//! Thread-safe (`Send + Sync`) indexed FASTA reference with a bounded tile cache.
//!
//! [`SharedReference`] serves concurrent region fetches across threads from either a plain
//! `.fa` + `.fai` or a BGZF-compressed `.fa.gz`/`.fa.bgz` + `.fai` + `.gzi`. Plain FASTA uses
//! positioned file reads (`pread` on Unix) so disk I/O never contends on a shared seek offset.
//! BGZF FASTA uses a small pool of independent seekable [`okazaki_bgzf::gzi::IndexedReader`]
//! handles. Decoded reference tiles are kept in a bounded [`std::sync::RwLock`] cache so repeated
//! and adjacent fetches hit RAM with shared read locks.

use std::collections::{HashMap, VecDeque};
use std::fmt;
use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, RwLock};

use okazaki_bgzf::gzi;
use okazaki_core::Region;

use crate::indexed_reader::EofBlockCheck;
use crate::{fai, probe_gzip_magic};

/// Default tile size in bases (256 KiB).
const DEFAULT_TILE_BASES: u64 = 256 * 1024;
/// Default memory budget for cached tiles (64 MiB).
const DEFAULT_CACHE_BYTES: usize = 64 * 1024 * 1024;
/// Maximum number of pooled BGZF handles opened for concurrent inflation.
const MAX_BGZF_READERS: usize = 8;

fn invalid_data(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

fn invalid_input(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, msg.into())
}

fn shorter_than_index() -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        "FASTA file is shorter than its index describes",
    )
}

/// Appends `.ext` to a path (`ref.fa` -> `ref.fa.fai`).
fn with_added_extension(path: &Path, ext: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".");
    s.push(ext);
    PathBuf::from(s)
}

enum Backing {
    #[cfg(unix)]
    Plain(File),
    #[cfg(not(unix))]
    Plain(Mutex<File>),
    Bgzf {
        readers: Vec<Mutex<gzi::IndexedReader<File>>>,
        next: AtomicUsize,
    },
}

impl fmt::Debug for Backing {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Plain(_) => f.write_str("Plain"),
            Self::Bgzf { readers, .. } => f
                .debug_struct("Bgzf")
                .field("readers", &readers.len())
                .finish(),
        }
    }
}

impl Backing {
    fn read_exact_at(&self, offset: u64, dst: &mut [u8]) -> io::Result<()> {
        match self {
            #[cfg(unix)]
            Self::Plain(file) => {
                use std::os::unix::fs::FileExt;
                let mut done = 0usize;
                while done < dst.len() {
                    match file.read_at(&mut dst[done..], offset + done as u64) {
                        Ok(0) => {
                            return Err(shorter_than_index());
                        },
                        Ok(n) => done += n,
                        Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
                        Err(e) => return Err(e),
                    }
                }
                Ok(())
            },
            #[cfg(not(unix))]
            Self::Plain(file) => {
                let mut guard = file
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner);
                guard.seek(SeekFrom::Start(offset))?;
                guard.read_exact(dst).map_err(|e| {
                    if e.kind() == io::ErrorKind::UnexpectedEof {
                        shorter_than_index()
                    } else {
                        e
                    }
                })
            },
            Self::Bgzf { readers, next } => {
                let start_slot = next.fetch_add(1, Ordering::Relaxed) % readers.len();
                let mut chosen = None;
                for step in 0..readers.len() {
                    let slot = (start_slot + step) % readers.len();
                    if let Ok(guard) = readers[slot].try_lock() {
                        chosen = Some(guard);
                        break;
                    }
                }
                let mut guard = match chosen {
                    Some(g) => g,
                    None => readers[start_slot]
                        .lock()
                        .unwrap_or_else(std::sync::PoisonError::into_inner),
                };
                guard.seek(SeekFrom::Start(offset))?;
                guard.read_exact(dst).map_err(|e| {
                    if e.kind() == io::ErrorKind::UnexpectedEof {
                        shorter_than_index()
                    } else {
                        e
                    }
                })
            },
        }
    }
}

struct TileCache {
    max_bytes: usize,
    used_bytes: usize,
    entries: HashMap<(usize, u64), Arc<[u8]>>,
    order: VecDeque<(usize, u64)>,
}

impl TileCache {
    fn new(max_bytes: usize) -> Self {
        Self {
            max_bytes,
            used_bytes: 0,
            entries: HashMap::new(),
            order: VecDeque::new(),
        }
    }

    fn get(&self, key: &(usize, u64)) -> Option<&Arc<[u8]>> {
        self.entries.get(key)
    }

    fn insert(&mut self, key: (usize, u64), tile: Arc<[u8]>) {
        let len = tile.len();
        if len > self.max_bytes || self.entries.contains_key(&key) {
            return;
        }
        while self.used_bytes + len > self.max_bytes {
            let Some(evict_key) = self.order.pop_front() else {
                break;
            };
            if let Some(evicted) = self.entries.remove(&evict_key) {
                self.used_bytes -= evicted.len();
            }
        }
        self.used_bytes += len;
        self.entries.insert(key, tile);
        self.order.push_back(key);
    }
}

/// Thread-safe (`Send + Sync`) indexed FASTA reference with a bounded tile cache.
///
/// Serves region fetches concurrently from plain `.fa` or BGZF-compressed `.fa.gz`/`.fa.bgz`
/// files backed by `.fai` (and `.gzi` for BGZF). Bases are returned as stored with line
/// terminators removed and case preserved.
///
/// # Example
///
/// ```
/// use okazaki_fasta::{RecordRef, Region, SharedReference, Writer};
///
/// let path = std::env::temp_dir().join(format!("okazaki-fasta-shared-{}.fa", std::process::id()));
/// let mut writer = Writer::from_path(&path)?;
/// writer.write_record(RecordRef::new(b"chr1", b"ACGTACGTACGT"))?;
/// writer.finish()?;
///
/// let reference = SharedReference::from_path(&path)?;
/// assert_eq!(reference.fetch("chr1", 3, 6)?, b"GTAC");
/// assert_eq!(reference.fetch_region(&"chr1:9-12".parse()?)?, b"ACGT");
/// # std::fs::remove_file(&path)?;
/// # Ok::<(), std::io::Error>(())
/// ```
pub struct SharedReference {
    index: fai::Index,
    backing: Backing,
    /// Uncompressed length of the FASTA data, which bounds every read the index describes.
    data_len: u64,
    /// BGZF end-of-file marker state, checked when a BGZF file is opened.
    eof: EofBlockCheck,
    cache: RwLock<TileCache>,
    tile_bases: u64,
}

impl fmt::Debug for SharedReference {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (cached_tiles, cached_bytes, max_bytes) = {
            let cache = self
                .cache
                .read()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            (cache.entries.len(), cache.used_bytes, cache.max_bytes)
        };
        f.debug_struct("SharedReference")
            .field("sequences", &self.index.records().len())
            .field("backing", &self.backing)
            .field("eof_block_missing", &self.eof.missing())
            .field("tile_bases", &self.tile_bases)
            .field("cached_tiles", &cached_tiles)
            .field("cached_bytes", &cached_bytes)
            .field("max_cache_bytes", &max_bytes)
            .finish()
    }
}

impl SharedReference {
    /// Opens an indexed FASTA reference (plain or BGZF) for thread-safe random access.
    ///
    /// Reads `<path>.fai` when present, or builds the `.fai` index in memory otherwise. For BGZF
    /// files, reads `<path>.gzi` when present, or builds the `.gzi` index in memory otherwise,
    /// and checks the last 28 bytes for the BGZF end-of-file marker block (see
    /// [`eof_block_missing`](Self::eof_block_missing)). Plain (non-BGZF) gzip files are rejected
    /// with [`io::ErrorKind::InvalidData`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for plain gzip input or malformed indexes, and any
    /// I/O error from opening or reading the FASTA file and its indexes.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let mut probe = BufReader::with_capacity(64 * 1024, File::open(path)?);
        let (bgzf, gzip) = probe_gzip_magic(&mut probe)?;
        if !bgzf && gzip {
            return Err(invalid_data(
                "gzip-compressed FASTA must be BGZF-compressed (bgzip) for random access",
            ));
        }
        let mut eof = EofBlockCheck::default();
        if bgzf {
            eof.check(&mut probe)?;
        }
        drop(probe);

        let fai_path = with_added_extension(path, "fai");
        let index = if fai_path.exists() {
            fai::Index::read_from_path(&fai_path)?
        } else {
            fai::Index::build_from_path(path)?
        };

        let data_len;
        let backing = if bgzf {
            let gzi_path = with_added_extension(path, "gzi");
            let gzi = if gzi_path.exists() {
                gzi::Index::read_from_path(&gzi_path)?
            } else {
                gzi::Index::build(BufReader::with_capacity(1 << 20, File::open(path)?))?
            };
            let pool_size = std::thread::available_parallelism()
                .map_or(4, |n| n.get().clamp(2, MAX_BGZF_READERS));
            let mut readers = Vec::with_capacity(pool_size);
            for _ in 0..pool_size {
                let reader = gzi::IndexedReader::from_path_with_index(path, gzi.clone())?;
                readers.push(Mutex::new(reader));
            }
            data_len = readers[0]
                .get_mut()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .uncompressed_len();
            Backing::Bgzf {
                readers,
                next: AtomicUsize::new(0),
            }
        } else {
            let file = File::open(path)?;
            data_len = file.metadata()?.len();
            #[cfg(unix)]
            {
                Backing::Plain(file)
            }
            #[cfg(not(unix))]
            {
                Backing::Plain(Mutex::new(file))
            }
        };

        Ok(Self {
            index,
            backing,
            data_len,
            eof,
            cache: RwLock::new(TileCache::new(DEFAULT_CACHE_BYTES)),
            tile_bases: DEFAULT_TILE_BASES,
        })
    }

    /// Configures the memory budget in bytes for the shared tile cache (default: 64 MiB).
    ///
    /// Passing `0` disables tile caching and serves every fetch directly from the backing file.
    #[must_use]
    pub fn with_cache_bytes(mut self, bytes: usize) -> Self {
        self.tile_bases = if bytes == 0 {
            0
        } else {
            DEFAULT_TILE_BASES.min(bytes as u64).max(1)
        };
        self.cache = RwLock::new(TileCache::new(bytes));
        self
    }

    /// Returns `true` if the reference is BGZF and does not end with the BGZF end-of-file marker
    /// block, which [`from_path`](Self::from_path) checks. Always `false` for plain FASTA.
    ///
    /// Fetches still read the file by default, as htslib does with a warning; call
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block) to make a missing marker an
    /// [`io::ErrorKind::UnexpectedEof`] error instead.
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        self.eof.missing()
    }

    /// Sets whether a BGZF reference must end with the BGZF end-of-file marker block (default
    /// `false`). Has no effect on plain FASTA.
    ///
    /// With `true`, [`fetch`](Self::fetch), [`fetch_into`](Self::fetch_into) and
    /// [`fetch_region`](Self::fetch_region) return [`io::ErrorKind::UnexpectedEof`] for a BGZF
    /// file without the marker.
    pub fn set_require_eof_block(&mut self, require: bool) {
        if let Backing::Bgzf { readers, .. } = &mut self.backing {
            self.eof.require = require;
            for reader in readers {
                reader
                    .get_mut()
                    .unwrap_or_else(std::sync::PoisonError::into_inner)
                    .set_require_eof_block(require);
            }
        }
    }

    /// Returns the `.fai` index for this reference.
    #[inline]
    pub fn index(&self) -> &fai::Index {
        &self.index
    }

    /// Returns the bases in the 1-based inclusive range `start_1based..=end_1based` of `name`.
    ///
    /// `end_1based` is clamped to the sequence length; a start past the end of the sequence yields
    /// an empty vector.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `start_1based == 0` or
    /// `end_1based < start_1based`, [`io::ErrorKind::NotFound`] if `name` is not in the index,
    /// [`io::ErrorKind::UnexpectedEof`] if the file is shorter than the index describes (checked
    /// before any buffer is sized from the index) or, with
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block), if a BGZF file lacks the
    /// end-of-file marker block, and any I/O or decompression error.
    pub fn fetch(&self, name: &str, start_1based: u64, end_1based: u64) -> io::Result<Vec<u8>> {
        let mut out = Vec::new();
        self.fetch_into(name, start_1based, end_1based, &mut out)?;
        Ok(out)
    }

    /// Appends the bases in the 1-based inclusive range `start_1based..=end_1based` of `name` to
    /// `dst`.
    ///
    /// # Errors
    ///
    /// As for [`SharedReference::fetch`].
    pub fn fetch_into(
        &self,
        name: &str,
        start_1based: u64,
        end_1based: u64,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        if start_1based == 0 || end_1based < start_1based {
            return Err(invalid_input(format!(
                "invalid 1-based FASTA range {start_1based}..={end_1based}"
            )));
        }
        self.fetch_zero_based_into(name.as_bytes(), start_1based - 1, end_1based, dst)
    }

    /// Returns the bases covered by `region`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::NotFound`] if the sequence is not in the index,
    /// [`io::ErrorKind::UnexpectedEof`] if the file is shorter than the index describes or, with
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block), if a BGZF file lacks the
    /// end-of-file marker block, and any I/O or decompression error.
    pub fn fetch_region(&self, region: &Region) -> io::Result<Vec<u8>> {
        let (start, end) = region.to_zero_based();
        let mut out = Vec::new();
        self.fetch_zero_based_into(region.name().as_bytes(), start, end, &mut out)?;
        Ok(out)
    }

    fn fetch_zero_based_into(
        &self,
        name: &[u8],
        start: u64,
        end: u64,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        self.eof.ensure()?;
        let (seq_idx, record) = self.index.get_with_index(name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "sequence not found in FASTA index: {}",
                    String::from_utf8_lossy(name)
                ),
            )
        })?;

        let end = end.min(record.length);
        let start = start.min(end);
        if start == end {
            return Ok(());
        }

        self.raw_extent(record, start, end)?;
        let want = usize::try_from(end - start)
            .map_err(|_| invalid_input("FASTA region too large for this platform"))?;
        dst.reserve(want);

        if self.tile_bases == 0 {
            return self.read_bases_direct(record, start, end, dst);
        }

        let first_tile = start / self.tile_bases;
        let last_tile = (end - 1) / self.tile_bases;
        for tile_idx in first_tile..=last_tile {
            let tile_start = tile_idx * self.tile_bases;
            let tile_end = tile_start
                .saturating_add(self.tile_bases)
                .min(record.length);
            let sub_start = (start.max(tile_start) - tile_start) as usize;
            let sub_end = (end.min(tile_end) - tile_start) as usize;
            let key = (seq_idx, tile_idx);

            if let Some(tile) = self
                .cache
                .read()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .get(&key)
                .cloned()
            {
                dst.extend_from_slice(&tile[sub_start..sub_end]);
                continue;
            }

            let mut tile_buf = Vec::with_capacity((tile_end - tile_start) as usize);
            self.read_bases_direct(record, tile_start, tile_end, &mut tile_buf)?;
            let tile: Arc<[u8]> = Arc::from(tile_buf);
            dst.extend_from_slice(&tile[sub_start..sub_end]);

            let mut cache = self
                .cache
                .write()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            cache.insert(key, tile);
        }

        Ok(())
    }

    /// Returns the byte offset and byte length of bases `[start, end)` of `record` in the
    /// uncompressed file, checking that they lie within it.
    fn raw_extent(&self, record: &fai::Record, start: u64, end: u64) -> io::Result<(u64, usize)> {
        let overflow = || invalid_data("FASTA index offsets overflow");
        let first = record.base_offset(start).ok_or_else(overflow)?;
        let last = record
            .base_offset(end - 1)
            .and_then(|o| o.checked_add(1))
            .ok_or_else(overflow)?;
        if last > self.data_len {
            return Err(shorter_than_index());
        }
        let raw_len = usize::try_from(last - first)
            .map_err(|_| invalid_input("FASTA region too large for this platform"))?;
        Ok((first, raw_len))
    }

    fn read_bases_direct(
        &self,
        record: &fai::Record,
        start: u64,
        end: u64,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        let (first, raw_len) = self.raw_extent(record, start, end)?;
        let mut raw_buf = vec![0u8; raw_len];
        self.backing.read_exact_at(first, &mut raw_buf)?;

        let line_bases = record.line_bases;
        let skip = (record.line_width - record.line_bases) as usize;
        let mut col = start % line_bases;
        let mut remaining = end - start;
        let mut raw = raw_buf.as_slice();
        dst.reserve(remaining as usize);
        while remaining > 0 {
            let take = (line_bases - col).min(remaining) as usize;
            dst.extend_from_slice(&raw[..take]);
            remaining -= take as u64;
            raw = &raw[take..];
            if remaining > 0 {
                raw = &raw[skip..];
            }
            col = 0;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::io::Write;
    use std::sync::Arc;
    use std::thread;

    use okazaki_bgzf::{CompressionLevel, Writer as BgzfWriter};

    use super::*;
    use crate::{RecordRef, WriterBuilder};

    fn assert_send_sync<T: Send + Sync>() {}

    fn make_seq(seed: usize, len: usize) -> Vec<u8> {
        const BASES: &[u8] = b"ACGTacgtNn";
        (0..len)
            .map(|i| BASES[(i * 13 + seed * 7) % BASES.len()])
            .collect()
    }

    #[test]
    fn shared_reference_concurrent_plain_and_bgzf() {
        assert_send_sync::<SharedReference>();

        let dir = std::env::temp_dir();
        let pid = std::process::id();
        let plain_path = dir.join(format!("okazaki-fasta-shared-plain-{pid}.fa"));
        let bgzf_path = dir.join(format!("okazaki-fasta-shared-bgzf-{pid}.fa.gz"));

        let chr1 = make_seq(1, 300_000);
        let chr2 = make_seq(2, 120_000);

        let mut fasta_bytes = Vec::new();
        {
            let mut w = WriterBuilder::new()
                .set_line_width(Some(60))
                .build_from_writer(&mut fasta_bytes);
            w.write_record(RecordRef::new(b"chr1", &chr1)).unwrap();
            w.write_record(RecordRef::new(b"chr2", &chr2)).unwrap();
            w.finish().unwrap();
        }
        std::fs::write(&plain_path, &fasta_bytes).unwrap();

        let mut bgzf_writer = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
        bgzf_writer.write_all(&fasta_bytes).unwrap();
        let bgzf_bytes = bgzf_writer.finish().unwrap();
        std::fs::write(&bgzf_path, &bgzf_bytes).unwrap();

        let fai = fai::Index::build(fasta_bytes.as_slice()).unwrap();
        fai.write_to_path(with_added_extension(&plain_path, "fai"))
            .unwrap();
        fai.write_to_path(with_added_extension(&bgzf_path, "fai"))
            .unwrap();
        let gzi = gzi::Index::build(bgzf_bytes.as_slice()).unwrap();
        gzi.write_to_path(with_added_extension(&bgzf_path, "gzi"))
            .unwrap();

        let chr1 = Arc::new(chr1);
        let chr2 = Arc::new(chr2);

        for (label, path, cache_bytes) in [
            ("plain_cached", &plain_path, 512 * 1024),
            ("plain_small_cache", &plain_path, 32 * 1024),
            ("plain_uncached", &plain_path, 0),
            ("bgzf_cached", &bgzf_path, 512 * 1024),
            ("bgzf_uncached", &bgzf_path, 0),
        ] {
            let reference = Arc::new(
                SharedReference::from_path(path)
                    .unwrap()
                    .with_cache_bytes(cache_bytes),
            );
            assert_eq!(reference.index().records().len(), 2);

            let mut handles = Vec::new();
            for t in 0..8usize {
                let r = Arc::clone(&reference);
                let c1 = Arc::clone(&chr1);
                let c2 = Arc::clone(&chr2);
                handles.push(thread::spawn(move || {
                    for iter in 0..40usize {
                        let (name, seq) = if (t + iter) % 2 == 0 {
                            ("chr1", &c1[..])
                        } else {
                            ("chr2", &c2[..])
                        };
                        let start0 = ((t * 17_389 + iter * 8_191) % (seq.len() - 500)) as u64;
                        let len = ((iter * 137 + t * 53) % 4_000 + 1) as u64;
                        let end0 = (start0 + len).min(seq.len() as u64);
                        let got = r.fetch(name, start0 + 1, end0).unwrap();
                        assert_eq!(
                            got,
                            &seq[start0 as usize..end0 as usize],
                            "{label} thread={t} iter={iter}"
                        );
                    }
                    // Whole-sequence region query.
                    let region: Region = "chr2:1000-2500".parse().unwrap();
                    assert_eq!(r.fetch_region(&region).unwrap(), &c2[999..2500]);
                }));
            }
            for h in handles {
                h.join().unwrap();
            }

            // Edge cases: invalid range, missing sequence, clamped end, start past end.
            assert_eq!(
                reference.fetch("chr1", 0, 10).unwrap_err().kind(),
                io::ErrorKind::InvalidInput
            );
            assert_eq!(
                reference.fetch("chr1", 20, 10).unwrap_err().kind(),
                io::ErrorKind::InvalidInput
            );
            assert_eq!(
                reference.fetch("missing", 1, 10).unwrap_err().kind(),
                io::ErrorKind::NotFound
            );
            assert_eq!(
                reference.fetch("chr2", 119_995, 130_000).unwrap(),
                &chr2[119_994..]
            );
            assert_eq!(reference.fetch("chr2", 200_000, 200_010).unwrap(), b"");
        }

        for p in [
            plain_path.clone(),
            with_added_extension(&plain_path, "fai"),
            bgzf_path.clone(),
            with_added_extension(&bgzf_path, "fai"),
            with_added_extension(&bgzf_path, "gzi"),
        ] {
            let _ = std::fs::remove_file(p);
        }
    }

    #[test]
    fn shared_reference_reports_and_enforces_missing_eof_block() {
        let dir = std::env::temp_dir();
        let pid = std::process::id();
        let fasta = b">chr1\nACGTACGT\n";
        let mut writer = BgzfWriter::new(Vec::new());
        writer.write_all(fasta).unwrap();
        let full = writer.finish().unwrap();
        let truncated = full[..full.len() - okazaki_bgzf::EOF_BLOCK.len()].to_vec();

        let plain_path = dir.join(format!("okazaki-fasta-shared-eof-plain-{pid}.fa"));
        let full_path = dir.join(format!("okazaki-fasta-shared-eof-full-{pid}.fa.gz"));
        let truncated_path = dir.join(format!("okazaki-fasta-shared-eof-truncated-{pid}.fa.gz"));
        std::fs::write(&plain_path, fasta).unwrap();
        std::fs::write(&full_path, &full).unwrap();
        std::fs::write(&truncated_path, &truncated).unwrap();

        let mut reference = SharedReference::from_path(&truncated_path).unwrap();
        assert!(reference.eof_block_missing());
        assert_eq!(reference.fetch("chr1", 2, 5).unwrap(), b"CGTA");
        reference.set_require_eof_block(true);
        assert_eq!(
            reference.fetch("chr1", 1, 4).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        assert_eq!(
            reference
                .fetch_region(&"chr1:1-4".parse().unwrap())
                .unwrap_err()
                .kind(),
            io::ErrorKind::UnexpectedEof
        );

        for path in [&full_path, &plain_path] {
            let mut reference = SharedReference::from_path(path).unwrap();
            reference.set_require_eof_block(true);
            assert!(!reference.eof_block_missing());
            assert_eq!(reference.fetch("chr1", 1, 4).unwrap(), b"ACGT");
        }

        for path in [plain_path, full_path, truncated_path] {
            let _ = std::fs::remove_file(path);
        }
    }
}
