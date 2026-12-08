//! Streaming, batched and parallel BAM v1 readers.
//!
//! - [`Reader::read_record`] reads one record into a reused [`Record`] buffer.
//! - [`Reader::read_batch`] and [`Reader::batches`] pack consecutive raw records into a contiguous
//!   [`RecordBatch`] arena of a requested size, without a heap allocation per record.
//! - [`Reader::par_for_each_batch`] copies records into [`RecordBatch`]es and hands them to a Rayon
//!   thread pool created for the call, or to the pool given to its `_on_pool` form; it works with
//!   any reader.
//! - [`Reader::into_par_for_each_zero_copy`] and [`Reader::into_par_transform`] hand batches
//!   borrowed from the inflated BGZF buffers of a multithreaded reader to the BGZF reader's pool or
//!   one created for the call, or to the pool given to their `_on_pool` forms.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use okazaki_bgzf::{EofBlockStatus, Reader as BgzfReader};
use okazaki_sam::{Header, ReferenceSequence};

use crate::record::{Record, validate_record_bytes};

mod batch;
mod builder;
mod spec;
mod transform;
mod zero_copy;

pub use batch::{BatchIter, RecordBatch};
pub use builder::ReaderBuilder;
pub use zero_copy::ZeroCopyBatch;

const BAM_MAGIC: &[u8; 4] = b"BAM\x01";
const FILE_BUF_CAPACITY: usize = 1 << 20;

/// Reads a BAM v1 binary header (`BAM\x01`, SAM header text, and reference dictionary).
///
/// The reference dictionary from the binary section replaces any `@SQ` references parsed from
/// the header text, and the `@SQ` lines are rewritten to match it (see
/// [`Header::set_references`]), so a file whose text lacks `@SQ` lines gets them. On success
/// `reader` is positioned at the first record.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if the magic number is wrong, a reference name has
/// length 0 or appears twice, or a reference length is outside `1..=2147483647`,
/// [`io::ErrorKind::UnexpectedEof`] if the stream ends inside the header, and any error from
/// parsing the SAM header text with [`Header::parse_sam_text`].
pub fn read_header<R: Read>(reader: &mut R) -> io::Result<Header> {
    let mut magic = [0u8; 4];
    reader.read_exact(&mut magic)?;
    if &magic != BAM_MAGIC {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BAM magic number (expected BAM\\x01)",
        ));
    }

    let mut u32_buf = [0u8; 4];
    reader.read_exact(&mut u32_buf)?;
    let l_text = u32::from_le_bytes(u32_buf) as usize;
    let mut text = Vec::new();
    append_exact(reader, &mut text, l_text)?;

    let mut header = Header::parse_sam_text(&text)?;

    reader.read_exact(&mut u32_buf)?;
    let n_ref = u32::from_le_bytes(u32_buf) as usize;
    let mut refs = Vec::with_capacity(n_ref.min(MAX_PREALLOC_ITEMS));
    for _ in 0..n_ref {
        reader.read_exact(&mut u32_buf)?;
        let l_name = u32::from_le_bytes(u32_buf) as usize;
        if l_name == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM reference sequence has l_name == 0",
            ));
        }
        let mut name = Vec::new();
        append_exact(reader, &mut name, l_name)?;
        if name.last() == Some(&0) {
            name.pop();
        }
        reader.read_exact(&mut u32_buf)?;
        let length = u32::from_le_bytes(u32_buf);
        if !(1..=i32::MAX as u32).contains(&length) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BAM reference {} length {length} is outside 1..=2147483647",
                    String::from_utf8_lossy(&name)
                ),
            ));
        }
        refs.push(ReferenceSequence::new(name, length));
    }
    header
        .set_references(refs)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.to_string()))?;
    Ok(header)
}

/// Creates a Rayon pool with one thread per available CPU (or `RAYON_NUM_THREADS`), for the
/// parallel methods called without a pool.
fn default_pool() -> io::Result<rayon::ThreadPool> {
    rayon::ThreadPoolBuilder::new()
        .thread_name(|i| format!("okazaki-bam-{i}"))
        .build()
        .map_err(io::Error::other)
}

/// Reads a 4-byte LE `block_size`, returning `Ok(None)` on clean EOF.
#[inline]
fn read_block_size<R: Read>(reader: &mut R) -> io::Result<Option<usize>> {
    let mut buf = [0u8; 4];
    let mut n = 0usize;
    while n < 4 {
        match reader.read(&mut buf[n..]) {
            Ok(0) => {
                if n == 0 {
                    return Ok(None);
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BAM record block_size",
                ));
            },
            Ok(k) => n += k,
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }
    Ok(Some(u32::from_le_bytes(buf) as usize))
}

/// Upper bound on bytes reserved up front from a length field read from untrusted input.
/// Larger payloads still load; the buffer grows only as bytes actually arrive.
pub(crate) const MAX_PREALLOC_BYTES: usize = 1 << 22;

/// Upper bound on elements reserved up front from a count field read from untrusted input.
pub(crate) const MAX_PREALLOC_ITEMS: usize = 4096;

/// Appends exactly `len` bytes from `reader` to `dst`.
///
/// Reservation is capped at [`MAX_PREALLOC_BYTES`], so a corrupt length field cannot force
/// an oversized allocation; a short stream fails with [`io::ErrorKind::UnexpectedEof`].
pub(crate) fn append_exact<R: Read>(
    reader: &mut R,
    dst: &mut Vec<u8>,
    len: usize,
) -> io::Result<()> {
    dst.reserve(len.min(MAX_PREALLOC_BYTES));
    let read = reader.take(len as u64).read_to_end(dst)?;
    if read < len {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "unexpected EOF inside BAM data",
        ));
    }
    Ok(())
}

/// Appends `len` bytes from `reader` to `dst`, copying straight from `fill_buf()` without
/// zero-filling `dst` or using an intermediate buffer.
#[inline]
pub(crate) fn append_exact_bufread<R: BufRead>(
    reader: &mut R,
    dst: &mut Vec<u8>,
    mut len: usize,
) -> io::Result<()> {
    dst.reserve(len.min(MAX_PREALLOC_BYTES));
    while len > 0 {
        let avail = match reader.fill_buf() {
            Ok(buf) => buf,
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        if avail.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "unexpected EOF inside BAM record",
            ));
        }
        let take = avail.len().min(len);
        dst.extend_from_slice(&avail[..take]);
        reader.consume(take);
        len -= take;
    }
    Ok(())
}

/// Reads a 4-byte LE `block_size` from a `BufRead`, directly from its buffer when it holds all
/// four bytes; returns `Ok(None)` on clean EOF.
#[inline]
pub(crate) fn read_block_size_bufread<R: BufRead>(reader: &mut R) -> io::Result<Option<usize>> {
    loop {
        match reader.fill_buf() {
            Ok(avail) if avail.len() >= 4 => {
                let n = u32::from_le_bytes([avail[0], avail[1], avail[2], avail[3]]) as usize;
                reader.consume(4);
                return Ok(Some(n));
            },
            Ok(_) => break,
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }
    read_block_size(reader)
}

/// A BAM v1 reader over a decompressed BAM byte stream `R` (typically a
/// [`okazaki_bgzf::Reader`] or [`okazaki_bgzf::MultithreadedReader`]).
///
/// Call [`read_header`](Self::read_header) once, then read records. Record reading methods
/// require `R: BufRead`; [`read_record_unbuffered`] reads from a plain `Read` stream.
///
/// # The BGZF end-of-file marker block
///
/// A BAM file ends with an empty BGZF block, the end-of-file marker. As htslib does with the
/// warning "EOF marker is absent", input that ends right after a complete block without the
/// marker is read to its end; [`eof_block_missing`](Self::eof_block_missing) then returns
/// `true`, since the file may have been cut short at a block boundary. To make such input an
/// [`io::ErrorKind::UnexpectedEof`] error after its last record, call
/// [`ReaderBuilder::set_require_eof_block`] or, for [`Reader::new`] and [`Reader::from_path`],
/// `get_mut().set_require_eof_block(true)`. Input cut inside a block is an error in either mode.
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
    eof_status: EofBlockStatus,
}

impl<R: Read> Reader<BgzfReader<R>> {
    /// Creates a BAM reader over BGZF-compressed input `inner`, decompressed on the calling
    /// thread.
    pub fn new(inner: R) -> Self {
        let bgzf = BgzfReader::new(inner);
        let eof_status = bgzf.eof_block_status();
        Self::with_eof_status(bgzf, eof_status)
    }
}

impl<R> Reader<R> {
    /// Creates a BAM reader over an already decompressed BAM byte stream `inner`.
    ///
    /// [`eof_block_missing`](Self::eof_block_missing) of this reader is always `false`; for a
    /// BGZF reader passed as `inner`, ask it through [`get_ref`](Self::get_ref).
    pub fn from_decompressed(inner: R) -> Self {
        Self::with_eof_status(inner, EofBlockStatus::default())
    }

    /// Creates a BAM reader over a decompressed stream that reports a missing BGZF end-of-file
    /// marker block through `eof_status`.
    pub(crate) fn with_eof_status(inner: R, eof_status: EofBlockStatus) -> Self {
        Self { inner, eof_status }
    }

    /// Returns `true` if the BGZF input has been read to its end and ended right after a block
    /// holding data, without the end-of-file marker block.
    ///
    /// The records read are complete, but the file may have been cut short at a block boundary;
    /// htslib warns "EOF marker is absent" for such a file. Returns `false` before the end of the
    /// input is reached, for uncompressed input, in strict mode (where such input is an error),
    /// and for a reader made with [`from_decompressed`](Self::from_decompressed).
    ///
    /// ```
    /// use okazaki_bam::{Reader, Record, RecordBuilder, Writer};
    /// use okazaki_sam::Header;
    ///
    /// let mut writer = Writer::new(Vec::new());
    /// writer.write_header(&Header::new())?;
    /// let record = RecordBuilder::new()
    ///     .set_name("r1")
    ///     .set_sequence("ACGT")
    ///     .build()?;
    /// writer.write_record(record.as_ref())?;
    /// let mut bam = writer.finish()?;
    /// bam.truncate(bam.len() - okazaki_bgzf::EOF_BLOCK.len());
    ///
    /// let mut reader = Reader::new(bam.as_slice());
    /// reader.read_header()?;
    /// let mut record = Record::default();
    /// while reader.read_record(&mut record)? {}
    /// assert!(reader.eof_block_missing());
    ///
    /// let mut strict = Reader::new(bam.as_slice());
    /// strict.get_mut().set_require_eof_block(true);
    /// strict.read_header()?;
    /// assert!(strict.read_record(&mut record)?);
    /// let err = strict.read_record(&mut record).unwrap_err();
    /// assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);
    /// # Ok::<(), std::io::Error>(())
    /// ```
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after this reader is moved or consumed, for example by
    /// [`Reader::into_par_for_each_zero_copy`].
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.eof_status.clone()
    }

    /// Returns a shared reference to the underlying stream.
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying stream.
    pub fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }

    /// Consumes the reader and returns its inner stream.
    pub fn into_inner(self) -> R {
        self.inner
    }
}

impl<R: Read> Reader<R> {
    /// Reads the BAM header (magic number, SAM header text and reference dictionary).
    ///
    /// Call this once before reading records; afterwards the reader is positioned at the first
    /// record.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for the free function [`read_header`](fn@read_header).
    pub fn read_header(&mut self) -> io::Result<Header> {
        read_header(&mut self.inner)
    }
}

impl Reader<BgzfReader<BufReader<File>>> {
    /// Opens a BGZF-compressed BAM file at `path` for single-threaded reading through a 1 MiB
    /// [`BufReader`].
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let f = BufReader::with_capacity(FILE_BUF_CAPACITY, File::open(path)?);
        Ok(Self::new(f))
    }
}

impl<R: BufRead> Reader<R> {
    /// Reads the next BAM record into `dst`, reusing its buffer.
    ///
    /// Returns `Ok(true)` if a record was read, or `Ok(false)` at end of stream.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::UnexpectedEof`] if the stream ends inside a record,
    /// [`io::ErrorKind::InvalidData`] if the record fails validation, or any error from the
    /// underlying stream. On error `dst` is reset to [`Record::default`], so it never holds
    /// unvalidated bytes.
    #[inline]
    pub fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        let Some(block_size) = read_block_size_bufread(&mut self.inner)? else {
            return Ok(false);
        };
        dst.0.clear();
        let res = append_exact_bufread(&mut self.inner, &mut dst.0, block_size)
            .and_then(|()| validate_record_bytes(&dst.0));
        if let Err(e) = res {
            dst.reset();
            return Err(e);
        }
        Ok(true)
    }

    /// Returns an iterator over the remaining records as owned [`Record`]s.
    ///
    /// Each item allocates a record; [`read_record`](Self::read_record) with a reused
    /// [`Record`] avoids that. The iterator ends after the first error.
    pub fn records(&mut self) -> Records<'_, R> {
        Records {
            reader: self,
            done: false,
        }
    }
}

/// Iterator over the records of a [`Reader`], returned by [`Reader::records`].
#[derive(Debug)]
pub struct Records<'a, R> {
    reader: &'a mut Reader<R>,
    done: bool,
}

impl<R: BufRead> Iterator for Records<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut record = Record::default();
        match self.reader.read_record(&mut record) {
            Ok(true) => Some(Ok(record)),
            Ok(false) => {
                self.done = true;
                None
            },
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }
}

/// Reads one BAM record from a plain `Read` (non-`BufRead`) stream into `dst`.
///
/// Returns `Ok(true)` if a record was read, or `Ok(false)` at end of stream.
///
/// # Errors
///
/// Returns the errors listed for [`Reader::read_record`]. On error `dst` is reset to
/// [`Record::default`], so it never holds unvalidated bytes.
pub fn read_record_unbuffered<R: Read>(reader: &mut R, dst: &mut Record) -> io::Result<bool> {
    let Some(block_size) = read_block_size(reader)? else {
        return Ok(false);
    };
    dst.0.clear();
    let res =
        append_exact(reader, &mut dst.0, block_size).and_then(|()| validate_record_bytes(&dst.0));
    if let Err(e) = res {
        dst.reset();
        return Err(e);
    }
    Ok(true)
}
