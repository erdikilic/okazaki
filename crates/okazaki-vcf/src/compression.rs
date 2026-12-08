//! [`Compression`] of VCF and BCF files, and the decoders the reader builders put in front of
//! the parsers.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read, Seek, SeekFrom};
use std::num::NonZeroUsize;
use std::path::Path;

use flate2::bufread::MultiGzDecoder;
use okazaki_bgzf::EofBlockStatus;

/// Compression of VCF or BCF input or output.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Compression {
    /// Uncompressed: VCF text, or the BCF binary stream as such.
    Plain,
    /// BGZF (`.vcf.gz`, `.bcf`).
    Bgzf,
}

impl Compression {
    /// The compression a VCF file name asks for: BGZF for the `.gz`, `.bgz` and `.bgzf`
    /// extensions, and plain text otherwise.
    pub(crate) fn from_vcf_path(path: &Path) -> Self {
        match path.extension().and_then(|e| e.to_str()) {
            Some(ext)
                if ext.eq_ignore_ascii_case("gz")
                    || ext.eq_ignore_ascii_case("bgz")
                    || ext.eq_ignore_ascii_case("bgzf") =>
            {
                Self::Bgzf
            },
            _ => Self::Plain,
        }
    }
}

/// Bytes read from the start of the input to detect its compression.
const MAGIC_LEN: usize = 64;

/// Buffer size of the readers over the input and over decoded gzip.
const BUF_BYTES: usize = 256 * 1024;

/// A decoded input stream and the report of whether BGZF input ended without the end-of-file
/// marker block (never set for other input).
pub(crate) type Decoded = (Box<dyn BufRead + Send>, EofBlockStatus);

/// Settings shared by the VCF and BCF reader builders.
#[derive(Debug, Clone, Default)]
pub(crate) struct DecoderSettings {
    pub(crate) compression: Option<Compression>,
    pub(crate) worker_count: Option<NonZeroUsize>,
    pub(crate) require_eof_block: bool,
}

impl DecoderSettings {
    /// Opens `path` and returns a decoder over it. For seekable files, compression detection
    /// rewinds the [`File`] and passes it unwrapped so BGZF multithreaded readers can use
    /// positioned reads (`pread`).
    pub(crate) fn decoder_from_path(&self, path: &Path) -> io::Result<Decoded> {
        let mut file = File::open(path)?;
        let Some(compression) = self.compression else {
            let magic = read_magic(&mut file)?;
            let detected = detect_compression(&magic);
            if file.seek(SeekFrom::Start(0)).is_ok() {
                return self.wrap_reader(file, detected);
            }
            return self.wrap_reader(Cursor::new(magic).chain(file), detected);
        };
        self.wrap_reader(file, Some(compression))
    }

    /// Returns a decoder over `reader`: BGZF (on the calling thread, or on `worker_count`
    /// threads), other gzip, or none. Without a set compression, it is detected from up to the
    /// first 64 bytes, which are passed on to the decoder, so `reader` need not be seekable.
    pub(crate) fn decoder<R: Read + Send + 'static>(&self, mut reader: R) -> io::Result<Decoded> {
        if let Some(compression) = self.compression {
            return self.wrap_reader(reader, Some(compression));
        }
        let magic = read_magic(&mut reader)?;
        let detected = detect_compression(&magic);
        self.wrap_reader(Cursor::new(magic).chain(reader), detected)
    }

    fn wrap_reader<R: Read + Send + 'static>(
        &self,
        stream: R,
        compression: Option<Compression>,
    ) -> io::Result<Decoded> {
        Ok(match compression {
            Some(Compression::Bgzf) => match self.worker_count {
                Some(workers) => {
                    let bgzf = okazaki_bgzf::ReaderBuilder::new()
                        .set_worker_count(workers)
                        .set_require_eof_block(self.require_eof_block)
                        .build_from_reader(stream)?;
                    let status = bgzf.eof_block_status();
                    (Box::new(bgzf), status)
                },
                None => {
                    let mut bgzf =
                        okazaki_bgzf::Reader::new(BufReader::with_capacity(BUF_BYTES, stream));
                    bgzf.set_require_eof_block(self.require_eof_block);
                    let status = bgzf.eof_block_status();
                    (Box::new(bgzf), status)
                },
            },
            Some(Compression::Plain) => (
                Box::new(BufReader::with_capacity(BUF_BYTES, stream)),
                EofBlockStatus::default(),
            ),
            // Gzip other than BGZF, detected only.
            None => {
                let decoder = MultiGzDecoder::new(BufReader::with_capacity(BUF_BYTES, stream));
                (
                    Box::new(BufReader::with_capacity(BUF_BYTES, decoder)),
                    EofBlockStatus::default(),
                )
            },
        })
    }
}

fn detect_compression(magic: &[u8]) -> Option<Compression> {
    if okazaki_bgzf::is_bgzf(magic) {
        Some(Compression::Bgzf)
    } else if magic.starts_with(&[0x1f, 0x8b]) {
        None
    } else {
        Some(Compression::Plain)
    }
}

/// Reads up to [`MAGIC_LEN`] bytes, fewer only at the end of the input.
fn read_magic<R: Read>(reader: &mut R) -> io::Result<Vec<u8>> {
    let mut magic = Vec::with_capacity(MAGIC_LEN);
    reader.take(MAGIC_LEN as u64).read_to_end(&mut magic)?;
    Ok(magic)
}

/// The error of an indexed reader in strict mode for input without the end-of-file marker block.
fn missing_eof_block() -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        "BGZF file ends without the end-of-file marker block; the file is probably truncated",
    )
}

/// Whether input of `len` bytes ending with `tail` (its last bytes, at most 28) lacks the BGZF
/// end-of-file marker block. Empty input lacks nothing.
fn tail_lacks_eof_block(len: u64, tail: &[u8]) -> bool {
    len != 0 && tail != okazaki_bgzf::EOF_BLOCK
}

/// The end-of-file marker check of an indexed reader.
///
/// Indexed readers seek, so they rarely read up to the end of the file. Like htslib's
/// `bgzf_check_EOF`, which bcftools runs when it opens a file, the check compares the last 28
/// bytes of the file with the marker once, before the first read; the position of the input is
/// restored afterwards.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct EofBlockCheck {
    require: bool,
    /// The result, once checked.
    missing: Option<bool>,
}

impl EofBlockCheck {
    pub(crate) fn set_require(&mut self, require: bool) {
        self.require = require;
    }

    /// Whether the check has run and found the marker missing.
    pub(crate) fn missing(&self) -> bool {
        self.missing == Some(true)
    }

    /// Checks `inner` if not done yet, and returns [`io::ErrorKind::UnexpectedEof`] if the
    /// marker is missing and required.
    pub(crate) fn check<R: Read + Seek>(&mut self, inner: &mut R) -> io::Result<()> {
        if self.missing.is_none() {
            let pos = inner.stream_position()?;
            let len = inner.seek(SeekFrom::End(0))?;
            let mut tail = [0u8; okazaki_bgzf::EOF_BLOCK.len()];
            let tail_len = len.min(tail.len() as u64);
            inner.seek(SeekFrom::Start(len - tail_len))?;
            let tail = &mut tail[..tail_len as usize];
            inner.read_exact(tail)?;
            inner.seek(SeekFrom::Start(pos))?;
            self.missing = Some(tail_lacks_eof_block(len, tail));
        }
        self.enforce()
    }

    /// Async form of [`check`](Self::check).
    #[cfg(feature = "async")]
    pub(crate) async fn check_async<R>(&mut self, inner: &mut R) -> io::Result<()>
    where
        R: tokio::io::AsyncRead + tokio::io::AsyncSeek + Unpin,
    {
        use tokio::io::{AsyncReadExt, AsyncSeekExt};

        if self.missing.is_none() {
            let pos = inner.stream_position().await?;
            let len = inner.seek(SeekFrom::End(0)).await?;
            let mut tail = [0u8; okazaki_bgzf::EOF_BLOCK.len()];
            let tail_len = len.min(tail.len() as u64);
            inner.seek(SeekFrom::Start(len - tail_len)).await?;
            let tail = &mut tail[..tail_len as usize];
            inner.read_exact(tail).await?;
            inner.seek(SeekFrom::Start(pos)).await?;
            self.missing = Some(tail_lacks_eof_block(len, tail));
        }
        self.enforce()
    }

    fn enforce(&self) -> io::Result<()> {
        if self.require && self.missing() {
            Err(missing_eof_block())
        } else {
            Ok(())
        }
    }
}
