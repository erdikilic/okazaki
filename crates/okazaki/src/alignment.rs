//! Format-agnostic alignment reading and writing across SAM, BAM, and CRAM.
//!
//! [`AlignmentReader`] detects the format from the leading bytes, looking inside gzip and BGZF
//! compression as htslib does (with file-extension fallback for empty streams), and yields every
//! record as an [`okazaki_sam::Record`]. [`AlignmentReaderBuilder`] sets the inflate threads, the
//! end-of-file marker rule and the CRAM reference. [`AlignmentWriter`] selects the output format
//! from the file extension (or an explicit [`AlignmentFormat`]) and writes
//! [`okazaki_sam::Record`]s to SAM, BAM, or CRAM.
//!
//! # The BGZF end-of-file marker block
//!
//! BAM and BGZF-compressed SAM end with an empty BGZF block, the end-of-file marker. As htslib
//! does with the warning "EOF marker is absent", the readers read a file without it, whose last
//! records may have been cut off at a block boundary, and report it:
//! [`AlignmentReader::eof_block_missing`] once the records have been read, and
//! [`AlignmentIndexedReader::eof_block_missing`] when the file is opened, from its last 28 bytes.
//! `set_require_eof_block(true)` on [`AlignmentReaderBuilder`] or
//! [`AlignmentIndexedReaderBuilder`] makes such a file an [`io::ErrorKind::UnexpectedEof`] error
//! instead.

use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Cursor, Read, Write};
#[cfg(feature = "bgzf")]
use std::num::NonZeroUsize;
use std::path::Path;
#[cfg(any(feature = "bam", feature = "cram"))]
use std::path::PathBuf;

#[cfg(any(feature = "bam", feature = "cram"))]
use okazaki_core::IntervalSet;
#[cfg(doc)]
use okazaki_core::Region;
pub use okazaki_core::TryIntoRegion;
use okazaki_sam::{Header, Record};

const IO_BUF_BYTES: usize = 1 << 20;
/// Leading bytes read for detection: a full canonical BGZF block header.
const MAGIC_LEN: usize = 18;
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];
const BAM_MAGIC: &[u8; 4] = b"BAM\x01";

/// External reference passed to the CRAM decoder or encoder.
#[cfg(feature = "cram")]
type CramReference = Box<dyn okazaki_cram::ReferenceSource>;
/// Without the `cram` feature no reference can be given.
#[cfg(not(feature = "cram"))]
type CramReference = std::convert::Infallible;

/// Reports whether BGZF input ended without the end-of-file marker block.
#[cfg(feature = "bgzf")]
use okazaki_bgzf::EofBlockStatus;

/// Without BGZF support no input is BGZF, so no marker is ever missing.
#[cfg(not(feature = "bgzf"))]
#[derive(Clone, Debug, Default)]
struct EofBlockStatus(());

#[cfg(not(feature = "bgzf"))]
impl EofBlockStatus {
    fn eof_block_missing(&self) -> bool {
        false
    }
}

/// How BGZF input is inflated.
#[derive(Clone, Copy, Debug, Default)]
struct BgzfOptions {
    /// Background inflate threads; the calling thread inflates when `None`.
    #[cfg(feature = "bgzf")]
    worker_count: Option<NonZeroUsize>,
    /// Whether the input must end with the end-of-file marker block.
    #[cfg_attr(not(feature = "bgzf"), allow(dead_code))]
    require_eof_block: bool,
}

/// Alignment file format handled by [`AlignmentReader`] and [`AlignmentWriter`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum AlignmentFormat {
    /// SAM v1 text.
    Sam,
    /// Binary BAM v1, normally BGZF-compressed.
    Bam,
    /// CRAM 3.0 or 3.1.
    Cram,
}

impl AlignmentFormat {
    /// Infers the alignment format from a path's file extension (`.sam`, `.bam`, `.cram`),
    /// compared case-insensitively.
    #[must_use]
    pub fn from_extension(path: &Path) -> Option<Self> {
        let ext = path.extension()?.to_str()?;
        if ext.eq_ignore_ascii_case("sam") {
            Some(Self::Sam)
        } else if ext.eq_ignore_ascii_case("bam") {
            Some(Self::Bam)
        } else if ext.eq_ignore_ascii_case("cram") {
            Some(Self::Cram)
        } else {
            None
        }
    }

    /// Detects the alignment format from the leading bytes of a stream.
    ///
    /// - `CRAM` magic (with major version byte `<= 4` when present) maps to [`Self::Cram`].
    /// - `BAM\1` (uncompressed BAM) maps to [`Self::Bam`].
    /// - Gzip / BGZF magic (`0x1f 0x8b`) maps to [`Self::Bam`] without looking at the compressed
    ///   content. [`AlignmentReader`] decompresses such input and reads it as SAM unless it starts
    ///   with `BAM\1`.
    /// - All other inputs return `None` (callers typically fall back to extension or
    ///   [`Self::Sam`]).
    #[must_use]
    pub fn from_magic(bytes: &[u8]) -> Option<Self> {
        if bytes.starts_with(b"CRAM") && (bytes.len() < 5 || bytes[4] <= 4) {
            Some(Self::Cram)
        } else if bytes.starts_with(&GZIP_MAGIC) || bytes.starts_with(BAM_MAGIC) {
            Some(Self::Bam)
        } else {
            None
        }
    }

    /// Detects the alignment format from leading magic bytes, falling back to `path`'s extension
    /// and finally [`Self::Sam`].
    #[must_use]
    pub fn detect(bytes: &[u8], path: Option<&Path>) -> Self {
        Self::from_magic(bytes)
            .or_else(|| path.and_then(Self::from_extension))
            .unwrap_or(Self::Sam)
    }
}

/// Reads up to `len` bytes, fewer only at end of input.
fn read_head<R: Read + ?Sized>(reader: &mut R, len: usize) -> io::Result<Vec<u8>> {
    let mut buf = Vec::with_capacity(len);
    reader.take(len as u64).read_to_end(&mut buf)?;
    Ok(buf)
}

/// Input handed to a format decoder.
enum Input {
    /// The bytes as stored: SAM text, BGZF-compressed BAM, or CRAM.
    Stored(Box<dyn Read + Send>),
    /// Decompressed content of gzip or BGZF input, or uncompressed BAM.
    Decoded(Box<dyn BufRead + Send>),
}

impl Input {
    /// Detects the format of `reader` from its leading bytes, as htslib's `hts_detect_format`
    /// does: gzip and BGZF input is identified by its decompressed content (`BAM\1` for BAM,
    /// SAM otherwise). BGZF input is inflated as `options` set, and the returned status reports
    /// a missing end-of-file marker block.
    fn detect(
        mut reader: Box<dyn Read + Send>,
        path: Option<&Path>,
        options: BgzfOptions,
    ) -> io::Result<(AlignmentFormat, Self, EofBlockStatus)> {
        let prefix = read_head(&mut reader, MAGIC_LEN)?;
        let gzip = prefix.starts_with(&GZIP_MAGIC);
        let bgzf = is_bgzf(&prefix);
        let raw_bam = prefix.starts_with(BAM_MAGIC);
        let format = AlignmentFormat::detect(&prefix, path);
        let stored: Box<dyn Read + Send> = Box::new(Cursor::new(prefix).chain(reader));
        if gzip {
            let (mut decoded, status) = decompress(stored, bgzf, options)?;
            let head = read_head(&mut decoded, BAM_MAGIC.len())?;
            let format = if head.starts_with(BAM_MAGIC) {
                AlignmentFormat::Bam
            } else {
                AlignmentFormat::Sam
            };
            let decoded = Cursor::new(head).chain(decoded);
            let decoded = Box::new(BufReader::with_capacity(IO_BUF_BYTES, decoded));
            return Ok((format, Self::Decoded(decoded), status));
        }
        if raw_bam {
            let decoded = Box::new(BufReader::with_capacity(IO_BUF_BYTES, stored));
            return Ok((
                AlignmentFormat::Bam,
                Self::Decoded(decoded),
                EofBlockStatus::default(),
            ));
        }
        Ok((format, Self::Stored(stored), EofBlockStatus::default()))
    }
}

#[cfg(feature = "bgzf")]
fn is_bgzf(prefix: &[u8]) -> bool {
    okazaki_bgzf::is_bgzf(prefix)
}

#[cfg(not(feature = "bgzf"))]
fn is_bgzf(_prefix: &[u8]) -> bool {
    false
}

/// Returns a BGZF reader over `stored`, inflating as `options` set, and the status that reports
/// a missing end-of-file marker block.
#[cfg(feature = "bgzf")]
fn bgzf_reader(
    stored: Box<dyn Read + Send>,
    options: BgzfOptions,
) -> io::Result<(Box<dyn BufRead + Send>, EofBlockStatus)> {
    match options.worker_count {
        Some(workers) => {
            let reader = okazaki_bgzf::ReaderBuilder::new()
                .set_worker_count(workers)
                .set_require_eof_block(options.require_eof_block)
                .build_from_reader(stored)?;
            let status = reader.eof_block_status();
            Ok((Box::new(reader), status))
        },
        None => {
            let mut reader = okazaki_bgzf::Reader::new(stored);
            reader.set_require_eof_block(options.require_eof_block);
            let status = reader.eof_block_status();
            Ok((Box::new(reader), status))
        },
    }
}

/// Returns a decoder over gzip input: the BGZF reader for BGZF, otherwise a gzip stream decoder,
/// and the status that reports a missing BGZF end-of-file marker block.
#[cfg(feature = "bgzf")]
fn decompress(
    stored: Box<dyn Read + Send>,
    is_bgzf: bool,
    options: BgzfOptions,
) -> io::Result<(Box<dyn Read + Send>, EofBlockStatus)> {
    if is_bgzf {
        let (reader, status) = bgzf_reader(stored, options)?;
        Ok((Box::new(reader), status))
    } else {
        Ok((decompress_gzip(stored)?, EofBlockStatus::default()))
    }
}

#[cfg(not(feature = "bgzf"))]
fn decompress(
    stored: Box<dyn Read + Send>,
    _is_bgzf: bool,
    _options: BgzfOptions,
) -> io::Result<(Box<dyn Read + Send>, EofBlockStatus)> {
    drop(stored);
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "reading gzip-compressed alignments requires the `bgzf` feature",
    ))
}

#[cfg(all(feature = "bgzf", any(feature = "gz", feature = "parallel-gz")))]
fn decompress_gzip(stored: Box<dyn Read + Send>) -> io::Result<Box<dyn Read + Send>> {
    let buffered = BufReader::with_capacity(IO_BUF_BYTES, stored);
    Ok(Box::new(okazaki_bgzf::gz::Reader::new(buffered)))
}

#[cfg(all(feature = "bgzf", not(any(feature = "gz", feature = "parallel-gz"))))]
fn decompress_gzip(stored: Box<dyn Read + Send>) -> io::Result<Box<dyn Read + Send>> {
    drop(stored);
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "reading gzip-compressed alignments that are not BGZF requires the `gz` feature",
    ))
}

enum ReaderInner {
    Sam(okazaki_sam::Reader<Box<dyn BufRead + Send>>),
    #[cfg(feature = "bam")]
    Bam {
        reader: okazaki_bam::Reader<Box<dyn BufRead + Send>>,
        buf: okazaki_bam::Record,
    },
    #[cfg(feature = "cram")]
    Cram {
        reader: Box<okazaki_cram::Reader<BufReader<Box<dyn Read + Send>>>>,
        buf: Box<okazaki_cram::Record>,
    },
}

/// Builder for an [`AlignmentReader`]: the format, the BGZF inflate threads, the end-of-file
/// marker rule, and the CRAM reference.
///
/// [`AlignmentReader::from_path`], [`open`] and the other `AlignmentReader` constructors call
/// this builder with the defaults: the format detected from the leading bytes, BGZF inflated on
/// the calling thread, a missing BGZF end-of-file marker block reported by
/// [`AlignmentReader::eof_block_missing`], and no reference.
///
/// ```
/// # #[cfg(feature = "bam")]
/// # fn main() -> std::io::Result<()> {
/// use okazaki::alignment::{AlignmentReaderBuilder, AlignmentWriter};
/// use okazaki_sam::Header;
///
/// let path = std::env::temp_dir().join(format!("okazaki-align-doc-{}.bam", std::process::id()));
/// AlignmentWriter::from_path(&path, &Header::new())?.finish()?;
///
/// // A BAM file cut at a block boundary: its end-of-file marker block is missing.
/// let mut bytes = std::fs::read(&path)?;
/// bytes.truncate(bytes.len() - okazaki::bgzf::EOF_BLOCK.len());
/// std::fs::write(&path, &bytes)?;
///
/// let mut reader = AlignmentReaderBuilder::new().build_from_path(&path)?;
/// assert!(reader.records().next().is_none());
/// assert!(reader.eof_block_missing());
///
/// let mut strict = AlignmentReaderBuilder::new()
///     .set_require_eof_block(true)
///     .build_from_path(&path)?;
/// let err = strict.records().next().unwrap().unwrap_err();
/// assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);
/// # std::fs::remove_file(&path)?;
/// # Ok(())
/// # }
/// # #[cfg(not(feature = "bam"))]
/// # fn main() {}
/// ```
#[derive(Default)]
pub struct AlignmentReaderBuilder {
    format: Option<AlignmentFormat>,
    bgzf: BgzfOptions,
    reference: Option<CramReference>,
}

impl fmt::Debug for AlignmentReaderBuilder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("AlignmentReaderBuilder")
            .field("format", &self.format)
            .field("bgzf", &self.bgzf)
            .field("reference", &self.reference.is_some())
            .finish()
    }
}

impl AlignmentReaderBuilder {
    /// Creates a builder with the default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Reads the input as `format` instead of detecting it. The input must then hold the bytes
    /// of that format as stored: SAM text, BGZF-compressed BAM, or CRAM.
    #[must_use]
    pub fn set_format(mut self, format: AlignmentFormat) -> Self {
        self.format = Some(format);
        self
    }

    /// Inflates BGZF input (BAM and BGZF-compressed SAM) on `worker_count` background threads
    /// instead of the calling thread; see [`okazaki_bgzf::ReaderBuilder::set_worker_count`].
    ///
    /// `okazaki::bam::open` inflates BAM on one thread per available CPU by default; this reader
    /// starts no thread unless this is set, so it also works where threads are not available,
    /// such as `wasm32-unknown-unknown`.
    #[cfg(feature = "bgzf")]
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.bgzf.worker_count = Some(worker_count);
        self
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default
    /// `false`).
    ///
    /// By default such input is read, as htslib reads it with a warning, and
    /// [`AlignmentReader::eof_block_missing`] reports it once the records have been read; with
    /// `true` it is an [`io::ErrorKind::UnexpectedEof`] error after the last record. Input cut
    /// inside a block is an error either way.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.bgzf.require_eof_block = require;
        self
    }

    /// Sets the reference passed to the CRAM decoder; it is not used for SAM and BAM.
    #[cfg(feature = "cram")]
    #[must_use]
    pub fn set_reference(
        mut self,
        reference: impl okazaki_cram::ReferenceSource + 'static,
    ) -> Self {
        self.reference = Some(Box::new(reference));
        self
    }

    /// Opens the SAM, BAM, or CRAM file at `path` and reads its header. The path `-` reads
    /// standard input; a file named `-` can be opened as `./-`.
    ///
    /// Without [`set_format`](Self::set_format) the format is detected from the leading bytes
    /// (after decompression for gzip and BGZF input), then the file extension.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened, if the format's Cargo feature is disabled
    /// ([`io::ErrorKind::Unsupported`]), if the inflate threads cannot be started, or if reading
    /// the header fails.
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<AlignmentReader> {
        let path = path.as_ref();
        if path == Path::new("-") {
            return self.build(Box::new(io::stdin()), None);
        }
        let file = File::open(path)?;
        self.build(Box::new(file), Some(path))
    }

    /// Builds a reader over `reader` and reads its header, as
    /// [`build_from_path`](Self::build_from_path) does for a file.
    ///
    /// # Errors
    ///
    /// As for [`build_from_path`](Self::build_from_path).
    pub fn build_from_reader(
        self,
        reader: impl Read + Send + 'static,
    ) -> io::Result<AlignmentReader> {
        self.build(Box::new(reader), None)
    }

    fn build(
        self,
        reader: Box<dyn Read + Send>,
        path: Option<&Path>,
    ) -> io::Result<AlignmentReader> {
        let file_name = path
            .and_then(Path::file_name)
            .map(|n| n.to_string_lossy().as_bytes().to_vec());
        let (format, input, status) = match self.format {
            Some(format) => (format, Input::Stored(reader), EofBlockStatus::default()),
            None => Input::detect(reader, path, self.bgzf)?,
        };
        AlignmentReader::open(input, format, file_name, self.reference, self.bgzf, status)
    }
}

/// Format-agnostic alignment reader supporting SAM, BAM, and CRAM through a single interface.
///
/// The header is read when the reader is constructed and is available immediately via
/// [`header`](Self::header). Records are decoded into [`okazaki_sam::Record`] through
/// [`read_record`](Self::read_record) or [`records`](Self::records).
///
/// The constructors that detect the format read SAM and BAM from gzip- or BGZF-compressed
/// input and BAM from uncompressed input, as htslib does. Plain gzip (not BGZF) needs the `gz`
/// or `parallel-gz` feature. The constructors call [`AlignmentReaderBuilder`] with its defaults;
/// see [the module docs](self#the-bgzf-end-of-file-marker-block) for input without the BGZF
/// end-of-file marker block.
pub struct AlignmentReader {
    format: AlignmentFormat,
    header: Header,
    inner: ReaderInner,
    eof_status: EofBlockStatus,
}

impl fmt::Debug for AlignmentReader {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("AlignmentReader")
            .field("format", &self.format)
            .field("references", &self.header.references().len())
            .finish_non_exhaustive()
    }
}

impl AlignmentReader {
    /// Returns a builder for the inflate threads, the end-of-file marker rule, an explicit
    /// format or a CRAM reference.
    #[must_use]
    pub fn builder() -> AlignmentReaderBuilder {
        AlignmentReaderBuilder::new()
    }

    /// Opens a SAM, BAM, or CRAM file at `path`, detecting its format from the leading bytes
    /// (after decompression for gzip and BGZF input) with extension fallback. The path `-`
    /// reads standard input; a file named `-` can be opened as `./-`.
    ///
    /// Shortcut for [`AlignmentReaderBuilder::build_from_path`] with the default settings. For
    /// reference-based CRAM files that require an external reference, use
    /// `from_path_with_reference` (available when the `cram` feature is enabled).
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened, if the detected format's Cargo feature is
    /// disabled ([`io::ErrorKind::Unsupported`]), or if reading the header fails.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        AlignmentReaderBuilder::new().build_from_path(path)
    }

    /// Opens a SAM, BAM, or CRAM file at `path` with an external CRAM reference source.
    ///
    /// The reference is passed to the CRAM decoder when the detected format is CRAM and ignored
    /// for SAM and BAM inputs.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened or if reading the header fails.
    #[cfg(feature = "cram")]
    pub fn from_path_with_reference(
        path: impl AsRef<Path>,
        reference: impl okazaki_cram::ReferenceSource + 'static,
    ) -> io::Result<Self> {
        AlignmentReaderBuilder::new()
            .set_reference(reference)
            .build_from_path(path)
    }

    /// Creates an alignment reader over `reader` using an explicit [`AlignmentFormat`] and reads
    /// its header.
    ///
    /// `reader` must hold the bytes of that format as stored: SAM text, BGZF-compressed BAM, or
    /// CRAM.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] if the requested format's feature is not enabled,
    /// or any error from reading the header.
    pub fn from_reader(reader: Box<dyn Read + Send>, format: AlignmentFormat) -> io::Result<Self> {
        AlignmentReaderBuilder::new()
            .set_format(format)
            .build_from_reader(reader)
    }

    /// Creates an alignment reader over `reader`, detecting the format automatically from its
    /// leading bytes (after decompression for gzip and BGZF input), and reads its header.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] if the detected format's feature is not enabled, or
    /// any error from sniffing or reading the header.
    pub fn from_reader_auto(reader: Box<dyn Read + Send>) -> io::Result<Self> {
        AlignmentReaderBuilder::new().build_from_reader(reader)
    }

    /// Creates an alignment reader over `reader` using an explicit [`AlignmentFormat`] and an
    /// external CRAM reference source, and reads its header.
    ///
    /// # Errors
    ///
    /// Returns any error from reading the header.
    #[cfg(feature = "cram")]
    pub fn from_reader_with_reference(
        reader: Box<dyn Read + Send>,
        format: AlignmentFormat,
        reference: impl okazaki_cram::ReferenceSource + 'static,
    ) -> io::Result<Self> {
        AlignmentReaderBuilder::new()
            .set_format(format)
            .set_reference(reference)
            .build_from_reader(reader)
    }

    /// Creates an alignment reader over `reader`, detecting the format from its leading bytes
    /// and supplying an external reference source for CRAM inputs.
    ///
    /// # Errors
    ///
    /// Returns any error from sniffing or reading the header.
    #[cfg(feature = "cram")]
    pub fn from_reader_auto_with_reference(
        reader: Box<dyn Read + Send>,
        reference: impl okazaki_cram::ReferenceSource + 'static,
    ) -> io::Result<Self> {
        AlignmentReaderBuilder::new()
            .set_reference(reference)
            .build_from_reader(reader)
    }

    fn open(
        input: Input,
        format: AlignmentFormat,
        file_name: Option<Vec<u8>>,
        reference: Option<CramReference>,
        options: BgzfOptions,
        #[cfg_attr(not(feature = "bam"), allow(unused_mut))] mut eof_status: EofBlockStatus,
    ) -> io::Result<Self> {
        let (header, inner) = match format {
            AlignmentFormat::Sam => {
                let reader: Box<dyn BufRead + Send> = match input {
                    Input::Stored(r) => Box::new(BufReader::with_capacity(IO_BUF_BYTES, r)),
                    Input::Decoded(r) => r,
                };
                let mut sam_reader = okazaki_sam::Reader::new(reader);
                (sam_reader.read_header()?, ReaderInner::Sam(sam_reader))
            },
            #[cfg(feature = "bam")]
            AlignmentFormat::Bam => {
                let reader: Box<dyn BufRead + Send> = match input {
                    Input::Stored(r) => {
                        let (reader, status) = bgzf_reader(r, options)?;
                        eof_status = status;
                        reader
                    },
                    Input::Decoded(r) => r,
                };
                let mut bam_reader = okazaki_bam::Reader::from_decompressed(reader);
                let header = bam_reader.read_header()?;
                let inner = ReaderInner::Bam {
                    reader: bam_reader,
                    buf: okazaki_bam::Record::default(),
                };
                (header, inner)
            },
            #[cfg(not(feature = "bam"))]
            AlignmentFormat::Bam => {
                drop((input, options));
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "BAM reading requires the `bam` feature",
                ));
            },
            #[cfg(feature = "cram")]
            AlignmentFormat::Cram => {
                let reader: Box<dyn Read + Send> = match input {
                    Input::Stored(r) => r,
                    Input::Decoded(r) => Box::new(r),
                };
                let mut cram_reader =
                    okazaki_cram::Reader::new(BufReader::with_capacity(IO_BUF_BYTES, reader));
                if let Some(prefix) = file_name {
                    cram_reader.set_name_prefix(prefix);
                }
                if let Some(reference) = reference {
                    cram_reader.set_reference(reference);
                }
                let header = cram_reader.read_header()?;
                let inner = ReaderInner::Cram {
                    reader: Box::new(cram_reader),
                    buf: Box::new(okazaki_cram::Record::default()),
                };
                (header, inner)
            },
            #[cfg(not(feature = "cram"))]
            AlignmentFormat::Cram => {
                drop((input, file_name, reference));
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "CRAM reading requires the `cram` feature",
                ));
            },
        };
        Ok(Self {
            format,
            header,
            inner,
            eof_status,
        })
    }

    /// Returns `true` if the input is BGZF (BAM or BGZF-compressed SAM), has been read to its
    /// end, and ended right after a block holding data, without the BGZF end-of-file marker
    /// block.
    ///
    /// The records read are complete, but the file may have been cut short at a block boundary;
    /// htslib reads such a file with the warning "EOF marker is absent". Returns `false` before
    /// the end of the input, for input that is not BGZF (SAM text, plain gzip, uncompressed BAM,
    /// CRAM), and in strict mode ([`AlignmentReaderBuilder::set_require_eof_block`]), where such
    /// input is an error.
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }

    /// Returns the detected or configured alignment format.
    #[must_use]
    pub fn format(&self) -> AlignmentFormat {
        self.format
    }

    /// Returns the SAM header parsed when the reader was opened.
    #[must_use]
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Reads the next alignment record into `record`, reusing its allocations.
    ///
    /// Returns `Ok(true)` if a record was read, or `Ok(false)` at end of input.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying format decoder or record conversion.
    pub fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        match &mut self.inner {
            ReaderInner::Sam(reader) => reader.read_record(record),
            #[cfg(feature = "bam")]
            ReaderInner::Bam { reader, buf } => {
                if !reader.read_record(buf)? {
                    return Ok(false);
                }
                buf.as_ref().to_sam_record_into(&self.header, record)?;
                Ok(true)
            },
            #[cfg(feature = "cram")]
            ReaderInner::Cram { reader, buf } => {
                if !reader.read_record(buf)? {
                    return Ok(false);
                }
                buf.to_sam_record_into(&self.header, record)?;
                Ok(true)
            },
        }
    }

    /// Returns an iterator over the remaining alignment records as owned [`Record`]s.
    pub fn records(&mut self) -> AlignmentRecords<'_> {
        AlignmentRecords {
            reader: self,
            done: false,
        }
    }
}

/// Iterator over the records of an [`AlignmentReader`], returned by [`AlignmentReader::records`].
#[derive(Debug)]
pub struct AlignmentRecords<'a> {
    reader: &'a mut AlignmentReader,
    done: bool,
}

impl Iterator for AlignmentRecords<'_> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut record = Record::new();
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

type BufferedSink = BufWriter<Box<dyn Write + Send>>;

enum WriterInner {
    Sam(okazaki_sam::Writer<BufferedSink>),
    #[cfg(feature = "bam")]
    Bam(Box<okazaki_bam::Writer<okazaki_bgzf::Writer<BufferedSink>>>),
    #[cfg(feature = "cram")]
    Cram(Box<okazaki_cram::Writer<BufferedSink>>),
}

/// Format-agnostic alignment writer supporting SAM, BAM, and CRAM through a single interface.
///
/// The header is written when the writer is constructed. Call [`finish`](Self::finish) after
/// writing all records to flush buffers and emit any format end-of-file markers (BGZF EOF for
/// BAM, EOF container for CRAM).
pub struct AlignmentWriter {
    format: AlignmentFormat,
    header: Header,
    inner: WriterInner,
}

impl fmt::Debug for AlignmentWriter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("AlignmentWriter")
            .field("format", &self.format)
            .field("references", &self.header.references().len())
            .finish_non_exhaustive()
    }
}

impl AlignmentWriter {
    /// Creates an alignment file at `path`, selecting the format from the file extension (`.sam`,
    /// `.bam`, or `.cram`), and writes `header`.
    ///
    /// For CRAM output, this writes reference-free CRAM (`ReferenceMode::None`). Use
    /// `from_path_with_reference` (with the `cram` feature) to write reference-based CRAM.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `path` does not have a recognized extension,
    /// [`io::ErrorKind::Unsupported`] if the format's feature is disabled, or any error from
    /// creating the file or writing the header.
    pub fn from_path(path: impl AsRef<Path>, header: &Header) -> io::Result<Self> {
        let path = path.as_ref();
        let format = AlignmentFormat::from_extension(path).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "cannot infer alignment format from extension of {}",
                    path.display()
                ),
            )
        })?;
        Self::from_path_with_format(path, format, header)
    }

    /// Creates an alignment file at `path` in an explicit [`AlignmentFormat`] and writes
    /// `header`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] if the format's feature is disabled, or any error
    /// from creating the file or writing the header.
    pub fn from_path_with_format(
        path: impl AsRef<Path>,
        format: AlignmentFormat,
        header: &Header,
    ) -> io::Result<Self> {
        let file = File::create(path)?;
        Self::from_writer(Box::new(file), format, header)
    }

    /// Creates an alignment writer over `writer` in an explicit [`AlignmentFormat`] and writes
    /// `header`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] if the format's feature is disabled, or any error
    /// from writing the header.
    pub fn from_writer(
        writer: Box<dyn Write + Send>,
        format: AlignmentFormat,
        header: &Header,
    ) -> io::Result<Self> {
        Self::open(writer, format, header, None)
    }

    /// Creates an alignment file at `path`, selecting the format from the file extension, with an
    /// external reference source used when writing CRAM, and writes `header`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `path` does not have a recognized extension, or
    /// any error from creating the file or writing the header.
    #[cfg(feature = "cram")]
    pub fn from_path_with_reference(
        path: impl AsRef<Path>,
        header: &Header,
        reference: impl okazaki_cram::ReferenceSource + 'static,
    ) -> io::Result<Self> {
        let path = path.as_ref();
        let format = AlignmentFormat::from_extension(path).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "cannot infer alignment format from extension of {}",
                    path.display()
                ),
            )
        })?;
        Self::from_path_with_format_and_reference(path, format, header, reference)
    }

    /// Creates an alignment file at `path` in an explicit [`AlignmentFormat`] with an external
    /// reference source used when writing CRAM, and writes `header`.
    ///
    /// # Errors
    ///
    /// Returns any error from creating the file or writing the header.
    #[cfg(feature = "cram")]
    pub fn from_path_with_format_and_reference(
        path: impl AsRef<Path>,
        format: AlignmentFormat,
        header: &Header,
        reference: impl okazaki_cram::ReferenceSource + 'static,
    ) -> io::Result<Self> {
        let file = File::create(path)?;
        Self::from_writer_with_reference(Box::new(file), format, header, reference)
    }

    /// Creates an alignment writer over `writer` in an explicit [`AlignmentFormat`] with an
    /// external reference source used when writing CRAM, and writes `header`.
    ///
    /// # Errors
    ///
    /// Returns any error from writing the header.
    #[cfg(feature = "cram")]
    pub fn from_writer_with_reference(
        writer: Box<dyn Write + Send>,
        format: AlignmentFormat,
        header: &Header,
        reference: impl okazaki_cram::ReferenceSource + 'static,
    ) -> io::Result<Self> {
        Self::open(writer, format, header, Some(Box::new(reference)))
    }

    fn open(
        writer: Box<dyn Write + Send>,
        format: AlignmentFormat,
        header: &Header,
        reference: Option<CramReference>,
    ) -> io::Result<Self> {
        let buffered = BufWriter::with_capacity(IO_BUF_BYTES, writer);
        let inner = match format {
            AlignmentFormat::Sam => {
                let mut sam_writer = okazaki_sam::Writer::new(buffered);
                sam_writer.write_header(header)?;
                WriterInner::Sam(sam_writer)
            },
            #[cfg(feature = "bam")]
            AlignmentFormat::Bam => {
                let mut bam_writer = okazaki_bam::Writer::new(buffered);
                bam_writer.write_header(header)?;
                WriterInner::Bam(Box::new(bam_writer))
            },
            #[cfg(not(feature = "bam"))]
            AlignmentFormat::Bam => {
                drop(buffered);
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "BAM writing requires the `bam` feature",
                ));
            },
            #[cfg(feature = "cram")]
            AlignmentFormat::Cram => {
                let mut builder = okazaki_cram::WriterBuilder::new();
                if let Some(reference) = reference {
                    builder = builder.set_reference(reference);
                } else {
                    builder = builder.set_reference_mode(okazaki_cram::ReferenceMode::None);
                }
                let mut cram_writer = builder.build_from_writer(buffered)?;
                cram_writer.write_header(header)?;
                WriterInner::Cram(Box::new(cram_writer))
            },
            #[cfg(not(feature = "cram"))]
            AlignmentFormat::Cram => {
                drop((buffered, reference));
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "CRAM writing requires the `cram` feature",
                ));
            },
        };
        Ok(Self {
            format,
            header: header.clone(),
            inner,
        })
    }

    /// Returns the output alignment format.
    #[must_use]
    pub fn format(&self) -> AlignmentFormat {
        self.format
    }

    /// Returns the SAM header written to the output.
    #[must_use]
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Writes one alignment record.
    ///
    /// # Errors
    ///
    /// Returns any error from converting or writing the record.
    pub fn write_record(&mut self, record: &Record) -> io::Result<()> {
        match &mut self.inner {
            WriterInner::Sam(writer) => writer.write_record(record),
            #[cfg(feature = "bam")]
            WriterInner::Bam(writer) => {
                let bam_record =
                    okazaki_bam::RecordBuilder::from_sam_record(record, &self.header)?.build()?;
                writer.write_record(bam_record.as_ref())
            },
            #[cfg(feature = "cram")]
            WriterInner::Cram(writer) => writer.write_sam_record(record),
        }
    }

    /// Finishes the alignment stream, writing any buffered records and end-of-file markers, and
    /// flushes the underlying writer.
    ///
    /// # Errors
    ///
    /// Returns any error from encoding, finishing, or flushing.
    pub fn finish(self) -> io::Result<()> {
        match self.inner {
            WriterInner::Sam(writer) => writer.finish()?.flush(),
            #[cfg(feature = "bam")]
            WriterInner::Bam(writer) => writer.finish()?.flush(),
            #[cfg(feature = "cram")]
            WriterInner::Cram(writer) => writer.finish()?.flush(),
        }
    }
}

/// Opens a SAM, BAM (including uBAM without `@SQ` lines), or CRAM file (`"-"` for standard
/// input), detecting format and compression automatically.
///
/// Shortcut for [`AlignmentReaderBuilder::build_from_path`] with the default settings, as
/// [`AlignmentReader::from_path`] is.
///
/// # Errors
///
/// As for [`AlignmentReaderBuilder::build_from_path`].
pub fn open(path: impl AsRef<Path>) -> io::Result<AlignmentReader> {
    AlignmentReaderBuilder::new().build_from_path(path)
}

#[cfg(any(feature = "bam", feature = "cram"))]
fn append_ext(path: &Path, ext: &str) -> PathBuf {
    let mut os = path.as_os_str().to_owned();
    os.push(ext);
    PathBuf::from(os)
}

/// Returns `<path><ext>` or, failing that, `path` with its extension replaced by `ext`, if the
/// file exists.
#[cfg(any(feature = "bam", feature = "cram"))]
fn find_index_path(path: &Path, ext: &str) -> Option<PathBuf> {
    let appended = append_ext(path, ext);
    if appended.is_file() {
        return Some(appended);
    }
    let replaced = path.with_extension(ext.trim_start_matches('.'));
    if replaced != path && replaced.is_file() {
        return Some(replaced);
    }
    None
}

#[cfg(any(feature = "bam", feature = "cram"))]
enum IndexedInner {
    #[cfg(feature = "bam")]
    BamBai(Box<okazaki_bam::IndexedReader<BufReader<File>, okazaki_bam::bai::Index>>),
    #[cfg(feature = "bam")]
    BamCsi(Box<okazaki_bam::IndexedReader<BufReader<File>, okazaki_bam::csi::Index>>),
    #[cfg(feature = "cram")]
    Cram(Box<okazaki_cram::IndexedReader<BufReader<File>>>),
}

/// Builder for an [`AlignmentIndexedReader`] with an explicit index path, a CRAM reference, or
/// the end-of-file marker rule.
#[cfg(any(feature = "bam", feature = "cram"))]
#[derive(Default)]
pub struct AlignmentIndexedReaderBuilder {
    index_path: Option<PathBuf>,
    reference: Option<CramReference>,
    require_eof_block: bool,
}

#[cfg(any(feature = "bam", feature = "cram"))]
impl fmt::Debug for AlignmentIndexedReaderBuilder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("AlignmentIndexedReaderBuilder")
            .field("index_path", &self.index_path)
            .field("reference", &self.reference.is_some())
            .field("require_eof_block", &self.require_eof_block)
            .finish()
    }
}

#[cfg(any(feature = "bam", feature = "cram"))]
impl AlignmentIndexedReaderBuilder {
    /// Creates a builder that finds the index next to the data file.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Reads the index at `path` instead of looking for one next to the data file. For BAM,
    /// a file starting with `BAI\1` is read as BAI and any other as CSI; for CRAM it must be
    /// CRAI.
    #[must_use]
    pub fn set_index_path(mut self, path: impl Into<PathBuf>) -> Self {
        self.index_path = Some(path.into());
        self
    }

    /// Sets the reference passed to the CRAM decoder; it is not used for BAM.
    #[cfg(feature = "cram")]
    #[must_use]
    pub fn set_reference(
        mut self,
        reference: impl okazaki_cram::ReferenceSource + 'static,
    ) -> Self {
        self.reference = Some(Box::new(reference));
        self
    }

    /// Sets whether a BAM file must end with the BGZF end-of-file marker block (default
    /// `false`).
    ///
    /// By default such a file is read, as samtools reads it with the warning "EOF marker is
    /// absent", and [`AlignmentIndexedReader::eof_block_missing`] reports it; with `true`,
    /// [`build_from_path`](Self::build_from_path) fails with [`io::ErrorKind::UnexpectedEof`].
    /// CRAM files have no BGZF marker and are not checked.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.require_eof_block = require;
        self
    }

    /// Opens the BAM or CRAM file at `path` with its index and reads the header.
    ///
    /// Without [`set_index_path`](Self::set_index_path), the index is looked for as htslib does:
    /// for BAM `<path>.csi`, `<stem>.csi`, `<path>.bai`, then `<stem>.bai`; for CRAM
    /// `<path>.crai`, then `<stem>.crai`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::NotFound`] if the file or index is missing,
    /// [`io::ErrorKind::Unsupported`] for input that cannot be indexed (SAM, gzip-compressed SAM,
    /// uncompressed BAM) or whose format's feature is disabled, and any I/O or parsing error.
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<AlignmentIndexedReader> {
        AlignmentIndexedReader::open_indexed(path.as_ref(), self)
    }
}

/// Indexed alignment reader over BAM (`.bai` / `.csi`) and CRAM (`.crai`) files, yielding
/// [`okazaki_sam::Record`]s.
///
/// The header and index are loaded on construction; region queries accept a [`Region`] or a
/// region string such as `"chr1:1-1000"`, and `"*"` selects the unplaced unmapped records.
/// [`AlignmentQuery::read_record`] reuses one record instead of allocating per record. For the
/// borrowed BAM records and parallel processing, use `okazaki::bam::IndexedReader` directly.
///
/// The end of a BAM file is checked for the BGZF end-of-file marker block when it is opened;
/// see [`eof_block_missing`](Self::eof_block_missing).
#[cfg(any(feature = "bam", feature = "cram"))]
pub struct AlignmentIndexedReader {
    format: AlignmentFormat,
    header: Header,
    inner: IndexedInner,
}

#[cfg(any(feature = "bam", feature = "cram"))]
impl fmt::Debug for AlignmentIndexedReader {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("AlignmentIndexedReader")
            .field("format", &self.format)
            .field("references", &self.header.references().len())
            .finish_non_exhaustive()
    }
}

/// Format of input for indexed reading, decided from its first bytes and, for gzip input, its
/// decompressed first bytes.
#[cfg(any(feature = "bam", feature = "cram"))]
fn indexed_format(path: &Path) -> io::Result<AlignmentFormat> {
    let unsupported = |msg: String| Err(io::Error::new(io::ErrorKind::Unsupported, msg));
    let mut file = File::open(path)?;
    let prefix = read_head(&mut file, MAGIC_LEN)?;
    if prefix.starts_with(b"CRAM") {
        return Ok(AlignmentFormat::Cram);
    }
    if prefix.starts_with(BAM_MAGIC) {
        return unsupported(format!(
            "{} is uncompressed BAM; indexed BAM must be BGZF-compressed",
            path.display()
        ));
    }
    if !prefix.starts_with(&GZIP_MAGIC) {
        return unsupported(format!(
            "{} is SAM text; indexed queries need BAM or CRAM",
            path.display()
        ));
    }
    if !is_bgzf(&prefix) {
        return unsupported(format!(
            "{} is gzip but not BGZF and cannot be indexed",
            path.display()
        ));
    }
    let stored: Box<dyn Read + Send> = Box::new(Cursor::new(prefix).chain(file));
    let (mut decoded, _) = decompress(stored, true, BgzfOptions::default())?;
    let head = read_head(&mut decoded, BAM_MAGIC.len())?;
    if head.starts_with(BAM_MAGIC) {
        Ok(AlignmentFormat::Bam)
    } else {
        unsupported(format!(
            "{} is BGZF-compressed SAM; indexed queries need BAM or CRAM",
            path.display()
        ))
    }
}

#[cfg(any(feature = "bam", feature = "cram"))]
impl AlignmentIndexedReader {
    /// Opens an indexed BAM (`.csi` or `.bai`) or CRAM (`.crai`) file at `path`, finding its
    /// index next to it; see [`AlignmentIndexedReaderBuilder::build_from_path`].
    ///
    /// # Errors
    ///
    /// As for [`AlignmentIndexedReaderBuilder::build_from_path`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        AlignmentIndexedReaderBuilder::new().build_from_path(path)
    }

    /// Opens an indexed BAM or CRAM file at `path` with the index at `index_path`; see
    /// [`AlignmentIndexedReaderBuilder::set_index_path`].
    ///
    /// # Errors
    ///
    /// As for [`AlignmentIndexedReaderBuilder::build_from_path`].
    pub fn from_paths(path: impl AsRef<Path>, index_path: impl Into<PathBuf>) -> io::Result<Self> {
        AlignmentIndexedReaderBuilder::new()
            .set_index_path(index_path)
            .build_from_path(path)
    }

    /// Opens an indexed BAM or CRAM file at `path`, passing `reference` to CRAM.
    ///
    /// # Errors
    ///
    /// As for [`AlignmentIndexedReaderBuilder::build_from_path`].
    #[cfg(feature = "cram")]
    pub fn from_path_with_reference(
        path: impl AsRef<Path>,
        reference: impl okazaki_cram::ReferenceSource + 'static,
    ) -> io::Result<Self> {
        AlignmentIndexedReaderBuilder::new()
            .set_reference(reference)
            .build_from_path(path)
    }

    /// Returns a builder for an explicit index path or a CRAM reference.
    #[must_use]
    pub fn builder() -> AlignmentIndexedReaderBuilder {
        AlignmentIndexedReaderBuilder::new()
    }

    fn open_indexed(path: &Path, builder: AlignmentIndexedReaderBuilder) -> io::Result<Self> {
        let AlignmentIndexedReaderBuilder {
            index_path,
            reference,
            require_eof_block,
        } = builder;
        let format = indexed_format(path)?;
        let missing = |what: &str| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!("no {what} index found for {}", path.display()),
            )
        };
        match format {
            #[cfg(feature = "bam")]
            AlignmentFormat::Bam => {
                let _ = reference;
                let index = match index_path {
                    Some(p) => p,
                    None => find_index_path(path, ".csi")
                        .or_else(|| find_index_path(path, ".bai"))
                        .ok_or_else(|| missing(".csi or .bai"))?,
                };
                let mut magic = Vec::new();
                File::open(&index)?.take(4).read_to_end(&mut magic)?;
                let inner = if magic == b"BAI\x01" {
                    let mut r = okazaki_bam::IndexedReader::from_paths(path, &index)?;
                    r.set_require_eof_block(require_eof_block);
                    let header = r.read_header()?;
                    (header, IndexedInner::BamBai(Box::new(r)))
                } else {
                    let mut r = okazaki_bam::IndexedReader::from_paths_csi(path, &index)?;
                    r.set_require_eof_block(require_eof_block);
                    let header = r.read_header()?;
                    (header, IndexedInner::BamCsi(Box::new(r)))
                };
                Ok(Self {
                    format,
                    header: inner.0,
                    inner: inner.1,
                })
            },
            #[cfg(feature = "cram")]
            AlignmentFormat::Cram => {
                let _ = require_eof_block;
                let crai = match index_path {
                    Some(p) => p,
                    None => find_index_path(path, ".crai").ok_or_else(|| missing(".crai"))?,
                };
                let mut r = okazaki_cram::IndexedReader::from_paths(path, crai)?;
                if let Some(reference) = reference {
                    r.set_reference(reference);
                }
                let header = r.read_header()?;
                Ok(Self {
                    format,
                    header,
                    inner: IndexedInner::Cram(Box::new(r)),
                })
            },
            other => {
                drop((index_path, reference, require_eof_block));
                Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    format!(
                        "indexed {other:?} reading requires the `{}` feature",
                        match other {
                            AlignmentFormat::Cram => "cram",
                            _ => "bam",
                        }
                    ),
                ))
            },
        }
    }

    /// Returns the detected alignment format (`Bam` or `Cram`).
    #[inline]
    #[must_use]
    pub const fn format(&self) -> AlignmentFormat {
        self.format
    }

    /// Returns the SAM header loaded when this reader was opened.
    #[inline]
    #[must_use]
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Returns `true` if the file is BAM and does not end with the BGZF end-of-file marker
    /// block; checked from the last 28 bytes of the file when it was opened, as samtools does.
    ///
    /// The records are read, but the file may have been cut short at a block boundary; samtools
    /// warns "EOF marker is absent" for such a file.
    /// [`AlignmentIndexedReaderBuilder::set_require_eof_block`] makes it an error at open
    /// instead. Always `false` for CRAM.
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        match &self.inner {
            #[cfg(feature = "bam")]
            IndexedInner::BamBai(r) => r.eof_block_missing(),
            #[cfg(feature = "bam")]
            IndexedInner::BamCsi(r) => r.eof_block_missing(),
            #[cfg(feature = "cram")]
            IndexedInner::Cram(_) => false,
        }
    }

    /// Queries records overlapping `region` (a [`Region`] or a string such as
    /// `"chr1:1-1000"`); `"*"` gives the unplaced unmapped records, as
    /// [`query_unmapped`](Self::query_unmapped) does.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `region` is invalid or names an unknown contig,
    /// or any index / I/O error.
    pub fn query(&mut self, region: impl TryIntoRegion) -> io::Result<AlignmentQuery<'_>> {
        if region.is_unplaced() {
            return self.query_unmapped();
        }
        let region = region.try_into_region()?;
        let header = &self.header;
        let inner = match &mut self.inner {
            #[cfg(feature = "bam")]
            IndexedInner::BamBai(r) => QueryInner::Bam(r.query(&region)?),
            #[cfg(feature = "bam")]
            IndexedInner::BamCsi(r) => QueryInner::Bam(r.query(&region)?),
            #[cfg(feature = "cram")]
            IndexedInner::Cram(r) => QueryInner::Cram(Box::new(r.query(&region)?)),
        };
        Ok(AlignmentQuery::new(header, inner))
    }

    /// Queries records overlapping the union of `regions` (each a [`Region`] or a region string),
    /// in file order without duplicates.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if any region is invalid, is `"*"` (use
    /// [`query_unmapped`](Self::query_unmapped)), or names an unknown contig, or any I/O error.
    pub fn query_regions<T: TryIntoRegion>(
        &mut self,
        regions: impl IntoIterator<Item = T>,
    ) -> io::Result<AlignmentMultiQuery<'_>> {
        let regions = regions
            .into_iter()
            .map(TryIntoRegion::try_into_region)
            .collect::<io::Result<Vec<_>>>()?;
        let header = &self.header;
        let inner = match &mut self.inner {
            #[cfg(feature = "bam")]
            IndexedInner::BamBai(r) => MultiQueryInner::Bam(r.query_regions(&regions)?),
            #[cfg(feature = "bam")]
            IndexedInner::BamCsi(r) => MultiQueryInner::Bam(r.query_regions(&regions)?),
            #[cfg(feature = "cram")]
            IndexedInner::Cram(r) => MultiQueryInner::Cram(Box::new(r.query_regions(&regions)?)),
        };
        Ok(AlignmentMultiQuery::new(header, inner))
    }

    /// Queries records overlapping any interval in an [`IntervalSet`], in file order without
    /// duplicates.
    ///
    /// # Errors
    ///
    /// As for [`query_regions`](Self::query_regions).
    pub fn query_intervals(
        &mut self,
        intervals: &IntervalSet,
    ) -> io::Result<AlignmentMultiQuery<'_>> {
        let regions = intervals.to_regions()?;
        self.query_regions(&regions)
    }

    /// Queries the unplaced unmapped records, which follow the placed records in a
    /// coordinate-sorted file.
    ///
    /// # Errors
    ///
    /// Returns any seek or index error.
    pub fn query_unmapped(&mut self) -> io::Result<AlignmentQuery<'_>> {
        let header = &self.header;
        let inner = match &mut self.inner {
            #[cfg(feature = "bam")]
            IndexedInner::BamBai(r) => QueryInner::Bam(r.query_unmapped()?),
            #[cfg(feature = "bam")]
            IndexedInner::BamCsi(r) => QueryInner::Bam(r.query_unmapped()?),
            #[cfg(feature = "cram")]
            IndexedInner::Cram(r) => QueryInner::Cram(Box::new(r.query_unmapped()?)),
        };
        Ok(AlignmentQuery::new(header, inner))
    }

    /// Counts the records of [`query`](Self::query)`(region)` that pass `filter`, as
    /// `samtools view -c` with `-q`, `-f` and `-F` does.
    ///
    /// # Errors
    ///
    /// As for [`query`](Self::query).
    #[cfg(feature = "bam")]
    pub fn count(
        &mut self,
        region: impl TryIntoRegion,
        filter: &okazaki_bam::RecordFilter,
    ) -> io::Result<u64> {
        if region.is_unplaced() {
            let mut query = self.query_unmapped()?;
            let mut record = Record::new();
            let mut n = 0;
            while query.read_record(&mut record)? {
                let mapq = record.mapping_quality.unwrap_or(255);
                n += u64::from(filter.matches_fields(record.flags, mapq));
            }
            return Ok(n);
        }
        let region = region.try_into_region()?;
        match &mut self.inner {
            IndexedInner::BamBai(r) => r.count(&region, filter),
            IndexedInner::BamCsi(r) => r.count(&region, filter),
            #[cfg(feature = "cram")]
            IndexedInner::Cram(r) => {
                let mut total = 0u64;
                for rec in r.query(&region)? {
                    let rec = rec?;
                    let mapq = rec.mapping_quality.unwrap_or(255);
                    total += u64::from(filter.matches_fields(rec.flags, mapq));
                }
                Ok(total)
            },
        }
    }

    /// Returns per-reference mapped and unmapped record counts, as `samtools idxstats` reports
    /// them.
    ///
    /// For BAM they are read from the index metadata without reading records. A `.crai` index
    /// holds no counts, so for CRAM every record is read, as `samtools idxstats` does; this needs
    /// the reference for reference-based CRAM and fails with [`io::ErrorKind::InvalidData`] if
    /// the file is not coordinate-sorted.
    ///
    /// # Errors
    ///
    /// Returns any error from reading CRAM records.
    #[cfg(feature = "bam")]
    pub fn idxstats(&mut self) -> io::Result<okazaki_bam::IdxStats> {
        match &mut self.inner {
            IndexedInner::BamBai(r) => Ok(r.idxstats(&self.header)),
            IndexedInner::BamCsi(r) => Ok(r.idxstats(&self.header)),
            #[cfg(feature = "cram")]
            IndexedInner::Cram(r) => cram_idxstats(r, &self.header),
        }
    }
}

/// Counts the records of a CRAM file per reference by reading them all, as `samtools idxstats`
/// does for files without index counts.
#[cfg(all(feature = "bam", feature = "cram"))]
fn cram_idxstats(
    reader: &mut okazaki_cram::IndexedReader<BufReader<File>>,
    header: &Header,
) -> io::Result<okazaki_bam::IdxStats> {
    let n = header.references().len();
    // Index 0 holds the unplaced records; reference `i` is at `i + 1`.
    let mut counts = vec![[0u64; 2]; n + 1];
    let mut last: Option<Option<usize>> = None;
    reader.read_header()?;
    let mut rec = okazaki_cram::Record::default();
    while reader.read_record(&mut rec)? {
        let slot = rec.reference_id.map_or(0, |i| i + 1);
        if slot > n {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "CRAM record reference index is not in the header",
            ));
        }
        if last != Some(rec.reference_id) {
            if last.is_some() && counts[slot] != [0, 0] {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "file is not position sorted",
                ));
            }
            last = Some(rec.reference_id);
        }
        counts[slot][usize::from(rec.flags.is_unmapped())] += 1;
    }
    let contigs = header
        .references()
        .iter()
        .zip(&counts[1..])
        .map(|(sq, &[mapped, unmapped])| {
            okazaki_bam::ContigIdxStats::new(
                sq.name.clone(),
                u64::from(sq.length),
                Some(mapped),
                Some(unmapped),
            )
        })
        .collect();
    Ok(okazaki_bam::IdxStats::new(
        contigs,
        counts[0][0],
        Some(counts[0][1]),
    ))
}

#[cfg(any(feature = "bam", feature = "cram"))]
enum QueryInner<'a> {
    #[cfg(feature = "bam")]
    Bam(okazaki_bam::Query<'a, BufReader<File>>),
    #[cfg(feature = "cram")]
    Cram(Box<okazaki_cram::Query<'a, BufReader<File>>>),
}

/// Records returned by [`AlignmentIndexedReader::query`] or
/// [`AlignmentIndexedReader::query_unmapped`], read with
/// [`read_record`](Self::read_record) or as an iterator of owned records.
#[cfg(any(feature = "bam", feature = "cram"))]
pub struct AlignmentQuery<'a> {
    header: &'a Header,
    inner: QueryInner<'a>,
    #[cfg(feature = "bam")]
    buf: okazaki_bam::Record,
    /// Whether the iterator has ended, after the last record or an error.
    done: bool,
}

#[cfg(any(feature = "bam", feature = "cram"))]
impl fmt::Debug for AlignmentQuery<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("AlignmentQuery").finish_non_exhaustive()
    }
}

#[cfg(any(feature = "bam", feature = "cram"))]
impl<'a> AlignmentQuery<'a> {
    fn new(header: &'a Header, inner: QueryInner<'a>) -> Self {
        Self {
            header,
            inner,
            #[cfg(feature = "bam")]
            buf: okazaki_bam::Record::default(),
            done: false,
        }
    }

    /// Reads the next record into `record`, reusing its allocations; for BAM no allocation is
    /// made per record. Returns `Ok(false)` when no records remain.
    ///
    /// # Errors
    ///
    /// Returns any error from reading, decoding or converting a record.
    pub fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        match &mut self.inner {
            #[cfg(feature = "bam")]
            QueryInner::Bam(q) => {
                if !q.read_record(&mut self.buf)? {
                    return Ok(false);
                }
                self.buf.as_ref().to_sam_record_into(self.header, record)?;
                Ok(true)
            },
            #[cfg(feature = "cram")]
            QueryInner::Cram(q) => match q.next() {
                Some(rec) => {
                    rec?.to_sam_record_into(self.header, record)?;
                    Ok(true)
                },
                None => Ok(false),
            },
        }
    }
}

#[cfg(any(feature = "bam", feature = "cram"))]
impl Iterator for AlignmentQuery<'_> {
    type Item = io::Result<Record>;

    /// Ends after the last record or the first error.
    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut record = Record::new();
        match self.read_record(&mut record) {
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

#[cfg(any(feature = "bam", feature = "cram"))]
enum MultiQueryInner<'a> {
    #[cfg(feature = "bam")]
    Bam(okazaki_bam::MultiQuery<'a, BufReader<File>>),
    #[cfg(feature = "cram")]
    Cram(Box<okazaki_cram::MultiQuery<'a, BufReader<File>>>),
}

/// Records returned by [`AlignmentIndexedReader::query_regions`] or
/// [`AlignmentIndexedReader::query_intervals`], read with
/// [`read_record`](Self::read_record) or as an iterator of owned records.
#[cfg(any(feature = "bam", feature = "cram"))]
pub struct AlignmentMultiQuery<'a> {
    header: &'a Header,
    inner: MultiQueryInner<'a>,
    #[cfg(feature = "bam")]
    buf: okazaki_bam::Record,
    /// Whether the iterator has ended, after the last record or an error.
    done: bool,
}

#[cfg(any(feature = "bam", feature = "cram"))]
impl fmt::Debug for AlignmentMultiQuery<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("AlignmentMultiQuery")
            .finish_non_exhaustive()
    }
}

#[cfg(any(feature = "bam", feature = "cram"))]
impl<'a> AlignmentMultiQuery<'a> {
    fn new(header: &'a Header, inner: MultiQueryInner<'a>) -> Self {
        Self {
            header,
            inner,
            #[cfg(feature = "bam")]
            buf: okazaki_bam::Record::default(),
            done: false,
        }
    }

    /// Reads the next record into `record`, reusing its allocations; for BAM no allocation is
    /// made per record. Returns `Ok(false)` when no records remain.
    ///
    /// # Errors
    ///
    /// Returns any error from reading, decoding or converting a record.
    pub fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        match &mut self.inner {
            #[cfg(feature = "bam")]
            MultiQueryInner::Bam(q) => {
                if !q.read_record(&mut self.buf)? {
                    return Ok(false);
                }
                self.buf.as_ref().to_sam_record_into(self.header, record)?;
                Ok(true)
            },
            #[cfg(feature = "cram")]
            MultiQueryInner::Cram(q) => match q.next() {
                Some(rec) => {
                    rec?.to_sam_record_into(self.header, record)?;
                    Ok(true)
                },
                None => Ok(false),
            },
        }
    }
}

#[cfg(any(feature = "bam", feature = "cram"))]
impl Iterator for AlignmentMultiQuery<'_> {
    type Item = io::Result<Record>;

    /// Ends after the last record or the first error.
    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut record = Record::new();
        match self.read_record(&mut record) {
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

#[cfg(test)]
mod tests {
    #[cfg(any(feature = "bam", feature = "cram"))]
    use okazaki_sam::Flags;

    #[allow(unused_imports, reason = "no test uses it when only `sam` is enabled")]
    use super::*;

    #[cfg(any(feature = "bam", feature = "cram"))]
    fn temp_path(tag: &str) -> PathBuf {
        std::env::temp_dir().join(format!(
            "okazaki-align-idx-test-{}-{tag}",
            std::process::id()
        ))
    }

    #[cfg(feature = "bam")]
    #[test]
    fn alignment_open_handles_ubam_zero_sq() {
        let path = temp_path("ubam.bam");
        let hdr = Header::new();
        let rec = okazaki_bam::RecordBuilder::new()
            .set_name("u1")
            .set_flags(Flags::UNMAPPED)
            .set_sequence("ACGT")
            .set_quality_scores([35u8; 4])
            .build()
            .unwrap();
        {
            let mut w = okazaki_bam::Writer::from_path(&path).unwrap();
            w.write_header(&hdr).unwrap();
            w.write_record(rec.as_ref()).unwrap();
            w.finish().unwrap();
        }
        let mut r = open(&path).unwrap();
        assert_eq!(r.format(), AlignmentFormat::Bam);
        assert!(r.header().references().is_empty());
        let recs: Vec<_> = r.records().collect::<io::Result<Vec<_>>>().unwrap();
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].name, b"u1");
        let _ = std::fs::remove_file(&path);
    }

    /// The records of the `i.sam` used for the samtools runs: a mapped read and its placed
    /// unmapped mate on `c1`, a MAPQ 255 read on `c2`, and an unplaced read.
    #[cfg(feature = "bam")]
    fn i_sam() -> (Header, Vec<okazaki_bam::Record>) {
        use okazaki_sam::{CigarKind, CigarOp};

        let mut header = Header::new();
        for name in ["c1", "c2", "c3"] {
            header.add_reference(name, 100).unwrap();
        }
        let rec = |name: &str, flags: u16, rid: Option<usize>, pos: Option<u32>, mapq, cigar| {
            okazaki_bam::RecordBuilder::new()
                .set_name(name)
                .set_flags(Flags::from_bits(flags))
                .set_reference_id(rid)
                .set_alignment_start(pos)
                .set_mapping_quality(mapq)
                .set_cigar(cigar)
                .set_sequence("ACGT")
                .set_quality_scores([40; 4])
                .build()
                .unwrap()
        };
        let m4 = vec![CigarOp::new(CigarKind::Match, 4)];
        let records = vec![
            rec("a", 65, Some(0), Some(10), Some(60), m4.clone()),
            rec("b", 141, Some(0), Some(10), Some(0), Vec::new()),
            rec("c", 0, Some(1), Some(5), None, m4),
            rec("d", 4, None, None, Some(0), Vec::new()),
        ];
        (header, records)
    }

    #[cfg(feature = "bam")]
    fn write_indexed_bam(path: &Path, format: okazaki_bam::IndexFormat, index_path: &Path) {
        let (header, records) = i_sam();
        let mut w = okazaki_bam::WriterBuilder::new()
            .set_index_format(format)
            .build_from_path(path)
            .unwrap();
        w.write_header(&header).unwrap();
        for rec in &records {
            w.write_record(rec.as_ref()).unwrap();
        }
        let (_, index) = w.finish_with_index().unwrap();
        match index {
            okazaki_bam::Index::Bai(i) => i.write_to_path(index_path).unwrap(),
            okazaki_bam::Index::Csi(i) => i.write_to_path(index_path).unwrap(),
            other => panic!("unexpected index: {other:?}"),
        }
    }

    #[cfg(feature = "bam")]
    #[test]
    fn bam_idxstats_and_counts_match_samtools() {
        // samtools idxstats i.bam; samtools view -c -q 30 i.bam c2 / '*'
        let expected = "c1\t100\t1\t1\nc2\t100\t1\t0\nc3\t100\t0\t0\n*\t0\t0\t1\n";
        for (tag, format, ext) in [
            ("bai.bam", okazaki_bam::IndexFormat::Bai, ".bai"),
            ("csi.bam", okazaki_bam::IndexFormat::Csi, ".csi"),
        ] {
            let bam = temp_path(tag);
            let index = append_ext(&bam, ext);
            write_indexed_bam(&bam, format, &index);
            let mut ir = AlignmentIndexedReader::from_path(&bam).unwrap();
            assert_eq!(ir.idxstats().unwrap().to_samtools_text(), expected, "{tag}");
            let q30 = okazaki_bam::RecordFilter::new().min_mapping_quality(30);
            assert_eq!(ir.count("c2", &q30).unwrap(), 1, "{tag}");
            assert_eq!(ir.count("*", &q30).unwrap(), 0, "{tag}");
            let all = okazaki_bam::RecordFilter::new();
            assert_eq!(ir.count("*", &all).unwrap(), 1, "{tag}");
            let mapped = all.exclude_flags(Flags::UNMAPPED);
            assert_eq!(ir.count("c1", &mapped).unwrap(), 1, "{tag}");

            let names: Vec<_> = ir.query("*").unwrap().map(|r| r.unwrap().name).collect();
            assert_eq!(names, [b"d".to_vec()]);
            let mut q = ir.query_regions(["c1:1-50", "c2"]).unwrap();
            let mut rec = Record::new();
            let mut names = Vec::new();
            while q.read_record(&mut rec).unwrap() {
                names.push(rec.name.clone());
            }
            assert_eq!(names, [b"a".to_vec(), b"b".to_vec(), b"c".to_vec()]);
            drop(q);
            assert!(ir.query_regions(["*"]).is_err());

            // An index with another name, given explicitly.
            let moved = temp_path(&format!("{tag}.index"));
            std::fs::rename(&index, &moved).unwrap();
            assert_eq!(
                AlignmentIndexedReader::from_path(&bam).unwrap_err().kind(),
                io::ErrorKind::NotFound
            );
            let mut ir = AlignmentIndexedReader::from_paths(&bam, &moved).unwrap();
            assert_eq!(ir.idxstats().unwrap().to_samtools_text(), expected, "{tag}");
            let _ = std::fs::remove_file(&bam);
            let _ = std::fs::remove_file(&moved);
        }
    }

    #[cfg(feature = "bam")]
    #[test]
    fn csi_is_preferred_to_bai_as_in_htslib() {
        let bam = temp_path("both.bam");
        let csi = append_ext(&bam, ".csi");
        write_indexed_bam(&bam, okazaki_bam::IndexFormat::Csi, &csi);
        // A stale `.bai` next to it is not read.
        std::fs::write(append_ext(&bam, ".bai"), b"not an index").unwrap();
        let mut ir = AlignmentIndexedReader::from_path(&bam).unwrap();
        assert_eq!(
            ir.count("c1", &okazaki_bam::RecordFilter::new()).unwrap(),
            2
        );
        let _ = std::fs::remove_file(&bam);
        let _ = std::fs::remove_file(&csi);
        let _ = std::fs::remove_file(append_ext(&bam, ".bai"));
    }

    #[cfg(feature = "bam")]
    #[test]
    fn unindexable_inputs_are_unsupported() {
        let raw = temp_path("raw.bam");
        let mut bam = Vec::new();
        okazaki_bam::write_header(&mut bam, &Header::new()).unwrap();
        std::fs::write(&raw, &bam).unwrap();
        let err = AlignmentIndexedReader::from_path(&raw).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::Unsupported, "{err}");

        let sam_gz = temp_path("text.sam.gz");
        let mut w = okazaki_bgzf::Writer::new(Vec::new());
        w.write_all(b"@HD\tVN:1.6\n").unwrap();
        std::fs::write(&sam_gz, w.finish().unwrap()).unwrap();
        let err = AlignmentIndexedReader::from_path(&sam_gz).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::Unsupported, "{err}");
        assert!(err.to_string().contains("SAM"), "{err}");
        let _ = std::fs::remove_file(&raw);
        let _ = std::fs::remove_file(&sam_gz);
    }

    #[cfg(feature = "cram")]
    #[test]
    fn cram_queries_and_idxstats_match_samtools() {
        // samtools idxstats i.cram gives the same counts as for i.bam.
        let cram_path = temp_path("i.cram");
        let crai_path = append_ext(&cram_path, ".crai");
        let (header, records) = i_sam();
        let mut w = okazaki_cram::WriterBuilder::new()
            .set_reference_mode(okazaki_cram::ReferenceMode::None)
            .build_from_path(&cram_path)
            .unwrap();
        w.write_header(&header).unwrap();
        for rec in &records {
            let sam = rec.as_ref().to_sam_record(&header).unwrap();
            w.write_record(&okazaki_cram::Record::from_sam_record(&sam, &header).unwrap())
                .unwrap();
        }
        let (_, crai) = w.finish_with_index().unwrap();
        crai.write_to_path(&crai_path).unwrap();

        let mut ir = AlignmentIndexedReader::from_path(&cram_path).unwrap();
        assert_eq!(ir.format(), AlignmentFormat::Cram);
        assert_eq!(
            ir.idxstats().unwrap().to_samtools_text(),
            "c1\t100\t1\t1\nc2\t100\t1\t0\nc3\t100\t0\t0\n*\t0\t0\t1\n"
        );
        let q30 = okazaki_bam::RecordFilter::new().min_mapping_quality(30);
        assert_eq!(ir.count("c2", &q30).unwrap(), 1);
        let got: Vec<_> = ir
            .query("c1:1-20")
            .unwrap()
            .map(|r| r.unwrap().name)
            .collect();
        assert_eq!(got, [b"a".to_vec(), b"b".to_vec()]);
        let unplaced: Vec<_> = ir.query("*").unwrap().map(|r| r.unwrap().name).collect();
        assert_eq!(unplaced, [b"d".to_vec()]);

        let _ = std::fs::remove_file(&cram_path);
        let _ = std::fs::remove_file(&crai_path);
    }
}
