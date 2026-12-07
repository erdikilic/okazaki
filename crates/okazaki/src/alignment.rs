//! Format-agnostic alignment reading and writing across SAM, BAM, and CRAM.
//!
//! [`AlignmentReader`] detects the format from the leading bytes, looking inside gzip and BGZF
//! compression as htslib does (with file-extension fallback for empty streams), and yields every
//! record as an [`okazaki_sam::Record`]. [`AlignmentWriter`] selects the output format from the
//! file extension (or an explicit [`AlignmentFormat`]) and writes [`okazaki_sam::Record`]s to
//! SAM, BAM, or CRAM.

use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Cursor, Read, Write};
use std::path::Path;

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

/// Alignment file format handled by [`AlignmentReader`] and [`AlignmentWriter`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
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
    /// SAM otherwise).
    fn detect(
        mut reader: Box<dyn Read + Send>,
        path: Option<&Path>,
    ) -> io::Result<(AlignmentFormat, Self)> {
        let prefix = read_head(&mut reader, MAGIC_LEN)?;
        let gzip = prefix.starts_with(&GZIP_MAGIC);
        let bgzf = is_bgzf(&prefix);
        let raw_bam = prefix.starts_with(BAM_MAGIC);
        let format = AlignmentFormat::detect(&prefix, path);
        let stored: Box<dyn Read + Send> = Box::new(Cursor::new(prefix).chain(reader));
        if gzip {
            let mut decoded = decompress(stored, bgzf)?;
            let head = read_head(&mut decoded, BAM_MAGIC.len())?;
            let format = if head.starts_with(BAM_MAGIC) {
                AlignmentFormat::Bam
            } else {
                AlignmentFormat::Sam
            };
            let decoded = Cursor::new(head).chain(decoded);
            let decoded = Box::new(BufReader::with_capacity(IO_BUF_BYTES, decoded));
            return Ok((format, Self::Decoded(decoded)));
        }
        if raw_bam {
            let decoded = Box::new(BufReader::with_capacity(IO_BUF_BYTES, stored));
            return Ok((AlignmentFormat::Bam, Self::Decoded(decoded)));
        }
        Ok((format, Self::Stored(stored)))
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

/// Returns a decoder over gzip input: the BGZF reader for BGZF, otherwise a gzip stream decoder.
#[cfg(feature = "bgzf")]
fn decompress(stored: Box<dyn Read + Send>, is_bgzf: bool) -> io::Result<Box<dyn Read + Send>> {
    if is_bgzf {
        Ok(Box::new(okazaki_bgzf::Reader::new(stored)))
    } else {
        decompress_gzip(stored)
    }
}

#[cfg(not(feature = "bgzf"))]
fn decompress(stored: Box<dyn Read + Send>, _is_bgzf: bool) -> io::Result<Box<dyn Read + Send>> {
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

/// Format-agnostic alignment reader supporting SAM, BAM, and CRAM through a single interface.
///
/// The header is read when the reader is constructed and is available immediately via
/// [`header`](Self::header). Records are decoded into [`okazaki_sam::Record`] through
/// [`read_record`](Self::read_record) or [`records`](Self::records).
///
/// The constructors that detect the format read SAM and BAM from gzip- or BGZF-compressed
/// input and BAM from uncompressed input, as htslib does. Plain gzip (not BGZF) needs the `gz`
/// or `parallel-gz` feature.
pub struct AlignmentReader {
    format: AlignmentFormat,
    header: Header,
    inner: ReaderInner,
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
    /// Opens a SAM, BAM, or CRAM file at `path`, detecting its format from the leading bytes
    /// (after decompression for gzip and BGZF input) with extension fallback.
    ///
    /// For reference-based CRAM files that require an external reference, use
    /// `from_path_with_reference` (available when the `cram` feature is enabled).
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened, if the detected format's Cargo feature is
    /// disabled ([`io::ErrorKind::Unsupported`]), or if reading the header fails.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::open_path(path.as_ref(), None)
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
        Self::open_path(path.as_ref(), Some(Box::new(reference)))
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
        Self::open(Input::Stored(reader), format, None, None)
    }

    /// Creates an alignment reader over `reader`, detecting the format automatically from its
    /// leading bytes (after decompression for gzip and BGZF input), and reads its header.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] if the detected format's feature is not enabled, or
    /// any error from sniffing or reading the header.
    pub fn from_reader_auto(reader: Box<dyn Read + Send>) -> io::Result<Self> {
        let (format, input) = Input::detect(reader, None)?;
        Self::open(input, format, None, None)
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
        Self::open(
            Input::Stored(reader),
            format,
            None,
            Some(Box::new(reference)),
        )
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
        let (format, input) = Input::detect(reader, None)?;
        Self::open(input, format, None, Some(Box::new(reference)))
    }

    fn open_path(path: &Path, reference: Option<CramReference>) -> io::Result<Self> {
        let file = File::open(path)?;
        let (format, input) = Input::detect(Box::new(file), Some(path))?;
        let file_name = path
            .file_name()
            .map(|n| n.to_string_lossy().as_bytes().to_vec());
        Self::open(input, format, file_name, reference)
    }

    fn open(
        input: Input,
        format: AlignmentFormat,
        file_name: Option<Vec<u8>>,
        reference: Option<CramReference>,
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
                    Input::Stored(r) => Box::new(okazaki_bgzf::Reader::new(r)),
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
                drop(input);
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
        })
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

enum WriterInner {
    Sam(okazaki_sam::Writer<BufWriter<Box<dyn Write + Send>>>),
    #[cfg(feature = "bam")]
    Bam(okazaki_bam::Writer<okazaki_bgzf::Writer<BufWriter<Box<dyn Write + Send>>>>),
    #[cfg(feature = "cram")]
    Cram(Box<okazaki_cram::Writer<BufWriter<Box<dyn Write + Send>>>>),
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
                WriterInner::Bam(bam_writer)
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
