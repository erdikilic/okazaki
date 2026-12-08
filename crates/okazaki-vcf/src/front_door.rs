//! Unified, auto-detecting VCF/BCF front door: [`open`], [`VariantReaderBuilder`],
//! [`VariantReader`], [`VariantIndexedReader`] and [`VariantQuery`].

use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read};
use std::num::NonZeroUsize;
use std::path::Path;

use okazaki_bgzf::EofBlockStatus;
use okazaki_core::TryIntoRegion;

use crate::cohort::{ac_an_values, add_allele_copies};
use crate::compression::{Compression, DecoderSettings};
use crate::genotype::Genotype;
use crate::header::Header;
use crate::indexed_reader::IndexedReader as VcfIndexedReader;
use crate::reader::Reader as VcfReader;
use crate::record::Record;
use crate::{bcf, tabix};

const BCF_MAGIC: &[u8; 3] = b"BCF";

/// Detected variant file format.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum VariantFormat {
    /// VCF text (plain, BGZF, or gzip).
    Vcf,
    /// Binary BCF 2.2 (BGZF or uncompressed).
    Bcf,
}

/// Returns whether the decompressed `stream` starts with the BCF magic number, and the stream
/// with those bytes still unread.
pub(crate) fn detect_bcf(
    mut stream: Box<dyn BufRead + Send>,
) -> io::Result<(bool, Box<dyn BufRead + Send>)> {
    let buf = stream.fill_buf()?;
    if buf.len() >= BCF_MAGIC.len() || buf.is_empty() {
        let is_bcf = buf.starts_with(BCF_MAGIC);
        return Ok((is_bcf, stream));
    }
    let mut head = Vec::with_capacity(BCF_MAGIC.len());
    (&mut stream)
        .take(BCF_MAGIC.len() as u64)
        .read_to_end(&mut head)?;
    let is_bcf = head.starts_with(BCF_MAGIC);
    Ok((is_bcf, Box::new(Cursor::new(head).chain(stream))))
}

/// The samples kept by a reader: the projected header and the index of each kept sample in the
/// file's header.
#[derive(Debug, Clone)]
struct Projection {
    header: Header,
    indices: Vec<usize>,
}

/// What a front-door reader does to each record after reading it.
#[derive(Debug, Clone, Default)]
struct RecordView {
    projection: Option<Projection>,
    update_ac_an: bool,
    strict: bool,
    /// Sample columns declared by the file's header.
    n_samples: usize,
}

/// Reused buffers of [`RecordView::apply`].
#[derive(Debug, Default)]
struct ViewScratch {
    line: String,
    info: String,
    spans: Vec<(usize, usize)>,
    ac: Vec<u64>,
}

impl RecordView {
    fn new(header: &Header, strict: bool, update_ac_an: bool) -> Self {
        Self {
            projection: None,
            update_ac_an,
            strict,
            n_samples: header.samples().len(),
        }
    }

    /// Keeps the samples `names` of `header`, in that order, using [`Header::subset_samples`].
    fn select<S: AsRef<str>>(&mut self, header: &Header, names: &[S]) -> io::Result<()> {
        let mut projected = header.clone();
        let indices = projected.subset_samples(names)?;
        if self.update_ac_an {
            projected.add_ac_an_definitions()?;
        }
        self.projection = Some(Projection {
            header: projected,
            indices,
        });
        Ok(())
    }

    fn indices(&self) -> Option<&[usize]> {
        self.projection.as_ref().map(|p| p.indices.as_slice())
    }

    /// Checks `record`, as read from the file, and applies the sample selection and the AC/AN
    /// update; `projected` tells that the samples were already selected while decoding.
    fn apply(
        &self,
        record: &mut Record,
        projected: bool,
        had_gt: bool,
        scratch: &mut ViewScratch,
    ) -> io::Result<()> {
        if self.strict && !projected {
            let got = record.samples().len();
            if got != self.n_samples {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "record has {got} sample columns, the header declares {}",
                        self.n_samples
                    ),
                ));
            }
        }
        let Some(projection) = &self.projection else {
            return Ok(());
        };
        let had_gt = if projected {
            had_gt
        } else {
            record.samples().field_index("GT").is_some()
        };
        if !projected {
            record.select_samples(&projection.indices, &mut scratch.line, &mut scratch.spans)?;
        }
        if self.update_ac_an {
            update_ac_an(record, had_gt, scratch)?;
        }
        Ok(())
    }
}

/// Sets INFO `AC` and `AN` of `record` from the allele copies of its `GT` values as
/// `bcftools view -s` does: values are replaced in place or appended `AC` first, `AC` is
/// removed when there is no ALT allele, and a record without `GT` is unchanged.
fn update_ac_an(record: &mut Record, had_gt: bool, scratch: &mut ViewScratch) -> io::Result<()> {
    use fmt::Write as _;

    let samples = record.samples();
    let gt_index = samples.field_index("GT");
    if gt_index.is_none() && !had_gt {
        return Ok(());
    }
    scratch.ac.clear();
    scratch.ac.resize(record.alternate_bases().count() + 1, 0);
    if let Some(gt_index) = gt_index {
        for sample in samples.iter() {
            if let Some(text) = sample.get_at(gt_index) {
                let genotype = Genotype::parse(text)?;
                add_allele_copies(&mut scratch.ac, genotype.alleles().iter().map(|a| a.index))?;
            }
        }
    }
    let (ac, an) = ac_an_values(&scratch.ac)?;
    let info = &mut scratch.info;
    info.clear();
    let push_ac = |info: &mut String| {
        info.push_str("AC=");
        for (i, v) in ac.iter().enumerate() {
            if i > 0 {
                info.push(',');
            }
            let _ = write!(info, "{v}");
        }
    };
    let (mut saw_ac, mut saw_an) = (false, false);
    for (key, value) in record.info().iter() {
        let start = info.len();
        if start > 0 {
            info.push(';');
        }
        match key {
            "AC" if !saw_ac => {
                saw_ac = true;
                if ac.is_empty() {
                    info.truncate(start);
                } else {
                    push_ac(info);
                }
            },
            "AN" if !saw_an => {
                saw_an = true;
                let _ = write!(info, "AN={an}");
            },
            _ => {
                info.push_str(key);
                if let Some(value) = value {
                    info.push('=');
                    info.push_str(value);
                }
            },
        }
    }
    if !saw_ac && !ac.is_empty() {
        if !info.is_empty() {
            info.push(';');
        }
        push_ac(info);
    }
    if !saw_an {
        if !info.is_empty() {
            info.push(';');
        }
        let _ = write!(info, "AN={an}");
    }
    let info = std::mem::take(&mut scratch.info);
    let result = record.replace_info(&info, &mut scratch.line);
    scratch.info = info;
    result
}

/// Builder for a [`VariantReader`] over VCF or BCF, plain, BGZF- or gzip-compressed, and for a
/// [`VariantIndexedReader`].
///
/// The format is detected from the decompressed data and the compression from the first bytes
/// of the input, with the decoders of [`ReaderBuilder`](crate::ReaderBuilder) and
/// [`bcf::ReaderBuilder`]. By default BGZF is inflated on the calling thread, BGZF input without
/// the end-of-file marker block is read and reported by [`VariantReader::eof_block_missing`],
/// every sample is kept, INFO is not changed, and the number of sample columns is not checked.
/// [`open`] uses these defaults.
///
/// ```
/// use std::num::NonZeroUsize;
///
/// use okazaki_vcf::VariantReaderBuilder;
///
/// let vcf = concat!(
///     "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n",
///     "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">\n",
///     "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele number\">\n",
///     "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
///     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n",
///     "chr1\t10\t.\tA\tC\t.\tPASS\tAC=3;AN=6\tGT\t0/1\t1/1\t0/0\n",
/// );
/// let reader = VariantReaderBuilder::new()
///     .set_worker_count(NonZeroUsize::new(2).unwrap())
///     .set_samples(&["s3", "s1"])
///     .set_update_ac_an(true)
///     .build_from_reader(std::io::Cursor::new(vcf))?;
/// assert_eq!(reader.header().samples(), ["s3", "s1"]);
/// let records = reader.collect::<std::io::Result<Vec<_>>>()?;
/// assert_eq!(
///     records[0].to_string(),
///     "chr1\t10\t.\tA\tC\t.\tPASS\tAC=1;AN=4\tGT\t0/0\t0/1"
/// );
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, Default)]
pub struct VariantReaderBuilder {
    settings: DecoderSettings,
    samples: Option<Vec<String>>,
    strict: bool,
    update_ac_an: bool,
}

impl VariantReaderBuilder {
    /// Creates a builder with default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the compression of the input instead of detecting it from the first bytes.
    #[must_use]
    pub fn set_compression(mut self, compression: Compression) -> Self {
        self.settings.compression = Some(compression);
        self
    }

    /// Inflates BGZF input on `worker_count` background threads with an
    /// [`okazaki_bgzf::MultithreadedReader`]. Other input is read on the calling thread.
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.settings.worker_count = Some(worker_count);
        self
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default `false`).
    ///
    /// By default, input that ends right after a complete block is read to that point, as
    /// htslib does with a warning, and [`VariantReader::eof_block_missing`] or
    /// [`VariantIndexedReader::eof_block_missing`] reports it. With `true`, a
    /// [`VariantReader`] fails with [`io::ErrorKind::UnexpectedEof`] after the records before
    /// the end, and [`build_indexed_from_path`](Self::build_indexed_from_path) fails for a file
    /// without the marker. Input cut inside a block is an error either way.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.settings.require_eof_block = require;
        self
    }

    /// Keeps only the samples `names`, in that order, in the header and the records, as
    /// `bcftools view -s` does. A name not in the header, or given twice, is an error of the
    /// `build` methods, as in htslib.
    ///
    /// INFO is not changed unless [`set_update_ac_an`](Self::set_update_ac_an) is set, so by
    /// default INFO `AC` and `AN` still describe every sample of the file, as with
    /// `bcftools view -I -s`.
    #[must_use]
    pub fn set_samples<S: AsRef<str>>(mut self, names: &[S]) -> Self {
        self.samples = Some(names.iter().map(|n| n.as_ref().to_owned()).collect());
        self
    }

    /// Sets whether INFO `AC` and `AN` are recomputed from the `GT` of the samples kept by
    /// [`set_samples`](Self::set_samples) (default `false`), as `bcftools view -s` does
    /// without `-I`: AN counts every called allele copy and AC the copies of each ALT allele;
    /// values are replaced in place or appended, `AC` is removed from a record without ALT
    /// alleles, a record without `GT` is unchanged, and the header gains the INFO `AC` and `AN`
    /// definitions of [`Header::add_ac_an_definitions`] when it lacks them. With no samples
    /// kept, a record that had `GT` gets `AC=0` (per ALT) and `AN=0`; bcftools 1.24 instead
    /// writes the counts of all samples. Without [`set_samples`](Self::set_samples) nothing is
    /// recomputed.
    #[must_use]
    pub fn set_update_ac_an(mut self, update: bool) -> Self {
        self.update_ac_an = update;
        self
    }

    /// Sets whether every VCF record must have as many sample columns as the header declares
    /// (default `false`). BCF records are always checked.
    #[must_use]
    pub fn set_strict(mut self, strict: bool) -> Self {
        self.strict = strict;
        self
    }

    /// Opens `path` (`"-"` for standard input) and builds a reader over it, reading the header.
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file, and the errors listed for
    /// [`build_from_reader`](Self::build_from_reader).
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<VariantReader> {
        let path = path.as_ref();
        if path == Path::new("-") {
            return self.build_from_reader(io::stdin());
        }
        let decoded = self.settings.decoder_from_path(path)?;
        self.build_from_stream(decoded)
    }

    /// Builds a reader over `reader`, such as a file, `stdin` or a pipe, reading the header.
    /// The bytes read to detect the format are passed on, so `reader` need not be seekable.
    ///
    /// # Errors
    ///
    /// Returns any I/O, decompression, or header-parsing error, and
    /// [`io::ErrorKind::InvalidInput`] if a sample of [`set_samples`](Self::set_samples) is not
    /// in the header or is given twice.
    pub fn build_from_reader<R: Read + Send + 'static>(
        self,
        reader: R,
    ) -> io::Result<VariantReader> {
        let decoded = self.settings.decoder(reader)?;
        self.build_from_stream(decoded)
    }

    fn build_from_stream(
        self,
        (stream, eof_status): (Box<dyn BufRead + Send>, EofBlockStatus),
    ) -> io::Result<VariantReader> {
        let (is_bcf, stream) = detect_bcf(stream)?;
        let (format, header, inner) = if is_bcf {
            let mut r = bcf::Reader::from_decompressed(stream);
            let header = r.read_header()?;
            (VariantFormat::Bcf, header, VariantInner::Bcf(Box::new(r)))
        } else {
            let mut r = VcfReader::new(stream);
            let header = r.read_header()?;
            (VariantFormat::Vcf, header, VariantInner::Vcf(r))
        };
        let view = self.view(&header)?;
        Ok(VariantReader {
            format,
            header,
            view,
            scratch: ViewScratch::default(),
            inner,
            eof_status,
        })
    }

    /// Opens an indexed `.vcf.gz` (`.tbi` or `.csi` index) or `.bcf` (`.csi` index) file,
    /// finding the index next to it, and reads the header. The sample, AC/AN, strict and
    /// end-of-file marker settings apply; the compression and thread settings do not, since
    /// indexed files are BGZF and read on the calling thread.
    ///
    /// # Errors
    ///
    /// Returns any I/O, missing-index, or header-parsing error, and the sample errors of
    /// [`build_from_reader`](Self::build_from_reader).
    pub fn build_indexed_from_path(
        self,
        path: impl AsRef<Path>,
    ) -> io::Result<VariantIndexedReader> {
        let path = path.as_ref();
        let (is_bcf, _) = detect_bcf(DecoderSettings::default().decoder_from_path(path)?.0)?;
        let require_eof_block = self.settings.require_eof_block;
        let (format, header, inner) = if is_bcf {
            let mut r = bcf::IndexedReader::from_path(path)?;
            r.set_require_eof_block(require_eof_block);
            let header = r.read_header()?;
            (
                VariantFormat::Bcf,
                header,
                IndexedVariantInner::Bcf(Box::new(r)),
            )
        } else {
            let mut r = VcfIndexedReader::from_path(path)?;
            r.set_require_eof_block(require_eof_block);
            let header = r.read_header()?;
            (
                VariantFormat::Vcf,
                header,
                IndexedVariantInner::Vcf(Box::new(r)),
            )
        };
        let view = self.view(&header)?;
        Ok(VariantIndexedReader {
            format,
            header,
            view,
            inner,
        })
    }

    fn view(&self, header: &Header) -> io::Result<RecordView> {
        let mut view = RecordView::new(header, self.strict, self.update_ac_an);
        if let Some(names) = &self.samples {
            view.select(header, names)?;
        }
        Ok(view)
    }
}

enum VariantInner {
    Vcf(VcfReader<Box<dyn BufRead + Send>>),
    Bcf(Box<bcf::Reader<Box<dyn BufRead + Send>>>),
}

/// Auto-detecting sequential VCF / BCF reader over plain, `.vcf.gz`, `.bcf`, and `"-"` stdin
/// input, built by [`open`] or a [`VariantReaderBuilder`], with optional sample selection.
///
/// BCF records are decoded into the same [`Record`] type as VCF lines; when samples are
/// selected, BCF records decode only those samples, and VCF lines are cut to them without being
/// parsed again.
pub struct VariantReader {
    format: VariantFormat,
    header: Header,
    view: RecordView,
    scratch: ViewScratch,
    inner: VariantInner,
    /// Whether BGZF input ended without the end-of-file marker block.
    eof_status: EofBlockStatus,
}

impl fmt::Debug for VariantReader {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("VariantReader")
            .field("format", &self.format)
            .field("samples", &self.header().samples().len())
            .field("strict", &self.view.strict)
            .finish_non_exhaustive()
    }
}

impl VariantReader {
    /// Opens a VCF, `.vcf.gz`, or `.bcf` file (`"-"` for standard input) with the default
    /// settings of [`VariantReaderBuilder`].
    ///
    /// # Errors
    ///
    /// As for [`VariantReaderBuilder::build_from_path`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        VariantReaderBuilder::new().build_from_path(path)
    }

    /// Reads VCF or BCF from any `Read + Send + 'static` stream with the default settings of
    /// [`VariantReaderBuilder`].
    ///
    /// # Errors
    ///
    /// As for [`VariantReaderBuilder::build_from_reader`].
    pub fn from_reader<R: Read + Send + 'static>(reader: R) -> io::Result<Self> {
        VariantReaderBuilder::new().build_from_reader(reader)
    }

    /// Keeps only the samples `names`, in that order, in [`header`](Self::header) and the
    /// records read from now on; see [`VariantReaderBuilder::set_samples`]. INFO `AC` and `AN`
    /// are updated if the reader was built with
    /// [`set_update_ac_an(true)`](VariantReaderBuilder::set_update_ac_an) (`bcftools view -s`),
    /// and not changed otherwise, as by [`from_path`](Self::from_path) and
    /// [`open`](crate::open) (`bcftools view -I -s`).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a name is not a sample of the file's header
    /// or is given twice.
    pub fn with_samples<S: AsRef<str>>(mut self, names: &[S]) -> io::Result<Self> {
        self.view.select(&self.header, names)?;
        Ok(self)
    }

    /// Returns the detected format (`Vcf` or `Bcf`).
    #[inline]
    #[must_use]
    pub const fn format(&self) -> VariantFormat {
        self.format
    }

    /// Returns the header, with only the selected samples if samples were selected.
    #[inline]
    #[must_use]
    pub fn header(&self) -> &Header {
        self.view
            .projection
            .as_ref()
            .map_or(&self.header, |p| &p.header)
    }

    /// Returns `true` if the input is BGZF, has been read to its end, and ended right after a
    /// block holding data, without the BGZF end-of-file marker block.
    ///
    /// The records read are complete, but the file may have been cut short at a block boundary;
    /// htslib reads such a file with the warning "EOF marker is absent". Such input is read by
    /// default; [`VariantReaderBuilder::set_require_eof_block`] makes it an error instead.
    /// Always `false` for plain and other gzip input.
    ///
    /// ```
    /// use std::io::Write;
    ///
    /// let mut bgzf = okazaki_bgzf::Writer::new(Vec::new());
    /// bgzf.write_all(
    ///     b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
    ///       chr1\t10\t.\tA\tC\t.\t.\t.\n",
    /// )?;
    /// let mut data = bgzf.finish()?;
    /// data.truncate(data.len() - okazaki_bgzf::EOF_BLOCK.len());
    ///
    /// let mut reader = okazaki_vcf::VariantReader::from_reader(std::io::Cursor::new(data))?;
    /// assert_eq!(reader.by_ref().count(), 1);
    /// assert!(reader.eof_block_missing());
    /// # Ok::<(), std::io::Error>(())
    /// ```
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after this reader is moved or consumed, for example by iterating it.
    #[must_use]
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.eof_status.clone()
    }

    /// Reads the next record into `record`, reusing its buffer. Returns `Ok(false)` at EOF.
    ///
    /// # Errors
    ///
    /// Returns any I/O or parsing error, and [`io::ErrorKind::InvalidData`] for a VCF record
    /// whose number of sample columns differs from the header when
    /// [`set_strict`](VariantReaderBuilder::set_strict) is set.
    pub fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        let (ok, projected, had_gt) = match &mut self.inner {
            VariantInner::Vcf(r) => (r.read_record(record)?, false, false),
            VariantInner::Bcf(r) => {
                let indices = self.view.indices();
                let ok = r.read_record_samples(record, indices)?;
                let had_gt = ok
                    && self.view.update_ac_an
                    && indices.is_some_and(<[usize]>::is_empty)
                    && r.last_record_has_gt();
                (ok, indices.is_some(), had_gt)
            },
        };
        if !ok {
            return Ok(false);
        }
        self.view
            .apply(record, projected, had_gt, &mut self.scratch)?;
        Ok(true)
    }
}

impl Iterator for VariantReader {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        let mut rec = Record::default();
        match self.read_record(&mut rec) {
            Ok(true) => Some(Ok(rec)),
            Ok(false) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

/// Opens a VCF, `.vcf.gz`, or `.bcf` file (`"-"` for stdin), detecting format and compression;
/// the shortcut for [`VariantReaderBuilder::build_from_path`] with default settings.
///
/// # Errors
///
/// As for [`VariantReaderBuilder::build_from_path`].
pub fn open(path: impl AsRef<Path>) -> io::Result<VariantReader> {
    VariantReaderBuilder::new().build_from_path(path)
}

enum IndexedVariantInner {
    Vcf(Box<VcfIndexedReader<BufReader<File>>>),
    Bcf(Box<bcf::IndexedReader<BufReader<File>>>),
}

/// Indexed reader over tabix- or CSI-indexed `.vcf.gz` and CSI-indexed `.bcf` files, whose
/// queries yield [`Record`]s lazily through a [`VariantQuery`].
pub struct VariantIndexedReader {
    format: VariantFormat,
    header: Header,
    view: RecordView,
    inner: IndexedVariantInner,
}

impl fmt::Debug for VariantIndexedReader {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("VariantIndexedReader")
            .field("format", &self.format)
            .field("samples", &self.header().samples().len())
            .finish_non_exhaustive()
    }
}

impl VariantIndexedReader {
    /// Opens an indexed `.vcf.gz` (`.tbi` or `.csi`) or `.bcf` (`.csi`) file with the default
    /// settings; see [`VariantReaderBuilder::build_indexed_from_path`].
    ///
    /// # Errors
    ///
    /// Returns any I/O, missing-index, or header-parsing error.
    pub fn open(path: impl AsRef<Path>) -> io::Result<Self> {
        VariantReaderBuilder::new().build_indexed_from_path(path)
    }

    /// Keeps only the samples `names`, in that order, in [`header`](Self::header) and the
    /// records of later queries; see [`VariantReaderBuilder::set_samples`]. INFO `AC` and `AN`
    /// are updated if the reader was built with
    /// [`set_update_ac_an(true)`](VariantReaderBuilder::set_update_ac_an) (`bcftools view -s`),
    /// and not changed otherwise, as by [`open`](Self::open) (`bcftools view -I -s`).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a name is not a sample of the file's header
    /// or is given twice.
    pub fn with_samples<S: AsRef<str>>(mut self, names: &[S]) -> io::Result<Self> {
        self.view.select(&self.header, names)?;
        Ok(self)
    }

    /// Returns the detected format (`Vcf` or `Bcf`).
    #[inline]
    #[must_use]
    pub const fn format(&self) -> VariantFormat {
        self.format
    }

    /// Returns the header, with only the selected samples if samples were selected.
    #[inline]
    #[must_use]
    pub fn header(&self) -> &Header {
        self.view
            .projection
            .as_ref()
            .map_or(&self.header, |p| &p.header)
    }

    /// Returns `true` if the file does not end with the BGZF end-of-file marker block, checked
    /// when the reader is built by comparing the last 28 bytes of the file with the marker, as
    /// htslib's `bgzf_check_EOF` does. Such a file is read by default, as bcftools reads it with
    /// the warning "No BGZF EOF marker; file may be truncated";
    /// [`VariantReaderBuilder::set_require_eof_block`] makes it an error.
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        match &self.inner {
            IndexedVariantInner::Vcf(r) => r.eof_block_missing(),
            IndexedVariantInner::Bcf(r) => r.eof_block_missing(),
        }
    }

    /// Returns an iterator over the records overlapping `region`, read lazily.
    ///
    /// ```no_run
    /// use okazaki_vcf::{Region, VariantIndexedReader};
    ///
    /// let mut reader = VariantIndexedReader::open("calls.vcf.gz")?;
    /// for record in reader.query("chr1:1-1000")? {
    ///     println!("{}", record?.position()?);
    /// }
    /// let region: Region = "chr2:1-1000".parse()?;
    /// let n = reader.query(&region)?.count();
    /// # Ok::<(), std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `region` is a string that is not a valid region,
    /// or any index or I/O error; the iterator yields any I/O, decoding, or sample error.
    pub fn query(&mut self, region: impl TryIntoRegion) -> io::Result<VariantQuery<'_>> {
        let region = &region.try_into_region()?;
        let inner = match &mut self.inner {
            IndexedVariantInner::Vcf(r) => QueryInner::Vcf(r.query(region)?),
            IndexedVariantInner::Bcf(r) => QueryInner::Bcf(r.query(region)?),
        };
        Ok(VariantQuery {
            inner,
            view: &self.view,
            scratch: ViewScratch::default(),
        })
    }

    /// Returns an iterator over the records overlapping any region in `regions` (each a
    /// [`Region`](crate::Region) or a region string), in file order without duplicates, read lazily.
    ///
    /// # Errors
    ///
    /// As for [`query`](Self::query).
    pub fn query_regions<T: TryIntoRegion>(
        &mut self,
        regions: impl IntoIterator<Item = T>,
    ) -> io::Result<VariantQuery<'_>> {
        let regions = regions
            .into_iter()
            .map(TryIntoRegion::try_into_region)
            .collect::<io::Result<Vec<_>>>()?;
        let regions = regions.as_slice();
        let inner = match &mut self.inner {
            IndexedVariantInner::Vcf(r) => QueryInner::VcfMulti(r.query_regions(regions)?),
            IndexedVariantInner::Bcf(r) => QueryInner::BcfMulti(r.query_regions(regions)?),
        };
        Ok(VariantQuery {
            inner,
            view: &self.view,
            scratch: ViewScratch::default(),
        })
    }
}

enum QueryInner<'a> {
    Vcf(tabix::Query<'a, BufReader<File>>),
    VcfMulti(tabix::MultiQuery<'a, BufReader<File>>),
    Bcf(bcf::Query<'a, BufReader<File>>),
    BcfMulti(bcf::MultiQuery<'a, BufReader<File>>),
}

/// Lazy iterator over the records of a [`VariantIndexedReader`] query, with the reader's
/// sample selection applied.
pub struct VariantQuery<'a> {
    inner: QueryInner<'a>,
    view: &'a RecordView,
    scratch: ViewScratch,
}

impl fmt::Debug for VariantQuery<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("VariantQuery").finish_non_exhaustive()
    }
}

impl Iterator for VariantQuery<'_> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        let next = match &mut self.inner {
            QueryInner::Vcf(q) => q.next(),
            QueryInner::VcfMulti(q) => q.next(),
            QueryInner::Bcf(q) => q.next(),
            QueryInner::BcfMulti(q) => q.next(),
        };
        Some(next?.and_then(|mut record| {
            self.view
                .apply(&mut record, false, false, &mut self.scratch)?;
            Ok(record)
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE_VCF: &str = concat!(
        "##fileformat=VCFv4.3\n",
        "##contig=<ID=chr1,length=10000>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n",
        "chr1\t100\trs1\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\n",
        "chr1\t200\trs2\tC\tT\t15\tPASS\t.\tGT\t0/0\t./.\n",
    );

    #[test]
    fn short_first_read_is_detected() {
        struct OneByte<'a>(&'a [u8]);
        impl Read for OneByte<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let n = buf.len().min(1).min(self.0.len());
                buf[..n].copy_from_slice(&self.0[..n]);
                self.0 = &self.0[n..];
                Ok(n)
            }
        }
        impl BufRead for OneByte<'_> {
            fn fill_buf(&mut self) -> io::Result<&[u8]> {
                Ok(&self.0[..self.0.len().min(1)])
            }

            fn consume(&mut self, n: usize) {
                self.0 = &self.0[n..];
            }
        }
        let (is_bcf, mut rest) = detect_bcf(Box::new(OneByte(b"BCF\x02\x02rest"))).unwrap();
        assert!(is_bcf);
        let mut all = Vec::new();
        rest.read_to_end(&mut all).unwrap();
        assert_eq!(all, b"BCF\x02\x02rest");
        let (is_bcf, _) = detect_bcf(Box::new(OneByte(b"##fileformat"))).unwrap();
        assert!(!is_bcf);
    }

    #[test]
    fn strict_checks_vcf_sample_columns() {
        let reader = VariantReaderBuilder::new()
            .set_strict(true)
            .build_from_reader(Cursor::new(SAMPLE_VCF))
            .unwrap();
        let err = reader.collect::<io::Result<Vec<_>>>().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        let lenient = VariantReader::from_reader(Cursor::new(SAMPLE_VCF)).unwrap();
        assert_eq!(lenient.count(), 2);
    }

    #[test]
    fn empty_sample_subset_updates_ac_an_on_vcf_and_bcf() {
        let vcf = concat!(
            "##fileformat=VCFv4.3\n",
            "##contig=<ID=chr1,length=10000>\n",
            "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">\n",
            "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total alleles\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n",
            "chr1\t100\trs1\tA\tG\t50\tPASS\tAC=3;AN=4\tGT\t0/1\t1/1\n",
            "chr1\t200\trs2\tC\tT\t15\tPASS\tAC=1;AN=2\tDP\t10\t20\n",
        );

        let vcf_recs: Vec<Record> = VariantReaderBuilder::new()
            .set_samples(&[] as &[&str])
            .set_update_ac_an(true)
            .build_from_reader(Cursor::new(vcf))
            .unwrap()
            .collect::<io::Result<_>>()
            .unwrap();
        assert_eq!(vcf_recs[0].info().get("AC"), Some(Some("0")));
        assert_eq!(vcf_recs[0].info().get("AN"), Some(Some("0")));
        assert_eq!(vcf_recs[1].info().get("AC"), Some(Some("1")));
        assert_eq!(vcf_recs[1].info().get("AN"), Some(Some("2")));

        // Round-trip the same records through BCF and verify identical AC/AN updates.
        let mut src = crate::Reader::new(Cursor::new(vcf));
        let header = src.read_header().unwrap();
        let mut bcf_writer = bcf::Writer::new(Vec::new());
        bcf_writer.write_header(&header).unwrap();
        let mut rec = Record::default();
        while src.read_record(&mut rec).unwrap() {
            bcf_writer.write_record(&rec).unwrap();
        }
        let bcf_bytes = bcf_writer.finish().unwrap();

        let bcf_recs: Vec<Record> = VariantReaderBuilder::new()
            .set_samples(&[] as &[&str])
            .set_update_ac_an(true)
            .build_from_reader(Cursor::new(bcf_bytes))
            .unwrap()
            .collect::<io::Result<_>>()
            .unwrap();
        assert_eq!(bcf_recs[0].info().get("AC"), Some(Some("0")));
        assert_eq!(bcf_recs[0].info().get("AN"), Some(Some("0")));
        assert_eq!(bcf_recs[1].info().get("AC"), Some(Some("1")));
        assert_eq!(bcf_recs[1].info().get("AN"), Some(Some("2")));
    }
}
