//! BCF 2.2 writing.

use std::collections::BTreeMap;
use std::io::{self, Write};

use okazaki_bgzf::{AnyWriter, VirtualPosition};
use okazaki_csi::{Chunk, Indexer};

use super::RecordRef;
use crate::csi;
use crate::header::Header;
use crate::indexing::SortCheck;
use crate::record::Record;

mod builder;
mod encode;
mod typed;

pub use builder::WriterBuilder;
use encode::{Dictionaries, Scratch, encode_indiv, encode_shared};
pub(super) use typed::{
    Element as TypedElement, put_descriptor, put_element, put_typed_int, put_typed_ints,
    put_typed_str,
};

fn invalid_input(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, msg.into())
}

fn invalid_data(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// A BCF 2.2 writer.
///
/// [`Writer::new`] writes BGZF-compressed BCF, the usual `.bcf` format;
/// [`Writer::from_uncompressed`] writes the binary stream without compression; a [`WriterBuilder`]
/// sets the compression, compression level and threads, and can build a CSI index while
/// writing. Call [`Writer::write_header`] once, then [`Writer::write_record`] for each record,
/// and finally [`Writer::finish`] (BGZF and built writers) or [`Writer::into_inner`]
/// (uncompressed).
///
/// Records are VCF [`Record`]s; each field is encoded with the type of its header definition:
///
/// - Integers use the smallest of int8, int16 and int32 that holds every present value of the field
///   (of all samples, for FORMAT fields). Values below `-2^31 + 8` are rejected, since BCF reserves
///   them for markers.
/// - Floats are stored as 32-bit IEEE values; `.` becomes the BCF missing value.
/// - String and Character values are stored as their VCF text, so a list of characters keeps its
///   commas, as htslib stores it.
/// - `GT` is stored as allele codes `(allele + 1) << 1 | phased`. A sample with fewer alleles than
///   the record's largest ploidy is padded with end-of-vector markers.
/// - In FORMAT data, a sample that omits a trailing field stores it as missing (`.`), as htslib
///   does, so it is decoded as `.`. Values shorter than the longest of the record are padded with
///   end-of-vector markers (NUL bytes for strings).
/// - `rlen` follows htslib 1.24: the record ends at the largest of INFO `END`, `POS + |SVLEN|` for
///   a symbolic `<DEL>`, `<DUP>`, `<CNV>` or `<INV>` ALT allele, and `POS + LEN - 1` for the FORMAT
///   `LEN` of a `<*>` or `<NON_REF>` reference block; `rlen` is at least the length of REF. `END`,
///   `SVLEN` and `LEN` count only when the header defines them with `Type=Integer`.
///
/// The header text is written unchanged; its string and contig dictionaries are derived as BCF
/// 2.2 specifies (see [`crate::bcf`]), so readers that build them the same way decode the
/// records. Contigs, filters, INFO and FORMAT keys used by a record must be defined in the
/// header.
///
/// ```
/// use okazaki_vcf::{Header, Record, bcf};
///
/// let text = concat!(
///     "##fileformat=VCFv4.3\n",
///     "##contig=<ID=chr1>\n",
///     "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
///     "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
///     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n",
/// );
/// let header = Header::parse(text.as_bytes())?;
/// let record = Record::parse("chr1\t100\trs7\tA\tG\t29.5\tPASS\tDP=14\tGT\t0|1")?;
///
/// let mut writer = bcf::Writer::new(Vec::new());
/// writer.write_header(&header)?;
/// writer.write_record(&record)?;
/// let data = writer.finish()?;
///
/// let mut reader = bcf::Reader::new(data.as_slice());
/// reader.read_header()?;
/// let mut decoded = Record::default();
/// assert!(reader.read_record(&mut decoded)?);
/// assert_eq!(decoded, record);
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug)]
pub struct Writer<W> {
    inner: W,
    dicts: Option<Dictionaries>,
    /// Framed BCF record buffer: `[l_shared: u32, l_indiv: u32, shared..., indiv...]`.
    record_buf: Vec<u8>,
    scratch: Scratch,
    indexing: Option<Box<Indexing<W>>>,
}

/// CSI index state of a [`Writer`] built with [`WriterBuilder::set_index`].
#[derive(Debug)]
struct Indexing<W> {
    /// Returns the virtual position of the next byte written to the BGZF writer.
    position: fn(&W) -> VirtualPosition,
    indexer: Indexer,
    sort: SortCheck,
    /// Contig names by BCF contig index, set by [`Writer::write_header`].
    contigs: BTreeMap<usize, String>,
    /// Number of CSI reference slots derived from `contigs`.
    n_refs: usize,
    /// Set when a record was written without being indexed; the index is then unusable.
    incomplete: bool,
}

impl<W> Indexing<W> {
    /// Indexes the record whose site data is `shared`, stored at `start..stop`.
    fn add(
        &mut self,
        shared: &[u8],
        start: VirtualPosition,
        stop: VirtualPosition,
    ) -> io::Result<()> {
        let field = |i: usize| i32::from_le_bytes(shared[4 * i..4 * i + 4].try_into().unwrap());
        let (chrom, pos, rlen) = (field(0), field(1), field(2));
        if pos < -1 {
            self.incomplete = true;
            return Err(invalid_data(format!(
                "BCF record has invalid position {pos}"
            )));
        }
        let tid = match usize::try_from(chrom) {
            Ok(tid) if tid < self.n_refs => tid,
            _ => {
                self.incomplete = true;
                return Err(invalid_data(format!(
                    "BCF record contig index {chrom} is out of range for header ({} contigs)",
                    self.n_refs
                )));
            },
        };
        let (beg, end) = crate::bcf::site_interval(pos, rlen);
        let name = self.contigs.get(&tid).map_or_default(String::as_str);
        let result = self
            .sort
            .check(tid, beg, |last| match last {
                Some(last) => format!(
                    "BCF record at {name}:{} follows {name}:{}",
                    beg + 1,
                    last + 1
                ),
                None => format!("BCF record at {name}:{}", beg + 1),
            })
            .and_then(|()| {
                self.indexer
                    .add_record(tid, Some((beg, end)), true, Chunk::new(start, stop))
                    .map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "record ending at {end} exceeds the CSI coordinate limit of 2^35"
                            ),
                        )
                    })
            });
        if result.is_err() {
            self.incomplete = true;
        }
        result
    }
}

impl<W: Write> Writer<okazaki_bgzf::Writer<W>> {
    /// Creates a writer of BGZF-compressed BCF over `inner`, compressed on the calling thread at
    /// the default level; see [`WriterBuilder`] for other settings.
    pub fn new(inner: W) -> Self {
        Self::from_uncompressed(okazaki_bgzf::Writer::new(inner))
    }

    /// Creates a BGZF-compressed BCF writer over `inner` and immediately writes `header`.
    ///
    /// # Errors
    ///
    /// As for [`Writer::write_header`].
    pub fn from_template(inner: W, header: &Header) -> io::Result<Self> {
        let mut writer = Self::new(inner);
        writer.write_header(header)?;
        Ok(writer)
    }

    /// Writes the remaining data and the BGZF end-of-file marker, and returns the underlying
    /// sink.
    ///
    /// # Errors
    ///
    /// Returns any error from compression or the underlying sink.
    pub fn finish(self) -> io::Result<W> {
        self.inner.finish()
    }
}

impl<W: Write> Writer<AnyWriter<W>> {
    /// Finishes the output, writing the BGZF end-of-file marker block for BGZF output, and
    /// returns the underlying sink, flushed; see [`AnyWriter::finish`].
    ///
    /// # Errors
    ///
    /// Returns any error from compression or the underlying sink.
    ///
    /// # Panics
    ///
    /// Panics if the writer thread of a multithreaded BGZF writer panicked.
    pub fn finish(self) -> io::Result<W> {
        self.inner.finish()
    }

    /// Writes the remaining data and the BGZF end-of-file marker, and returns the underlying sink
    /// with the CSI index built while writing (see [`WriterBuilder::set_index`]), as
    /// [`csi::build_from_bcf`] would build it from the file. If indexing was not
    /// enabled or [`write_record`](Self::write_record) failed to index a record, call
    /// [`finish`](Self::finish) instead to keep the output.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the writer was built without an index;
    /// [`io::ErrorKind::InvalidData`] if a record could not be indexed (unsorted records, a
    /// contig index outside the header, an invalid position, or a record ending at or beyond
    /// 2^35); and the errors of [`finish`](Self::finish). The output is
    /// dropped with the error.
    pub fn finish_with_index(self) -> io::Result<(W, csi::Index)> {
        let (Some(indexing), AnyWriter::Single(mut bgzf)) = (self.indexing, self.inner) else {
            return Err(invalid_input(
                "indexing was not enabled (see bcf::WriterBuilder::set_index)",
            ));
        };
        if indexing.incomplete {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "some records were written without being indexed",
            ));
        }
        let mut indexer = indexing.indexer;
        // Once the last data block is flushed, the end of the last record is the start of the
        // following block. An index built from the finished file records that virtual position,
        // so the recorded end is replaced with it.
        let tail = bgzf.virtual_position();
        bgzf.flush()?;
        indexer.replace_end(tail, bgzf.virtual_position());
        let inner = bgzf.finish()?;
        Ok((inner, indexer.build(indexing.n_refs)))
    }
}

impl<W> Writer<W> {
    /// Creates a writer of uncompressed BCF over `inner`.
    ///
    /// `inner` may also be a BGZF writer built elsewhere; finish it after [`Writer::into_inner`].
    /// [`WriterBuilder`] builds writers with a compression level, threads or an index.
    pub fn from_uncompressed(inner: W) -> Self {
        Self {
            inner,
            dicts: None,
            record_buf: Vec::new(),
            scratch: Scratch::default(),
            indexing: None,
        }
    }

    /// Returns a shared reference to the underlying sink.
    pub fn get_ref(&self) -> &W {
        &self.inner
    }

    /// Returns a mutable reference to the underlying sink.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.inner
    }

    /// Consumes the writer and returns the underlying sink, without flushing it.
    pub fn into_inner(self) -> W {
        self.inner
    }
}

impl<W: Write> Writer<W> {
    /// Writes the BCF magic number and the header text, and builds the dictionaries used to
    /// encode records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the header has `2^24` or more samples or its
    /// text contains a NUL byte or exceeds 4 GiB, and any error from the underlying sink.
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        let dicts = Dictionaries::new(header)?;
        let index_contigs = if self.indexing.is_some() {
            let contigs = header.contig_dictionary()?;
            let n_refs = csi::reference_count(&contigs)?;
            Some((contigs, n_refs))
        } else {
            None
        };
        let mut text = header.to_text().into_bytes();
        if text.contains(&0) {
            return Err(invalid_input("VCF header text contains a NUL byte"));
        }
        text.push(0);
        let l_text = u32::try_from(text.len())
            .map_err(|_| invalid_input("VCF header text is too long for BCF"))?;
        self.inner.write_all(b"BCF\x02\x02")?;
        self.inner.write_all(&l_text.to_le_bytes())?;
        self.inner.write_all(&text)?;
        self.dicts = Some(dicts);
        if let (Some(indexing), Some((contigs, n_refs))) =
            (self.indexing.as_deref_mut(), index_contigs)
        {
            indexing.contigs = contigs;
            indexing.n_refs = n_refs;
        }
        Ok(())
    }

    /// Encodes `record` and writes it.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the header has not been written, the record
    /// uses a contig, filter, INFO or FORMAT key that the header does not define, its number of
    /// sample columns differs from the header, or a count exceeds a BCF field width (65 535
    /// alleles or INFO fields, 255 FORMAT keys). Returns [`io::ErrorKind::InvalidData`] if a
    /// position, number or genotype does not parse, a non-flag INFO field has no value, or a
    /// flag has one. Returns any error from the underlying sink. Nothing is written when one of
    /// these errors is returned. When building an index ([`WriterBuilder::set_index`]), returns
    /// [`io::ErrorKind::InvalidData`] for a record out of order or ending at or beyond 2^35,
    /// after the record has been written; the index is then unusable.
    pub fn write_record(&mut self, record: &Record) -> io::Result<()> {
        let dicts = self
            .dicts
            .as_ref()
            .ok_or_else(|| invalid_input("BCF header must be written before records"))?;
        self.record_buf.clear();
        self.record_buf.resize(8, 0);
        encode_shared(dicts, record, &mut self.record_buf, &mut self.scratch)?;
        let shared_len = self.record_buf.len() - 8;
        encode_indiv(dicts, record, &mut self.record_buf, &mut self.scratch)?;
        let indiv_len = self.record_buf.len() - 8 - shared_len;
        let l_shared = u32::try_from(shared_len)
            .map_err(|_| invalid_input("BCF record site data exceeds 4 GiB"))?;
        let l_indiv = u32::try_from(indiv_len)
            .map_err(|_| invalid_input("BCF record sample data exceeds 4 GiB"))?;
        self.record_buf[0..4].copy_from_slice(&l_shared.to_le_bytes());
        self.record_buf[4..8].copy_from_slice(&l_indiv.to_le_bytes());
        let Some(indexing) = self.indexing.as_deref_mut() else {
            return self.inner.write_all(&self.record_buf);
        };
        let start = (indexing.position)(&self.inner);
        let written = self.inner.write_all(&self.record_buf);
        if written.is_err() {
            indexing.incomplete = true;
        }
        written?;
        let stop = (indexing.position)(&self.inner);
        indexing.add(&self.record_buf[8..8 + shared_len], start, stop)
    }

    /// Writes a validated binary [`RecordRef`] directly without decoding to VCF text or
    /// re-encoding (zero-copy binary pass-through).
    ///
    /// The caller must ensure the record uses the same header dictionaries (contig, FILTER, INFO,
    /// and FORMAT indices) as the header written to this writer. The sample count is checked
    /// against the header.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the header has not been written, if
    /// `record.n_sample()` does not match the header's sample count, or if the record body
    /// exceeds 4 GiB; and any error from writing. When building an index
    /// ([`WriterBuilder::set_index`]), returns [`io::ErrorKind::InvalidData`] for a contig
    /// index outside the header, a position below -1, or a record out of order or ending at or
    /// beyond 2^35, after the record has been written; the index is then unusable.
    pub fn write_record_ref(&mut self, record: &RecordRef<'_>) -> io::Result<()> {
        let dicts = self
            .dicts
            .as_ref()
            .ok_or_else(|| invalid_input("BCF header must be written before records"))?;
        if record.n_sample() != dicts.n_samples() {
            return Err(invalid_input(format!(
                "BCF record has {} samples, but header defines {}",
                record.n_sample(),
                dicts.n_samples()
            )));
        }
        self.write_framed(record.shared_bytes(), record.indiv_bytes())
    }

    /// Writes pre-encoded binary `(shared, indiv)` BCF record slices, such as those of an
    /// [`OwnedBcfRecord`](super::OwnedBcfRecord). The slices are parsed as a [`RecordRef`] and
    /// checked as by [`write_record_ref`](Self::write_record_ref).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the slices are not a well-formed BCF record,
    /// and the errors of [`write_record_ref`](Self::write_record_ref).
    pub fn write_raw_record(&mut self, shared: &[u8], indiv: &[u8]) -> io::Result<()> {
        if self.dicts.is_none() {
            return Err(invalid_input("BCF header must be written before records"));
        }
        self.write_record_ref(&RecordRef::parse(shared, indiv)?)
    }

    /// Writes a record built by [`RecordEditor`](super::RecordEditor); see
    /// [`write_raw_record`](Self::write_raw_record).
    ///
    /// # Errors
    ///
    /// As for [`write_raw_record`](Self::write_raw_record).
    pub fn write_owned(&mut self, record: &super::OwnedBcfRecord) -> io::Result<()> {
        self.write_raw_record(record.shared(), record.indiv())
    }

    /// Frames `shared` and `indiv` into the record buffer and writes it with one call, then
    /// indexes the record.
    fn write_framed(&mut self, shared: &[u8], indiv: &[u8]) -> io::Result<()> {
        let l_shared = u32::try_from(shared.len())
            .map_err(|_| invalid_input("BCF record site data exceeds 4 GiB"))?;
        let l_indiv = u32::try_from(indiv.len())
            .map_err(|_| invalid_input("BCF record sample data exceeds 4 GiB"))?;
        self.record_buf.clear();
        self.record_buf.extend_from_slice(&l_shared.to_le_bytes());
        self.record_buf.extend_from_slice(&l_indiv.to_le_bytes());
        self.record_buf.extend_from_slice(shared);
        self.record_buf.extend_from_slice(indiv);
        let Some(indexing) = self.indexing.as_deref_mut() else {
            return self.inner.write_all(&self.record_buf);
        };
        let start = (indexing.position)(&self.inner);
        let written = self.inner.write_all(&self.record_buf);
        if written.is_err() {
            indexing.incomplete = true;
        }
        written?;
        let stop = (indexing.position)(&self.inner);
        indexing.add(shared, start, stop)
    }

    /// Flushes the underlying sink.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink.
    pub fn flush(&mut self) -> io::Result<()> {
        let Some(indexing) = self.indexing.as_deref_mut() else {
            return self.inner.flush();
        };
        let tail = (indexing.position)(&self.inner);
        self.inner.flush()?;
        let next = (indexing.position)(&self.inner);
        if next != tail {
            indexing.indexer.replace_end(tail, next);
        }
        Ok(())
    }
}
