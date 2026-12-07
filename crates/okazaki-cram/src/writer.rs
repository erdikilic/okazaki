//! CRAM writer.
//!
//! [`Writer`] writes CRAM 3.0 or 3.1 files from [`Record`]s, BAM records or SAM records. Records
//! are buffered into slices (10,000 records per slice and one slice per container by default,
//! as in htslib) and encoded container by container: read bases are stored as differences from
//! the reference, mates within a slice are linked, and every data series and tag goes to its
//! own external block, compressed with whichever of the configured codecs gives the smallest
//! output.
//!
//! The reference comes from a [`ReferenceSource`], usually a `.fai`-indexed FASTA file. Without
//! one, files are written reference-free ([`ReferenceMode::None`]): bases are stored verbatim
//! and the files decode without a reference. With [`ReferenceMode::Embedded`] the reference
//! segment of each slice is stored in the slice itself.
//!
//! A [`crai::Index`] is built while writing; see [`Writer::finish_with_index`].
//!
//! # Fidelity
//!
//! Decoding a written file gives back every field of every record, except where CRAM itself
//! normalises the data, as htslib does:
//!
//! - CIGAR `=` and `X` operations decode as `M`, and adjacent operations of the same kind are
//!   merged (`5M5M` decodes as `10M`). Operations of length 0 are dropped.
//! - Bases of mapped reads are stored in upper case.
//! - Unmapped reads have no CIGAR and decode with mapping quality 0.
//! - Records without a name decode with a generated name, as do all records but those stored with
//!   their mate fields when read names are not kept.
//! - The mate reference of a read without the paired flag is not stored.
//! - Mapped reads without a CIGAR decode with an `M` operation covering the read.
//! - Quality scores of a read without a sequence are not stored.
//! - An `RG` field that is the last auxiliary field and names a read group of the header is stored
//!   as the read group of the record; other auxiliary fields keep their order and types.
//! - Mapped reads with a sequence that lack `MD` or `NM` decode with the missing fields computed
//!   from the reference when the file is written with a reference ([`ReferenceMode::External`] or
//!   [`ReferenceMode::Embedded`]), as htslib decodes them; see
//!   [`Reader::set_generate_md_nm`](crate::Reader::set_generate_md_nm).
//!
//! # Example
//!
//! ```
//! use okazaki_cram::{Reader, Record, Writer};
//! use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
//!
//! let mut header = Header::new();
//! header.add_reference("chr1", 1000)?;
//!
//! let record = Record {
//!     name: b"r1".to_vec(),
//!     flags: Flags::from(0),
//!     reference_id: Some(0),
//!     alignment_start: Some(100),
//!     mapping_quality: Some(60),
//!     cigar: vec![CigarOp::new(CigarKind::Match, 4)],
//!     sequence: b"ACGT".to_vec(),
//!     quality_scores: vec![30, 31, 32, 33],
//!     ..Record::default()
//! };
//!
//! // Without a reference the bases are stored verbatim.
//! let mut writer = Writer::new(Vec::new());
//! writer.write_header(&header)?;
//! writer.write_record(&record)?;
//! let cram = writer.finish()?;
//!
//! let mut reader = Reader::new(&cram[..]);
//! reader.read_header()?;
//! let records = reader.records().collect::<std::io::Result<Vec<_>>>()?;
//! assert_eq!(records, [record]);
//! # Ok::<(), std::io::Error>(())
//! ```

mod blocks;
mod builder;
mod records;

use std::collections::HashMap;
use std::fmt;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use okazaki_bam as bam;
use okazaki_sam as sam;
use okazaki_sam::Header;

use self::blocks::{
    CodecChooser, ContainerHeaderFields, EOF_CONTAINER, container_span, write_block, write_slice,
};
pub use self::builder::WriterBuilder;
use self::builder::default_encoders;
use self::records::ContainerEncoder;
use crate::codecs::Encoder;
use crate::container::ContentType;
use crate::crai;
use crate::record::Record;
use crate::reference::ReferenceSource;

/// CRAM format version written.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Version {
    /// CRAM 3.0: gzip, bzip2, xz and rANS 4x8 block codecs.
    #[default]
    V3_0,
    /// CRAM 3.1: adds the rANS Nx16 codec.
    V3_1,
}

/// How read bases are stored relative to a reference.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ReferenceMode {
    /// Bases are stored as differences from an external reference, which decoding needs. This
    /// is the default when a reference source is set; slices record the MD5 of their reference
    /// segment.
    #[default]
    External,
    /// Bases are stored as differences from the reference segment of each slice, which is
    /// embedded in the slice. Decoding needs no reference.
    Embedded,
    /// Bases are stored verbatim (the preservation map's `RR` is false). Decoding needs no
    /// reference. This is the mode used when no reference source is set.
    None,
}

/// Default number of records per slice, as in htslib.
pub const DEFAULT_RECORDS_PER_SLICE: usize = 10_000;
/// Default number of bases per slice, as in htslib; slices of long reads end at this many bases.
pub const DEFAULT_BASES_PER_SLICE: usize = 500 * DEFAULT_RECORDS_PER_SLICE;
/// Default number of slices per container, as in htslib.
pub const DEFAULT_SLICES_PER_CONTAINER: usize = 1;

/// Where a record goes: the reference of a single-reference slice, or none for unplaced reads.
type SliceKey = Option<usize>;

/// Records of a slice before encoding.
#[derive(Debug, Default)]
struct PendingSlice {
    records: Vec<Record>,
    bases: usize,
    key: SliceKey,
    multi: bool,
}

/// Settings of a [`Writer`] that take effect when the header is written.
struct Setup {
    version: Version,
    reference: Option<Box<dyn ReferenceSource>>,
    mode: ReferenceMode,
    read_names: bool,
}

/// Writes CRAM files.
///
/// Call [`Writer::write_header`] once, then write records. Records are buffered and written a
/// container at a time. Call [`Writer::finish`] (or [`Writer::finish_with_index`]) to write the
/// remaining records and the end-of-file container and to observe errors; a writer dropped
/// without finishing finishes the file and ignores errors.
pub struct Writer<W: Write> {
    /// `None` once the writer has been finished.
    inner: Option<W>,
    position: u64,
    header: Header,
    /// Settings consumed by [`Writer::write_header`]; `None` once the header is written.
    setup: Option<Setup>,
    /// Record encoder, created by [`Writer::write_header`].
    encoder: Option<ContainerEncoder>,
    chooser: CodecChooser,
    records_per_slice: usize,
    bases_per_slice: usize,
    slices_per_container: usize,
    slices: Vec<PendingSlice>,
    current: PendingSlice,
    record_counter: i64,
    index: Vec<crai::Record>,
}

impl<W: Write> fmt::Debug for Writer<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Writer")
            .field("position", &self.position)
            .field("records_written", &self.record_counter)
            .field("buffered_records", &self.current.records.len())
            .field("finished", &self.inner.is_none())
            .finish_non_exhaustive()
    }
}

impl Writer<BufWriter<File>> {
    /// Creates (or truncates) a CRAM file at `path` with default settings; see
    /// [`WriterBuilder`].
    ///
    /// # Errors
    ///
    /// As for [`WriterBuilder::build_from_path`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        WriterBuilder::default().build_from_path(path)
    }
}

impl<W: Write> Writer<W> {
    /// Creates a writer over `inner` with default settings and no reference. See
    /// [`WriterBuilder`] for the options. Call [`Writer::write_header`] before writing records.
    pub fn new(inner: W) -> Self {
        WriterBuilder::default()
            .build_from_writer(inner)
            .expect("the default CRAM writer settings are valid")
    }

    fn from_builder(builder: WriterBuilder, inner: W) -> io::Result<Self> {
        let invalid = |msg: &str| io::Error::new(io::ErrorKind::InvalidInput, msg.to_owned());
        let mode = match (builder.reference_mode, &builder.reference) {
            (Some(ReferenceMode::None), _) | (None, None) => ReferenceMode::None,
            (mode, Some(_)) => mode.unwrap_or_default(),
            (Some(ReferenceMode::External), None) => {
                return Err(invalid("external references need a reference source"));
            },
            (Some(ReferenceMode::Embedded), None) => {
                return Err(invalid("embedded references need a reference source"));
            },
        };
        let candidates = builder
            .encoders
            .unwrap_or_else(|| default_encoders(builder.version));
        if builder.version == Version::V3_0 && candidates.iter().any(|e| !e.is_cram_3_0()) {
            return Err(invalid("CRAM 3.0 files cannot use CRAM 3.1 codecs"));
        }
        Ok(Self {
            inner: Some(inner),
            position: 0,
            header: Header::new(),
            setup: Some(Setup {
                version: builder.version,
                reference: builder.reference,
                mode,
                read_names: builder.read_names,
            }),
            encoder: None,
            chooser: CodecChooser {
                candidates,
                learned: HashMap::new(),
            },
            records_per_slice: builder.records_per_slice,
            bases_per_slice: builder.bases_per_slice,
            slices_per_container: builder.slices_per_container,
            slices: Vec::new(),
            current: PendingSlice::default(),
            record_counter: 0,
            index: Vec::new(),
        })
    }

    /// Writes the file definition and the SAM header container.
    ///
    /// Call this once, before writing records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the header has already been written or is too
    /// large, and any write error.
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        let setup = self.setup.take().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "the CRAM header has already been written",
            )
        })?;
        self.header = header.clone();
        self.encoder = Some(ContainerEncoder::new(
            header,
            setup.reference,
            setup.mode,
            setup.read_names,
        ));
        self.write_file_header(setup.version)
    }

    /// Returns the SAM header written by [`Writer::write_header`] (empty before).
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Returns a reference to the inner writer.
    ///
    /// # Panics
    ///
    /// Panics if called after the writer has been finished, which only happens while it is
    /// dropped.
    pub fn get_ref(&self) -> &W {
        self.inner.as_ref().expect("CRAM writer used after finish")
    }

    /// Returns a mutable reference to the inner writer. Writing to it directly corrupts the
    /// file.
    pub fn get_mut(&mut self) -> &mut W {
        self.inner.as_mut().expect("CRAM writer used after finish")
    }

    /// Returns the encoder, or an error if the header has not been written.
    fn encoder(&mut self) -> io::Result<&mut ContainerEncoder> {
        self.encoder.as_mut().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "the CRAM header has not been written (call Writer::write_header first)",
            )
        })
    }

    /// Returns the number of bytes written so far.
    pub fn position(&self) -> u64 {
        self.position
    }

    fn write_bytes(&mut self, bytes: &[u8]) -> io::Result<()> {
        self.inner
            .as_mut()
            .expect("CRAM writer used after finish")
            .write_all(bytes)?;
        self.position += bytes.len() as u64;
        Ok(())
    }

    fn write_file_header(&mut self, version: Version) -> io::Result<()> {
        let mut out = b"CRAM".to_vec();
        out.push(3);
        out.push(match version {
            Version::V3_0 => 0,
            Version::V3_1 => 1,
        });
        out.extend_from_slice(&[0; 20]);

        let text = self.header.to_sam_text();
        let len = i32::try_from(text.len())
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "SAM header too large"))?;
        let mut data = len.to_le_bytes().to_vec();
        data.extend_from_slice(&text);
        let mut block = Vec::new();
        write_block(
            &mut block,
            Encoder::Raw,
            ContentType::FileHeader,
            0,
            data.len(),
            &data,
        )?;
        let header = ContainerHeaderFields {
            reference_id: 0,
            alignment_start: 0,
            alignment_span: 0,
            record_count: 0,
            record_counter: 0,
            base_count: 0,
            block_count: 1,
            landmarks: Vec::new(),
        };
        header.write(&mut out, block.len())?;
        out.extend_from_slice(&block);
        self.write_bytes(&out)
    }

    /// Buffers a record for writing.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the header has not been written, for a
    /// reference id outside the header, a sequence whose length differs from the CIGAR, or
    /// quality scores whose length differs from the sequence; such errors may also surface on a
    /// later call, when the container holding the record is encoded. Returns
    /// [`io::ErrorKind::NotFound`] if a needed reference sequence is missing from the reference
    /// source, and any write error.
    pub fn write_record(&mut self, record: &Record) -> io::Result<()> {
        self.push(record.clone())
    }

    /// Buffers a BAM record for writing; see [`Writer::write_record`].
    ///
    /// # Errors
    ///
    /// As for [`Writer::write_record`], and [`io::ErrorKind::InvalidData`] for a malformed
    /// record.
    pub fn write_bam_record(&mut self, record: bam::RecordRef<'_>) -> io::Result<()> {
        self.push(Record::from_bam_record(record)?)
    }

    /// Buffers a SAM record for writing, resolving reference names with the writer's header;
    /// see [`Writer::write_record`].
    ///
    /// # Errors
    ///
    /// As for [`Writer::write_record`], and [`io::ErrorKind::InvalidInput`] for a reference
    /// name that is not in the header.
    pub fn write_sam_record(&mut self, record: &sam::Record) -> io::Result<()> {
        let record = Record::from_sam_record(record, &self.header)?;
        self.push(record)
    }

    fn push(&mut self, record: Record) -> io::Result<()> {
        let multi_reference = self.encoder()?.allows_multi_reference_slices();
        if let Some(id) = record.reference_id
            && id >= self.header.references().len()
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("reference id {id} is not in the header"),
            ));
        }
        let key = record.reference_id;
        let cur = &mut self.current;
        if !cur.records.is_empty() {
            let full =
                cur.records.len() >= self.records_per_slice || cur.bases >= self.bases_per_slice;
            let other_reference = !cur.multi && cur.key != key;
            // A slice whose reference changes early holds records of several references,
            // which suits unsorted input; sorted input gets one slice per reference.
            let mixable = multi_reference && cur.records.len() < self.records_per_slice / 4;
            if full || (other_reference && !mixable) {
                self.close_slice()?;
            } else if other_reference {
                self.current.multi = true;
            }
        }
        let cur = &mut self.current;
        if cur.records.is_empty() {
            cur.key = key;
        }
        cur.bases += record.sequence.len();
        cur.records.push(record);
        Ok(())
    }

    fn close_slice(&mut self) -> io::Result<()> {
        let slice = std::mem::take(&mut self.current);
        if !slice.records.is_empty() {
            self.slices.push(slice);
        }
        if self.slices.len() >= self.slices_per_container {
            self.flush_container()?;
        }
        Ok(())
    }

    /// Encodes and writes the buffered slices as one container.
    fn flush_container(&mut self) -> io::Result<()> {
        if self.slices.is_empty() {
            return Ok(());
        }
        let slices = std::mem::take(&mut self.slices);
        let groups: Vec<(&[Record], bool)> = slices
            .iter()
            .map(|s| (s.records.as_slice(), s.multi))
            .collect();
        let encoded = self
            .encoder
            .as_mut()
            .expect("records are buffered only after the header is written")
            .encode(&groups, self.record_counter, &mut self.chooser)?;

        // Payload: compression header block, then the blocks of each slice.
        let mut payload = Vec::new();
        write_block(
            &mut payload,
            Encoder::Raw,
            ContentType::CompressionHeader,
            0,
            encoded.compression_header.len(),
            &encoded.compression_header,
        )?;
        let mut landmarks = Vec::with_capacity(encoded.slices.len());
        let mut block_count = 1;
        let mut slice_sizes = Vec::with_capacity(encoded.slices.len());
        for slice in &encoded.slices {
            landmarks.push(payload.len());
            let start = payload.len();
            block_count += write_slice(&mut payload, slice)?;
            slice_sizes.push(payload.len() - start);
        }

        let (reference_id, alignment_start, alignment_span) = container_span(&encoded.slices)?;
        let record_count: usize = encoded.slices.iter().map(|s| s.record_count).sum();
        let base_count: i64 = encoded.slices.iter().map(|s| s.base_count).sum();
        let header = ContainerHeaderFields {
            reference_id,
            alignment_start,
            alignment_span,
            record_count,
            record_counter: self.record_counter,
            base_count,
            block_count,
            landmarks: landmarks.clone(),
        };
        let mut out = Vec::with_capacity(payload.len() + 64);
        header.write(&mut out, payload.len())?;
        out.extend_from_slice(&payload);

        let container_offset = self.position;
        for ((slice, &landmark), &size) in encoded.slices.iter().zip(&landmarks).zip(&slice_sizes) {
            for span in &slice.index_spans {
                self.index.push(crai::Record {
                    reference_id: span.reference_id,
                    alignment_start: span.alignment_start,
                    alignment_span: span.alignment_span,
                    container_offset,
                    slice_offset: landmark as u64,
                    slice_size: size as u64,
                });
            }
        }
        self.write_bytes(&out)?;
        self.record_counter += record_count as i64;
        Ok(())
    }

    fn finish_in_place(&mut self) -> io::Result<()> {
        self.encoder()?;
        self.close_slice()?;
        self.flush_container()?;
        self.write_bytes(&EOF_CONTAINER)?;
        self.inner
            .as_mut()
            .expect("CRAM writer used after finish")
            .flush()
    }

    /// Writes the buffered records and the end-of-file container, flushes, and returns the
    /// inner writer.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the header has not been written, and the errors
    /// listed for [`Writer::write_record`].
    pub fn finish(self) -> io::Result<W> {
        self.finish_with_index().map(|(inner, _)| inner)
    }

    /// Writes the buffered records and the end-of-file container, and returns the inner writer
    /// and the CRAI index of the file.
    ///
    /// The index has one line per slice, and one per reference for slices that hold records of
    /// several references, as htslib writes them; see [`crai::Index::write`] to store it.
    ///
    /// # Errors
    ///
    /// As for [`Writer::finish`].
    pub fn finish_with_index(mut self) -> io::Result<(W, crai::Index)> {
        self.finish_in_place()?;
        let index = crai::Index::from_records(std::mem::take(&mut self.index));
        let inner = self.inner.take().expect("CRAM writer used after finish");
        Ok((inner, index))
    }
}

impl<W: Write> Drop for Writer<W> {
    fn drop(&mut self) {
        if self.inner.is_some() {
            let _ = self.finish_in_place();
        }
    }
}
