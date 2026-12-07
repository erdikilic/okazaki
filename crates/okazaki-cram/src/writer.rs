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

pub(crate) mod blocks;
mod builder;
pub(crate) mod records;

use std::collections::HashMap;
use std::fmt;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::sync::Arc;

use okazaki_bam as bam;
use okazaki_sam as sam;
use okazaki_sam::Header;

use self::blocks::{CodecChooser, EOF_CONTAINER, encode_file_header, serialize_container};
pub use self::builder::WriterBuilder;
use self::builder::default_encoders;
use self::records::ContainerEncoder;
use crate::crai;
use crate::record::Record;
use crate::reference::ReferenceSource;
use crate::slice::ReferenceAccess;

/// CRAM format version written.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Version {
    /// CRAM 3.0: gzip, bzip2, xz and rANS 4x8 block codecs.
    #[default]
    V3_0,
    /// CRAM 3.1: adds rANS Nx16, adaptive arithmetic coding, fqzcomp, and name tokenisation.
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
pub(crate) struct PendingSlice {
    pub(crate) records: Vec<Record>,
    pub(crate) bases: usize,
    pub(crate) key: SliceKey,
    pub(crate) multi: bool,
}

/// Buffers records into slices and yields complete container slice batches.
#[derive(Debug)]
pub(crate) struct SliceAccumulator {
    records_per_slice: usize,
    bases_per_slice: usize,
    slices_per_container: usize,
    slices: Vec<PendingSlice>,
    current: PendingSlice,
}

impl SliceAccumulator {
    pub(crate) fn new(
        records_per_slice: usize,
        bases_per_slice: usize,
        slices_per_container: usize,
    ) -> Self {
        Self {
            records_per_slice,
            bases_per_slice,
            slices_per_container,
            slices: Vec::new(),
            current: PendingSlice::default(),
        }
    }

    pub(crate) fn buffered_records(&self) -> usize {
        self.current.records.len()
    }

    /// Buffers `record` and returns a full container's slices when ready to flush.
    pub(crate) fn push(
        &mut self,
        record: Record,
        multi_reference: bool,
    ) -> Option<Vec<PendingSlice>> {
        let key = record.reference_id;
        let mut ready = None;
        if !self.current.records.is_empty() {
            let full = self.current.records.len() >= self.records_per_slice
                || self.current.bases >= self.bases_per_slice;
            let other_reference = !self.current.multi && self.current.key != key;
            // A slice whose reference changes early holds records of several references,
            // which suits unsorted input; sorted input gets one slice per reference.
            let mixable =
                multi_reference && self.current.records.len() < self.records_per_slice / 4;
            if full || (other_reference && !mixable) {
                ready = self.close_slice();
            } else if other_reference {
                self.current.multi = true;
            }
        }
        if self.current.records.is_empty() {
            self.current.key = key;
        }
        self.current.bases += record.sequence.len();
        self.current.records.push(record);
        ready
    }

    fn close_slice(&mut self) -> Option<Vec<PendingSlice>> {
        let slice = std::mem::take(&mut self.current);
        if !slice.records.is_empty() {
            self.slices.push(slice);
        }
        if self.slices.len() >= self.slices_per_container {
            Some(std::mem::take(&mut self.slices))
        } else {
            None
        }
    }

    /// Flushes any remaining buffered records and slices as a final container batch.
    pub(crate) fn finish(&mut self) -> Option<Vec<PendingSlice>> {
        let slice = std::mem::take(&mut self.current);
        if !slice.records.is_empty() {
            self.slices.push(slice);
        }
        if self.slices.is_empty() {
            None
        } else {
            Some(std::mem::take(&mut self.slices))
        }
    }
}

/// Settings of a [`Writer`] that take effect when the header is written.
struct Setup {
    version: Version,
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
    reference: Option<Box<dyn ReferenceSource>>,
    /// Record encoder, created by [`Writer::write_header`].
    encoder: Option<ContainerEncoder>,
    chooser: CodecChooser,
    accumulator: SliceAccumulator,
    record_counter: i64,
    index: Vec<crai::Record>,
}

impl<W: Write> fmt::Debug for Writer<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Writer")
            .field("position", &self.position)
            .field("records_written", &self.record_counter)
            .field("buffered_records", &self.accumulator.buffered_records())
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
        let reference: Option<Box<dyn ReferenceSource>> =
            match (builder.shared_reference, builder.reference) {
                (Some(shared), _) => Some(Box::new(shared)),
                (None, reference) => reference,
            };
        let mode = match (builder.reference_mode, &reference) {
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
                mode,
                read_names: builder.read_names,
            }),
            reference: if mode == ReferenceMode::None {
                None
            } else {
                reference
            },
            encoder: None,
            chooser: CodecChooser {
                candidates,
                learned: HashMap::new(),
            },
            accumulator: SliceAccumulator::new(
                builder.records_per_slice,
                builder.bases_per_slice,
                builder.slices_per_container,
            ),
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
            Arc::new(header.clone()),
            setup.mode,
            setup.read_names,
        ));
        let out = encode_file_header(setup.version, &self.header)?;
        self.write_bytes(&out)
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
        if let Some(slices) = self.accumulator.push(record, multi_reference) {
            self.write_container(slices)?;
        }
        Ok(())
    }

    /// Encodes and writes `slices` as one container.
    fn write_container(&mut self, slices: Vec<PendingSlice>) -> io::Result<()> {
        let groups: Vec<(&[Record], bool)> = slices
            .iter()
            .map(|s| (s.records.as_slice(), s.multi))
            .collect();
        let reference = self.reference.as_deref_mut().map(ReferenceAccess::Mutable);
        let encoded = self
            .encoder
            .as_ref()
            .expect("records are buffered only after the header is written")
            .encode(reference, &groups, self.record_counter, &mut self.chooser)?;
        let serialized = serialize_container(encoded, self.record_counter)?;

        let container_offset = self.position;
        for slice in serialized.slices {
            for span in slice.spans {
                self.index.push(crai::Record {
                    reference_id: span.reference_id,
                    alignment_start: span.alignment_start,
                    alignment_span: span.alignment_span,
                    container_offset,
                    slice_offset: slice.landmark,
                    slice_size: slice.size,
                });
            }
        }
        self.write_bytes(&serialized.bytes)?;
        self.record_counter += serialized.record_count as i64;
        Ok(())
    }

    fn finish_in_place(&mut self) -> io::Result<()> {
        self.encoder()?;
        if let Some(slices) = self.accumulator.finish() {
            self.write_container(slices)?;
        }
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
