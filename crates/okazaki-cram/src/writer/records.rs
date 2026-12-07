//! Encoding of records into slices and of the compression header.

use std::collections::{BTreeMap, HashMap};
use std::io;
use std::sync::Arc;

#[cfg(feature = "rayon")]
use okazaki_sam::{AuxValueBuf, CigarKind, Header, Tag};

use super::blocks::BlockHint;
use super::{CodecChooser, ReferenceMode};
use crate::codecs::Encoder;
use crate::compression_header::{DataSeries, SubstitutionMatrix, TagKey};
use crate::container::ContentType;
use crate::num::write_itf8;
use crate::record::Record;
use crate::slice::ReferenceAccess;

mod compression;
mod mates;
mod slice;

use compression::{TagDictionary, inspect_tag_value};
use slice::{finish_slice_header, layout};

const CF_QUALITY_AS_ARRAY: i32 = 0x1;
const CF_DETACHED: i32 = 0x2;
const CF_MATE_DOWNSTREAM: i32 = 0x4;
const CF_NO_SEQUENCE: i32 = 0x8;

const MF_MATE_REVERSE: i32 = 0x1;
const MF_MATE_UNMAPPED: i32 = 0x2;

/// Content ids: data series `s` uses `s as i32 + 1`; the lengths of the `BB` and `QQ` byte
/// arrays and the embedded reference have their own blocks. Tag values use the tag key id,
/// which is at least `0x20_2020` and so never collides with these.
const SERIES_IDS: i32 = DataSeries::QualityScore as i32 + 2;
const BASES_LEN_ID: i32 = SERIES_IDS;
const SCORES_LEN_ID: i32 = SERIES_IDS + 1;
const EMBEDDED_REFERENCE_ID: i32 = SERIES_IDS + 2;
const STREAM_COUNT: usize = SCORES_LEN_ID as usize + 1;

fn series_id(s: DataSeries) -> i32 {
    s as i32 + 1
}

/// Byte streams of one slice, before compression.
struct Streams {
    series: Vec<Vec<u8>>,
    tags: BTreeMap<i32, Vec<u8>>,
    /// Per-record byte lengths appended to the `QualityScore` stream, for `fqzcomp`.
    qs_lengths: Vec<usize>,
}

impl Streams {
    fn new() -> Self {
        Self {
            series: vec![Vec::new(); STREAM_COUNT],
            tags: BTreeMap::new(),
            qs_lengths: Vec::new(),
        }
    }

    #[inline]
    fn int(&mut self, s: DataSeries, v: i32) {
        write_itf8(&mut self.series[series_id(s) as usize], v);
    }

    #[inline]
    fn byte(&mut self, s: DataSeries, b: u8) {
        self.series[series_id(s) as usize].push(b);
    }

    #[inline]
    fn bytes(&mut self, s: DataSeries, b: &[u8]) {
        self.series[series_id(s) as usize].extend_from_slice(b);
    }

    fn terminated(&mut self, s: DataSeries, b: &[u8]) {
        let dst = &mut self.series[series_id(s) as usize];
        dst.extend_from_slice(b);
        dst.push(0);
    }

    fn prefixed(&mut self, s: DataSeries, len_id: i32, b: &[u8]) -> io::Result<()> {
        write_itf8(
            &mut self.series[len_id as usize],
            checked_i32(b.len(), "byte array length")?,
        );
        self.bytes(s, b);
        Ok(())
    }
}

/// A slice ready to be written.
#[derive(Debug)]
pub(super) struct EncodedSlice {
    pub(super) reference_id: i32,
    pub(super) alignment_start: i32,
    pub(super) alignment_span: i32,
    pub(super) record_count: usize,
    pub(super) base_count: i64,
    /// Decompressed slice header block.
    pub(super) header: Vec<u8>,
    /// Core and external data blocks.
    pub(super) blocks: Vec<EncodedBlock>,
    /// CRAI lines of the slice.
    pub(super) index_spans: Vec<IndexSpan>,
}

/// A compressed block.
#[derive(Debug)]
pub(super) struct EncodedBlock {
    pub(super) encoder: Encoder,
    pub(super) content_type: ContentType,
    pub(super) content_id: i32,
    pub(super) raw_size: usize,
    pub(super) data: Vec<u8>,
}

/// Reference range covered by a slice on one reference, for the index.
#[derive(Debug)]
pub(crate) struct IndexSpan {
    pub(crate) reference_id: i32,
    pub(crate) alignment_start: i64,
    pub(crate) alignment_span: i64,
}

/// A container ready to be written.
#[derive(Debug)]
pub(crate) struct EncodedContainer {
    /// Decompressed compression header block.
    pub(super) compression_header: Vec<u8>,
    pub(super) slices: Vec<EncodedSlice>,
}

/// How a record refers to its mate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MateLink {
    /// Mate fields stored with the record.
    Detached,
    /// No mate fields: an unpaired record without mate information.
    None,
    /// The mate is the record this many records further on in the slice.
    Downstream(usize),
    /// The record is the second of an attached pair.
    Upstream,
}

/// Reference bases of a slice: one window per reference id, starting at a 1-based position.
#[derive(Debug, Default)]
struct Windows {
    windows: HashMap<usize, (i64, Vec<u8>)>,
}

impl Windows {
    /// Resolves the reference window `(start_1based, bases)` for `reference_id`.
    #[inline]
    fn window_for(&self, reference_id: Option<usize>) -> Option<(i64, &[u8])> {
        let (start, bases) = self.windows.get(&reference_id?)?;
        Some((*start, bases.as_slice()))
    }
}

/// Encodes containers; holds immutable settings shared across containers.
pub(crate) struct ContainerEncoder {
    header: Arc<Header>,
    read_groups: HashMap<Vec<u8>, i32>,
    mode: ReferenceMode,
    read_names: bool,
    matrix: SubstitutionMatrix,
}

impl std::fmt::Debug for ContainerEncoder {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ContainerEncoder")
            .field("mode", &self.mode)
            .field("read_names", &self.read_names)
            .finish_non_exhaustive()
    }
}

/// Per-record values derived before encoding.
#[derive(Debug, Clone, Copy)]
struct Prepared {
    read_length: usize,
    /// Reference positions covered, as the decoder computes them from the read features.
    span: i64,
    /// Read group index, when an `RG` field is stored as the read group.
    read_group: i32,
    tag_set: usize,
}

fn invalid_input(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, msg)
}

fn checked_i32<T: TryInto<i32>>(value: T, what: &str) -> io::Result<i32> {
    value
        .try_into()
        .map_err(|_| invalid_input(format!("{what} exceeds CRAM 32-bit signed range")))
}

/// Query length and reference length of a CIGAR.
fn cigar_lengths(record: &Record) -> (usize, i64) {
    let (mut query, mut reference) = (0usize, 0i64);
    for op in &record.cigar {
        let n = op.len() as usize;
        match op.kind() {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                query += n;
                reference += n as i64;
            },
            CigarKind::Insertion | CigarKind::SoftClip => query += n,
            CigarKind::Deletion | CigarKind::Skip => reference += n as i64,
            CigarKind::HardClip | CigarKind::Pad => {},
        }
    }
    (query, reference)
}

/// Mapped records have read features; unmapped records store their bases directly.
fn is_mapped(record: &Record) -> bool {
    !record.flags.is_unmapped()
}

/// Uncompressed per-slice streams and container metadata ready for block compression.
struct EncodedStreams {
    slices: Vec<EncodedSlice>,
    raw: Vec<Streams>,
    block_ids: Vec<i32>,
    compression_header: Vec<u8>,
}

/// One external block compression job for parallel container encoding.
#[cfg(feature = "rayon")]
struct BlockTask {
    slice_idx: usize,
    block_idx: usize,
    id: i32,
    data: Vec<u8>,
    qs_lengths: Vec<usize>,
}

impl ContainerEncoder {
    pub(crate) fn new(header: Arc<Header>, mode: ReferenceMode, read_names: bool) -> Self {
        let read_groups = header
            .read_groups()
            .enumerate()
            .filter_map(|(i, rg)| Some((rg.get(b"ID")?.to_vec(), i as i32)))
            .collect();
        Self {
            header,
            read_groups,
            mode,
            read_names,
            matrix: SubstitutionMatrix::default(),
        }
    }

    /// Slices with an embedded reference hold one reference only.
    pub(crate) fn allows_multi_reference_slices(&self) -> bool {
        self.mode != ReferenceMode::Embedded
    }

    fn prepare(
        &self,
        record: &Record,
        tags: &mut TagDictionary,
        keys: &mut Vec<TagKey>,
    ) -> io::Result<Prepared> {
        if memchr::memchr(0, &record.name).is_some() {
            return Err(invalid_input(
                "record name contains an embedded NUL byte".to_owned(),
            ));
        }
        if memchr::memchr(0, &record.sequence).is_some() {
            return Err(invalid_input(format!(
                "record {}: sequence contains an embedded NUL byte",
                String::from_utf8_lossy(&record.name)
            )));
        }
        let (query, reference) = cigar_lengths(record);
        let seq = record.sequence.len();
        let mapped = is_mapped(record);
        if mapped && seq > 0 && !record.cigar.is_empty() && query != seq {
            return Err(invalid_input(format!(
                "record {}: sequence length {seq} differs from the CIGAR query length {query}",
                String::from_utf8_lossy(&record.name)
            )));
        }
        if seq > 0 && !record.quality_scores.is_empty() && record.quality_scores.len() != seq {
            return Err(invalid_input(format!(
                "record {}: {} quality scores for {seq} bases",
                String::from_utf8_lossy(&record.name),
                record.quality_scores.len()
            )));
        }
        let read_length = if !mapped || seq > 0 { seq } else { query };
        let span = if mapped && !record.cigar.is_empty() {
            reference
        } else {
            read_length as i64
        };

        let rg = Tag::from(*b"RG");
        let mut aux = record.aux.as_slice();
        let mut read_group = -1;
        if let Some(((tag, AuxValueBuf::String(id)), rest)) = aux.split_last()
            && *tag == rg
            && !rest.iter().any(|(t, _)| *t == rg)
            && let Some(&i) = self.read_groups.get(id)
        {
            read_group = i;
            aux = rest;
        }
        keys.clear();
        keys.reserve(aux.len());
        for (tag, value) in aux {
            let (key, layout) = inspect_tag_value(*tag, value)?;
            tags.observe_layout(key, layout);
            keys.push(key);
        }
        Ok(Prepared {
            read_length,
            span,
            read_group,
            tag_set: tags.set_id(keys),
        })
    }

    /// Fetches the reference bases needed by the mapped records of a slice.
    fn fetch_windows(
        &self,
        reference: &mut Option<ReferenceAccess<'_>>,
        records: &[Record],
        prepared: &[Prepared],
    ) -> io::Result<Windows> {
        let mut windows = Windows::default();
        if self.mode == ReferenceMode::None {
            return Ok(windows);
        }
        let Some(source) = reference.as_mut() else {
            return Ok(windows);
        };
        let mut ranges: BTreeMap<usize, (i64, i64)> = BTreeMap::new();
        for (r, p) in records.iter().zip(prepared) {
            let (Some(id), Some(start)) = (r.reference_id, r.alignment_start) else {
                continue;
            };
            if start == 0 {
                continue;
            }
            let start = i64::from(start);
            let end = start + p.span.max(1) - 1;
            let e = ranges.entry(id).or_insert((start, end));
            e.0 = e.0.min(start);
            e.1 = e.1.max(end);
        }
        for (id, (start, end)) in ranges {
            let mut bases = Vec::new();
            source.fetch_with_header(
                &self.header,
                id,
                (start - 1) as u64,
                end as u64,
                &mut bases,
            )?;
            bases.make_ascii_uppercase();
            windows.windows.insert(id, (start, bases));
        }
        Ok(windows)
    }

    /// Encodes the records of each slice into raw byte streams and resolves container-wide block
    /// ids and the compression header.
    fn encode_streams(
        &self,
        reference: &mut Option<ReferenceAccess<'_>>,
        slices: &[(&[Record], bool)],
        record_counter: i64,
    ) -> io::Result<EncodedStreams> {
        let mut tags = TagDictionary::default();
        let mut keys = Vec::new();
        let mut prepared = Vec::with_capacity(slices.len());
        for (records, _) in slices {
            let p = records
                .iter()
                .map(|r| self.prepare(r, &mut tags, &mut keys))
                .collect::<io::Result<Vec<_>>>()?;
            prepared.push(p);
        }
        let mut buf = Vec::new();

        // Alignment starts are stored as deltas when no delta within a slice is negative.
        let deltas = slices.iter().zip(&prepared).all(|((records, multi), p)| {
            let start = layout(records, *multi, p).alignment_start;
            i64::from(records[0].alignment_start.unwrap_or(0)) >= start
                && records
                    .windows(2)
                    .all(|w| w[0].alignment_start.unwrap_or(0) <= w[1].alignment_start.unwrap_or(0))
        });

        let mut encoded = Vec::with_capacity(slices.len());
        let mut raw = Vec::with_capacity(slices.len());
        let mut counter = record_counter;
        for ((records, multi), p) in slices.iter().zip(&prepared) {
            let (slice, streams) = self.encode_slice(
                reference, records, *multi, p, &tags, deltas, counter, &mut buf,
            )?;
            counter += records.len() as i64;
            encoded.push(slice);
            raw.push(streams);
        }

        // Every slice has a block for each content id that the container's encodings name.
        let mut used = [false; STREAM_COUNT];
        let mut tag_ids: Vec<i32> = Vec::new();
        for streams in &raw {
            for (u, s) in used.iter_mut().zip(&streams.series) {
                *u |= !s.is_empty();
            }
            for &id in streams.tags.keys() {
                if !tag_ids.contains(&id) {
                    tag_ids.push(id);
                }
            }
        }
        let series: Vec<DataSeries> = DataSeries::ALL
            .into_iter()
            .filter(|&s| {
                used[series_id(s) as usize]
                    || (s == DataSeries::Bases && used[BASES_LEN_ID as usize])
                    || (s == DataSeries::Scores && used[SCORES_LEN_ID as usize])
            })
            .collect();
        let mut block_ids: Vec<i32> = Vec::new();
        for &s in &series {
            block_ids.push(series_id(s));
            match s {
                DataSeries::Bases => block_ids.push(BASES_LEN_ID),
                DataSeries::Scores => block_ids.push(SCORES_LEN_ID),
                _ => {},
            }
        }
        tag_ids.sort_unstable();
        block_ids.extend_from_slice(&tag_ids);
        let compression_header = self.compression_header(&series, &tags, &tag_ids, deltas)?;
        Ok(EncodedStreams {
            slices: encoded,
            raw,
            block_ids,
            compression_header,
        })
    }

    /// Encodes the slices of one container sequentially.
    pub(crate) fn encode(
        &self,
        mut reference: Option<ReferenceAccess<'_>>,
        slices: &[(&[Record], bool)],
        record_counter: i64,
        chooser: &mut CodecChooser,
    ) -> io::Result<EncodedContainer> {
        let EncodedStreams {
            slices: mut encoded,
            raw,
            block_ids,
            compression_header,
        } = self.encode_streams(&mut reference, slices, record_counter)?;

        let rn_id = series_id(DataSeries::ReadName);
        let qs_id = series_id(DataSeries::QualityScore);
        for (slice, mut streams) in encoded.iter_mut().zip(raw) {
            let mut blocks = vec![EncodedBlock {
                encoder: Encoder::Raw,
                content_type: ContentType::CoreData,
                content_id: 0,
                raw_size: 0,
                data: Vec::new(),
            }];
            for &id in &block_ids {
                let data = if id < STREAM_COUNT as i32 {
                    std::mem::take(&mut streams.series[id as usize])
                } else {
                    streams.tags.remove(&id).unwrap_or_default()
                };
                let hint = if id == rn_id {
                    BlockHint::ReadNames
                } else if id == qs_id {
                    BlockHint::QualityScores(&streams.qs_lengths)
                } else {
                    BlockHint::Generic
                };
                let (encoder, packed) = chooser.compress(id, hint, &data)?;
                blocks.push(EncodedBlock {
                    encoder,
                    content_type: ContentType::ExternalData,
                    content_id: id,
                    raw_size: data.len(),
                    data: packed,
                });
            }
            if let Some(reference) = slice.blocks.pop() {
                blocks.push(reference);
            }
            slice.blocks = blocks;
            finish_slice_header(slice)?;
        }

        Ok(EncodedContainer {
            compression_header,
            slices: encoded,
        })
    }

    /// Encodes the slices of one container, compressing external blocks in parallel on the
    /// current Rayon thread pool.
    ///
    /// A block uses the codec `learned` holds for its content ID; a block without one, or smaller
    /// than the trial threshold, tries every candidate. Also returns, in block order, the codec
    /// chosen by each non-empty block that tried every candidate.
    #[cfg(feature = "rayon")]
    pub(crate) fn encode_parallel(
        &self,
        mut reference: Option<ReferenceAccess<'_>>,
        slices: &[(&[Record], bool)],
        record_counter: i64,
        candidates: &[Encoder],
        learned: &HashMap<i32, Encoder>,
    ) -> io::Result<(EncodedContainer, Vec<(i32, Encoder)>)> {
        use rayon::prelude::*;

        let EncodedStreams {
            slices: mut encoded,
            raw,
            block_ids,
            compression_header,
        } = self.encode_streams(&mut reference, slices, record_counter)?;

        let rn_id = series_id(DataSeries::ReadName);
        let qs_id = series_id(DataSeries::QualityScore);
        let mut tasks: Vec<BlockTask> = Vec::with_capacity(raw.len() * block_ids.len());
        for (slice_idx, mut streams) in raw.into_iter().enumerate() {
            let mut qs_lengths = std::mem::take(&mut streams.qs_lengths);
            for (block_idx, &id) in block_ids.iter().enumerate() {
                let data = if id < STREAM_COUNT as i32 {
                    std::mem::take(&mut streams.series[id as usize])
                } else {
                    streams.tags.remove(&id).unwrap_or_default()
                };
                let lengths = if id == qs_id {
                    std::mem::take(&mut qs_lengths)
                } else {
                    Vec::new()
                };
                tasks.push(BlockTask {
                    slice_idx,
                    block_idx,
                    id,
                    data,
                    qs_lengths: lengths,
                });
            }
        }

        let compressed: Vec<(usize, usize, i32, bool, EncodedBlock)> = tasks
            .into_par_iter()
            .map(|task| {
                let learned = learned.get(&task.id).map(|&encoder| (encoder, 0));
                let hint = if task.id == rn_id {
                    BlockHint::ReadNames
                } else if task.id == qs_id {
                    BlockHint::QualityScores(&task.qs_lengths)
                } else {
                    BlockHint::Generic
                };
                let (encoder, packed, retried) =
                    CodecChooser::compress_with_candidates(candidates, learned, hint, &task.data)?;
                let block = EncodedBlock {
                    encoder,
                    content_type: ContentType::ExternalData,
                    content_id: task.id,
                    raw_size: task.data.len(),
                    data: packed,
                };
                Ok((task.slice_idx, task.block_idx, task.id, retried, block))
            })
            .collect::<io::Result<Vec<_>>>()?;

        let mut per_slice: Vec<Vec<Option<EncodedBlock>>> = (0..encoded.len())
            .map(|_| (0..block_ids.len()).map(|_| None).collect())
            .collect();
        let mut updates = Vec::new();
        for (slice_idx, block_idx, id, retried, block) in compressed {
            if block.raw_size > 0 && retried {
                updates.push((id, block.encoder));
            }
            per_slice[slice_idx][block_idx] = Some(block);
        }

        for (slice, slice_blocks) in encoded.iter_mut().zip(per_slice) {
            let mut blocks = Vec::with_capacity(slice_blocks.len() + 2);
            blocks.push(EncodedBlock {
                encoder: Encoder::Raw,
                content_type: ContentType::CoreData,
                content_id: 0,
                raw_size: 0,
                data: Vec::new(),
            });
            for block in slice_blocks {
                blocks.push(block.expect("every external block was compressed"));
            }
            if let Some(reference_block) = slice.blocks.pop() {
                blocks.push(reference_block);
            }
            slice.blocks = blocks;
            finish_slice_header(slice)?;
        }

        Ok((
            EncodedContainer {
                compression_header,
                slices: encoded,
            },
            updates,
        ))
    }
}
