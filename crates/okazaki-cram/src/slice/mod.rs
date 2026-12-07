//! Slices: record decoding, sequence reconstruction and mate resolution.

use std::collections::HashMap;
use std::io;

use md5::Digest;
use okazaki_sam::{Flags, Header};

use crate::compression_header::{CompressionHeader, DataSeries};
use crate::container::{Block, ContentType};
use crate::num::{eof, invalid_data, read_itf8, read_itf8_usize, read_ltf8, split_off};
use crate::record::Record;
#[cfg(feature = "rayon")]
use crate::reference::SyncReferenceSource;
use crate::reference::{ReferenceSource, segment_md5};

mod codec;
mod mates;
mod md_nm;
mod reconstruct;
mod record_decoder;

use codec::{
    BitReader, Codec, MAX_SLICE_DECODED_BYTES, MAX_SLICE_FEATURES, MAX_SLICE_RECORDS, Streams,
};
use mates::resolve_mates;
use reconstruct::finish_record;
use record_decoder::RecordDecoder;

/// Header of a slice.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct SliceHeader {
    /// Reference sequence id: `-1` for unmapped records, `-2` for multiple references.
    pub(crate) reference_id: i32,
    /// First reference position (1-based) covered by the records.
    pub(crate) alignment_start: i32,
    /// Number of reference positions covered by the records.
    pub(crate) alignment_span: i32,
    /// Number of records.
    pub(crate) record_count: usize,
    /// 0-based index of the first record in the file.
    pub(crate) record_counter: i64,
    /// Number of blocks following the slice header.
    pub(crate) block_count: usize,
    /// Content ids of those blocks.
    pub(crate) content_ids: Vec<i32>,
    /// Content id of the block holding the embedded reference, if any.
    pub(crate) embedded_reference: Option<i32>,
    /// MD5 of the reference segment, if recorded.
    pub(crate) reference_md5: Option<[u8; 16]>,
    /// Optional tags in BAM auxiliary format.
    pub(crate) tags: Vec<u8>,
}

impl SliceHeader {
    /// Parses a decompressed slice header block.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for malformed content.
    pub(crate) fn parse(mut src: &[u8]) -> io::Result<Self> {
        let src = &mut src;
        let reference_id = read_itf8(src)?;
        let alignment_start = read_itf8(src)?;
        let alignment_span = read_itf8(src)?;
        let record_count = read_itf8_usize(src)?;
        let record_counter = read_ltf8(src)?;
        let block_count = read_itf8_usize(src)?;
        let n = read_itf8_usize(src)?;
        let content_ids = (0..n)
            .map(|_| read_itf8(src))
            .collect::<io::Result<Vec<_>>>()?;
        let embedded = read_itf8(src)?;
        let md5: [u8; 16] = split_off(src, 16)?
            .try_into()
            .map_err(|_| eof("a reference MD5"))?;
        Ok(Self {
            reference_id,
            alignment_start,
            alignment_span,
            record_count,
            record_counter,
            block_count,
            content_ids,
            embedded_reference: (embedded >= 0).then_some(embedded),
            reference_md5: md5.iter().any(|&b| b != 0).then_some(md5),
            tags: src.to_vec(),
        })
    }
}

/// CRAM record flags (`CF`).
const CF_QUALITY_AS_ARRAY: i32 = 0x1;
const CF_DETACHED: i32 = 0x2;
const CF_MATE_DOWNSTREAM: i32 = 0x4;
const CF_NO_SEQUENCE: i32 = 0x8;

/// Quality score of bases without a stored score in reads that store scores for some of their
/// bases, as in htslib and htsjdk.
const DEFAULT_QUALITY: u8 = 30;

/// Longest read accepted; longer lengths indicate corrupt data.
const MAX_READ_LENGTH: usize = 1 << 28;

/// Mate flags (`MF`).
const MF_MATE_REVERSE: i32 = 0x1;
const MF_MATE_UNMAPPED: i32 = 0x2;

/// htslib's `cF:C` tag: bits that stop the decoder from generating MD (`0x1`) and NM (`0x2`).
/// The tag is internal to CRAM and is not part of the decoded record.
const CRAM_TAG_FLAGS: [u8; 2] = *b"cF";
const CF_TAG_NO_MD: u8 = 0x1;
const CF_TAG_NO_NM: u8 = 0x2;

/// Read feature: a difference between the read and the reference at a read position.
#[derive(Debug, Clone, Copy)]
enum Feature {
    /// `B`: a base and its quality.
    ReadBase(u8, u8),
    /// `X`: a substitution code.
    Substitution(u8),
    /// `I`: inserted bases (range into the feature byte arena).
    Insertion(usize, usize),
    /// `D`: deleted reference bases.
    Deletion(u32),
    /// `i`: one inserted base.
    InsertBase(u8),
    /// `Q`: a quality score.
    QualityScore(u8),
    /// `N`: skipped reference bases.
    ReferenceSkip(u32),
    /// `S`: soft-clipped bases (arena range).
    SoftClip(usize, usize),
    /// `P`: padding.
    Padding(u32),
    /// `H`: hard-clipped bases.
    HardClip(u32),
    /// `b`: a stretch of bases (arena range).
    Bases(usize, usize),
    /// `q`: a stretch of quality scores (arena range).
    Scores(usize, usize),
}

/// Slice-wide storage for decoded read features and their byte payloads.
#[derive(Debug, Default)]
struct SliceArena {
    features: Vec<(usize, Feature)>,
    bytes: Vec<u8>,
}

/// Fields of a record that are needed after decoding to resolve mates and reconstruct bases.
#[derive(Debug, Default)]
struct Pending {
    cram_flags: i32,
    read_length: usize,
    mate_distance: Option<usize>,
    has_name: bool,
    /// Span of this record's read features in [`SliceArena::features`].
    features_start: usize,
    features_len: usize,
    /// Bases of unmapped reads; quality scores stored as an array.
    bases: Vec<u8>,
    scores: Vec<u8>,
    /// Whether the last auxiliary field is the `RG` restored from the read group data series.
    read_group_appended: bool,
    /// Value of the `cF:C` tag, `0` when absent.
    tag_flags: u8,
}

impl Pending {
    #[inline]
    fn features<'a>(&self, arena: &'a SliceArena) -> &'a [(usize, Feature)] {
        &arena.features[self.features_start..self.features_start + self.features_len]
    }

    /// Reference span from the read length and features: deletions and skips add reference
    /// positions, insertions and soft clips remove them.
    fn reference_span(&self, arena: &SliceArena) -> i64 {
        let mut span = self.read_length as i64;
        for &(_, f) in self.features(arena) {
            match f {
                Feature::Insertion(_, n) | Feature::SoftClip(_, n) => {
                    span = span.saturating_sub(n as i64);
                },
                Feature::InsertBase(_) => span = span.saturating_sub(1),
                Feature::Deletion(n) | Feature::ReferenceSkip(n) => {
                    span = span.saturating_add(i64::from(n));
                },
                _ => {},
            }
        }
        span
    }

    fn needs_reference(&self, flags: Flags) -> bool {
        !flags.is_unmapped() && self.cram_flags & CF_NO_SEQUENCE == 0
    }
}

/// Reference bases available to a slice: one window per reference id.
struct ReferenceWindows {
    windows: HashMap<usize, (i64, Vec<u8>)>,
    /// Embedded reference: bases starting at the slice alignment start.
    embedded: Option<(i64, Vec<u8>)>,
}

impl ReferenceWindows {
    /// Resolves the reference window `(start_1based, bases)` for `ref_id`.
    #[inline]
    fn window_for(&self, ref_id: i32) -> Option<(i64, &[u8])> {
        let window = self.embedded.as_ref().or_else(|| {
            let id = usize::try_from(ref_id).ok()?;
            self.windows.get(&id)
        })?;
        Some((window.0, window.1.as_slice()))
    }
}

/// Returns the reference base at 1-based `pos` within a resolved window, or `N` when absent.
#[inline]
fn window_base(window: Option<(i64, &[u8])>, pos: i64) -> u8 {
    window
        .and_then(|(start, bases)| {
            let i = pos
                .checked_sub(start)
                .and_then(|d| usize::try_from(d).ok())?;
            bases.get(i).copied()
        })
        .unwrap_or(b'N')
}

/// Returns the `n` reference bases from 1-based `pos` within a resolved window, if all lie in
/// bounds.
#[inline]
fn window_segment(window: Option<(i64, &[u8])>, pos: i64, n: usize) -> Option<&[u8]> {
    let (start, bases) = window?;
    let i = pos
        .checked_sub(start)
        .and_then(|d| usize::try_from(d).ok())?;
    bases.get(i..i.checked_add(n)?)
}

/// Reference source handle passed into slice decoding and encoding.
pub(crate) enum ReferenceAccess<'a> {
    Mutable(&'a mut (dyn ReferenceSource + 'static)),
    #[cfg(feature = "rayon")]
    Shared(&'a dyn SyncReferenceSource),
}

impl ReferenceAccess<'_> {
    pub(crate) fn fetch_with_header(
        &mut self,
        header: &Header,
        ref_id: usize,
        start: u64,
        end: u64,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        match self {
            Self::Mutable(source) => source.fetch_with_header(header, ref_id, start, end, dst),
            #[cfg(feature = "rayon")]
            Self::Shared(source) => {
                let id = i32::try_from(ref_id).map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "reference id exceeds i32::MAX")
                })?;
                let len = usize::try_from(end.saturating_sub(start)).map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "reference range too large")
                })?;
                let bases = source.fetch(header, id, start, len)?;
                dst.extend_from_slice(&bases);
                Ok(())
            },
        }
    }
}

/// Inputs shared by all slices of a container.
pub(crate) struct SliceContext<'a> {
    pub(crate) header: &'a Header,
    pub(crate) compression: &'a CompressionHeader,
    pub(crate) reference: Option<ReferenceAccess<'a>>,
    pub(crate) name_prefix: &'a [u8],
    /// Whether MD and NM are computed for mapped reads that do not store them.
    pub(crate) generate_md_nm: bool,
}

/// A parsed slice: its header and blocks, not yet decoded.
#[derive(Debug, Clone)]
pub(crate) struct Slice<'a> {
    /// Slice header.
    pub(crate) header: SliceHeader,
    /// Data blocks: one core data block and the external blocks.
    pub(crate) blocks: Vec<Block<'a>>,
}

impl<'a> Slice<'a> {
    /// Parses a slice header block and the blocks that follow it from the front of `src`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for malformed blocks.
    pub(crate) fn parse(src: &mut &'a [u8]) -> io::Result<Self> {
        let block = Block::parse(src)?;
        if block.content_type != ContentType::SliceHeader {
            return Err(invalid_data(format!(
                "expected a slice header block, found content type {:?}",
                block.content_type
            )));
        }
        let header = SliceHeader::parse(&block.decode()?)?;
        let blocks = (0..header.block_count)
            .map(|_| Block::parse(src))
            .collect::<io::Result<Vec<_>>>()?;
        Ok(Self { header, blocks })
    }

    /// Decodes the records of the slice and appends them to `out`.
    pub(crate) fn decode(
        &self,
        ctx: &mut SliceContext<'_>,
        out: &mut Vec<Record>,
    ) -> io::Result<()> {
        let mut core_data = Vec::new();
        let mut external_data = Vec::new();
        let mut ids = HashMap::new();
        for block in &self.blocks {
            match block.content_type {
                ContentType::CoreData => core_data = block.decode()?,
                ContentType::ExternalData => {
                    if ids.contains_key(&block.content_id) {
                        return Err(invalid_data(format!(
                            "duplicate external block content id {} in slice",
                            block.content_id
                        )));
                    }
                    ids.insert(block.content_id, external_data.len());
                    external_data.push((block.content_id, block.decode()?));
                },
                other => {
                    return Err(invalid_data(format!(
                        "unexpected block content type {other:?} in slice"
                    )));
                },
            }
        }

        let missing = external_data.len();
        let ch = ctx.compression;
        let series: Vec<Option<Codec>> = DataSeries::ALL
            .iter()
            .map(|&s| {
                ch.series(s)
                    .map(|e| Codec::new(e, &ids, missing))
                    .transpose()
            })
            .collect::<io::Result<_>>()?;
        let tag_sets = ch
            .preservation
            .tag_sets
            .iter()
            .map(|set| {
                set.iter()
                    .map(|&key| {
                        let codec = match ch.tag_encoding(key) {
                            Some(e) => Codec::new(e, &ids, missing)?,
                            None => Codec::Unsupported(format!(
                                "missing encoding for tag {}:{}",
                                key.tag, key.ty as char
                            )),
                        };
                        Ok((key, codec))
                    })
                    .collect::<io::Result<Vec<_>>>()
            })
            .collect::<io::Result<Vec<_>>>()?;

        if self.header.record_count > MAX_SLICE_RECORDS {
            return Err(invalid_data(format!(
                "slice record count {} exceeds the limit of {MAX_SLICE_RECORDS}",
                self.header.record_count
            )));
        }
        let mut streams = Streams {
            core: BitReader::new(&core_data),
            // Writers omit empty external blocks; encodings that name one read from an empty
            // stream at index `missing`.
            external: external_data
                .iter()
                .map(|(_, d)| d.as_slice())
                .chain([&[][..]])
                .collect(),
            remaining_bytes: MAX_SLICE_DECODED_BYTES,
            remaining_features: MAX_SLICE_FEATURES,
        };
        let record_overhead = size_of::<Record>() + size_of::<Pending>();
        streams.charge_bytes(self.header.record_count.saturating_mul(record_overhead))?;
        let read_groups: Vec<Option<&[u8]>> =
            ctx.header.read_groups().map(|r| r.get(b"ID")).collect();
        let decoder = RecordDecoder {
            series: &series,
            tag_sets: &tag_sets,
            read_groups: &read_groups,
            compression: ch,
            slice: &self.header,
        };

        let first = out.len();
        let capacity = self.header.record_count.min(1 << 16);
        let mut pending = Vec::with_capacity(capacity);
        let mut arena = SliceArena::default();
        let mut tag_buf = Vec::new();
        out.reserve(capacity);
        let mut prev_start = i64::from(self.header.alignment_start);
        for _ in 0..self.header.record_count {
            let mut record = Record::default();
            let p = decoder.decode(
                &mut streams,
                &mut record,
                &mut prev_start,
                &mut arena,
                &mut tag_buf,
            )?;
            out.push(record);
            pending.push(p);
        }
        let records = &mut out[first..];

        let windows = self.reference_windows(ctx, records, &pending, &arena, &external_data)?;
        // As in htslib, MD and NM are computed whenever the slice has reference bases: an
        // embedded reference, or an external one (`RR` true).
        let md_nm = ctx.generate_md_nm
            && (windows.embedded.is_some() || ch.preservation.reference_required);
        let single_ref = self.header.reference_id != -2 || windows.embedded.is_some();
        let slice_window = if single_ref {
            windows.window_for(self.header.reference_id)
        } else {
            None
        };
        for (record, p) in records.iter_mut().zip(&mut pending) {
            let reference_length = record
                .reference_id
                .filter(|_| md_nm)
                .and_then(|id| ctx.header.references().get(id))
                .map(|r| i64::from(r.length));
            let window = if single_ref {
                slice_window
            } else {
                record
                    .reference_id
                    .and_then(|id| i32::try_from(id).ok())
                    .and_then(|id| windows.window_for(id))
            };
            finish_record(
                record,
                p,
                &arena,
                window,
                &ch.preservation.substitution_matrix,
                reference_length,
            )?;
        }
        resolve_mates(
            records,
            &pending,
            &arena,
            self.header.record_counter,
            ctx.name_prefix,
        )?;
        Ok(())
    }

    fn reference_windows(
        &self,
        ctx: &mut SliceContext<'_>,
        records: &[Record],
        pending: &[Pending],
        arena: &SliceArena,
        external: &[(i32, Vec<u8>)],
    ) -> io::Result<ReferenceWindows> {
        let mut windows = ReferenceWindows {
            windows: HashMap::new(),
            embedded: None,
        };
        if let Some(id) = self.header.embedded_reference {
            let raw = external
                .iter()
                .find(|(i, _)| *i == id)
                .map(|(_, d)| d.as_slice())
                .ok_or_else(|| {
                    invalid_data("embedded reference block is missing from the slice")
                })?;
            if let Some(expected) = self.header.reference_md5 {
                // htslib hashes the whole block as stored. okazaki 0.1.0 hashed the block without
                // the `N` padding past the end of the reference, so that is accepted too.
                let unpadded = raw.len() - raw.iter().rev().take_while(|&&b| b == b'N').count();
                let stored: [u8; 16] = md5::Md5::digest(raw).into();
                if stored != expected
                    && segment_md5(raw) != expected
                    && segment_md5(&raw[..unpadded]) != expected
                {
                    return Err(invalid_data(
                        "embedded reference MD5 mismatch; the embedded reference block is corrupt",
                    ));
                }
            }
            windows.embedded = Some((
                i64::from(self.header.alignment_start),
                raw.to_ascii_uppercase(),
            ));
            return Ok(windows);
        }
        if !ctx.compression.preservation.reference_required {
            return Ok(windows);
        }

        // Range of reference positions needed per reference id.
        let mut ranges: HashMap<usize, (i64, i64)> = HashMap::new();
        for (r, p) in records.iter().zip(pending) {
            if !p.needs_reference(r.flags) {
                continue;
            }
            let (Some(id), Some(start)) = (r.reference_id, r.alignment_start) else {
                continue;
            };
            let start = i64::from(start);
            let end = start + p.reference_span(arena).max(1) - 1;
            let e = ranges.entry(id).or_insert((start, end));
            e.0 = e.0.min(start);
            e.1 = e.1.max(end);
        }
        let slice_ref = usize::try_from(self.header.reference_id).ok();
        let check_md5 = match (slice_ref, self.header.reference_md5) {
            (Some(id), Some(md5)) if self.header.alignment_span > 0 => {
                let start = i64::from(self.header.alignment_start);
                let end = start + i64::from(self.header.alignment_span) - 1;
                let e = ranges.entry(id).or_insert((start, end));
                e.0 = e.0.min(start);
                e.1 = e.1.max(end);
                Some((id, start, end, md5))
            },
            _ => None,
        };
        if ranges.is_empty() {
            return Ok(windows);
        }

        let source = ctx.reference.as_mut().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                "CRAM slice needs reference sequences but no reference was supplied",
            )
        })?;
        for (id, (start, end)) in ranges {
            if ctx.header.references().get(id).is_none() {
                return Err(invalid_data(format!(
                    "reference id {id} is not in the header"
                )));
            }
            let mut bases = Vec::new();
            let first = u64::try_from(start.max(1) - 1).unwrap_or(0);
            source.fetch_with_header(
                ctx.header,
                id,
                first,
                u64::try_from(end).unwrap_or(0),
                &mut bases,
            )?;
            bases.make_ascii_uppercase();
            windows.windows.insert(id, (first as i64 + 1, bases));
        }

        if let Some((id, start, end, expected)) = check_md5 {
            let (wstart, bases) = &windows.windows[&id];
            let from = usize::try_from(start - wstart)
                .unwrap_or(0)
                .min(bases.len());
            let to = usize::try_from(end - wstart + 1)
                .unwrap_or(0)
                .min(bases.len());
            let actual = segment_md5(&bases[from..to]);
            if actual != expected {
                let name = String::from_utf8_lossy(&ctx.header.references()[id].name);
                return Err(invalid_data(format!(
                    "reference MD5 mismatch for {name}:{start}-{end}; the supplied reference \
                     differs from the one used to write the file"
                )));
            }
        }
        Ok(windows)
    }
}
