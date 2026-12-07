//! Encoding of the records of one slice: slice layout, per-record data series and read features,
//! and the slice header.

use std::collections::BTreeMap;
use std::io;

use okazaki_sam::{CigarKind, CigarOp};

use super::compression::{TagDictionary, aux_type_byte, write_tag_value};
use super::mates::link_mates;
use super::{
    BASES_LEN_ID, CF_DETACHED, CF_MATE_DOWNSTREAM, CF_NO_SEQUENCE, CF_QUALITY_AS_ARRAY,
    ContainerEncoder, EMBEDDED_REFERENCE_ID, EncodedBlock, EncodedSlice, IndexSpan,
    MF_MATE_REVERSE, MF_MATE_UNMAPPED, MateLink, Prepared, Streams, checked_i32, is_mapped,
    series_id,
};
use crate::codecs::Encoder;
use crate::compression_header::{DataSeries, TagKey};
use crate::container::ContentType;
use crate::num::{write_itf8, write_ltf8};
use crate::record::Record;
use crate::reference::segment_md5;
use crate::slice::ReferenceAccess;
use crate::writer::ReferenceMode;

/// Reference id, alignment range and index lines of a slice.
#[derive(Debug)]
pub(super) struct Layout {
    /// One reference id, `-1` for unplaced reads, or `-2` for several references.
    reference_id: i32,
    pub(super) alignment_start: i64,
    alignment_span: i64,
    index_spans: Vec<IndexSpan>,
}

/// Computes the layout of a slice. Placed unmapped reads count with their position.
pub(super) fn layout(records: &[Record], multi: bool, prepared: &[Prepared]) -> Layout {
    let first = records[0].reference_id;
    let single = !multi && records.iter().all(|r| r.reference_id == first);
    let reference_id = match (single, first) {
        (true, Some(id)) => id as i32,
        (true, None) => -1,
        (false, _) => -2,
    };
    // Range per reference id; a start of 0 means no positioned record yet.
    let mut ranges: BTreeMap<i32, (i64, i64)> = BTreeMap::new();
    for (r, p) in records.iter().zip(prepared) {
        let id = r.reference_id.map_or(-1, |i| i as i32);
        let e = ranges.entry(id).or_insert((0, 0));
        if let (Some(_), Some(s)) = (r.reference_id, r.alignment_start)
            && s > 0
        {
            let s = i64::from(s);
            let end = if is_mapped(r) {
                s + p.span.max(1) - 1
            } else {
                s
            };
            if e.0 == 0 || s < e.0 {
                e.0 = s;
            }
            e.1 = e.1.max(end);
        }
    }
    let span = |(s, e): (i64, i64)| if s > 0 { e - s + 1 } else { 0 };
    let (alignment_start, alignment_span) = if reference_id >= 0 {
        let range = ranges.get(&reference_id).copied().unwrap_or((0, 0));
        (range.0, span(range))
    } else {
        (0, 0)
    };
    let index_spans = if reference_id == -2 {
        ranges
            .iter()
            .map(|(&id, &range)| IndexSpan {
                reference_id: id,
                alignment_start: if id < 0 { 0 } else { range.0 },
                alignment_span: if id < 0 { 0 } else { span(range) },
            })
            .collect()
    } else {
        vec![IndexSpan {
            reference_id,
            alignment_start,
            alignment_span,
        }]
    };
    Layout {
        reference_id,
        alignment_start,
        alignment_span,
        index_spans,
    }
}

impl ContainerEncoder {
    /// Encodes the records of one slice into byte streams. The returned slice has its layout
    /// and, in embedded reference mode, the reference block as its only block; the data blocks
    /// and the header follow once the container's blocks are known.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn encode_slice(
        &self,
        reference: &mut Option<ReferenceAccess<'_>>,
        records: &[Record],
        multi: bool,
        prepared: &[Prepared],
        tags: &TagDictionary,
        deltas: bool,
        record_counter: i64,
        buf: &mut Vec<u8>,
    ) -> io::Result<(EncodedSlice, Streams)> {
        let Layout {
            reference_id,
            alignment_start,
            alignment_span,
            index_spans,
        } = layout(records, multi, prepared);

        let windows = self.fetch_windows(reference, records, prepared)?;
        let links = link_mates(records, prepared);

        let mut streams = Streams::new();
        let mut prev_start = alignment_start;
        let mut base_count = 0i64;
        let single_ref = reference_id != -2;
        let slice_window = if single_ref {
            windows.window_for(usize::try_from(reference_id).ok())
        } else {
            None
        };
        for ((record, p), link) in records.iter().zip(prepared).zip(&links) {
            base_count += p.read_length as i64;
            let window = if single_ref {
                slice_window
            } else {
                windows.window_for(record.reference_id)
            };
            self.encode_record(
                &mut streams,
                record,
                p,
                *link,
                window,
                tags,
                SliceState {
                    multi: reference_id == -2,
                    deltas,
                },
                &mut prev_start,
                buf,
            )?;
        }

        let mut reference_md5 = [0u8; 16];
        let mut embedded = None;
        if reference_id >= 0 && alignment_span > 0 {
            let id = reference_id as usize;
            if let Some((wstart, bases)) = windows.windows.get(&id) {
                let from = usize::try_from(alignment_start - wstart)
                    .unwrap_or(0)
                    .min(bases.len());
                let to = usize::try_from(alignment_start + alignment_span - wstart)
                    .unwrap_or(0)
                    .min(bases.len());
                let segment = &bases[from..to];
                if self.mode == ReferenceMode::Embedded {
                    // The embedded segment covers the whole slice span, as htslib requires;
                    // positions past the end of the reference hold N.
                    let mut segment = segment.to_vec();
                    segment.resize(usize::try_from(alignment_span).unwrap_or(0), b'N');
                    reference_md5 = segment_md5(&segment);
                    embedded = Some(EncodedBlock {
                        encoder: Encoder::Gzip(6),
                        content_type: ContentType::ExternalData,
                        content_id: EMBEDDED_REFERENCE_ID,
                        raw_size: segment.len(),
                        data: crate::codecs::compress(Encoder::Gzip(6), &segment)?,
                    });
                } else {
                    reference_md5 = segment_md5(segment);
                }
            }
        }

        let slice_start = checked_i32(alignment_start, "slice alignment start")?;
        let slice_span = checked_i32(alignment_span, "slice alignment span")?;
        let slice_records = checked_i32(records.len(), "slice record count")?;
        let mut header = Vec::new();
        write_itf8(&mut header, reference_id);
        write_itf8(&mut header, slice_start);
        write_itf8(&mut header, slice_span);
        write_itf8(&mut header, slice_records);
        write_ltf8(&mut header, record_counter);
        // Block count, content ids, embedded reference id and MD5 follow in
        // `finish_slice_header`; keep what they need here.
        let slice = EncodedSlice {
            reference_id,
            alignment_start: slice_start,
            alignment_span: slice_span,
            record_count: records.len(),
            base_count,
            header,
            blocks: embedded.into_iter().collect(),
            index_spans,
        };
        let mut slice = slice;
        slice.header.extend_from_slice(&reference_md5);
        Ok((slice, streams))
    }

    #[allow(clippy::too_many_arguments)]
    fn encode_record(
        &self,
        st: &mut Streams,
        record: &Record,
        p: &Prepared,
        link: MateLink,
        window: Option<(i64, &[u8])>,
        tags: &TagDictionary,
        slice: SliceState,
        prev_start: &mut i64,
        buf: &mut Vec<u8>,
    ) -> io::Result<()> {
        use DataSeries as S;
        let mapped = is_mapped(record);
        let has_sequence = !record.sequence.is_empty();
        let mut cf = 0;
        if has_sequence {
            cf |= CF_QUALITY_AS_ARRAY;
        } else {
            cf |= CF_NO_SEQUENCE;
        }
        match link {
            MateLink::Detached => cf |= CF_DETACHED,
            MateLink::Downstream(_) => cf |= CF_MATE_DOWNSTREAM,
            MateLink::None | MateLink::Upstream => {},
        }

        st.int(S::BamFlags, i32::from(record.flags.bits()));
        st.int(S::CramFlags, cf);
        if slice.multi {
            let rid = match record.reference_id {
                Some(i) => checked_i32(i, "reference id")?,
                None => -1,
            };
            st.int(S::ReferenceId, rid);
        }
        st.int(S::ReadLength, checked_i32(p.read_length, "read length")?);
        let start = i64::from(record.alignment_start.unwrap_or(0));
        if slice.deltas {
            st.int(
                S::AlignmentStart,
                checked_i32(start - *prev_start, "alignment start delta")?,
            );
        } else {
            st.int(S::AlignmentStart, checked_i32(start, "alignment start")?);
        }
        *prev_start = start;
        st.int(S::ReadGroup, p.read_group);

        let name: &[u8] = if record.name.is_empty() {
            b"*"
        } else {
            &record.name
        };
        if self.read_names {
            st.terminated(S::ReadName, name);
        }
        match link {
            MateLink::Detached => {
                let mut mf = 0;
                if record.flags.is_mate_reverse_complemented() && record.flags.is_segmented() {
                    mf |= MF_MATE_REVERSE;
                }
                if record.flags.is_mate_unmapped() {
                    mf |= MF_MATE_UNMAPPED;
                }
                st.int(S::MateFlags, mf);
                if !self.read_names {
                    st.terminated(S::ReadName, name);
                }
                let mate_rid = match record.mate_reference_id {
                    Some(i) => checked_i32(i, "mate reference id")?,
                    None => -1,
                };
                st.int(S::MateReferenceId, mate_rid);
                let mate_pos = match record.mate_alignment_start {
                    Some(pos) => checked_i32(pos, "mate alignment start")?,
                    None => 0,
                };
                st.int(S::MateAlignmentStart, mate_pos);
                st.int(S::TemplateLength, record.template_length);
            },
            MateLink::Downstream(d) => st.int(S::MateDistance, checked_i32(d, "mate distance")?),
            MateLink::None | MateLink::Upstream => {},
        }

        st.int(S::TagSetId, checked_i32(p.tag_set, "tag set id")?);
        let aux = if p.read_group >= 0 {
            &record.aux[..record.aux.len() - 1]
        } else {
            &record.aux[..]
        };
        for (tag, value) in aux {
            let key = TagKey {
                tag: *tag,
                ty: aux_type_byte(value),
            };
            let layout = tags.layout(key);
            let dst = st.tags.entry(key.id()).or_default();
            write_tag_value(*tag, value, layout, dst, buf)?;
        }

        let qs_before = st.series[series_id(S::QualityScore) as usize].len();
        if mapped {
            let quality = |i: usize| record.quality_scores.get(i).copied().unwrap_or(0xff);
            let features = self.encode_features(st, record, window, quality, buf)?;
            st.int(S::FeatureCount, checked_i32(features, "feature count")?);
            st.int(
                S::MappingQuality,
                i32::from(record.mapping_quality.unwrap_or(255)),
            );
        } else {
            st.bytes(S::Base, &record.sequence);
        }
        if has_sequence {
            // Missing quality scores are stored as 0xff, which decoders read back as absent.
            if record.quality_scores.is_empty() {
                let qs = &mut st.series[series_id(S::QualityScore) as usize];
                qs.resize(qs.len() + record.sequence.len(), 0xff);
            } else {
                st.bytes(S::QualityScore, &record.quality_scores);
            }
        }
        let qs_added = st.series[series_id(S::QualityScore) as usize].len() - qs_before;
        if qs_added > 0 {
            st.qs_lengths.push(qs_added);
        }
        Ok(())
    }

    /// Writes the read features of a mapped record and returns their number.
    fn encode_features(
        &self,
        st: &mut Streams,
        record: &Record,
        window: Option<(i64, &[u8])>,
        quality: impl Fn(usize) -> u8,
        scratch: &mut Vec<u8>,
    ) -> io::Result<usize> {
        use DataSeries as S;
        let seq = &record.sequence;
        let has_sequence = !seq.is_empty();
        let verbatim = self.mode == ReferenceMode::None;
        let mut count = 0usize;
        let mut last_pos = 0usize;
        let mut feature = |st: &mut Streams, code: u8, pos: usize| -> io::Result<()> {
            st.byte(S::FeatureCode, code);
            st.int(
                S::FeaturePosition,
                checked_i32(pos - last_pos, "feature position delta")?,
            );
            last_pos = pos;
            count += 1;
            Ok(())
        };
        let fill_bases = |scratch: &mut Vec<u8>, from: usize, n: usize| {
            scratch.clear();
            if has_sequence {
                scratch.extend_from_slice(&seq[from..from + n]);
                scratch.make_ascii_uppercase();
            } else {
                scratch.resize(n, b'N');
            }
        };

        // A mapped read without a CIGAR is stored as a match over its whole length.
        let whole = [CigarOp::new(
            CigarKind::Match,
            u32::try_from(seq.len()).map_err(|_| {
                super::invalid_input("read sequence length exceeds u32::MAX".into())
            })?,
        )];
        let cigar = if record.cigar.is_empty() {
            &whole[..]
        } else {
            &record.cigar[..]
        };
        // 1-based read position and reference position.
        let mut read_pos = 1usize;
        let mut ref_pos = i64::from(record.alignment_start.unwrap_or(0));
        for op in cigar {
            let n = op.len() as usize;
            if n == 0 {
                continue;
            }
            match op.kind() {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    if has_sequence && verbatim {
                        feature(st, b'b', read_pos)?;
                        fill_bases(scratch, read_pos - 1, n);
                        st.prefixed(S::Bases, BASES_LEN_ID, scratch)?;
                    } else if has_sequence {
                        let bases = &seq[read_pos - 1..read_pos - 1 + n];
                        let in_bounds_ref = window.and_then(|(wstart, ref_bases)| {
                            let off = ref_pos
                                .checked_sub(wstart)
                                .and_then(|d| usize::try_from(d).ok())?;
                            ref_bases.get(off..off.checked_add(n)?)
                        });
                        if let Some(ref_slice) = in_bounds_ref {
                            for (k, (&base, &reference)) in bases.iter().zip(ref_slice).enumerate()
                            {
                                let base = base.to_ascii_uppercase();
                                if base == reference {
                                    continue;
                                }
                                let i = read_pos - 1 + k;
                                if let Some(code) = self.matrix.code(reference, base) {
                                    feature(st, b'X', i + 1)?;
                                    st.byte(S::SubstitutionCode, code);
                                } else {
                                    feature(st, b'B', i + 1)?;
                                    st.byte(S::Base, base);
                                    st.byte(S::QualityScore, quality(i));
                                }
                            }
                        } else {
                            for (k, &base) in bases.iter().enumerate() {
                                let reference = window
                                    .and_then(|(wstart, ref_bases)| {
                                        let off = (ref_pos + k as i64)
                                            .checked_sub(wstart)
                                            .and_then(|d| usize::try_from(d).ok())?;
                                        ref_bases.get(off).copied()
                                    })
                                    .unwrap_or(b'N');
                                let base = base.to_ascii_uppercase();
                                if base == reference {
                                    continue;
                                }
                                let i = read_pos - 1 + k;
                                if let Some(code) = self.matrix.code(reference, base) {
                                    feature(st, b'X', i + 1)?;
                                    st.byte(S::SubstitutionCode, code);
                                } else {
                                    feature(st, b'B', i + 1)?;
                                    st.byte(S::Base, base);
                                    st.byte(S::QualityScore, quality(i));
                                }
                            }
                        }
                    }
                    read_pos += n;
                    ref_pos += n as i64;
                },
                CigarKind::Insertion => {
                    feature(st, b'I', read_pos)?;
                    fill_bases(scratch, read_pos - 1, n);
                    st.terminated(S::Insertion, scratch);
                    read_pos += n;
                },
                CigarKind::SoftClip => {
                    feature(st, b'S', read_pos)?;
                    fill_bases(scratch, read_pos - 1, n);
                    st.terminated(S::SoftClip, scratch);
                    read_pos += n;
                },
                CigarKind::Deletion => {
                    feature(st, b'D', read_pos)?;
                    st.int(S::DeletionLength, checked_i32(n, "deletion length")?);
                    ref_pos += n as i64;
                },
                CigarKind::Skip => {
                    feature(st, b'N', read_pos)?;
                    st.int(S::ReferenceSkip, checked_i32(n, "reference skip length")?);
                    ref_pos += n as i64;
                },
                CigarKind::HardClip => {
                    feature(st, b'H', read_pos)?;
                    st.int(S::HardClip, checked_i32(n, "hard clip length")?);
                },
                CigarKind::Pad => {
                    feature(st, b'P', read_pos)?;
                    st.int(S::Padding, checked_i32(n, "padding length")?);
                },
            }
        }
        Ok(count)
    }
}

/// Slice-wide settings for encoding a record.
#[derive(Debug, Clone, Copy)]
struct SliceState {
    multi: bool,
    deltas: bool,
}

/// Completes a slice header: block count, external content ids, embedded reference id and MD5.
/// On entry the header holds the leading fields followed by the 16-byte MD5.
pub(super) fn finish_slice_header(slice: &mut EncodedSlice) -> io::Result<()> {
    let md5_at = slice.header.len() - 16;
    let md5: Vec<u8> = slice.header.split_off(md5_at);
    let h = &mut slice.header;
    write_itf8(h, checked_i32(slice.blocks.len(), "slice block count")?);
    let external: Vec<i32> = slice
        .blocks
        .iter()
        .filter(|b| b.content_type == ContentType::ExternalData)
        .map(|b| b.content_id)
        .collect();
    write_itf8(
        h,
        checked_i32(external.len(), "slice external block count")?,
    );
    for id in external {
        write_itf8(h, id);
    }
    let embedded = slice
        .blocks
        .iter()
        .any(|b| b.content_id == EMBEDDED_REFERENCE_ID);
    write_itf8(h, if embedded { EMBEDDED_REFERENCE_ID } else { -1 });
    h.extend_from_slice(&md5);
    Ok(())
}
