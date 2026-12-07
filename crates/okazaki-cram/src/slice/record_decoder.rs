//! Decoding of the data series of one record into a [`Record`] and its [`Pending`] fields.

use std::io;

use okazaki_sam::{ArraySubtype, AuxArrayBuf, AuxValueBuf, Flags, Tag};

use super::codec::{Codec, Streams};
use super::{
    CF_DETACHED, CF_MATE_DOWNSTREAM, CF_NO_SEQUENCE, CF_QUALITY_AS_ARRAY, CRAM_TAG_FLAGS, Feature,
    MAX_READ_LENGTH, MF_MATE_REVERSE, MF_MATE_UNMAPPED, Pending, SliceArena, SliceHeader,
};
use crate::compression_header::{CompressionHeader, DataSeries, TagKey};
use crate::num::{MAX_PREALLOC_ITEMS, eof, invalid_data};
use crate::record::Record;

pub(super) struct RecordDecoder<'c> {
    pub(super) series: &'c [Option<Codec>],
    pub(super) tag_sets: &'c [Vec<(TagKey, Codec)>],
    pub(super) read_groups: &'c [Option<&'c [u8]>],
    pub(super) compression: &'c CompressionHeader,
    pub(super) slice: &'c SliceHeader,
}

impl RecordDecoder<'_> {
    fn codec(&self, s: DataSeries) -> io::Result<&Codec> {
        self.series[s as usize]
            .as_ref()
            .ok_or_else(|| invalid_data(format!("missing encoding for data series {}", s.key())))
    }

    fn int(&self, streams: &mut Streams<'_>, s: DataSeries) -> io::Result<i32> {
        streams.int(self.codec(s)?)
    }

    fn uint(&self, streams: &mut Streams<'_>, s: DataSeries) -> io::Result<usize> {
        let v = self.int(streams, s)?;
        usize::try_from(v)
            .map_err(|_| invalid_data(format!("negative value {v} in data series {}", s.key())))
    }

    fn byte(&self, streams: &mut Streams<'_>, s: DataSeries) -> io::Result<u8> {
        streams.byte(self.codec(s)?)
    }

    fn byte_array(
        &self,
        streams: &mut Streams<'_>,
        s: DataSeries,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        streams.byte_array(self.codec(s)?, dst)
    }

    fn arena_array(
        &self,
        streams: &mut Streams<'_>,
        s: DataSeries,
        arena: &mut Vec<u8>,
    ) -> io::Result<(usize, usize)> {
        let start = arena.len();
        self.byte_array(streams, s, arena)?;
        Ok((start, arena.len() - start))
    }

    pub(super) fn decode(
        &self,
        streams: &mut Streams<'_>,
        record: &mut Record,
        prev_start: &mut i64,
        arena: &mut SliceArena,
        tag_buf: &mut Vec<u8>,
    ) -> io::Result<Pending> {
        use DataSeries as S;
        let mut p = Pending::default();
        let preservation = &self.compression.preservation;

        let bf = self.int(streams, S::BamFlags)?;
        let bf = u16::try_from(bf).map_err(|_| invalid_data(format!("invalid BAM flags {bf}")))?;
        record.flags = Flags::from(bf);
        p.cram_flags = self.int(streams, S::CramFlags)?;

        let ref_id = if self.slice.reference_id == -2 {
            self.int(streams, S::ReferenceId)?
        } else {
            self.slice.reference_id
        };
        record.reference_id = usize::try_from(ref_id).ok();
        p.read_length = self.uint(streams, S::ReadLength)?;
        if p.read_length > MAX_READ_LENGTH {
            return Err(invalid_data(format!(
                "read length {} is too large",
                p.read_length
            )));
        }

        let ap = i64::from(self.int(streams, S::AlignmentStart)?);
        let start = if preservation.alignment_start_deltas {
            prev_start
                .checked_add(ap)
                .ok_or_else(|| invalid_data("alignment start overflow"))?
        } else {
            ap
        };
        *prev_start = start;
        let start = u32::try_from(start)
            .map_err(|_| invalid_data(format!("alignment start {start} is out of range")))?;
        record.alignment_start = (start > 0).then_some(start);

        let read_group = self.int(streams, S::ReadGroup)?;

        if preservation.read_names {
            self.read_name(streams, record, &mut p)?;
        }

        if p.cram_flags & CF_DETACHED != 0 {
            let mf = self.int(streams, S::MateFlags)?;
            // A reversed mate implies a paired read, as in htslib.
            if mf & MF_MATE_REVERSE != 0 {
                record.flags |= Flags::MATE_REVERSE_COMPLEMENTED | Flags::SEGMENTED;
            }
            if mf & MF_MATE_UNMAPPED != 0 {
                record.flags |= Flags::MATE_UNMAPPED;
            }
            if !preservation.read_names {
                self.read_name(streams, record, &mut p)?;
            }
            let ns = self.int(streams, S::MateReferenceId)?;
            let np = self.int(streams, S::MateAlignmentStart)?;
            record.template_length = self.int(streams, S::TemplateLength)?;
            // Unpaired reads have no mate reference, whatever is stored; the stored mate
            // position and template length are kept.
            if record.flags.is_segmented() {
                record.mate_reference_id = usize::try_from(ns).ok();
            }
            record.mate_alignment_start = u32::try_from(np).ok().filter(|&s| s > 0);
        } else if p.cram_flags & CF_MATE_DOWNSTREAM != 0 {
            p.mate_distance = Some(self.uint(streams, S::MateDistance)?);
        }

        self.read_tags(streams, record, &mut p, tag_buf)?;

        if record.flags.is_unmapped() {
            // No mapping quality is stored for unmapped reads; they decode with 0, as in htslib.
            record.mapping_quality = Some(0);
            // A read without bases reads nothing from BA and QS; writers may declare no
            // encoding for them, as htslib does.
            if p.read_length > 0 {
                let base = self.codec(S::Base)?;
                streams.bytes_n(base, p.read_length, &mut p.bases)?;
                if p.cram_flags & CF_QUALITY_AS_ARRAY != 0 {
                    streams.bytes_n(self.codec(S::QualityScore)?, p.read_length, &mut p.scores)?;
                }
            }
        } else {
            if p.cram_flags & CF_NO_SEQUENCE == 0 {
                streams.charge_bytes(p.read_length)?;
            }
            if p.cram_flags & CF_QUALITY_AS_ARRAY == 0 {
                streams.charge_bytes(p.read_length)?;
            }
            let n = self.uint(streams, S::FeatureCount)?;
            streams.charge_features(n)?;
            streams.charge_bytes(n.saturating_mul(size_of::<(usize, Feature)>()))?;
            p.features_start = arena.features.len();
            arena.features.reserve(n.min(MAX_PREALLOC_ITEMS));
            let mut pos = 0usize;
            for _ in 0..n {
                let code = self.byte(streams, S::FeatureCode)?;
                let delta = self.uint(streams, S::FeaturePosition)?;
                pos = pos
                    .checked_add(delta)
                    .ok_or_else(|| invalid_data("read feature position overflow"))?;
                let f = match code {
                    b'B' => {
                        let base = self.byte(streams, S::Base)?;
                        Feature::ReadBase(base, self.byte(streams, S::QualityScore)?)
                    },
                    b'X' => Feature::Substitution(self.byte(streams, S::SubstitutionCode)?),
                    b'I' => {
                        let (s, n) = self.arena_array(streams, S::Insertion, &mut arena.bytes)?;
                        Feature::Insertion(s, n)
                    },
                    b'D' => Feature::Deletion(self.uint(streams, S::DeletionLength)? as u32),
                    b'i' => Feature::InsertBase(self.byte(streams, S::Base)?),
                    b'Q' => Feature::QualityScore(self.byte(streams, S::QualityScore)?),
                    b'N' => Feature::ReferenceSkip(self.uint(streams, S::ReferenceSkip)? as u32),
                    b'S' => {
                        let (s, n) = self.arena_array(streams, S::SoftClip, &mut arena.bytes)?;
                        Feature::SoftClip(s, n)
                    },
                    b'P' => Feature::Padding(self.uint(streams, S::Padding)? as u32),
                    b'H' => Feature::HardClip(self.uint(streams, S::HardClip)? as u32),
                    b'b' => {
                        let (s, n) = self.arena_array(streams, S::Bases, &mut arena.bytes)?;
                        Feature::Bases(s, n)
                    },
                    b'q' => {
                        let (s, n) = self.arena_array(streams, S::Scores, &mut arena.bytes)?;
                        Feature::Scores(s, n)
                    },
                    c => {
                        return Err(invalid_data(format!(
                            "unknown read feature code {:?}",
                            c as char
                        )));
                    },
                };
                arena.features.push((pos, f));
            }
            p.features_len = arena.features.len() - p.features_start;
            let mq = self.int(streams, S::MappingQuality)?;
            record.mapping_quality = u8::try_from(mq).ok().filter(|&q| q != 255);
            if p.read_length > 0 && p.cram_flags & CF_QUALITY_AS_ARRAY != 0 {
                streams.bytes_n(self.codec(S::QualityScore)?, p.read_length, &mut p.scores)?;
            }
        }

        // A stored RG field takes precedence over the read group data series.
        let has_rg = record.aux.iter().any(|(t, _)| *t == Tag::from(*b"RG"));
        if read_group >= 0 && !has_rg {
            let rg = self
                .read_groups
                .get(read_group as usize)
                .copied()
                .flatten()
                .ok_or_else(|| {
                    invalid_data(format!("read group {read_group} is not in the header"))
                })?;
            record
                .aux
                .push((Tag::from(*b"RG"), AuxValueBuf::String(rg.to_vec())));
            p.read_group_appended = true;
        }
        Ok(p)
    }

    fn read_name(
        &self,
        streams: &mut Streams<'_>,
        record: &mut Record,
        p: &mut Pending,
    ) -> io::Result<()> {
        record.name.clear();
        self.byte_array(streams, DataSeries::ReadName, &mut record.name)?;
        if record.name == b"*" {
            record.name.clear();
        } else {
            p.has_name = true;
        }
        Ok(())
    }

    fn read_tags(
        &self,
        streams: &mut Streams<'_>,
        record: &mut Record,
        p: &mut Pending,
        buf: &mut Vec<u8>,
    ) -> io::Result<()> {
        let id = self.uint(streams, DataSeries::TagSetId)?;
        let set = self
            .tag_sets
            .get(id)
            .ok_or_else(|| invalid_data(format!("tag set {id} is not in the tag dictionary")))?;
        for (key, codec) in set {
            buf.clear();
            streams.byte_array(codec, buf)?;
            if key.tag == Tag::from(CRAM_TAG_FLAGS) && key.ty == b'C' && buf.len() == 1 {
                p.tag_flags = buf[0];
                continue;
            }
            // Each value costs an aux entry even when its bytes are empty or constant.
            streams.charge_bytes(size_of::<(Tag, AuxValueBuf)>())?;
            let value = parse_aux_value(key.ty, buf).map_err(|e| {
                invalid_data(format!(
                    "invalid value for tag {}:{}: {e}",
                    key.tag, key.ty as char
                ))
            })?;
            record.aux.push((key.tag, value));
        }
        Ok(())
    }
}

/// Parses a tag value stored in BAM binary form.
fn parse_aux_value(ty: u8, raw: &[u8]) -> io::Result<AuxValueBuf> {
    fn take<const N: usize>(raw: &[u8]) -> io::Result<[u8; N]> {
        raw.get(..N)
            .and_then(|s| s.try_into().ok())
            .ok_or_else(|| eof("a tag value"))
    }
    fn cstr(raw: &[u8]) -> Vec<u8> {
        let end = memchr::memchr(0, raw).unwrap_or(raw.len());
        raw[..end].to_vec()
    }
    Ok(match ty {
        b'A' => AuxValueBuf::Character(take::<1>(raw)?[0]),
        b'c' => AuxValueBuf::Int8(take::<1>(raw)?[0] as i8),
        b'C' => AuxValueBuf::UInt8(take::<1>(raw)?[0]),
        b's' => AuxValueBuf::Int16(i16::from_le_bytes(take(raw)?)),
        b'S' => AuxValueBuf::UInt16(u16::from_le_bytes(take(raw)?)),
        b'i' => AuxValueBuf::Int32(i32::from_le_bytes(take(raw)?)),
        b'I' => AuxValueBuf::UInt32(u32::from_le_bytes(take(raw)?)),
        b'f' => AuxValueBuf::Float(f32::from_le_bytes(take(raw)?)),
        b'Z' => AuxValueBuf::String(cstr(raw)),
        b'H' => AuxValueBuf::Hex(cstr(raw)),
        b'B' => {
            let subtype = *raw.first().ok_or_else(|| eof("an array tag"))?;
            let count = u32::from_le_bytes(take(&raw[1..])?) as usize;
            let data = &raw[5..];
            let width = ArraySubtype::from_byte(subtype)
                .ok_or_else(|| {
                    invalid_data(format!("invalid array subtype {:?}", subtype as char))
                })?
                .elem_size();
            let need = count
                .checked_mul(width)
                .filter(|&n| n <= data.len())
                .ok_or_else(|| eof("an array tag"))?;
            let data = &data[..need];
            let array = match subtype {
                b'c' => AuxArrayBuf::Int8(data.iter().map(|&b| b as i8).collect()),
                b'C' => AuxArrayBuf::UInt8(data.to_vec()),
                b's' => AuxArrayBuf::Int16(
                    data.as_chunks::<2>()
                        .0
                        .iter()
                        .map(|c| i16::from_le_bytes(*c))
                        .collect(),
                ),
                b'S' => AuxArrayBuf::UInt16(
                    data.as_chunks::<2>()
                        .0
                        .iter()
                        .map(|c| u16::from_le_bytes(*c))
                        .collect(),
                ),
                b'i' => AuxArrayBuf::Int32(
                    data.as_chunks::<4>()
                        .0
                        .iter()
                        .map(|c| i32::from_le_bytes(*c))
                        .collect(),
                ),
                b'I' => AuxArrayBuf::UInt32(
                    data.as_chunks::<4>()
                        .0
                        .iter()
                        .map(|c| u32::from_le_bytes(*c))
                        .collect(),
                ),
                _ => AuxArrayBuf::Float(
                    data.as_chunks::<4>()
                        .0
                        .iter()
                        .map(|c| f32::from_le_bytes(*c))
                        .collect(),
                ),
            };
            AuxValueBuf::Array(array)
        },
        t => return Err(invalid_data(format!("unknown tag type {:?}", t as char))),
    })
}
