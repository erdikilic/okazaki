//! Compression header of a container: data series and tag encodings, the tag dictionary and the
//! preservation map.

use std::collections::{BTreeMap, HashMap};
use std::io;

use okazaki_sam::{AuxValueBuf, Tag};

use super::{BASES_LEN_ID, ContainerEncoder, SCORES_LEN_ID, checked_i32, series_id};
use crate::compression_header::{DataSeries, Encoding, TagKey};
use crate::num::write_itf8;
use crate::writer::ReferenceMode;

/// Encoding of each data series: integers and single bytes in an external block, byte arrays
/// terminated by a NUL byte or preceded by their length.
fn series_encoding(s: DataSeries) -> Encoding {
    use DataSeries as S;
    let ext = |id| Encoding::External { block: id };
    match s {
        S::ReadName | S::Insertion | S::SoftClip => Encoding::ByteArrayStop {
            stop: 0,
            block: series_id(s),
        },
        S::Bases => Encoding::ByteArrayLen {
            len: Box::new(ext(BASES_LEN_ID)),
            value: Box::new(ext(series_id(s))),
        },
        S::Scores => Encoding::ByteArrayLen {
            len: Box::new(ext(SCORES_LEN_ID)),
            value: Box::new(ext(series_id(s))),
        },
        _ => ext(series_id(s)),
    }
}

/// Fixed size in bytes of the values of a tag type, or `None` for strings and arrays.
fn fixed_size(ty: u8) -> Option<usize> {
    match ty {
        b'A' | b'c' | b'C' => Some(1),
        b's' | b'S' => Some(2),
        b'i' | b'I' | b'f' => Some(4),
        _ => None,
    }
}

/// How the values of a tag are stored.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum TagLayout {
    /// Fixed-size values; the length is a constant.
    Fixed(usize),
    /// Strings with their NUL terminator, followed by a tab.
    Terminated,
    /// Values preceded by their length.
    Prefixed,
}

impl TagLayout {
    fn encoding(self, key: TagKey) -> Encoding {
        let block = key.id();
        match self {
            Self::Fixed(n) => Encoding::ByteArrayLen {
                len: Box::new(Encoding::Huffman {
                    alphabet: vec![n as i32],
                    lengths: vec![0],
                }),
                value: Box::new(Encoding::External { block }),
            },
            Self::Terminated => Encoding::ByteArrayStop { stop: b'\t', block },
            Self::Prefixed => Encoding::ByteArrayLen {
                len: Box::new(Encoding::External { block }),
                value: Box::new(Encoding::External { block }),
            },
        }
    }
}

/// Container-wide tag information: the tag dictionary and the layout of each tag.
#[derive(Debug, Default)]
pub(super) struct TagDictionary {
    sets: Vec<Vec<TagKey>>,
    index: HashMap<Vec<TagKey>, usize>,
    layouts: BTreeMap<i32, (TagKey, TagLayout)>,
}

impl TagDictionary {
    pub(super) fn set_id(&mut self, keys: &[TagKey]) -> usize {
        if let Some(&i) = self.index.get(keys) {
            return i;
        }
        let i = self.sets.len();
        let owned = keys.to_vec();
        self.sets.push(owned.clone());
        self.index.insert(owned, i);
        i
    }

    /// Records the layout of a tag observed from one of its values.
    pub(super) fn observe_layout(&mut self, key: TagKey, layout: TagLayout) {
        self.layouts
            .entry(key.id())
            .and_modify(|e| {
                if layout == TagLayout::Prefixed {
                    e.1 = TagLayout::Prefixed;
                }
            })
            .or_insert((key, layout));
    }

    pub(super) fn layout(&self, key: TagKey) -> TagLayout {
        self.layouts[&key.id()].1
    }
}

/// Returns the BAM type byte of `value`.
#[inline]
pub(super) fn aux_type_byte(value: &AuxValueBuf) -> u8 {
    match value {
        AuxValueBuf::Character(_) => b'A',
        AuxValueBuf::Int8(_) => b'c',
        AuxValueBuf::UInt8(_) => b'C',
        AuxValueBuf::Int16(_) => b's',
        AuxValueBuf::UInt16(_) => b'S',
        AuxValueBuf::Int32(_) => b'i',
        AuxValueBuf::UInt32(_) => b'I',
        AuxValueBuf::Float(_) => b'f',
        AuxValueBuf::String(_) => b'Z',
        AuxValueBuf::Hex(_) => b'H',
        AuxValueBuf::Array(_) => b'B',
    }
}

/// Validates an auxiliary value and returns its [`TagKey`] and candidate [`TagLayout`]
/// without serializing the payload.
pub(super) fn inspect_tag_value(tag: Tag, value: &AuxValueBuf) -> io::Result<(TagKey, TagLayout)> {
    let ty = aux_type_byte(value);
    let layout = match value {
        AuxValueBuf::String(s) => {
            if memchr::memchr(0, s).is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "BAM Z aux string contains an embedded NUL byte",
                ));
            }
            if memchr::memchr(b'\t', s).is_none() {
                TagLayout::Terminated
            } else {
                TagLayout::Prefixed
            }
        },
        AuxValueBuf::Hex(h) => {
            if memchr::memchr(0, h).is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "BAM H aux hex string contains an embedded NUL byte",
                ));
            }
            if memchr::memchr(b'\t', h).is_none() {
                TagLayout::Terminated
            } else {
                TagLayout::Prefixed
            }
        },
        AuxValueBuf::Array(arr) => {
            if u32::try_from(arr.len()).is_err() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "BAM B aux array length exceeds u32::MAX",
                ));
            }
            TagLayout::Prefixed
        },
        _ => TagLayout::Fixed(fixed_size(ty).expect("scalar aux type has fixed size")),
    };
    Ok((TagKey { tag, ty }, layout))
}

/// Appends the CRAM-encoded value bytes of `(tag, value)` directly into `dst` according to
/// `layout`, using `scratch` only when formatting array tags.
pub(super) fn write_tag_value(
    tag: Tag,
    value: &AuxValueBuf,
    layout: TagLayout,
    dst: &mut Vec<u8>,
    scratch: &mut Vec<u8>,
) -> io::Result<()> {
    match value {
        AuxValueBuf::Character(c) => dst.push(*c),
        AuxValueBuf::Int8(n) => dst.push(*n as u8),
        AuxValueBuf::UInt8(n) => dst.push(*n),
        AuxValueBuf::Int16(n) => dst.extend_from_slice(&n.to_le_bytes()),
        AuxValueBuf::UInt16(n) => dst.extend_from_slice(&n.to_le_bytes()),
        AuxValueBuf::Int32(n) => dst.extend_from_slice(&n.to_le_bytes()),
        AuxValueBuf::UInt32(n) => dst.extend_from_slice(&n.to_le_bytes()),
        AuxValueBuf::Float(x) => dst.extend_from_slice(&x.to_le_bytes()),
        AuxValueBuf::String(s) | AuxValueBuf::Hex(s) => match layout {
            TagLayout::Terminated => {
                dst.extend_from_slice(s);
                dst.push(0);
                dst.push(b'\t');
            },
            TagLayout::Prefixed => {
                write_itf8(dst, checked_i32(s.len() + 1, "tag value length")?);
                dst.extend_from_slice(s);
                dst.push(0);
            },
            TagLayout::Fixed(_) => {
                dst.extend_from_slice(s);
                dst.push(0);
            },
        },
        AuxValueBuf::Array(_) => {
            scratch.clear();
            value.encode_bam(tag, scratch)?;
            let raw = &scratch[3..];
            write_itf8(dst, checked_i32(raw.len(), "tag value length")?);
            dst.extend_from_slice(raw);
        },
    }
    Ok(())
}

impl ContainerEncoder {
    pub(super) fn compression_header(
        &self,
        series: &[DataSeries],
        tags: &TagDictionary,
        tag_ids: &[i32],
        deltas: bool,
    ) -> io::Result<Vec<u8>> {
        let mut out = Vec::new();

        let mut td = Vec::new();
        for set in &tags.sets {
            for key in set {
                td.extend_from_slice(key.tag.as_ref());
                td.push(key.ty);
            }
            td.push(0);
        }
        let mut map = Vec::new();
        write_itf8(&mut map, 5);
        map.extend_from_slice(b"RN");
        map.push(u8::from(self.read_names));
        map.extend_from_slice(b"AP");
        map.push(u8::from(deltas));
        map.extend_from_slice(b"RR");
        map.push(u8::from(self.mode == ReferenceMode::External));
        map.extend_from_slice(b"SM");
        map.extend_from_slice(&self.matrix.to_bytes());
        map.extend_from_slice(b"TD");
        write_itf8(&mut map, checked_i32(td.len(), "tag dictionary length")?);
        map.extend_from_slice(&td);
        write_itf8(&mut out, checked_i32(map.len(), "preservation map length")?);
        out.extend_from_slice(&map);

        let mut ds = Vec::new();
        write_itf8(&mut ds, checked_i32(series.len(), "data series count")?);
        for &s in series {
            ds.extend_from_slice(s.key().as_bytes());
            series_encoding(s).write(&mut ds);
        }
        write_itf8(&mut out, checked_i32(ds.len(), "data series map length")?);
        out.extend_from_slice(&ds);

        let mut te = Vec::new();
        write_itf8(&mut te, checked_i32(tag_ids.len(), "tag encoding count")?);
        for id in tag_ids {
            let (key, layout) = tags.layouts[id];
            write_itf8(&mut te, *id);
            layout.encoding(key).write(&mut te);
        }
        write_itf8(&mut out, checked_i32(te.len(), "tag encoding map length")?);
        out.extend_from_slice(&te);
        Ok(out)
    }
}
