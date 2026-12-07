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
    pub(super) fn set_id(&mut self, keys: Vec<TagKey>) -> usize {
        if let Some(&i) = self.index.get(&keys) {
            return i;
        }
        let i = self.sets.len();
        self.sets.push(keys.clone());
        self.index.insert(keys, i);
        i
    }

    /// Records the layout of a tag given one of its values (without tag and type).
    pub(super) fn observe(&mut self, key: TagKey, value: &[u8]) {
        let layout = match fixed_size(key.ty) {
            Some(n) => TagLayout::Fixed(n),
            None if matches!(key.ty, b'Z' | b'H') && !value.contains(&b'\t') => {
                TagLayout::Terminated
            },
            None => TagLayout::Prefixed,
        };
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

/// Splits an auxiliary value into its key and BAM value bytes (without tag and type).
pub(super) fn tag_value(tag: Tag, value: &AuxValueBuf, buf: &mut Vec<u8>) -> io::Result<TagKey> {
    buf.clear();
    value.encode_bam(tag, buf)?;
    let ty = buf[2];
    buf.drain(..3);
    Ok(TagKey { tag, ty })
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
