//! Data series decoding: the core-block bit reader, canonical Huffman codes and the encodings
//! of the compression header resolved against a slice's blocks.

use std::collections::HashMap;
use std::io;

use crate::compression_header::Encoding;
use crate::num::{eof, invalid_data, read_itf8, split_off};

/// Largest single byte array accepted during slice decoding (64 MiB).
pub(super) const MAX_BYTE_ARRAY_LEN: usize = 1 << 26;

/// Cumulative decoded byte budget per slice (256 MiB).
pub(super) const MAX_SLICE_DECODED_BYTES: usize = 1 << 28;

/// Maximum number of read features decoded in a single slice.
pub(super) const MAX_SLICE_FEATURES: usize = 1 << 22;

/// Maximum number of records decoded in a single slice.
pub(super) const MAX_SLICE_RECORDS: usize = 1 << 20;

/// MSB-first bit reader over the core data block.
pub(super) struct BitReader<'a> {
    src: &'a [u8],
    byte: usize,
    bit: u32,
}

impl<'a> BitReader<'a> {
    pub(super) fn new(src: &'a [u8]) -> Self {
        Self {
            src,
            byte: 0,
            bit: 0,
        }
    }

    #[inline]
    fn read_bit(&mut self) -> io::Result<u32> {
        let b = *self
            .src
            .get(self.byte)
            .ok_or_else(|| eof("the core data block"))?;
        let v = u32::from(b >> (7 - self.bit)) & 1;
        self.bit += 1;
        if self.bit == 8 {
            self.bit = 0;
            self.byte += 1;
        }
        Ok(v)
    }

    #[inline]
    fn read_bits(&mut self, n: u32) -> io::Result<u32> {
        let mut v = 0u32;
        for _ in 0..n {
            v = (v << 1) | self.read_bit()?;
        }
        Ok(v)
    }
}

/// Canonical Huffman decoder.
#[derive(Debug, Clone)]
pub(super) struct Huffman {
    /// Symbols sorted by code length, then value.
    symbols: Vec<i32>,
    /// For each code length: first code, index of its first symbol, number of codes.
    lengths: Vec<(u32, u32, usize, usize)>,
}

impl Huffman {
    fn new(alphabet: &[i32], lens: &[u32]) -> io::Result<Self> {
        if alphabet.is_empty() {
            return Err(invalid_data("empty Huffman alphabet"));
        }
        let mut pairs: Vec<(u32, i32)> =
            lens.iter().copied().zip(alphabet.iter().copied()).collect();
        pairs.sort_unstable();

        // Validate code lengths and the Kraft inequality (sum of 2^-len <= 1).
        let mut kraft = 0u64;
        let max_kraft = 1u64 << 32;
        for &(len, _) in &pairs {
            if len == 0 || len > 31 {
                return Err(invalid_data(format!("invalid Huffman code length {len}")));
            }
            kraft = kraft
                .checked_add(1u64 << (32 - len))
                .filter(|&k| k <= max_kraft)
                .ok_or_else(|| invalid_data("over-subscribed Huffman code table"))?;
        }

        let symbols = pairs.iter().map(|&(_, s)| s).collect();
        let mut lengths: Vec<(u32, u32, usize, usize)> = Vec::new();
        let mut code = 0u32;
        let mut prev_len = pairs[0].0;
        for (i, &(len, _)) in pairs.iter().enumerate() {
            if i > 0 {
                code = code
                    .checked_add(1)
                    .ok_or_else(|| invalid_data("Huffman code overflow"))?;
            }
            if len > prev_len {
                code = code
                    .checked_shl(len - prev_len)
                    .ok_or_else(|| invalid_data("Huffman code shift overflow"))?;
                prev_len = len;
            }
            if u64::from(code) >= (1u64 << len) {
                return Err(invalid_data("over-subscribed Huffman code table"));
            }
            match lengths.last_mut() {
                Some(last) if last.0 == len => last.3 += 1,
                _ => lengths.push((len, code, i, 1)),
            }
        }
        Ok(Self { symbols, lengths })
    }

    fn decode(&self, bits: &mut BitReader<'_>) -> io::Result<i32> {
        let mut code = 0u32;
        let mut len = 0u32;
        for &(l, first, index, count) in &self.lengths {
            if l > len {
                code = (code << (l - len)) | bits.read_bits(l - len)?;
                len = l;
            }
            let offset = code.wrapping_sub(first) as usize;
            if code >= first && offset < count {
                return Ok(self.symbols[index + offset]);
            }
        }
        Err(invalid_data("invalid Huffman code in core data block"))
    }
}

/// An [`Encoding`] prepared for decoding, with external block ids resolved to indices.
#[derive(Debug, Clone)]
pub(super) enum Codec {
    Constant(i32),
    External(usize),
    Huffman(Huffman),
    ByteArrayLen(Box<Codec>, Box<Codec>),
    ByteArrayStop(u8, usize),
    Beta(i32, u32),
    Subexp(i32, u32),
    Gamma(i32),
    Unsupported(String),
}

impl Codec {
    pub(super) fn new(
        enc: &Encoding,
        blocks: &HashMap<i32, usize>,
        missing: usize,
    ) -> io::Result<Self> {
        let block = |id: &i32| blocks.get(id).copied().unwrap_or(missing);
        Ok(match enc {
            Encoding::Null => Self::Unsupported("NULL encoding has no values".into()),
            Encoding::External { block: id } => Self::External(block(id)),
            Encoding::Huffman { alphabet, lengths } => {
                if alphabet.len() == 1 && lengths[0] == 0 {
                    Self::Constant(alphabet[0])
                } else if alphabet.is_empty() {
                    Self::Unsupported("empty Huffman alphabet".into())
                } else {
                    Self::Huffman(Huffman::new(alphabet, lengths)?)
                }
            },
            Encoding::ByteArrayLen { len, value } => Self::ByteArrayLen(
                Box::new(Self::new(len, blocks, missing)?),
                Box::new(Self::new(value, blocks, missing)?),
            ),
            Encoding::ByteArrayStop { stop, block: id } => Self::ByteArrayStop(*stop, block(id)),
            Encoding::Beta { offset, bits } => {
                if *bits == 0 {
                    Self::Constant(0i32.wrapping_sub(*offset))
                } else {
                    Self::Beta(*offset, *bits)
                }
            },
            Encoding::Subexp { offset, k } => match u32::try_from(*k) {
                Ok(k) if k < 32 => Self::Subexp(*offset, k),
                _ => Self::Unsupported(format!("SUBEXP with invalid k {k}")),
            },
            Encoding::Gamma { offset } => Self::Gamma(*offset),
            Encoding::Golomb { .. } => {
                Self::Unsupported("GOLOMB encoding (deprecated) is not supported".into())
            },
            Encoding::GolombRice { .. } => {
                Self::Unsupported("GOLOMB_RICE encoding (deprecated) is not supported".into())
            },
            Encoding::Other(id) => Self::Unsupported(format!("unknown encoding id {id}")),
        })
    }
}

/// Decoded blocks of a slice with read cursors and per-slice resource budgets.
pub(super) struct Streams<'a> {
    pub(super) core: BitReader<'a>,
    pub(super) external: Vec<&'a [u8]>,
    pub(super) remaining_bytes: usize,
    pub(super) remaining_features: usize,
}

impl<'a> Streams<'a> {
    pub(super) fn charge_bytes(&mut self, n: usize) -> io::Result<()> {
        self.remaining_bytes = self
            .remaining_bytes
            .checked_sub(n)
            .ok_or_else(|| invalid_data("slice decoded byte limit exceeded"))?;
        Ok(())
    }

    pub(super) fn charge_features(&mut self, n: usize) -> io::Result<()> {
        self.remaining_features = self
            .remaining_features
            .checked_sub(n)
            .ok_or_else(|| invalid_data("slice read feature limit exceeded"))?;
        Ok(())
    }

    fn external(&mut self, i: usize) -> io::Result<&mut &'a [u8]> {
        self.external.get_mut(i).ok_or_else(|| {
            invalid_data("encoding refers to an external block that is not in the slice")
        })
    }

    pub(super) fn int(&mut self, codec: &Codec) -> io::Result<i32> {
        match codec {
            Codec::Constant(v) => Ok(*v),
            Codec::External(i) => read_itf8(self.external(*i)?),
            Codec::Huffman(h) => h.decode(&mut self.core),
            Codec::Beta(offset, bits) => {
                Ok((self.core.read_bits(*bits)? as i32).wrapping_sub(*offset))
            },
            Codec::Gamma(offset) => {
                let mut n = 0;
                while self.core.read_bit()? == 0 {
                    n += 1;
                    if n > 31 {
                        return Err(invalid_data("GAMMA code longer than 31 bits"));
                    }
                }
                let v = (1u32 << n) | self.core.read_bits(n)?;
                Ok((v as i32).wrapping_sub(*offset))
            },
            Codec::Subexp(offset, k) => {
                let mut i = 0u32;
                while self.core.read_bit()? == 1 {
                    i += 1;
                    if i + k > 32 {
                        return Err(invalid_data("SUBEXP code too long"));
                    }
                }
                let v = if i == 0 {
                    self.core.read_bits(*k)?
                } else {
                    let b = i + k - 1;
                    (1u32 << b) | self.core.read_bits(b)?
                };
                Ok((v as i32).wrapping_sub(*offset))
            },
            Codec::ByteArrayLen(..) | Codec::ByteArrayStop(..) => Err(invalid_data(
                "byte array encoding used for an integer data series",
            )),
            Codec::Unsupported(msg) => Err(unsupported(msg)),
        }
    }

    pub(super) fn byte(&mut self, codec: &Codec) -> io::Result<u8> {
        match codec {
            Codec::External(i) => {
                let src = self.external(*i)?;
                let (&b, rest) = src.split_first().ok_or_else(|| eof("an external block"))?;
                *src = rest;
                Ok(b)
            },
            _ => self.int(codec).map(|v| v as u8),
        }
    }

    /// Appends `n` bytes decoded with a byte codec.
    pub(super) fn bytes_n(&mut self, codec: &Codec, n: usize, dst: &mut Vec<u8>) -> io::Result<()> {
        self.charge_bytes(n)?;
        match codec {
            Codec::External(i) => dst.extend_from_slice(split_off(self.external(*i)?, n)?),
            Codec::Constant(v) => dst.resize(dst.len() + n, *v as u8),
            _ => {
                for _ in 0..n {
                    let b = self.byte(codec)?;
                    dst.push(b);
                }
            },
        }
        Ok(())
    }

    /// Appends one byte array.
    pub(super) fn byte_array(&mut self, codec: &Codec, dst: &mut Vec<u8>) -> io::Result<()> {
        match codec {
            Codec::ByteArrayLen(len, value) => {
                let n = self.int(len)?;
                let n = usize::try_from(n)
                    .map_err(|_| invalid_data(format!("negative byte array length {n}")))?;
                if n > MAX_BYTE_ARRAY_LEN {
                    return Err(invalid_data(format!(
                        "byte array length {n} exceeds the limit of {MAX_BYTE_ARRAY_LEN}"
                    )));
                }
                self.bytes_n(value, n, dst)
            },
            Codec::ByteArrayStop(stop, i) => {
                let end = {
                    let src = self.external(*i)?;
                    src.iter()
                        .position(|b| b == stop)
                        .ok_or_else(|| eof("a stop-terminated byte array"))?
                };
                if end > MAX_BYTE_ARRAY_LEN {
                    return Err(invalid_data(format!(
                        "byte array length {end} exceeds the limit of {MAX_BYTE_ARRAY_LEN}"
                    )));
                }
                self.charge_bytes(end)?;
                let src = self.external(*i)?;
                dst.extend_from_slice(&src[..end]);
                *src = &src[end + 1..];
                Ok(())
            },
            Codec::Unsupported(msg) => Err(unsupported(msg)),
            _ => Err(invalid_data(
                "integer encoding used for a byte array data series",
            )),
        }
    }
}

fn unsupported(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::Unsupported, msg.to_owned())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn huffman_rejects_invalid_tables() {
        // Zero-length code in a multi-symbol alphabet.
        let err = Huffman::new(&[1, 2], &[0, 1]).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        // Over-subscribed table: three 1-bit codes violate Kraft's inequality.
        let err = Huffman::new(&[1, 2, 3], &[1, 1, 1]).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        // Over-subscribed with longer codes: 1/2 + 1/2 + 1/4 > 1.
        let err = Huffman::new(&[1, 2, 3], &[1, 1, 2]).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        // Valid complete and incomplete tables succeed.
        assert!(Huffman::new(&[1, 2], &[1, 1]).is_ok());
        assert!(Huffman::new(&[1, 2], &[2, 2]).is_ok());
    }

    #[test]
    fn constant_byte_array_respects_length_and_slice_budget() {
        let mut streams = Streams {
            core: BitReader::new(&[]),
            external: Vec::new(),
            remaining_bytes: 1024,
            remaining_features: 1024,
        };
        let huge = Codec::ByteArrayLen(
            Box::new(Codec::Constant(i32::MAX)),
            Box::new(Codec::Constant(b'A'.into())),
        );
        let mut dst = Vec::new();
        let err = streams.byte_array(&huge, &mut dst).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(dst.is_empty());

        let chunk = Codec::ByteArrayLen(
            Box::new(Codec::Constant(600)),
            Box::new(Codec::Constant(b'A'.into())),
        );
        streams.byte_array(&chunk, &mut dst).unwrap();
        assert_eq!(dst.len(), 600);
        let err = streams.byte_array(&chunk, &mut dst).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }
}
