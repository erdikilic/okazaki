//! Block compression codecs.
//!
//! Every CRAM block names the method used to compress its payload. The reader decodes all of
//! them; the writer compresses blocks with the [`Encoder`]s given to
//! [`WriterBuilder::set_block_encoders`](crate::WriterBuilder::set_block_encoders), keeping the
//! smallest result per data series.
//!
//! | id | method                            | decoder                  | encoder                     |
//! |----|-----------------------------------|--------------------------|-----------------------------|
//! | 0  | raw                               | yes                      | [`Encoder::Raw`]            |
//! | 1  | gzip                              | `flate2`                 | [`Encoder::Gzip`]           |
//! | 2  | bzip2                             | `bzip2` (pure Rust)      | [`Encoder::Bzip2`]          |
//! | 3  | lzma (xz container)               | `lzma-rust2` (pure Rust) | [`Encoder::Lzma`]           |
//! | 4  | rANS 4x8, orders 0 and 1          | yes                      | [`Encoder::Rans4x8`]        |
//! | 5  | rANS Nx16, all flags              | yes                      | [`Encoder::RansNx16`]       |
//! | 6  | adaptive arithmetic coder         | yes                      | none                        |
//! | 7  | fqzcomp quality codec             | yes                      | none                        |
//! | 8  | name tokeniser (tok3)             | yes                      | none                        |
//!
//! # Example
//!
//! ```
//! use okazaki_cram::WriterBuilder;
//! use okazaki_cram::codecs::{Encoder, rans_nx16, rans4x8};
//!
//! let builder = WriterBuilder::default().set_block_encoders([
//!     Encoder::Gzip(6),
//!     Encoder::Rans4x8(rans4x8::Order::One),
//!     Encoder::RansNx16(rans_nx16::ORDER | rans_nx16::PACK),
//! ]);
//! # let _ = builder;
//! ```

use std::io::{self, Read, Write};

use crate::num::{MAX_PREALLOC_BYTES, invalid_data, stream_size};

mod arith;
mod fqzcomp;
#[cfg(test)]
mod htscodecs_tests;
pub mod rans4x8;
pub mod rans_nx16;
mod tok3;

/// Compression method of a block.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub(crate) enum CompressionMethod {
    /// Uncompressed.
    Raw,
    /// gzip (RFC 1952).
    Gzip,
    /// bzip2.
    Bzip2,
    /// LZMA in the xz container.
    Lzma,
    /// rANS 4x8 (CRAM 3.0).
    Rans4x8,
    /// rANS Nx16 (CRAM 3.1).
    RansNx16,
    /// Adaptive arithmetic coder (CRAM 3.1).
    Arith,
    /// fqzcomp quality codec (CRAM 3.1).
    Fqzcomp,
    /// Name tokeniser (CRAM 3.1).
    NameTokenizer,
    /// A method id this crate does not know.
    Other(u8),
}

impl From<u8> for CompressionMethod {
    fn from(n: u8) -> Self {
        match n {
            0 => Self::Raw,
            1 => Self::Gzip,
            2 => Self::Bzip2,
            3 => Self::Lzma,
            4 => Self::Rans4x8,
            5 => Self::RansNx16,
            6 => Self::Arith,
            7 => Self::Fqzcomp,
            8 => Self::NameTokenizer,
            n => Self::Other(n),
        }
    }
}

impl From<CompressionMethod> for u8 {
    fn from(method: CompressionMethod) -> Self {
        match method {
            CompressionMethod::Raw => 0,
            CompressionMethod::Gzip => 1,
            CompressionMethod::Bzip2 => 2,
            CompressionMethod::Lzma => 3,
            CompressionMethod::Rans4x8 => 4,
            CompressionMethod::RansNx16 => 5,
            CompressionMethod::Arith => 6,
            CompressionMethod::Fqzcomp => 7,
            CompressionMethod::NameTokenizer => 8,
            CompressionMethod::Other(n) => n,
        }
    }
}

/// Decompresses a block payload.
///
/// `raw_size` is the uncompressed size recorded in the block header. The decoded data must have
/// exactly this length, except for fqzcomp and name tokeniser streams, which record their own
/// size.
///
/// # Errors
///
/// Returns [`io::ErrorKind::Unsupported`] for an unknown method,
/// [`io::ErrorKind::InvalidData`] for corrupt data or a size mismatch, and
/// [`io::ErrorKind::UnexpectedEof`] for truncated data.
pub(crate) fn decompress(
    method: CompressionMethod,
    src: &[u8],
    raw_size: usize,
) -> io::Result<Vec<u8>> {
    // fqzcomp and name tokeniser streams record their own decoded size, and some writers store
    // the compressed size in the block header instead, so only the other methods are checked
    // against `raw_size`.
    let self_sized = matches!(
        method,
        CompressionMethod::Fqzcomp | CompressionMethod::NameTokenizer
    );
    if !self_sized {
        stream_size(raw_size)?;
    }
    let data = match method {
        CompressionMethod::Raw => {
            if src.len() != raw_size {
                return Err(invalid_data(format!(
                    "Raw block decoded to {} bytes, expected {raw_size}",
                    src.len()
                )));
            }
            src.to_vec()
        },
        CompressionMethod::Gzip => {
            read_all(flate2::read::MultiGzDecoder::new(src), raw_size, "gzip")?
        },
        CompressionMethod::Bzip2 => {
            read_all(bzip2::read::MultiBzDecoder::new(src), raw_size, "bzip2")?
        },
        CompressionMethod::Lzma => read_all(lzma_rust2::XzReader::new(src, true), raw_size, "xz")?,
        CompressionMethod::Rans4x8 => rans4x8::decode(src)?,
        CompressionMethod::RansNx16 => rans_nx16::decode_limited(src, raw_size, raw_size)?,
        CompressionMethod::Arith => arith::decode_limited(src, raw_size, raw_size)?,
        CompressionMethod::Fqzcomp => fqzcomp::decode(src)?,
        CompressionMethod::NameTokenizer => tok3::decode(src)?,
        CompressionMethod::Other(n) => {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("unsupported CRAM block compression method {n}"),
            ));
        },
    };
    if data.len() != raw_size && !self_sized {
        return Err(invalid_data(format!(
            "{method:?} block decoded to {} bytes, expected {raw_size}",
            data.len()
        )));
    }
    Ok(data)
}

/// A block compression method with its parameters, for writing.
///
/// Encoders exist for the CRAM 3.0 methods and for rANS Nx16; the other CRAM 3.1 methods
/// (arithmetic coder, fqzcomp, name tokeniser) are decoded only.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Encoder {
    /// Stored uncompressed.
    Raw,
    /// gzip at a level from 0 to 9.
    Gzip(u32),
    /// bzip2 at a block size level from 1 to 9.
    Bzip2(u32),
    /// xz at a preset level from 0 to 9.
    Lzma(u32),
    /// rANS 4x8 (CRAM 3.0).
    Rans4x8(rans4x8::Order),
    /// rANS Nx16 (CRAM 3.1) with the given format flags, the constants of [`rans_nx16`].
    RansNx16(u8),
}

impl Encoder {
    /// Returns the method id recorded in the block header.
    pub(crate) fn method(self) -> CompressionMethod {
        match self {
            Self::Raw => CompressionMethod::Raw,
            Self::Gzip(_) => CompressionMethod::Gzip,
            Self::Bzip2(_) => CompressionMethod::Bzip2,
            Self::Lzma(_) => CompressionMethod::Lzma,
            Self::Rans4x8(_) => CompressionMethod::Rans4x8,
            Self::RansNx16(_) => CompressionMethod::RansNx16,
        }
    }

    /// Returns `true` for methods that CRAM 3.0 files may use.
    pub(crate) fn is_cram_3_0(self) -> bool {
        !matches!(self, Self::RansNx16(_))
    }
}

/// Compresses a block payload.
///
/// The output decodes with [`decompress`] given the encoder's [`Encoder::method`] and the
/// length of `src`.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] for invalid levels and inputs larger than the method
/// supports.
pub(crate) fn compress(encoder: Encoder, src: &[u8]) -> io::Result<Vec<u8>> {
    let level = |n: u32, max: u32| -> io::Result<u32> {
        if n <= max {
            Ok(n)
        } else {
            Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("compression level {n} is out of range for {encoder:?}"),
            ))
        }
    };
    match encoder {
        Encoder::Raw => Ok(src.to_vec()),
        Encoder::Gzip(n) => {
            let n = level(n, 9)?;
            let mut enc = flate2::write::GzEncoder::new(
                Vec::with_capacity(src.len() / 3 + 32),
                flate2::Compression::new(n),
            );
            enc.write_all(src)?;
            enc.finish()
        },
        Encoder::Bzip2(n) => {
            let n = level(n, 9)?.max(1);
            let mut enc = bzip2::write::BzEncoder::new(
                Vec::with_capacity(src.len() / 3 + 64),
                bzip2::Compression::new(n),
            );
            enc.write_all(src)?;
            enc.finish()
        },
        Encoder::Lzma(n) => {
            let n = level(n, 9)?;
            let options = lzma_rust2::XzOptions::with_preset(n);
            let mut enc =
                lzma_rust2::XzWriter::new(Vec::with_capacity(src.len() / 3 + 64), options)?;
            enc.write_all(src)?;
            enc.finish()
        },
        Encoder::Rans4x8(order) => rans4x8::encode(order, src),
        Encoder::RansNx16(flags) => rans_nx16::encode(src, flags),
    }
}

fn read_all(reader: impl Read, raw_size: usize, name: &str) -> io::Result<Vec<u8>> {
    let mut dst = Vec::with_capacity(raw_size.min(MAX_PREALLOC_BYTES));
    let limit = (raw_size as u64).saturating_add(1);
    reader
        .take(limit)
        .read_to_end(&mut dst)
        .map_err(|e| invalid_data(format!("invalid {name} block: {e}")))?;
    Ok(dst)
}

/// Scales symbol counts to frequencies that sum to exactly `total`, keeping every symbol that
/// occurs at a frequency of at least 1. All-zero counts give all-zero frequencies.
///
/// `total` must be at least 256 so that every symbol can keep a non-zero frequency.
pub(crate) fn normalize_frequencies(counts: &[u32; 256], total: u32) -> [u32; 256] {
    let mut freq = [0u32; 256];
    let sum: u64 = counts.iter().map(|&c| u64::from(c)).sum();
    if sum == 0 {
        return freq;
    }
    let mut assigned: i64 = 0;
    let mut max_sym = 0;
    for (s, (&c, f)) in counts.iter().zip(&mut freq).enumerate() {
        if c == 0 {
            continue;
        }
        *f = ((u64::from(c) * u64::from(total) / sum) as u32).max(1);
        assigned += i64::from(*f);
        if c > counts[max_sym] {
            max_sym = s;
        }
    }
    let mut diff = i64::from(total) - assigned;
    if diff >= 0 || i64::from(freq[max_sym]) + diff >= 1 {
        freq[max_sym] = (i64::from(freq[max_sym]) + diff) as u32;
        return freq;
    }
    // Symbols raised to the minimum frequency pushed the sum over the total: take the excess
    // from the largest frequencies.
    while diff < 0 {
        let (s, &f) = freq
            .iter()
            .enumerate()
            .max_by_key(|&(_, &f)| f)
            .expect("frequency table is not empty");
        let take = (i64::from(f) - 1).min(-diff);
        freq[s] = (i64::from(f) - take) as u32;
        diff += take;
    }
    freq
}

/// Deterministic test inputs shared by the codec tests.
#[cfg(test)]
pub(crate) mod test_data {
    /// xorshift64* generator.
    pub(crate) struct Rng(pub(crate) u64);

    impl Rng {
        pub(crate) fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
        }
    }

    /// Inputs of many sizes and symbol distributions: empty, single bytes, constant runs, few
    /// symbols, skewed text-like data, uniform bytes and long runs.
    pub(crate) fn inputs() -> Vec<Vec<u8>> {
        let mut rng = Rng(0x1234_5678_9abc_def1);
        let mut out: Vec<Vec<u8>> = vec![
            Vec::new(),
            vec![0],
            vec![255],
            vec![7; 3],
            vec![0; 5000],
            b"ACGT".to_vec(),
            (0..=255).collect(),
            (0..=255).rev().cycle().take(3000).collect(),
        ];
        for &len in &[
            1usize, 2, 3, 4, 5, 7, 8, 15, 16, 17, 31, 33, 100, 1000, 1001, 4097, 70_000,
        ] {
            out.push(
                (0..len)
                    .map(|_| b"ACGTN"[(rng.next() % 5) as usize])
                    .collect(),
            );
            out.push((0..len).map(|_| rng.next() as u8).collect());
            out.push(
                (0..len)
                    .map(|_| {
                        let r = rng.next() % 100;
                        if r < 70 { b'F' } else { b'!' + (r % 40) as u8 }
                    })
                    .collect(),
            );
            let mut runs = Vec::with_capacity(len);
            while runs.len() < len {
                let b = (rng.next() % 4) as u8;
                let n = 1 + (rng.next() % 40) as usize;
                runs.extend(std::iter::repeat_n(b, n.min(len - runs.len())));
            }
            out.push(runs);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_encoder_round_trips() {
        let encoders = [
            Encoder::Raw,
            Encoder::Gzip(1),
            Encoder::Gzip(9),
            Encoder::Bzip2(9),
            Encoder::Lzma(1),
            Encoder::Rans4x8(rans4x8::Order::Zero),
            Encoder::Rans4x8(rans4x8::Order::One),
            Encoder::RansNx16(0),
            Encoder::RansNx16(rans_nx16::ORDER | rans_nx16::X32),
        ];
        for data in test_data::inputs() {
            for encoder in encoders {
                let packed = compress(encoder, &data).unwrap();
                let unpacked = decompress(encoder.method(), &packed, data.len())
                    .unwrap_or_else(|e| panic!("{encoder:?}, {} bytes: {e}", data.len()));
                assert!(unpacked == data, "{encoder:?}, {} bytes", data.len());
            }
        }
    }

    #[test]
    fn frequencies_sum_to_total() {
        let mut counts = [0u32; 256];
        for (i, c) in counts.iter_mut().enumerate() {
            *c = if i == 7 { 1_000_000 } else { 1 };
        }
        for total in [1 << 10, 1 << 12] {
            let f = normalize_frequencies(&counts, total);
            assert_eq!(f.iter().sum::<u32>(), total);
            assert!(f.iter().all(|&x| x >= 1));
        }
        assert_eq!(normalize_frequencies(&[0; 256], 4096), [0; 256]);
    }

    #[test]
    fn decompress_rejects_oversized_raw_size_and_bombs() {
        let zeros = vec![0u8; 1 << 20];
        for encoder in [Encoder::Gzip(6), Encoder::Bzip2(9), Encoder::Lzma(1)] {
            let packed = compress(encoder, &zeros).unwrap();
            let err = decompress(encoder.method(), &packed, 16).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{encoder:?}");

            let err =
                decompress(encoder.method(), &packed, crate::num::MAX_STREAM_SIZE + 1).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{encoder:?}");
        }
        let err = decompress(
            CompressionMethod::Raw,
            b"abc",
            crate::num::MAX_STREAM_SIZE + 1,
        )
        .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }
}
