//! Pluggable DEFLATE/Inflate + CRC-32 codec backends with reusable per-thread state.

use std::io;

#[cfg(not(any(feature = "libdeflate", feature = "zlib-rs")))]
compile_error!(
    "okazaki-bgzf needs a DEFLATE codec: enable the `libdeflate` feature (default) or the \
     pure-Rust `zlib-rs` feature, for example `--no-default-features --features zlib-rs`"
);

/// BGZF DEFLATE compression level.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct CompressionLevel(u8);

impl CompressionLevel {
    /// Default balanced compression level (6, matching gzip/htslib/noodles).
    pub const DEFAULT: Self = Self(6);
    /// Fastest compression level.
    pub const FAST: Self = Self(1);
    /// Maximum compression level supported by the active backend.
    #[cfg(feature = "libdeflate")]
    pub const MAX: Self = Self(12);
    /// Maximum compression level supported by the active backend.
    #[cfg(not(feature = "libdeflate"))]
    pub const MAX: Self = Self(9);
    /// Stored (uncompressed) DEFLATE blocks.
    pub const NONE: Self = Self(0);

    /// Creates a compression level if it is within the active backend's valid range.
    pub const fn new(level: u8) -> Option<Self> {
        if level <= Self::MAX.0 {
            Some(Self(level))
        } else {
            None
        }
    }

    /// Returns the numeric level.
    #[inline]
    pub const fn get(self) -> u8 {
        self.0
    }
}

impl Default for CompressionLevel {
    fn default() -> Self {
        Self::DEFAULT
    }
}

impl TryFrom<u8> for CompressionLevel {
    type Error = io::Error;

    fn try_from(value: u8) -> Result<Self, Self::Error> {
        Self::new(value).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "invalid BGZF compression level {value} (expected 0..={})",
                    Self::MAX.0
                ),
            )
        })
    }
}

// ============================================================================
// libdeflate backend (default, C + SIMD, whole-buffer reusable state)
// ============================================================================
#[cfg(feature = "libdeflate")]
mod imp {
    use std::io;

    use super::CompressionLevel;

    #[inline]
    pub(crate) fn crc32(src: &[u8]) -> u32 {
        let mut crc = libdeflater::Crc::new();
        crc.update(src);
        crc.sum()
    }

    pub(crate) struct Decoder {
        inner: libdeflater::Decompressor,
    }

    impl Decoder {
        #[inline]
        pub(crate) fn new() -> Self {
            Self {
                inner: libdeflater::Decompressor::new(),
            }
        }

        /// Inflates raw DEFLATE `src` into exact-sized `dst` and optionally verifies CRC-32.
        #[inline]
        pub(crate) fn inflate_block(
            &mut self,
            src: &[u8],
            dst: &mut [u8],
            expected_crc32: u32,
            verify_crc: bool,
        ) -> io::Result<()> {
            if dst.is_empty() {
                // Empty BGZF block (e.g. EOF marker): still verify CRC32 == 0 and valid deflate.
                let mut dummy = [0u8; 0];
                let n = self
                    .inner
                    .deflate_decompress(src, &mut dummy)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
                if n != 0 || (verify_crc && expected_crc32 != 0) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid empty BGZF block",
                    ));
                }
                return Ok(());
            }

            let actual = self
                .inner
                .deflate_decompress(src, dst)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            if actual != dst.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "BGZF block ISIZE mismatch: expected {}, got {actual}",
                        dst.len()
                    ),
                ));
            }
            if verify_crc && crc32(dst) != expected_crc32 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BGZF block CRC-32 checksum mismatch",
                ));
            }
            Ok(())
        }
    }

    pub(crate) struct RawEncoder {
        inner: libdeflater::Compressor,
    }

    impl RawEncoder {
        #[inline]
        pub(crate) fn new(level: CompressionLevel) -> Self {
            let lvl = libdeflater::CompressionLvl::new(i32::from(level.get()))
                .expect("CompressionLevel is pre-validated");
            Self {
                inner: libdeflater::Compressor::new(lvl),
            }
        }

        #[inline]
        pub(crate) fn compress_bound(&mut self, len: usize) -> usize {
            self.inner.deflate_compress_bound(len)
        }

        /// Compresses `src` with raw DEFLATE into `dst`, returning `(compressed_len, crc32)`.
        #[inline]
        pub(crate) fn deflate_block(
            &mut self,
            src: &[u8],
            dst: &mut [u8],
        ) -> io::Result<(usize, u32)> {
            let n = self
                .inner
                .deflate_compress(src, dst)
                .map_err(|e| io::Error::other(format!("BGZF compression failed: {e:?}")))?;
            Ok((n, crc32(src)))
        }
    }
}

// ============================================================================
// Pure-Rust zlib-rs fallback backend
// ============================================================================
#[cfg(all(not(feature = "libdeflate"), feature = "zlib-rs"))]
mod imp {
    use std::io;

    use zlib_rs::{Deflate, DeflateFlush, Inflate, InflateFlush, Status, compress_bound};

    use super::CompressionLevel;

    #[inline]
    pub(crate) fn crc32(src: &[u8]) -> u32 {
        zlib_rs::crc32::crc32(0, src)
    }

    pub(crate) struct Decoder {
        inner: Inflate,
    }

    impl Decoder {
        pub(crate) fn new() -> Self {
            Self {
                inner: Inflate::new(false, 15),
            }
        }

        pub(crate) fn inflate_block(
            &mut self,
            src: &[u8],
            dst: &mut [u8],
            expected_crc32: u32,
            verify_crc: bool,
        ) -> io::Result<()> {
            self.inner.reset(false);
            let status = self
                .inner
                .decompress(src, dst, InflateFlush::Finish)
                .map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, "deflate inflate failed")
                })?;
            if status != Status::StreamEnd || self.inner.total_out() as usize != dst.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BGZF block inflate size mismatch",
                ));
            }
            if verify_crc && crc32(dst) != expected_crc32 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BGZF block CRC-32 checksum mismatch",
                ));
            }
            Ok(())
        }
    }

    pub(crate) struct RawEncoder {
        inner: Deflate,
    }

    impl RawEncoder {
        pub(crate) fn new(level: CompressionLevel) -> Self {
            Self {
                inner: Deflate::new(i32::from(level.get()), false, 15),
            }
        }

        #[inline]
        pub(crate) fn compress_bound(&mut self, len: usize) -> usize {
            compress_bound(len)
        }

        pub(crate) fn deflate_block(
            &mut self,
            src: &[u8],
            dst: &mut [u8],
        ) -> io::Result<(usize, u32)> {
            self.inner.reset();
            let status = self
                .inner
                .compress(src, dst, DeflateFlush::Finish)
                .map_err(|_| io::Error::other("BGZF compression failed"))?;
            if status != Status::StreamEnd {
                return Err(io::Error::other("BGZF compression did not finish"));
            }
            let n = self.inner.total_out() as usize;
            Ok((n, crc32(src)))
        }
    }
}

// ============================================================================
// Placeholder when no codec feature is enabled
// ============================================================================
// The `compile_error!` above rejects this configuration; these declarations only keep the rest
// of the crate type-checking so that the feature error is the single diagnostic reported.
#[cfg(not(any(feature = "libdeflate", feature = "zlib-rs")))]
mod imp {
    use std::io;

    use super::CompressionLevel;

    pub(crate) fn crc32(_src: &[u8]) -> u32 {
        0
    }

    pub(crate) struct Decoder;

    impl Decoder {
        pub(crate) fn new() -> Self {
            Self
        }

        pub(crate) fn inflate_block(
            &mut self,
            _src: &[u8],
            _dst: &mut [u8],
            _expected_crc32: u32,
            _verify_crc: bool,
        ) -> io::Result<()> {
            Err(io::Error::from(io::ErrorKind::Unsupported))
        }
    }

    pub(crate) struct RawEncoder;

    impl RawEncoder {
        pub(crate) fn new(_level: CompressionLevel) -> Self {
            Self
        }

        pub(crate) fn compress_bound(&mut self, len: usize) -> usize {
            len
        }

        pub(crate) fn deflate_block(
            &mut self,
            _src: &[u8],
            _dst: &mut [u8],
        ) -> io::Result<(usize, u32)> {
            Err(io::Error::from(io::ErrorKind::Unsupported))
        }
    }
}

/// Writes a single final RFC 1951 stored DEFLATE block (`BFINAL=1, BTYPE=00`) for `src`
/// (`src.len() <= u16::MAX`) into `dst[..src.len() + 5]`.
#[inline]
pub(crate) fn write_stored_block(src: &[u8], dst: &mut [u8]) {
    let len = src.len() as u16;
    let nlen = !len;
    dst[0] = 0x01;
    dst[1..3].copy_from_slice(&len.to_le_bytes());
    dst[3..5].copy_from_slice(&nlen.to_le_bytes());
    dst[5..5 + src.len()].copy_from_slice(src);
}

pub(crate) struct Encoder {
    level: CompressionLevel,
    /// `None` for [`CompressionLevel::NONE`], which writes stored DEFLATE blocks directly.
    inner: Option<imp::RawEncoder>,
    /// Reusable pre-zeroed scratch buffer for stateless block encoding into arbitrary caller
    /// `Vec`s.
    scratch: Vec<u8>,
}

impl Encoder {
    #[inline]
    pub(crate) fn new(level: CompressionLevel) -> Self {
        let inner = (level != CompressionLevel::NONE).then(|| imp::RawEncoder::new(level));
        Self {
            level,
            inner,
            scratch: Vec::new(),
        }
    }

    #[inline]
    pub(crate) fn level(&self) -> CompressionLevel {
        self.level
    }

    #[inline]
    pub(crate) fn compress_bound(&mut self, len: usize) -> usize {
        match self.inner.as_mut() {
            Some(enc) => enc.compress_bound(len),
            None => len + 5,
        }
    }

    /// Compresses `src` with raw DEFLATE into `dst`, returning `(compressed_len, crc32)`.
    #[inline]
    pub(crate) fn deflate_block(&mut self, src: &[u8], dst: &mut [u8]) -> io::Result<(usize, u32)> {
        match self.inner.as_mut() {
            Some(enc) => enc.deflate_block(src, dst),
            None => {
                debug_assert!(src.len() <= u16::MAX as usize);
                write_stored_block(src, dst);
                Ok((src.len() + 5, crc32(src)))
            },
        }
    }

    /// Compresses `src` into the encoder's reusable scratch buffer, returning
    /// `(compressed_slice, crc32)`.
    #[inline]
    pub(crate) fn deflate_to_scratch(&mut self, src: &[u8]) -> io::Result<(&[u8], u32)> {
        let bound = self.compress_bound(src.len());
        if self.scratch.len() < bound {
            self.scratch.resize(bound, 0);
        }
        let (n, crc32) = match self.inner.as_mut() {
            Some(enc) => enc.deflate_block(src, &mut self.scratch[..bound])?,
            None => {
                debug_assert!(src.len() <= u16::MAX as usize);
                write_stored_block(src, &mut self.scratch[..src.len() + 5]);
                (src.len() + 5, crc32(src))
            },
        };
        Ok((&self.scratch[..n], crc32))
    }
}

pub(crate) use imp::{Decoder, crc32};
