//! rANS Nx16 encoder and decoder (CRAM 3.1 block compression method 5).
//!
//! The first byte holds format flags:
//!
//! | bit    | name   | meaning                                                         |
//! |--------|--------|-----------------------------------------------------------------|
//! | `0x01` | ORDER  | order-1 (previous byte) context model instead of order 0        |
//! | `0x04` | X32    | 32 interleaved rANS states instead of 4                         |
//! | `0x08` | STRIPE | data split into N byte-interleaved sub-streams, each encoded separately |
//! | `0x10` | NOSZ   | the uncompressed size is not stored and comes from the caller   |
//! | `0x20` | CAT    | data stored uncompressed                                        |
//! | `0x40` | RLE    | run-length transform applied before entropy coding              |
//! | `0x80` | PACK   | 2, 4 or 8 symbols packed per byte before entropy coding         |
//!
//! States are 32-bit and renormalised 16 bits at a time; order-0 frequencies sum to 4096 and
//! order-1 frequencies to 1024 or 4096.

mod decode;
mod encode;

#[cfg(test)]
pub(crate) use decode::decode;
pub(crate) use decode::decode_limited;
pub(super) use decode::{Pack, decode_stripes};
pub(crate) use encode::encode;
pub(super) use encode::pack;

/// Flag: order-1 context model.
pub const ORDER: u8 = 0x01;
/// Flag: 32 interleaved states.
pub const X32: u8 = 0x04;
/// Flag: byte-interleaved sub-streams (the encoder writes four; the decoder reads any number).
pub const STRIPE: u8 = 0x08;
/// Flag: the uncompressed size is not stored.
pub const NOSZ: u8 = 0x10;
/// Flag: data stored uncompressed.
pub const CAT: u8 = 0x20;
/// Flag: run-length transform.
pub const RLE: u8 = 0x40;
/// Flag: symbol packing.
pub const PACK: u8 = 0x80;

const RANS_L: u32 = 1 << 15;

#[cfg(test)]
mod tests {
    use std::io;

    use super::*;
    use crate::codecs::test_data::inputs;

    /// Frequencies whose sum does not fit in 32 bits are rejected.
    #[test]
    fn frequency_sum_overflow_is_an_error() {
        // Order 0, 4 bytes; symbols 65 and 66 with frequencies 2^32 - 1 and 4097, which sum to
        // 4096 modulo 2^32.
        let src = [
            0, 4, 65, 66, 0, 0, 0x8f, 0xff, 0xff, 0xff, 0x7f, 0xa0, 0x01, 0, 0, 0, 0, 0, 0, 0, 0,
        ];
        let err = decode(&src, 0).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn round_trips_with_every_flag_combination() {
        for data in inputs() {
            for flags in 0..=255u8 {
                if flags & 0x02 != 0 {
                    continue;
                }
                let packed = encode(&data, flags).unwrap();
                let size = if flags & NOSZ != 0 { data.len() } else { 0 };
                let unpacked = decode(&packed, size).unwrap_or_else(|e| {
                    panic!("flags {flags:#04x}, {} bytes: {e}", data.len());
                });
                assert!(unpacked == data, "flags {flags:#04x}, {} bytes", data.len());
            }
        }
    }
}
