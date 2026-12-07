//! Byte-level readers shared by the container parser and the block codecs.
//!
//! CRAM stores integers in three variable-length forms: ITF8 (up to 32 bits in at most five
//! bytes), LTF8 (up to 64 bits in at most nine bytes) and, in the CRAM 3.1 codecs, uint7 (seven
//! bits per byte, big-endian, high bit set on all but the last byte).

use std::io;

pub(crate) fn invalid_data(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

pub(crate) fn eof(what: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        format!("unexpected end of data while reading {what}"),
    )
}

/// Largest decoded stream size accepted by the codecs (1 GiB). Larger declared sizes are treated
/// as corrupt input rather than allocated.
pub(crate) const MAX_STREAM_SIZE: usize = 1 << 30;

/// Largest number of items reserved up front for a count read from the input; larger
/// collections grow as their items are decoded, so a corrupt count cannot force a large
/// allocation.
pub(crate) const MAX_PREALLOC_ITEMS: usize = 1 << 16;

/// Largest byte buffer reserved up front for a declared uncompressed size.
pub(crate) const MAX_PREALLOC_BYTES: usize = 4 << 20;

/// Checks a declared decoded size against [`MAX_STREAM_SIZE`].
pub(crate) fn stream_size(n: usize) -> io::Result<usize> {
    if n > MAX_STREAM_SIZE {
        Err(invalid_data(format!(
            "declared size of {n} bytes exceeds the limit of {MAX_STREAM_SIZE}"
        )))
    } else {
        Ok(n)
    }
}

pub(crate) fn split_off<'a>(src: &mut &'a [u8], len: usize) -> io::Result<&'a [u8]> {
    if len > src.len() {
        return Err(eof("a length-prefixed field"));
    }
    let (head, tail) = src.split_at(len);
    *src = tail;
    Ok(head)
}

pub(crate) fn read_u8(src: &mut &[u8]) -> io::Result<u8> {
    let (&b, rest) = src.split_first().ok_or_else(|| eof("a byte"))?;
    *src = rest;
    Ok(b)
}

pub(crate) fn read_array<const N: usize>(src: &mut &[u8]) -> io::Result<[u8; N]> {
    let (head, rest) = src
        .split_first_chunk::<N>()
        .ok_or_else(|| eof("a fixed-size field"))?;
    *src = rest;
    Ok(*head)
}

pub(crate) fn read_u16_le(src: &mut &[u8]) -> io::Result<u16> {
    read_array(src).map(u16::from_le_bytes)
}

pub(crate) fn read_u32_le(src: &mut &[u8]) -> io::Result<u32> {
    read_array(src).map(u32::from_le_bytes)
}

pub(crate) fn read_i32_le(src: &mut &[u8]) -> io::Result<i32> {
    read_array(src).map(i32::from_le_bytes)
}

/// Decodes an ITF8 integer given its first byte and a source of continuation bytes.
fn itf8_from(b0: u8, mut next: impl FnMut() -> io::Result<u8>) -> io::Result<i32> {
    let b0 = u32::from(b0);
    let n = if b0 & 0x80 == 0 {
        b0
    } else if b0 & 0x40 == 0 {
        ((b0 & 0x7f) << 8) | u32::from(next()?)
    } else if b0 & 0x20 == 0 {
        let b1 = u32::from(next()?);
        let b2 = u32::from(next()?);
        ((b0 & 0x3f) << 16) | (b1 << 8) | b2
    } else if b0 & 0x10 == 0 {
        let b1 = u32::from(next()?);
        let b2 = u32::from(next()?);
        let b3 = u32::from(next()?);
        ((b0 & 0x1f) << 24) | (b1 << 16) | (b2 << 8) | b3
    } else {
        let b1 = u32::from(next()?);
        let b2 = u32::from(next()?);
        let b3 = u32::from(next()?);
        let b4 = u32::from(next()?);
        ((b0 & 0x0f) << 28) | (b1 << 20) | (b2 << 12) | (b3 << 4) | (b4 & 0x0f)
    };
    Ok(n as i32)
}

pub(crate) fn read_itf8(src: &mut &[u8]) -> io::Result<i32> {
    let b0 = read_u8(src)?;
    itf8_from(b0, || read_u8(src))
}

/// Reads an ITF8 integer that must be non-negative, such as a length or a count.
pub(crate) fn read_itf8_usize(src: &mut &[u8]) -> io::Result<usize> {
    let n = read_itf8(src)?;
    usize::try_from(n).map_err(|_| invalid_data(format!("negative length or count: {n}")))
}

pub(crate) fn read_ltf8(src: &mut &[u8]) -> io::Result<i64> {
    let b0 = read_u8(src)?;
    let extra = b0.leading_ones() as usize;
    let mut n = if extra >= 8 {
        0
    } else {
        // The bits below the length prefix belong to the value.
        u64::from(b0) & (0xff >> (extra + 1))
    };
    for _ in 0..extra {
        n = (n << 8) | u64::from(read_u8(src)?);
    }
    Ok(n as i64)
}

pub(crate) fn read_uint7(src: &mut &[u8]) -> io::Result<u32> {
    let mut n: u32 = 0;
    for _ in 0..5 {
        let b = read_u8(src)?;
        if n > (u32::MAX >> 7) {
            return Err(invalid_data("uint7 value exceeds u32::MAX"));
        }
        n = (n << 7) | u32::from(b & 0x7f);
        if b & 0x80 == 0 {
            return Ok(n);
        }
    }
    Err(invalid_data("uint7 value longer than 5 bytes"))
}

pub(crate) fn read_uint7_usize(src: &mut &[u8]) -> io::Result<usize> {
    read_uint7(src).map(|n| n as usize)
}

/// Appends an ITF8 integer.
pub(crate) fn write_itf8(dst: &mut Vec<u8>, n: i32) {
    let u = n as u32;
    if u < 0x80 {
        dst.push(u as u8);
    } else if u < 0x4000 {
        dst.extend_from_slice(&[0x80 | (u >> 8) as u8, u as u8]);
    } else if u < 0x20_0000 {
        dst.extend_from_slice(&[0xc0 | (u >> 16) as u8, (u >> 8) as u8, u as u8]);
    } else if u < 0x1000_0000 {
        dst.extend_from_slice(&[
            0xe0 | (u >> 24) as u8,
            (u >> 16) as u8,
            (u >> 8) as u8,
            u as u8,
        ]);
    } else {
        dst.extend_from_slice(&[
            0xf0 | (u >> 28) as u8,
            (u >> 20) as u8,
            (u >> 12) as u8,
            (u >> 4) as u8,
            (u & 0x0f) as u8,
        ]);
    }
}

/// Appends an LTF8 integer.
pub(crate) fn write_ltf8(dst: &mut Vec<u8>, n: i64) {
    let u = n as u64;
    // `k` extra bytes hold 7 * (k + 1) value bits: 7 - k in the first byte after its length
    // prefix of `k` one bits, and 8 in each extra byte. Nine bytes hold all 64 bits.
    let k = if u < 1 << 7 {
        0
    } else if u < 1 << 14 {
        1
    } else if u < 1 << 21 {
        2
    } else if u < 1 << 28 {
        3
    } else if u < 1 << 35 {
        4
    } else if u < 1 << 42 {
        5
    } else if u < 1 << 49 {
        6
    } else if u < 1 << 56 {
        7
    } else {
        8
    };
    if k == 8 {
        dst.push(0xff);
        dst.extend_from_slice(&u.to_be_bytes());
        return;
    }
    let prefix = !(0xffu8 >> k);
    let first = prefix | (u >> (8 * k)) as u8;
    dst.push(first);
    for i in (0..k).rev() {
        dst.push((u >> (8 * i)) as u8);
    }
}

/// Appends a uint7 integer: seven bits per byte, most significant group first.
pub(crate) fn write_uint7(dst: &mut Vec<u8>, n: u32) {
    let mut groups = 1;
    while groups < 5 && n >> (7 * groups) != 0 {
        groups += 1;
    }
    for i in (0..groups).rev() {
        let b = ((n >> (7 * i)) & 0x7f) as u8;
        dst.push(if i > 0 { b | 0x80 } else { b });
    }
}

/// Computes the IEEE CRC-32 checksum of `data`.
#[inline]
pub(crate) fn crc32(data: &[u8]) -> u32 {
    #[cfg(feature = "libdeflate")]
    {
        let mut crc = libdeflater::Crc::new();
        crc.update(data);
        crc.sum()
    }
    #[cfg(not(feature = "libdeflate"))]
    {
        zlib_rs::crc32::crc32(0, data)
    }
}

/// Appends `v` formatted in base 10 without heap allocation.
#[inline]
pub(crate) fn push_u64(dst: &mut Vec<u8>, mut v: u64) {
    let mut buf = [0u8; 20];
    let mut i = buf.len();
    loop {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    dst.extend_from_slice(&buf[i..]);
}

/// Appends `v` formatted in base 10 without heap allocation.
#[inline]
pub(crate) fn push_i64(dst: &mut Vec<u8>, v: i64) {
    if v < 0 {
        dst.push(b'-');
    }
    push_u64(dst, v.unsigned_abs());
}

/// Streaming reader for the container header, which is parsed before its length is known and
/// whose bytes are covered by a CRC32.
pub(crate) struct CrcReader<'a, R> {
    inner: &'a mut R,
    #[cfg(feature = "libdeflate")]
    crc: libdeflater::Crc,
    #[cfg(not(feature = "libdeflate"))]
    crc: u32,
}

impl<'a, R: io::Read> CrcReader<'a, R> {
    pub(crate) fn new(inner: &'a mut R) -> Self {
        Self {
            inner,
            #[cfg(feature = "libdeflate")]
            crc: libdeflater::Crc::new(),
            #[cfg(not(feature = "libdeflate"))]
            crc: 0,
        }
    }

    pub(crate) fn update(&mut self, bytes: &[u8]) {
        #[cfg(feature = "libdeflate")]
        self.crc.update(bytes);
        #[cfg(not(feature = "libdeflate"))]
        {
            self.crc = zlib_rs::crc32::crc32(self.crc, bytes);
        }
    }

    pub(crate) fn sum(&self) -> u32 {
        #[cfg(feature = "libdeflate")]
        {
            self.crc.sum()
        }
        #[cfg(not(feature = "libdeflate"))]
        {
            self.crc
        }
    }

    pub(crate) fn read_exact(&mut self, buf: &mut [u8]) -> io::Result<()> {
        self.inner.read_exact(buf)?;
        self.update(buf);
        Ok(())
    }

    pub(crate) fn read_u8(&mut self) -> io::Result<u8> {
        let mut b = [0; 1];
        self.read_exact(&mut b)?;
        Ok(b[0])
    }

    pub(crate) fn read_itf8(&mut self) -> io::Result<i32> {
        let b0 = self.read_u8()?;
        itf8_from(b0, || self.read_u8())
    }

    pub(crate) fn read_ltf8(&mut self) -> io::Result<i64> {
        let b0 = self.read_u8()?;
        let extra = b0.leading_ones() as usize;
        let mut buf = [0u8; 9];
        buf[0] = b0;
        self.read_exact(&mut buf[1..=extra])?;
        read_ltf8(&mut &buf[..=extra])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itf8_round_values() {
        let cases: &[(&[u8], i32)] = &[
            (&[0x00], 0),
            (&[0x7f], 127),
            (&[0x80, 0x80], 128),
            (&[0xbf, 0xff], 0x3fff),
            (&[0xc0, 0x40, 0x00], 0x4000),
            (&[0xe0, 0x20, 0x00, 0x00], 0x0020_0000),
            (&[0xf1, 0x00, 0x00, 0x00, 0x00], 0x1000_0000),
            (&[0xff, 0xff, 0xff, 0xff, 0x0f], -1),
        ];
        for &(bytes, expected) in cases {
            let mut src = bytes;
            assert_eq!(read_itf8(&mut src).unwrap(), expected, "{bytes:02x?}");
            assert!(src.is_empty());
        }
    }

    #[test]
    fn ltf8_round_values() {
        let cases: &[(&[u8], i64)] = &[
            (&[0x00], 0),
            (&[0x7f], 127),
            (&[0x80, 0x80], 128),
            (&[0xc0, 0x40, 0x00], 0x4000),
            (&[0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff], -1),
            (&[0xfe, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00], 1 << 48),
        ];
        for &(bytes, expected) in cases {
            let mut src = bytes;
            assert_eq!(read_ltf8(&mut src).unwrap(), expected, "{bytes:02x?}");
            assert!(src.is_empty());
        }
    }

    #[test]
    fn uint7_values() {
        let mut src: &[u8] = &[0x00, 0x7f, 0x81, 0x00, 0x82, 0x80, 0x01];
        assert_eq!(read_uint7(&mut src).unwrap(), 0);
        assert_eq!(read_uint7(&mut src).unwrap(), 127);
        assert_eq!(read_uint7(&mut src).unwrap(), 128);
        assert_eq!(read_uint7(&mut src).unwrap(), (2 << 14) | 1);
        assert!(read_uint7(&mut &[0x80u8][..]).is_err());
        // Five-byte value with upper bits > 0x8f overflows u32.
        let mut overflow = &[0x90u8, 0x80, 0x80, 0x80, 0x00][..];
        let err = read_uint7(&mut overflow).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        // Five-byte u32::MAX (leading byte 0x8f) succeeds.
        let mut max = &[0x8fu8, 0xff, 0xff, 0xff, 0x7f][..];
        assert_eq!(read_uint7(&mut max).unwrap(), u32::MAX);
    }

    #[test]
    fn itf8_and_ltf8_writers_round_trip() {
        let ints = [
            0,
            1,
            127,
            128,
            0x3fff,
            0x4000,
            0x1f_ffff,
            0x20_0000,
            0x0fff_ffff,
        ];
        for n in ints
            .into_iter()
            .chain([0x1000_0000, i32::MAX, -1, -2, i32::MIN])
        {
            let mut buf = Vec::new();
            write_itf8(&mut buf, n);
            let mut src = buf.as_slice();
            assert_eq!(read_itf8(&mut src).unwrap(), n);
            assert!(src.is_empty());
        }
        for shift in (0..64).step_by(7) {
            for n in [
                1i64 << shift,
                (1i64 << shift).wrapping_sub(1),
                (1i64 << shift).wrapping_neg(),
                i64::MAX,
                i64::MIN,
            ] {
                let mut buf = Vec::new();
                write_ltf8(&mut buf, n);
                let mut src = buf.as_slice();
                assert_eq!(read_ltf8(&mut src).unwrap(), n);
                assert!(src.is_empty());
            }
        }
    }

    #[test]
    fn uint7_writer_round_trips() {
        for n in [
            0u32,
            1,
            127,
            128,
            16_383,
            16_384,
            1 << 21,
            1 << 28,
            u32::MAX,
        ] {
            let mut buf = Vec::new();
            write_uint7(&mut buf, n);
            let mut src = buf.as_slice();
            assert_eq!(read_uint7(&mut src).unwrap(), n);
            assert!(src.is_empty());
        }
    }
}
