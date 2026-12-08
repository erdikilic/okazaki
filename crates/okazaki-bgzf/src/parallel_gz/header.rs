//! Gzip member header parser (RFC 1952).

use std::io;

use zlib_rs::crc32;

/// Parses a standard RFC 1952 gzip header from `data`, returning the byte offset where
/// the raw DEFLATE bitstream starts.
///
/// Optional `FEXTRA`, `FNAME`, `FCOMMENT`, and `FHCRC` fields are skipped; `FHCRC` is verified.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if the magic bytes or compression method are wrong,
/// reserved flag bits are set, or the header CRC-16 does not match. As in zlib and the sequential
/// `gz::Reader`, the magic bytes are checked once `data` holds both of them, and the compression
/// method together with the flags once `data` holds those. Otherwise returns
/// [`io::ErrorKind::UnexpectedEof`] if `data` is shorter than the 10-byte fixed header or ends
/// inside an optional field.
pub(crate) fn parse_gzip_header(data: &[u8]) -> io::Result<usize> {
    if data.len() >= 2 && (data[0] != 0x1f || data[1] != 0x8b) || data.len() >= 4 && data[2] != 0x08
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid gzip header",
        ));
    }
    if data.len() >= 4 && data[3] & 0xe0 != 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "reserved gzip header flags set",
        ));
    }
    if data.len() < 10 {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "truncated gzip header",
        ));
    }
    let flg = data[3];
    if (flg & 0xe0) != 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "reserved gzip header flags set",
        ));
    }
    let mut pos = 10usize;
    if (flg & 0x04) != 0 {
        // FEXTRA
        if pos + 2 > data.len() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated gzip FEXTRA",
            ));
        }
        let xlen = usize::from(u16::from_le_bytes([data[pos], data[pos + 1]]));
        pos += 2 + xlen;
        if pos > data.len() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated gzip FEXTRA payload",
            ));
        }
    }
    if (flg & 0x08) != 0 {
        // FNAME (NUL-terminated)
        let nul = data[pos.min(data.len())..]
            .iter()
            .position(|&b| b == 0)
            .ok_or_else(|| io::Error::new(io::ErrorKind::UnexpectedEof, "truncated gzip FNAME"))?;
        pos += nul + 1;
    }
    if (flg & 0x10) != 0 {
        // FCOMMENT (NUL-terminated)
        let nul = data[pos.min(data.len())..]
            .iter()
            .position(|&b| b == 0)
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::UnexpectedEof, "truncated gzip FCOMMENT")
            })?;
        pos += nul + 1;
    }
    if (flg & 0x02) != 0 {
        // FHCRC: low 16 bits of the CRC-32 of every header byte preceding it.
        if pos + 2 > data.len() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated gzip FHCRC",
            ));
        }
        let stored = u16::from_le_bytes([data[pos], data[pos + 1]]);
        let computed = (crc32::crc32(0, &data[..pos]) & 0xffff) as u16;
        if stored != computed {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "gzip header CRC-16 mismatch",
            ));
        }
        pos += 2;
    }
    Ok(pos)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_crc16_is_validated() {
        let mut hdr = vec![0x1f, 0x8b, 0x08, 0x02, 0, 0, 0, 0, 0, 0xff];
        let crc = (crc32::crc32(0, &hdr) & 0xffff) as u16;
        hdr.extend_from_slice(&crc.to_le_bytes());
        assert_eq!(parse_gzip_header(&hdr).unwrap(), 12);
        let n = hdr.len();
        hdr[n - 1] ^= 0xff;
        assert_eq!(
            parse_gzip_header(&hdr).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
    }
}
