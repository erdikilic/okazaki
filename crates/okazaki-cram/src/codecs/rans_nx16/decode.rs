//! rANS Nx16 decoding: order-0 and order-1 entropy decoding, stripes and the RLE and PACK
//! transforms.

use std::io;

use super::{CAT, NOSZ, ORDER, PACK, RANS_L, RLE, STRIPE, X32};
use crate::num::{
    eof, invalid_data, read_u8, read_u16_le, read_u32_le, read_uint7_usize, split_off, stream_size,
};

/// [`decode_limited`] with the global stream size limit.
#[cfg(test)]
pub(crate) fn decode(src: &[u8], size: usize) -> io::Result<Vec<u8>> {
    decode_limited(src, size, crate::num::MAX_STREAM_SIZE)
}

/// Decodes a rANS Nx16 stream.
///
/// `size` is the uncompressed size, used only when the stream does not store its own (the
/// `NOSZ` flag, as in name tokeniser sub-streams and stripes).
///
/// A stream that declares more than `max` decoded bytes is rejected before its output is
/// allocated.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] for malformed streams and
/// [`io::ErrorKind::UnexpectedEof`] for truncated input.
pub(crate) fn decode_limited(src: &[u8], size: usize, max: usize) -> io::Result<Vec<u8>> {
    decode_inner(src, size, max, true)
}

/// Decodes one stripe, whose length is known exactly.
fn decode_no_stripe(src: &[u8], size: usize) -> io::Result<Vec<u8>> {
    decode_inner(src, size, size, false)
}

fn decode_inner(
    mut src: &[u8],
    size: usize,
    max: usize,
    allow_stripe: bool,
) -> io::Result<Vec<u8>> {
    let flags = read_u8(&mut src)?;

    let mut len = stream_size(if flags & NOSZ == 0 {
        read_uint7_usize(&mut src)?
    } else {
        size
    })?;
    if len > max {
        return Err(invalid_data(format!(
            "rANS Nx16 stream declares {len} bytes, more than the {max} expected"
        )));
    }

    if flags & STRIPE != 0 {
        if !allow_stripe {
            return Err(invalid_data("nested rANS Nx16 stripe stream"));
        }
        return decode_stripes(&mut src, len, decode_no_stripe);
    }
    let total = len;
    let states = if flags & X32 != 0 { 32 } else { 4 };

    let pack = if flags & PACK != 0 {
        let pack = Pack::read(&mut src)?;
        // Packing only shrinks the data.
        len = read_uint7_usize(&mut src)?;
        if len > total {
            return Err(invalid_data(
                "rANS Nx16 packed size exceeds the stream size",
            ));
        }
        Some(pack)
    } else {
        None
    };
    let packed_len = len;

    let rle = if flags & RLE != 0 {
        // Run-length coding only shrinks the data, and its metadata holds at most the run
        // symbols and one length of up to five bytes per run.
        let meta_len = read_uint7_usize(&mut src)?;
        len = read_uint7_usize(&mut src)?;
        if len > packed_len || meta_len / 2 > packed_len.saturating_mul(5).saturating_add(512) {
            return Err(invalid_data(
                "rANS Nx16 run-length sizes exceed the stream size",
            ));
        }
        let meta = if meta_len & 1 != 0 {
            split_off(&mut src, meta_len / 2)?.to_vec()
        } else {
            let compressed = read_uint7_usize(&mut src)?;
            let mut buf = split_off(&mut src, compressed)?;
            let mut meta = vec![0; meta_len / 2];
            // Compressed run-length metadata uses as many states as the data.
            decode_order0(&mut buf, &mut meta, states)?;
            meta
        };
        Some(meta)
    } else {
        None
    };

    let mut data = vec![0; len];
    if flags & CAT != 0 {
        data.copy_from_slice(split_off(&mut src, len)?);
    } else if len > 0 {
        if flags & ORDER != 0 {
            decode_order1(&mut src, &mut data, states)?;
        } else {
            decode_order0(&mut src, &mut data, states)?;
        }
    }

    if let Some(meta) = rle {
        data = unrle(&data, &meta, packed_len)?;
    }
    if let Some(pack) = pack {
        data = pack.unpack(&data, total)?;
    }
    if data.len() != total {
        return Err(invalid_data("rANS Nx16 output size mismatch"));
    }
    Ok(data)
}

/// Splits `len` bytes into `n` byte-interleaved stripes: stripe `j` holds bytes `j`, `j + n`,
/// `j + 2n`, and so on. Each stripe is encoded as an independent stream preceded by a table of
/// compressed sizes.
pub(in crate::codecs) fn decode_stripes(
    src: &mut &[u8],
    len: usize,
    decode_one: fn(&[u8], usize) -> io::Result<Vec<u8>>,
) -> io::Result<Vec<u8>> {
    let n = usize::from(read_u8(src)?);
    if n == 0 {
        return Err(invalid_data("stripe count is zero"));
    }
    let mut sizes = Vec::with_capacity(n);
    for _ in 0..n {
        sizes.push(read_uint7_usize(src)?);
    }
    let mut dst = vec![0; len];
    for (j, &compressed) in sizes.iter().enumerate() {
        let stripe_len = len / n + usize::from(len % n > j);
        let buf = split_off(src, compressed)?;
        let stripe = decode_one(buf, stripe_len)?;
        if stripe.len() != stripe_len {
            return Err(invalid_data("stripe size mismatch"));
        }
        for (k, &b) in stripe.iter().enumerate() {
            dst[k * n + j] = b;
        }
    }
    Ok(dst)
}

/// Symbol packing map: up to 16 distinct symbols stored as 4-, 2- or 1-bit indices, least
/// significant bits first.
#[derive(Debug)]
pub(in crate::codecs) struct Pack {
    map: Vec<u8>,
}

impl Pack {
    pub(in crate::codecs) fn read(src: &mut &[u8]) -> io::Result<Self> {
        let n = match read_u8(src)? {
            0 => 256,
            n => usize::from(n),
        };
        if n > 16 {
            // More than 16 symbols are stored unpacked; no map follows.
            return Ok(Self { map: Vec::new() });
        }
        let map = split_off(src, n)?.to_vec();
        Ok(Self { map })
    }

    pub(in crate::codecs) fn unpack(&self, src: &[u8], len: usize) -> io::Result<Vec<u8>> {
        let per_byte = match self.map.len() {
            0 => {
                if src.len() != len {
                    return Err(invalid_data("unpacked data size mismatch"));
                }
                return Ok(src.to_vec());
            },
            1 => return Ok(vec![self.map[0]; len]),
            2 => 8,
            3..=4 => 4,
            _ => 2,
        };
        let bits = 8 / per_byte;
        let mask = (1u8 << bits) - 1;
        if src.len() < len.div_ceil(per_byte) {
            return Err(eof("packed symbols"));
        }
        let mut dst = vec![0; len];
        for (chunk, &packed) in dst.chunks_mut(per_byte).zip(src) {
            let mut v = packed;
            for d in chunk {
                *d = *self
                    .map
                    .get(usize::from(v & mask))
                    .ok_or_else(|| invalid_data("packed symbol outside the pack map"))?;
                v >>= bits;
            }
        }
        Ok(dst)
    }
}

/// Expands run-length encoded literals. `meta` lists the symbols that carry runs (a count byte,
/// zero meaning 256, then the symbols) followed by the uint7 run lengths, each giving the number
/// of extra copies of the preceding literal.
fn unrle(lit: &[u8], meta: &[u8], len: usize) -> io::Result<Vec<u8>> {
    let mut meta = meta;
    let n = match read_u8(&mut meta)? {
        0 => 256,
        n => usize::from(n),
    };
    let mut is_run = [false; 256];
    for &s in split_off(&mut meta, n)? {
        is_run[usize::from(s)] = true;
    }
    let mut dst = Vec::with_capacity(len);
    for &b in lit {
        if is_run[usize::from(b)] {
            let run = read_uint7_usize(&mut meta)?;
            if dst.len() + run + 1 > len {
                return Err(invalid_data("RLE run exceeds the output size"));
            }
            dst.resize(dst.len() + run + 1, b);
        } else {
            if dst.len() >= len {
                return Err(invalid_data("RLE literals exceed the output size"));
            }
            dst.push(b);
        }
    }
    Ok(dst)
}

/// Reads the run-length encoded symbol alphabet that precedes a frequency table.
fn read_alphabet(src: &mut &[u8]) -> io::Result<[bool; 256]> {
    let mut alphabet = [false; 256];
    let mut rle = 0u8;
    let mut sym = read_u8(src)?;
    loop {
        alphabet[usize::from(sym)] = true;
        if rle > 0 {
            rle -= 1;
            sym = sym
                .checked_add(1)
                .ok_or_else(|| invalid_data("rANS Nx16 alphabet run past symbol 255"))?;
        } else {
            let next = read_u8(src)?;
            if sym.checked_add(1) == Some(next) {
                sym = next;
                rle = read_u8(src)?;
            } else {
                sym = next;
            }
        }
        if sym == 0 {
            return Ok(alphabet);
        }
    }
}

/// Scales frequencies up by a power of two so that they sum to `1 << bits`.
fn normalize(freq: &mut [u32; 256], bits: u32) -> io::Result<()> {
    let target = 1u32 << bits;
    let sum: u64 = freq.iter().map(|&f| u64::from(f)).sum();
    if sum > u64::from(target) {
        return Err(invalid_data("rANS Nx16 frequencies exceed the total"));
    }
    let mut sum = sum as u32;
    if sum == 0 || sum == target {
        return Ok(());
    }
    let mut shift = 0;
    while sum < target {
        sum *= 2;
        shift += 1;
    }
    for f in freq.iter_mut() {
        *f <<= shift;
    }
    Ok(())
}

/// Frequencies, cumulative frequencies and a reverse lookup for one context.
struct Table {
    freq: [u32; 256],
    cum: [u32; 256],
    lookup: Vec<u8>,
}

impl Table {
    fn new(freq: [u32; 256], bits: u32) -> io::Result<Self> {
        let total = 1usize << bits;
        let mut cum = [0; 256];
        let mut lookup = vec![0; total];
        let mut x = 0usize;
        for (s, &f) in freq.iter().enumerate() {
            cum[s] = x as u32;
            let end = x + f as usize;
            if end > total {
                return Err(invalid_data("rANS Nx16 frequencies exceed the total"));
            }
            lookup[x..end].fill(s as u8);
            x = end;
        }
        Ok(Self { freq, cum, lookup })
    }

    #[inline]
    fn step(&self, state: &mut u32, bits: u32, src: &mut &[u8]) -> io::Result<u8> {
        let mask = (1 << bits) - 1;
        let m = *state & mask;
        let sym = self.lookup[m as usize];
        let s = usize::from(sym);
        let f = self.freq[s];
        if f == 0 {
            return Err(invalid_data(
                "rANS Nx16 state decodes to a zero-frequency symbol",
            ));
        }
        *state = f * (*state >> bits) + m - self.cum[s];
        if *state < RANS_L {
            // The final renormalisations of a stream may run past its end; the decoded
            // symbols do not depend on those bytes.
            if let Ok(w) = read_u16_le(src) {
                *state = (*state << 16) | u32::from(w);
            }
        }
        Ok(sym)
    }
}

fn read_states(src: &mut &[u8], n: usize) -> io::Result<Vec<u32>> {
    (0..n).map(|_| read_u32_le(src)).collect()
}

fn decode_order0(src: &mut &[u8], dst: &mut [u8], n: usize) -> io::Result<()> {
    let alphabet = read_alphabet(src)?;
    let mut freq = [0u32; 256];
    for (f, _) in freq.iter_mut().zip(alphabet).filter(|(_, a)| *a) {
        *f = read_uint7_usize(src)? as u32;
    }
    normalize(&mut freq, 12)?;
    let table = Table::new(freq, 12)?;
    let mut states = read_states(src, n)?;
    for chunk in dst.chunks_mut(n) {
        for (d, state) in chunk.iter_mut().zip(&mut states) {
            *d = table.step(state, 12, src)?;
        }
    }
    Ok(())
}

/// Upper bound on the uncompressed size of an order-1 frequency table. A table holds an
/// alphabet of at most 256 symbols (under 1 KiB with runs) and, per context, at most 256
/// frequencies of up to 4096 (two `uint7` bytes each) or zero-run pairs: about 129 KiB.
const MAX_ORDER1_TABLE_SIZE: usize = 1 << 20;

fn decode_order1(src: &mut &[u8], dst: &mut [u8], n: usize) -> io::Result<()> {
    let header = read_u8(src)?;
    let bits = u32::from(header >> 4);
    if !(1..=12).contains(&bits) {
        return Err(invalid_data(format!(
            "invalid rANS Nx16 order-1 frequency precision: {bits} bits"
        )));
    }
    let tables = if header & 1 != 0 {
        let len = read_uint7_usize(src)?;
        if len > MAX_ORDER1_TABLE_SIZE {
            return Err(invalid_data(format!(
                "rANS Nx16 order-1 frequency table declares {len} bytes, more than the \
                 {MAX_ORDER1_TABLE_SIZE} a table can take"
            )));
        }
        let compressed = read_uint7_usize(src)?;
        let mut buf = split_off(src, compressed)?;
        let mut freqs = vec![0; len];
        decode_order0(&mut buf, &mut freqs, 4)?;
        read_order1_tables(&mut freqs.as_slice(), bits)?
    } else {
        read_order1_tables(src, bits)?
    };

    let mut states = read_states(src, n)?;
    let mut ctxs = vec![0u8; n];
    let chunk = dst.len() / n;
    let missing = || invalid_data("rANS Nx16 order-1 context has no frequency table");
    for i in 0..chunk {
        for (j, (state, ctx)) in states.iter_mut().zip(&mut ctxs).enumerate() {
            let table = tables[usize::from(*ctx)].as_ref().ok_or_else(missing)?;
            let sym = table.step(state, bits, src)?;
            dst[j * chunk + i] = sym;
            *ctx = sym;
        }
    }
    let (state, ctx) = (&mut states[n - 1], &mut ctxs[n - 1]);
    for d in &mut dst[n * chunk..] {
        let table = tables[usize::from(*ctx)].as_ref().ok_or_else(missing)?;
        let sym = table.step(state, bits, src)?;
        *d = sym;
        *ctx = sym;
    }
    Ok(())
}

/// Reads one frequency table per context in the alphabet. Within a table a zero frequency is
/// followed by a count of further zero entries that are omitted.
fn read_order1_tables(src: &mut &[u8], bits: u32) -> io::Result<Vec<Option<Table>>> {
    let alphabet = read_alphabet(src)?;
    let mut tables: Vec<Option<Table>> = (0..256).map(|_| None).collect();
    for (i, _) in alphabet.iter().enumerate().filter(|(_, a)| **a) {
        let mut freq = [0u32; 256];
        let mut zeros = 0usize;
        for (f, _) in freq.iter_mut().zip(alphabet).filter(|(_, a)| *a) {
            if zeros > 0 {
                zeros -= 1;
                continue;
            }
            *f = read_uint7_usize(src)? as u32;
            if *f == 0 {
                zeros = usize::from(read_u8(src)?);
            }
        }
        normalize(&mut freq, bits)?;
        tables[i] = Some(Table::new(freq, bits)?);
    }
    Ok(tables)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::num::write_uint7;

    #[test]
    fn stripe_with_nosz_uses_caller_size() {
        let original = b"ABCDEFGHIJKL";
        // Two stripes of 6 bytes each, stored with CAT | NOSZ.
        let s0 = [CAT | NOSZ, b'A', b'C', b'E', b'G', b'I', b'K'];
        let s1 = [CAT | NOSZ, b'B', b'D', b'F', b'H', b'J', b'L'];
        let mut stream = vec![STRIPE | NOSZ, 2];
        write_uint7(&mut stream, s0.len() as u32);
        write_uint7(&mut stream, s1.len() as u32);
        stream.extend_from_slice(&s0);
        stream.extend_from_slice(&s1);

        let decoded = decode(&stream, original.len()).unwrap();
        assert_eq!(decoded, original);
    }

    #[test]
    fn nested_stripe_is_rejected() {
        let inner_stripe = [CAT | NOSZ, b'A', b'B'];
        let mut inner = vec![STRIPE | NOSZ, 1];
        write_uint7(&mut inner, inner_stripe.len() as u32);
        inner.extend_from_slice(&inner_stripe);

        let mut outer = vec![STRIPE];
        write_uint7(&mut outer, 2);
        outer.push(1);
        write_uint7(&mut outer, inner.len() as u32);
        outer.extend_from_slice(&inner);

        let err = decode(&outer, 0).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    /// An order-1 frequency table that declares a 1 GiB uncompressed size is rejected before
    /// the table is allocated or decoded.
    #[test]
    fn oversized_order1_frequency_table_is_rejected() {
        let mut src = vec![ORDER];
        write_uint7(&mut src, 8);
        src.push(0xc1); // 12-bit frequencies, compressed table
        write_uint7(&mut src, 1 << 30);
        // Order-0 body: alphabet {65}, frequency 4096, four states at the lower bound. Every
        // symbol costs no input, so it decodes to any length.
        let body = [
            65, 0, 0xa0, 0x00, 0, 0, 0x80, 0, 0, 0, 0x80, 0, 0, 0, 0x80, 0, 0, 0, 0x80, 0,
        ];
        write_uint7(&mut src, body.len() as u32);
        src.extend_from_slice(&body);
        let err = decode(&src, 0).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("frequency table"), "{err}");
    }
}
