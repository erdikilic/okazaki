//! rANS 4x8 encoder and decoder (CRAM 3.0 block compression method 4).
//!
//! The stream starts with a 9-byte header: the order (0 or 1), the compressed size and the
//! uncompressed size, both little-endian `u32`. A frequency table follows, then four interleaved
//! 32-bit rANS states renormalised one byte at a time. Frequencies sum to 4096.

use std::io;

use crate::num::{eof, invalid_data, read_u8, read_u32_le, stream_size};

const TF_SHIFT: u32 = 12;
const TOTFREQ: u32 = 1 << TF_SHIFT;
const RANS_BYTE_L: u32 = 1 << 23;

/// Symbol frequency table with a reverse lookup from cumulative frequency to symbol.
struct Table {
    freq: [u32; 256],
    cum: [u32; 256],
    lookup: Box<[u8; TOTFREQ as usize]>,
}

impl Table {
    fn empty() -> Self {
        Self {
            freq: [0; 256],
            cum: [0; 256],
            lookup: Box::new([0; TOTFREQ as usize]),
        }
    }
}

/// Decodes a rANS 4x8 stream.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] for an unknown order, inconsistent sizes or a malformed
/// frequency table, and [`io::ErrorKind::UnexpectedEof`] for truncated input.
pub(crate) fn decode(mut src: &[u8]) -> io::Result<Vec<u8>> {
    let order = read_u8(&mut src)?;
    let compressed_size = read_u32_le(&mut src)? as usize;
    let size = stream_size(read_u32_le(&mut src)? as usize)?;
    if compressed_size > src.len() {
        return Err(eof("a rANS 4x8 stream"));
    }
    let src = &src[..compressed_size];
    let mut dst = vec![0; size];
    if size == 0 {
        return Ok(dst);
    }
    match order {
        0 => decode_order0(src, &mut dst)?,
        1 => decode_order1(src, &mut dst)?,
        _ => return Err(invalid_data(format!("invalid rANS 4x8 order: {order}"))),
    }
    Ok(dst)
}

/// Reads one frequency table whose symbols are run-length encoded: after a symbol `s`, a next
/// symbol of `s + 1` is followed by a count of further consecutive symbols that are implied.
/// Each symbol may be listed once.
///
/// Frequencies sum to 4096, or to 4095 as older htscodecs encoders wrote them; as in htscodecs,
/// the last slot of a 4095 table then repeats the symbol before it.
fn read_table(src: &mut &[u8], table: &mut Table) -> io::Result<()> {
    let mut rle = 0u8;
    let mut sym = read_u8(src)?;
    let mut x = 0u32;
    let mut seen = [false; 256];
    loop {
        let mut f = u32::from(read_u8(src)?);
        if f >= 128 {
            f = ((f & 0x7f) << 8) | u32::from(read_u8(src)?);
        }
        let s = usize::from(sym);
        if std::mem::replace(&mut seen[s], true) {
            return Err(invalid_data(format!(
                "rANS 4x8 frequency table lists symbol {s} twice"
            )));
        }
        table.freq[s] = f;
        table.cum[s] = x;
        let end = x
            .checked_add(f)
            .filter(|&e| e <= TOTFREQ)
            .ok_or_else(|| invalid_data("rANS 4x8 frequencies exceed 4096"))?;
        table.lookup[x as usize..end as usize].fill(sym);
        x = end;

        if rle > 0 {
            rle -= 1;
            sym = sym.wrapping_add(1);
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
            break;
        }
    }
    match x {
        TOTFREQ => {},
        x if x == TOTFREQ - 1 => {
            let last = table.lookup[x as usize - 1];
            table.lookup[x as usize] = last;
        },
        _ => {
            return Err(invalid_data(format!(
                "rANS 4x8 frequency table sums to {x}, expected 4095 or {TOTFREQ}"
            )));
        },
    }
    Ok(())
}

fn read_states<const N: usize>(src: &mut &[u8]) -> io::Result<[u32; N]> {
    let mut states = [0; N];
    for s in &mut states {
        *s = read_u32_le(src)?;
    }
    Ok(states)
}

#[inline]
fn step(table: &Table, state: &mut u32, src: &mut &[u8]) -> io::Result<u8> {
    let m = *state & (TOTFREQ - 1);
    let sym = table.lookup[m as usize];
    let s = usize::from(sym);
    if table.freq[s] == 0 {
        return Err(invalid_data(
            "rANS 4x8 state decodes to a zero-frequency symbol",
        ));
    }
    *state = table.freq[s] * (*state >> TF_SHIFT) + m - table.cum[s];
    while *state < RANS_BYTE_L {
        // Running out of input while renormalising is tolerated: valid streams only ever
        // consume bytes that the encoder flushed, and the final states need no further input.
        match src.split_first() {
            Some((&b, rest)) => {
                *state = (*state << 8) | u32::from(b);
                *src = rest;
            },
            None => break,
        }
    }
    Ok(sym)
}

fn decode_order0(mut src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    let mut table = Table::empty();
    read_table(&mut src, &mut table)?;
    let mut states = read_states::<4>(&mut src)?;
    for (i, d) in dst.iter_mut().enumerate() {
        *d = step(&table, &mut states[i & 3], &mut src)?;
    }
    Ok(())
}

fn decode_order1(mut src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    let mut tables: Vec<Option<Table>> = (0..256).map(|_| None).collect();
    let mut rle = 0u8;
    let mut ctx = read_u8(&mut src)?;
    loop {
        let mut table = Table::empty();
        read_table(&mut src, &mut table)?;
        tables[usize::from(ctx)] = Some(table);

        if rle > 0 {
            rle -= 1;
            ctx = ctx.wrapping_add(1);
        } else {
            let next = read_u8(&mut src)?;
            if ctx.checked_add(1) == Some(next) {
                ctx = next;
                rle = read_u8(&mut src)?;
            } else {
                ctx = next;
            }
        }
        if ctx == 0 {
            break;
        }
    }

    let mut states = read_states::<4>(&mut src)?;
    let quarter = dst.len() / 4;
    let mut ctxs = [0u8; 4];
    let missing = || invalid_data("rANS 4x8 order-1 context has no frequency table");

    for i in 0..quarter {
        for (j, (state, ctx)) in states.iter_mut().zip(&mut ctxs).enumerate() {
            let table = tables[usize::from(*ctx)].as_ref().ok_or_else(missing)?;
            let sym = step(table, state, &mut src)?;
            dst[j * quarter + i] = sym;
            *ctx = sym;
        }
    }
    let (state, ctx) = (&mut states[3], &mut ctxs[3]);
    for d in &mut dst[4 * quarter..] {
        let table = tables[usize::from(*ctx)].as_ref().ok_or_else(missing)?;
        let sym = step(table, state, &mut src)?;
        *d = sym;
        *ctx = sym;
    }
    Ok(())
}

/// Order of the rANS 4x8 context model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Order {
    /// Symbols are coded independently.
    Zero,
    /// Each symbol is coded in the context of the preceding byte.
    One,
}

/// Encodes `src` as a rANS 4x8 stream.
///
/// The output decodes with [`decode`] and with the htscodecs reference decoder.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if `src` is longer than `u32::MAX` bytes.
pub(crate) fn encode(order: Order, src: &[u8]) -> io::Result<Vec<u8>> {
    let size = u32::try_from(src.len())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "rANS 4x8 input too large"))?;
    let mut body = Vec::new();
    if !src.is_empty() {
        match order {
            Order::Zero => encode_order0(src, &mut body),
            Order::One => encode_order1(src, &mut body),
        }
    }
    let mut dst = Vec::with_capacity(9 + body.len());
    dst.push(match order {
        Order::Zero => 0,
        Order::One => 1,
    });
    dst.extend_from_slice(&(body.len() as u32).to_le_bytes());
    dst.extend_from_slice(&size.to_le_bytes());
    dst.extend_from_slice(&body);
    Ok(dst)
}

/// Encoding parameters of one symbol.
#[derive(Debug, Clone, Copy, Default)]
struct EncSymbol {
    freq: u32,
    start: u32,
}

fn enc_symbols(freq: &[u32; 256]) -> [EncSymbol; 256] {
    let mut syms = [EncSymbol::default(); 256];
    let mut x = 0;
    for (s, &f) in syms.iter_mut().zip(freq) {
        *s = EncSymbol { freq: f, start: x };
        x += f;
    }
    syms
}

/// Encoder output, written back to front.
struct Reversed(Vec<u8>);

impl Reversed {
    #[inline]
    fn put(&mut self, state: &mut u32, sym: EncSymbol) {
        let x_max = ((RANS_BYTE_L >> TF_SHIFT) << 8) * sym.freq;
        while *state >= x_max {
            self.0.push(*state as u8);
            *state >>= 8;
        }
        *state = ((*state / sym.freq) << TF_SHIFT) + (*state % sym.freq) + sym.start;
    }

    /// Writes the final states so that they read back in order `states[0]`, `states[1]`, ...
    fn flush(&mut self, states: &[u32]) {
        for &s in states.iter().rev() {
            self.0.extend_from_slice(&s.to_be_bytes());
        }
    }

    fn append_to(mut self, dst: &mut Vec<u8>) {
        self.0.reverse();
        dst.extend_from_slice(&self.0);
    }
}

/// Writes a frequency table in the run-length encoded symbol format read by `read_table`.
fn write_table(freq: &[u32; 256], dst: &mut Vec<u8>) {
    write_symbol_runs(
        |j| freq[j] != 0,
        dst,
        |j, dst| {
            let f = freq[j];
            if f >= 128 {
                dst.push(0x80 | (f >> 8) as u8);
                dst.push(f as u8);
            } else {
                dst.push(f as u8);
            }
        },
    );
}

/// Writes the symbols for which `present` holds, calling `each` after every symbol. A symbol
/// that follows its predecessor is followed by the count of further consecutive symbols, which
/// are then implied; a zero byte ends the list.
pub(super) fn write_symbol_runs(
    present: impl Fn(usize) -> bool,
    dst: &mut Vec<u8>,
    mut each: impl FnMut(usize, &mut Vec<u8>),
) {
    let mut rle = 0usize;
    for j in 0..256 {
        if !present(j) {
            continue;
        }
        if rle > 0 {
            rle -= 1;
        } else {
            dst.push(j as u8);
            if j > 0 && present(j - 1) {
                rle = (j + 1..256).take_while(|&k| present(k)).count();
                dst.push(rle as u8);
            }
        }
        each(j, dst);
    }
    dst.push(0);
}

fn encode_order0(src: &[u8], dst: &mut Vec<u8>) {
    let mut counts = [0u32; 256];
    for &b in src {
        counts[usize::from(b)] += 1;
    }
    let freq = super::normalize_frequencies(&counts, TOTFREQ);
    write_table(&freq, dst);
    let syms = enc_symbols(&freq);

    let mut out = Reversed(Vec::with_capacity(src.len() + 16));
    let mut states = [RANS_BYTE_L; 4];
    for (i, &b) in src.iter().enumerate().rev() {
        out.put(&mut states[i & 3], syms[usize::from(b)]);
    }
    out.flush(&states);
    out.append_to(dst);
}

/// Context of the symbol at `i` under the decoder's layout: the input is split into four
/// quarters decoded in parallel, each starting with context 0, and the remainder after the
/// fourth quarter continues the last one.
#[inline]
fn order1_context(src: &[u8], quarter: usize, i: usize) -> u8 {
    if i < 4 * quarter {
        if i.is_multiple_of(quarter) {
            0
        } else {
            src[i - 1]
        }
    } else if i == 0 {
        0
    } else {
        src[i - 1]
    }
}

fn encode_order1(src: &[u8], dst: &mut Vec<u8>) {
    let quarter = src.len() / 4;
    let mut counts = vec![[0u32; 256]; 256];
    for i in 0..src.len() {
        let ctx = order1_context(src, quarter, i);
        counts[usize::from(ctx)][usize::from(src[i])] += 1;
    }
    let mut freqs: Vec<[u32; 256]> = vec![[0; 256]; 256];
    let mut used = [false; 256];
    for (ctx, c) in counts.iter().enumerate() {
        if c.iter().any(|&n| n > 0) {
            used[ctx] = true;
            freqs[ctx] = super::normalize_frequencies(c, TOTFREQ);
        }
    }
    // Each context of the list is followed by its frequency table.
    write_symbol_runs(|j| used[j], dst, |j, dst| write_table(&freqs[j], dst));

    let syms: Vec<[EncSymbol; 256]> = freqs.iter().map(enc_symbols).collect();
    let mut out = Reversed(Vec::with_capacity(src.len() + 16));
    let mut states = [RANS_BYTE_L; 4];
    // Reverse of the decoding order: the remainder first, then the quarters from the last index.
    for i in (4 * quarter..src.len()).rev() {
        let ctx = order1_context(src, quarter, i);
        out.put(&mut states[3], syms[usize::from(ctx)][usize::from(src[i])]);
    }
    for i in (0..quarter).rev() {
        for j in (0..4).rev() {
            let k = j * quarter + i;
            let ctx = order1_context(src, quarter, k);
            out.put(&mut states[j], syms[usize::from(ctx)][usize::from(src[k])]);
        }
    }
    out.flush(&states);
    out.append_to(dst);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::codecs::test_data::inputs;

    /// A frequency table that lists a symbol twice is rejected: its ranges would overlap.
    #[test]
    fn repeated_symbol_is_an_error() {
        let body = [&[65, 100, 67, 100, 65, 100, 0][..], &[0; 16]].concat();
        let mut src = vec![0];
        src.extend((body.len() as u32).to_le_bytes());
        src.extend(4u32.to_le_bytes());
        src.extend(body);
        let err = decode(&src).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn incomplete_frequency_table_is_an_error() {
        // Single symbol 65 with frequency 100 (sum != 4096).
        let body = [&[65, 100, 0][..], &[0; 16]].concat();
        let mut src = vec![0];
        src.extend((body.len() as u32).to_le_bytes());
        src.extend(4u32.to_le_bytes());
        src.extend(body);
        let err = decode(&src).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn round_trips() {
        for data in inputs() {
            for order in [Order::Zero, Order::One] {
                let packed = encode(order, &data).unwrap();
                let unpacked = decode(&packed).unwrap_or_else(|e| {
                    panic!("{order:?}, {} bytes: {e}", data.len());
                });
                assert!(unpacked == data, "{order:?}, {} bytes", data.len());
            }
        }
    }
}
