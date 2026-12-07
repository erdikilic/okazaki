//! rANS 4x8 encoder and decoder (CRAM 3.0 block compression method 4).
//!
//! The stream starts with a 9-byte header: the order (0 or 1), the compressed size and the
//! uncompressed size, both little-endian `u32`. A frequency table follows, then four interleaved
//! 32-bit rANS states renormalised one byte at a time. Frequencies sum to 4096.

use std::io;

use crate::num::{eof, invalid_data, read_u8, read_u32_le, stream_size};

const TF_SHIFT: u32 = 12;
const TOTFREQ: u32 = 1 << TF_SHIFT;
const TOTFREQ_MASK: u32 = TOTFREQ - 1;
const RANS_BYTE_L: u32 = 1 << 23;
const MISSING_CTX: u32 = u32::MAX;

/// Packs a rANS lookup entry into a single 32-bit word:
/// - bits `0..8`: symbol byte (`0..=255`)
/// - bits `8..20`: cumulative frequency (`0..=4095`)
/// - bits `20..32`: `freq - 1` (`0..=4095`, representing `freq` in `1..=4096`)
#[inline(always)]
const fn pack_entry(sym: u8, cum: u32, freq: u32) -> u32 {
    (sym as u32) | (cum << 8) | ((freq - 1) << 20)
}

#[inline(always)]
const fn entry_sym(entry: u32) -> u8 {
    entry as u8
}

#[inline(always)]
const fn entry_cum(entry: u32) -> u32 {
    (entry >> 8) & TOTFREQ_MASK
}

#[inline(always)]
const fn entry_freq(entry: u32) -> u32 {
    (entry >> 20) + 1
}

/// [`decode_limited`] with the global stream size limit.
#[cfg(test)]
pub(crate) fn decode(src: &[u8]) -> io::Result<Vec<u8>> {
    decode_limited(src, crate::num::MAX_STREAM_SIZE)
}

/// Decodes a rANS 4x8 stream.
///
/// A stream that declares more than `max` decoded bytes is rejected before its output is
/// allocated.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] for an unknown order, inconsistent sizes or a malformed
/// frequency table, and [`io::ErrorKind::UnexpectedEof`] for truncated input.
pub(crate) fn decode_limited(mut src: &[u8], max: usize) -> io::Result<Vec<u8>> {
    let order = read_u8(&mut src)?;
    let compressed_size = read_u32_le(&mut src)? as usize;
    let size = stream_size(read_u32_le(&mut src)? as usize)?;
    if size > max {
        return Err(invalid_data(format!(
            "rANS 4x8 stream declares {size} bytes, more than the {max} expected"
        )));
    }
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

/// Reads one frequency table into a 4096-entry flat packed lookup table.
///
/// Symbols are run-length encoded: after a symbol `s`, a next symbol of `s + 1` is followed by
/// a count of further consecutive symbols that are implied. Each symbol may be listed once.
///
/// Frequencies sum to 4096, or to 4095 as htscodecs writes order-0 tables; the last slot then
/// repeats the symbol before it, as in htscodecs.
///
/// In order-1 tables (`order1`) a frequency of 0 stands for 4096, as htscodecs
/// `rans_uncompress_O1` reads it; in order-0 tables it lists a symbol with no slots.
fn read_table_into(src: &mut &[u8], lookup: &mut [u32], order1: bool) -> io::Result<()> {
    debug_assert_eq!(lookup.len(), TOTFREQ as usize);
    let mut rle = 0u8;
    let mut sym = read_u8(src)?;
    let mut x = 0u32;
    let mut seen = [false; 256];
    loop {
        let mut f = u32::from(read_u8(src)?);
        if f >= 128 {
            f = ((f & 0x7f) << 8) | u32::from(read_u8(src)?);
        }
        if f == 0 && order1 {
            f = TOTFREQ;
        }
        let s = usize::from(sym);
        if std::mem::replace(&mut seen[s], true) {
            return Err(invalid_data(format!(
                "rANS 4x8 frequency table lists symbol {s} twice"
            )));
        }
        let end = x
            .checked_add(f)
            .filter(|&e| e <= TOTFREQ)
            .ok_or_else(|| invalid_data("rANS 4x8 frequencies exceed 4096"))?;
        if f > 0 {
            let entry = pack_entry(sym, x, f);
            lookup[x as usize..end as usize].fill(entry);
            x = end;
        }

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
            let last = lookup[x as usize - 1];
            lookup[x as usize] = last;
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

#[inline(always)]
fn advance_state(lookup: &[u32], state: &mut u32) -> u8 {
    let m = *state & TOTFREQ_MASK;
    // SAFETY: `lookup` has length `TOTFREQ` (4096) and `m = *state & 4095 < 4096`.
    let entry = unsafe { *lookup.get_unchecked(m as usize) };
    // Initial states come straight from the stream, so the product can overflow on corrupt
    // input; wrapping keeps such decodes panic-free in debug builds.
    *state = entry_freq(entry)
        .wrapping_mul(*state >> TF_SHIFT)
        .wrapping_add(m - entry_cum(entry));
    entry_sym(entry)
}

#[inline(always)]
fn renorm_checked(state: &mut u32, src: &mut &[u8]) {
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
}

/// Renormalises a state that was `>= RANS_BYTE_L` prior to `advance_state`.
///
/// With `state >= 2^23` before stepping and `freq >= 1`, the post-step state is at least
/// `2^11`, so at most two 8-bit refills restore `state >= 2^23`.
///
/// # Safety
///
/// `ptr` must be valid for reading at least 2 bytes (`ptr + 2 <= end`).
#[inline(always)]
unsafe fn renorm_fast(state: &mut u32, ptr: &mut *const u8) {
    if *state < RANS_BYTE_L {
        // SAFETY: Caller guarantees at least 2 readable bytes at `ptr`.
        unsafe {
            *state = (*state << 8) | u32::from(*(*ptr));
            *ptr = (*ptr).add(1);
            if *state < RANS_BYTE_L {
                *state = (*state << 8) | u32::from(*(*ptr));
                *ptr = (*ptr).add(1);
            }
        }
    }
}

fn decode_order0(mut src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    let mut table = [0u32; TOTFREQ as usize];
    read_table_into(&mut src, &mut table, false)?;
    let [mut s0, mut s1, mut s2, mut s3] = read_states::<4>(&mut src)?;

    let mut pos = 0usize;
    let fast_end = dst.len() & !3;

    // Fast 4-way unrolled loop when all states satisfy the `>= RANS_BYTE_L` invariant and at
    // least 8 input bytes remain (each lane consumes at most 2 bytes per step).
    if s0 >= RANS_BYTE_L
        && s1 >= RANS_BYTE_L
        && s2 >= RANS_BYTE_L
        && s3 >= RANS_BYTE_L
        && src.len() >= 8
    {
        let base = src.as_ptr();
        let mut ptr = base;
        // SAFETY: Checked `src.len() >= 8` above.
        let safe_end = unsafe { base.add(src.len() - 8) };
        while pos < fast_end && ptr <= safe_end {
            let b0 = advance_state(&table, &mut s0);
            let b1 = advance_state(&table, &mut s1);
            let b2 = advance_state(&table, &mut s2);
            let b3 = advance_state(&table, &mut s3);
            // SAFETY: `pos + 4 <= fast_end <= dst.len()`.
            unsafe {
                *dst.get_unchecked_mut(pos) = b0;
                *dst.get_unchecked_mut(pos + 1) = b1;
                *dst.get_unchecked_mut(pos + 2) = b2;
                *dst.get_unchecked_mut(pos + 3) = b3;
            }
            // SAFETY: `ptr <= base + src.len() - 8`, so at least 8 bytes remain for 4 lanes
            // that each consume at most 2 bytes.
            unsafe {
                renorm_fast(&mut s0, &mut ptr);
                renorm_fast(&mut s1, &mut ptr);
                renorm_fast(&mut s2, &mut ptr);
                renorm_fast(&mut s3, &mut ptr);
            }
            pos += 4;
        }
        // SAFETY: `ptr` started at `base` and advanced within `src`.
        let consumed = unsafe { ptr.offset_from(base) as usize };
        src = &src[consumed..];
    }

    let mut states = [s0, s1, s2, s3];
    for (i, d) in dst[pos..].iter_mut().enumerate() {
        let state = &mut states[(pos + i) & 3];
        *d = advance_state(&table, state);
        renorm_checked(state, &mut src);
    }
    Ok(())
}

fn decode_order1(mut src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    let stride = TOTFREQ as usize;
    let mut offsets = [MISSING_CTX; 256];
    let mut data: Vec<u32> = Vec::new();
    let mut rle = 0u8;
    let mut ctx = read_u8(&mut src)?;
    loop {
        let c = usize::from(ctx);
        let offset = if offsets[c] != MISSING_CTX {
            offsets[c] as usize
        } else {
            let off = data.len();
            data.resize(off + stride, 0);
            offsets[c] = off as u32;
            off
        };
        read_table_into(&mut src, &mut data[offset..offset + stride], true)?;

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

    let [mut s0, mut s1, mut s2, mut s3] = read_states::<4>(&mut src)?;
    let quarter = dst.len() / 4;
    let (mut c0, mut c1, mut c2, mut c3) = (0u8, 0u8, 0u8, 0u8);
    let missing = || invalid_data("rANS 4x8 order-1 context has no frequency table");

    let mut i = 0usize;
    if s0 >= RANS_BYTE_L
        && s1 >= RANS_BYTE_L
        && s2 >= RANS_BYTE_L
        && s3 >= RANS_BYTE_L
        && src.len() >= 8
    {
        let base = src.as_ptr();
        let mut ptr = base;
        let safe_end = base.wrapping_add(src.len() - 8);
        while i < quarter && ptr <= safe_end {
            let o0 = offsets[usize::from(c0)];
            let o1 = offsets[usize::from(c1)];
            let o2 = offsets[usize::from(c2)];
            let o3 = offsets[usize::from(c3)];
            if (o0 | o1 | o2 | o3) == MISSING_CTX {
                return Err(missing());
            }
            // SAFETY: Non-`MISSING_CTX` offsets are multiples of `stride` allocated inside `data`.
            let (b0, b1, b2, b3) = unsafe {
                let t0 = data.get_unchecked(o0 as usize..o0 as usize + stride);
                let t1 = data.get_unchecked(o1 as usize..o1 as usize + stride);
                let t2 = data.get_unchecked(o2 as usize..o2 as usize + stride);
                let t3 = data.get_unchecked(o3 as usize..o3 as usize + stride);
                (
                    advance_state(t0, &mut s0),
                    advance_state(t1, &mut s1),
                    advance_state(t2, &mut s2),
                    advance_state(t3, &mut s3),
                )
            };
            // SAFETY: `i < quarter` so `3 * quarter + i < 4 * quarter <= dst.len()`.
            unsafe {
                *dst.get_unchecked_mut(i) = b0;
                *dst.get_unchecked_mut(quarter + i) = b1;
                *dst.get_unchecked_mut(2 * quarter + i) = b2;
                *dst.get_unchecked_mut(3 * quarter + i) = b3;
            }
            c0 = b0;
            c1 = b1;
            c2 = b2;
            c3 = b3;
            // SAFETY: `ptr <= base + src.len() - 8`, so at least 8 bytes remain for 4 lanes
            // that each consume at most 2 bytes.
            unsafe {
                renorm_fast(&mut s0, &mut ptr);
                renorm_fast(&mut s1, &mut ptr);
                renorm_fast(&mut s2, &mut ptr);
                renorm_fast(&mut s3, &mut ptr);
            }
            i += 1;
        }
        // SAFETY: `ptr` started at `base` and advanced within `src`.
        let consumed = unsafe { ptr.offset_from(base) as usize };
        src = &src[consumed..];
    }

    let mut states = [s0, s1, s2, s3];
    let mut ctxs = [c0, c1, c2, c3];
    while i < quarter {
        for (j, (state, ctx)) in states.iter_mut().zip(&mut ctxs).enumerate() {
            let off = offsets[usize::from(*ctx)];
            if off == MISSING_CTX {
                return Err(missing());
            }
            let table = &data[off as usize..off as usize + stride];
            let sym = advance_state(table, state);
            renorm_checked(state, &mut src);
            dst[j * quarter + i] = sym;
            *ctx = sym;
        }
        i += 1;
    }

    let (state, ctx) = (&mut states[3], &mut ctxs[3]);
    for d in &mut dst[4 * quarter..] {
        let off = offsets[usize::from(*ctx)];
        if off == MISSING_CTX {
            return Err(missing());
        }
        let table = &data[off as usize..off as usize + stride];
        let sym = advance_state(table, state);
        renorm_checked(state, &mut src);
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
    let mut dst = Vec::with_capacity(9 + src.len() + 32);
    dst.resize(9, 0);
    if !src.is_empty() {
        match order {
            Order::Zero => encode_order0(src, &mut dst),
            Order::One => encode_order1(src, &mut dst),
        }
    }
    let body_len = (dst.len() - 9) as u32;
    dst[0] = match order {
        Order::Zero => 0,
        Order::One => 1,
    };
    dst[1..5].copy_from_slice(&body_len.to_le_bytes());
    dst[5..9].copy_from_slice(&size.to_le_bytes());
    Ok(dst)
}

/// Precomputed encoding parameters for one symbol using an exact multiply-shift reciprocal
/// over `state < 2^31`.
#[derive(Debug, Clone, Copy, Default)]
struct EncSymbol {
    x_max: u32,
    rcp_freq: u32,
    rcp_shift: u32,
    bias: u32,
    cmpl_freq: u32,
}

impl EncSymbol {
    fn new(freq: u32, start: u32) -> Self {
        if freq == 0 {
            return Self::default();
        }
        let shift = 32 - (freq - 1).leading_zeros();
        let rcp_shift = 31 + shift;
        let rcp_freq = (((1u64 << rcp_shift) + u64::from(freq) - 1) / u64::from(freq)) as u32;
        Self {
            x_max: ((RANS_BYTE_L >> TF_SHIFT) << 8) * freq,
            rcp_freq,
            rcp_shift,
            bias: start,
            cmpl_freq: TOTFREQ - freq,
        }
    }
}

fn enc_symbols(freq: &[u32; 256]) -> [EncSymbol; 256] {
    let mut syms = [EncSymbol::default(); 256];
    let mut x = 0;
    for (s, &f) in syms.iter_mut().zip(freq) {
        *s = EncSymbol::new(f, x);
        x += f;
    }
    syms
}

/// Encoder output written from back to front into a pre-allocated buffer.
struct BackBuffer {
    buf: Vec<u8>,
    pos: usize,
}

impl BackBuffer {
    fn new(cap: usize) -> Self {
        let cap = cap.max(64);
        Self {
            buf: vec![0u8; cap],
            pos: cap,
        }
    }

    #[cold]
    fn grow(&mut self, extra: usize) {
        let old_len = self.buf.len();
        let used = old_len - self.pos;
        let new_len = (old_len * 2).max(used + extra + 64);
        let shift = new_len - old_len;
        self.buf.resize(new_len, 0);
        self.buf.copy_within(self.pos..old_len, self.pos + shift);
        self.pos += shift;
    }

    #[inline]
    fn push_u8(&mut self, b: u8) {
        if self.pos == 0 {
            self.grow(1);
        }
        self.pos -= 1;
        self.buf[self.pos] = b;
    }

    #[inline]
    fn push_u32_le(&mut self, v: u32) {
        if self.pos < 4 {
            self.grow(4);
        }
        self.pos -= 4;
        self.buf[self.pos..self.pos + 4].copy_from_slice(&v.to_le_bytes());
    }

    #[inline]
    fn put(&mut self, state: &mut u32, sym: EncSymbol) {
        let mut x = *state;
        while x >= sym.x_max {
            self.push_u8(x as u8);
            x >>= 8;
        }
        let q = ((u64::from(x) * u64::from(sym.rcp_freq)) >> sym.rcp_shift) as u32;
        *state = x + sym.bias + q * sym.cmpl_freq;
    }

    /// Writes the final states so that they read back in order `states[0]`, `states[1]`, ...
    fn flush(&mut self, states: &[u32]) {
        for &s in states.iter().rev() {
            self.push_u32_le(s);
        }
    }

    fn append_to(&self, dst: &mut Vec<u8>) {
        dst.extend_from_slice(&self.buf[self.pos..]);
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

    let mut out = BackBuffer::new(src.len() + 32);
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
    let mut out = BackBuffer::new(src.len() + 32);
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

    /// In an order-1 table a zero frequency stands for 4096, as in htscodecs.
    #[test]
    fn order1_zero_frequency_reads_as_4096() {
        // Context 0 lists symbol 65 with frequency 0; context 65 lists it with 4096.
        let tables = [0, 65, 0x00, 0, 65, 65, 0x90, 0x00, 0, 0];
        let body = [&tables[..], &[0, 0, 0x80, 0].repeat(4)].concat();
        let mut src = vec![1];
        src.extend((body.len() as u32).to_le_bytes());
        src.extend(8u32.to_le_bytes());
        src.extend(body);
        assert_eq!(decode(&src).unwrap(), b"AAAAAAAA");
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

    #[test]
    fn reciprocal_matches_exact_division() {
        for freq in 1..=TOTFREQ {
            let start = TOTFREQ - freq;
            let sym = EncSymbol::new(freq, start);
            let max_x = sym.x_max - 1;
            for x in [
                0,
                1,
                freq - 1,
                freq,
                freq + 1,
                max_x.saturating_sub(freq),
                max_x.saturating_sub(1),
                max_x,
            ] {
                let q = ((u64::from(x) * u64::from(sym.rcp_freq)) >> sym.rcp_shift) as u32;
                assert_eq!(q, x / freq, "freq={freq}, x={x}");
                let got = x + sym.bias + q * sym.cmpl_freq;
                let expected = ((x / freq) << TF_SHIFT) + (x % freq) + start;
                assert_eq!(got, expected, "freq={freq}, x={x}");
            }
        }
    }
}
