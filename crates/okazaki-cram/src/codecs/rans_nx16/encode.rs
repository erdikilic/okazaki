//! rANS Nx16 encoding: transform selection, order-0 and order-1 entropy encoding.

use std::io;

use super::{CAT, NOSZ, ORDER, PACK, RANS_L, RLE, STRIPE, X32};
use crate::num::write_uint7;

/// Encodes `src` as a rANS Nx16 stream with the given flags ([`ORDER`], [`X32`], [`STRIPE`],
/// [`NOSZ`], [`CAT`], [`RLE`] and [`PACK`]).
///
/// Transforms that do not pay off are dropped and their flags cleared, as in htscodecs: `PACK`
/// needs at most 16 distinct symbols, `RLE` must shrink the data, `STRIPE` needs more than 20
/// bytes, `X32` more than 1000 and `ORDER` at least 8 bytes after the transforms. Data that
/// entropy coding does not shrink is stored verbatim with the `CAT` flag. The output decodes
/// with [`decode`](fn@super::decode) and with the htscodecs reference decoder.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if `src` is longer than `u32::MAX` bytes.
pub(crate) fn encode(src: &[u8], flags: u8) -> io::Result<Vec<u8>> {
    let len = u32::try_from(src.len())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "rANS Nx16 input too large"))?;
    let mut dst = Vec::with_capacity(src.len() / 2 + 64);
    let mut flags = flags;
    if src.len() <= 20 {
        flags &= !STRIPE;
    }
    if src.len() <= 1000 {
        flags &= !X32;
    }

    if flags & STRIPE != 0 {
        const N: usize = 4;
        dst.push(flags & !NOSZ);
        write_uint7(&mut dst, len);
        dst.push(N as u8);
        let sub_flags = (flags & (ORDER | X32 | RLE | PACK)) | NOSZ;
        let mut parts = Vec::with_capacity(N);
        for j in 0..N {
            let stripe: Vec<u8> = src.iter().skip(j).step_by(N).copied().collect();
            parts.push(encode(&stripe, sub_flags)?);
        }
        for p in &parts {
            write_uint7(&mut dst, p.len() as u32);
        }
        for p in &parts {
            dst.extend_from_slice(p);
        }
        return Ok(dst);
    }

    if flags & CAT != 0 {
        dst.push(CAT | (flags & NOSZ));
        if flags & NOSZ == 0 {
            write_uint7(&mut dst, len);
        }
        dst.extend_from_slice(src);
        return Ok(dst);
    }

    dst.push(flags);
    if flags & NOSZ == 0 {
        write_uint7(&mut dst, len);
    }

    let mut data: std::borrow::Cow<'_, [u8]> = src.into();
    if flags & PACK != 0 {
        match pack(&data) {
            Some((map, packed)) if !src.is_empty() => {
                dst.push(map.len() as u8);
                dst.extend_from_slice(&map);
                write_uint7(&mut dst, packed.len() as u32);
                data = packed.into();
                if data.len() < 32 {
                    flags &= !X32;
                }
            },
            _ => flags &= !PACK,
        }
    }

    if flags & RLE != 0 {
        match rle(&data) {
            Some((meta, literals)) if !data.is_empty() => {
                if meta.len() < 32 || literals.len() < 32 {
                    flags &= !X32;
                }
                let meta_states = if flags & X32 != 0 { 32 } else { 4 };
                let mut compressed = Vec::new();
                encode_order0(&meta, meta_states, &mut compressed);
                if compressed.len() < meta.len() {
                    write_uint7(&mut dst, (meta.len() * 2) as u32);
                    write_uint7(&mut dst, literals.len() as u32);
                    write_uint7(&mut dst, compressed.len() as u32);
                    dst.extend_from_slice(&compressed);
                } else {
                    write_uint7(&mut dst, (meta.len() * 2 + 1) as u32);
                    write_uint7(&mut dst, literals.len() as u32);
                    dst.extend_from_slice(&meta);
                }
                data = literals.into();
            },
            _ => flags &= !RLE,
        }
    }
    if data.len() < 8 {
        flags &= !ORDER;
    }

    // Data that entropy coding does not shrink, including empty data, is stored verbatim.
    let states = if flags & X32 != 0 { 32 } else { 4 };
    let mut coded = Vec::with_capacity(data.len());
    if !data.is_empty() {
        if flags & ORDER != 0 {
            encode_order1(&data, states, &mut coded);
        } else {
            encode_order0(&data, states, &mut coded);
        }
    }
    if coded.len() >= data.len() {
        flags = (flags & !ORDER) | CAT;
        dst.extend_from_slice(&data);
    } else {
        dst.extend_from_slice(&coded);
    }
    dst[0] = flags;
    Ok(dst)
}

/// Packs data with at most 16 distinct symbols into 1, 2 or 4 bits per symbol, least significant
/// bits first. Returns the sorted symbol map and the packed bytes, or `None` for more than 16
/// symbols. A single symbol packs to no bytes.
pub(in crate::codecs) fn pack(src: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
    let mut present = [false; 256];
    for &b in src {
        present[usize::from(b)] = true;
    }
    let map: Vec<u8> = (0..=255u8).filter(|&b| present[usize::from(b)]).collect();
    if map.len() > 16 {
        return None;
    }
    let mut code = [0u8; 256];
    for (i, &s) in map.iter().enumerate() {
        code[usize::from(s)] = i as u8;
    }
    let per_byte = match map.len() {
        0 | 1 => return Some((map, Vec::new())),
        2 => 8,
        3..=4 => 4,
        _ => 2,
    };
    let bits = 8 / per_byte;
    let packed = src
        .chunks(per_byte)
        .map(|chunk| {
            chunk.iter().enumerate().fold(0u8, |acc, (k, &b)| {
                acc | (code[usize::from(b)] << (k * bits))
            })
        })
        .collect();
    Some((map, packed))
}

/// Run-length transform. Symbols whose runs average more than two bytes are run symbols: each
/// of their runs becomes one literal plus a uint7 count of extra copies in the metadata. Returns
/// the metadata (run symbol count, run symbols, counts) and the literals, or `None` when the
/// transform does not shrink the data by at least 1%.
fn rle(src: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
    let mut count = [0u64; 256];
    let mut runs = [0u64; 256];
    let mut prev = None;
    for &b in src {
        count[usize::from(b)] += 1;
        if prev != Some(b) {
            runs[usize::from(b)] += 1;
        }
        prev = Some(b);
    }
    let is_run: Vec<bool> = (0..256).map(|s| count[s] > 2 * runs[s]).collect();
    let symbols: Vec<u8> = (0..=255u8).filter(|&s| is_run[usize::from(s)]).collect();
    if symbols.is_empty() {
        return None;
    }
    let mut meta = Vec::with_capacity(symbols.len() + 1 + src.len() / 4);
    meta.push(symbols.len() as u8);
    meta.extend_from_slice(&symbols);
    let mut literals = Vec::with_capacity(src.len() / 2);
    let mut i = 0;
    while i < src.len() {
        let b = src[i];
        literals.push(b);
        if is_run[usize::from(b)] {
            let run = src[i..].iter().take_while(|&&c| c == b).count();
            write_uint7(&mut meta, (run - 1) as u32);
            i += run;
        } else {
            i += 1;
        }
    }
    if (literals.len() + meta.len()) as f64 >= 0.99 * src.len() as f64 {
        return None;
    }
    Some((meta, literals))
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
    fn new(freq: u32, start: u32, bits: u32) -> Self {
        if freq == 0 {
            return Self::default();
        }
        let shift = 32 - (freq - 1).leading_zeros();
        let rcp_shift = 31 + shift;
        let rcp_freq = (((1u64 << rcp_shift) + u64::from(freq) - 1) / u64::from(freq)) as u32;
        Self {
            x_max: ((RANS_L >> bits) << 16) * freq,
            rcp_freq,
            rcp_shift,
            bias: start,
            cmpl_freq: (1u32 << bits) - freq,
        }
    }
}

fn enc_symbols(freq: &[u32; 256], bits: u32) -> [EncSymbol; 256] {
    let mut syms = [EncSymbol::default(); 256];
    let mut x = 0;
    for (s, &f) in syms.iter_mut().zip(freq) {
        *s = EncSymbol::new(f, x, bits);
        x += f;
    }
    syms
}

/// Encoder output written from back to front in 16-bit words into a pre-allocated buffer.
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
    fn push_u16_le(&mut self, v: u16) {
        if self.pos < 2 {
            self.grow(2);
        }
        self.pos -= 2;
        self.buf[self.pos..self.pos + 2].copy_from_slice(&v.to_le_bytes());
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
        if x >= sym.x_max {
            self.push_u16_le(x as u16);
            x >>= 16;
        }
        let q = ((u64::from(x) * u64::from(sym.rcp_freq)) >> sym.rcp_shift) as u32;
        *state = x + sym.bias + q * sym.cmpl_freq;
    }

    fn finish(&mut self, states: &[u32], dst: &mut Vec<u8>) {
        for &s in states.iter().rev() {
            self.push_u32_le(s);
        }
        dst.extend_from_slice(&self.buf[self.pos..]);
    }
}

/// Writes the alphabet of symbols for which `present` holds in the run-length encoded form read
/// by `read_alphabet`.
fn write_alphabet(present: &[bool; 256], dst: &mut Vec<u8>) {
    crate::codecs::rans4x8::write_symbol_runs(|j| present[j], dst, |_, _| {});
}

/// Writes an order-0 frequency table, the interleaved states and the coded data.
fn encode_order0(src: &[u8], n: usize, dst: &mut Vec<u8>) {
    let mut counts = [0u32; 256];
    for &b in src {
        counts[usize::from(b)] += 1;
    }
    let freq = crate::codecs::normalize_frequencies(&counts, 1 << 12);
    let present = freq.map(|f| f > 0);
    write_alphabet(&present, dst);
    for &f in freq.iter().filter(|&&f| f > 0) {
        write_uint7(dst, f);
    }
    let syms = enc_symbols(&freq, 12);

    let mut out = BackBuffer::new(src.len() + 4 * n + 16);
    let mut states_buf = [RANS_L; 32];
    let states = &mut states_buf[..n];
    let mask = n - 1;
    for (i, &b) in src.iter().enumerate().rev() {
        out.put(&mut states[i & mask], syms[usize::from(b)]);
    }
    out.finish(states, dst);
}

/// Writes order-1 frequency tables (compressed with order 0 when that is smaller), the
/// interleaved states and the coded data.
fn encode_order1(src: &[u8], n: usize, dst: &mut Vec<u8>) {
    const BITS: u32 = 12;
    let chunk = src.len() / n;
    let context = |i: usize| -> usize {
        if i < n * chunk && i.is_multiple_of(chunk) || i == 0 {
            0
        } else {
            usize::from(src[i - 1])
        }
    };
    let mut counts = vec![[0u32; 256]; 256];
    for (i, &b) in src.iter().enumerate() {
        counts[context(i)][usize::from(b)] += 1;
    }
    let mut present = [false; 256];
    present[0] = true;
    for &b in src {
        present[usize::from(b)] = true;
    }
    let first = present.iter().position(|&p| p).unwrap_or(0);
    let freqs: Vec<[u32; 256]> = counts
        .iter()
        .map(|c| {
            if c.iter().all(|&x| x == 0) {
                // A context that is never used; its table is written but never read.
                let mut f = [0; 256];
                f[first] = 1 << BITS;
                f
            } else {
                crate::codecs::normalize_frequencies(c, 1 << BITS)
            }
        })
        .collect();

    let mut table = Vec::new();
    write_alphabet(&present, &mut table);
    let alphabet: Vec<usize> = (0..256).filter(|&s| present[s]).collect();
    for &ctx in &alphabet {
        let row = &freqs[ctx];
        let mut k = 0;
        while k < alphabet.len() {
            let f = row[alphabet[k]];
            write_uint7(&mut table, f);
            k += 1;
            if f == 0 {
                let zeros = alphabet[k..]
                    .iter()
                    .take(255)
                    .take_while(|&&s| row[s] == 0)
                    .count();
                table.push(zeros as u8);
                k += zeros;
            }
        }
    }
    let mut compressed = Vec::new();
    encode_order0(&table, 4, &mut compressed);
    if compressed.len() < table.len() {
        dst.push(((BITS as u8) << 4) | 1);
        write_uint7(dst, table.len() as u32);
        write_uint7(dst, compressed.len() as u32);
        dst.extend_from_slice(&compressed);
    } else {
        dst.push((BITS as u8) << 4);
        dst.extend_from_slice(&table);
    }

    let syms: Vec<[EncSymbol; 256]> = freqs.iter().map(|f| enc_symbols(f, BITS)).collect();
    let mut out = BackBuffer::new(src.len() + 4 * n + 16);
    let mut states_buf = [RANS_L; 32];
    let states = &mut states_buf[..n];
    let put = |out: &mut BackBuffer, state: &mut u32, i: usize| {
        let (ctx, s) = (context(i), usize::from(src[i]));
        out.put(state, syms[ctx][s]);
    };
    for i in (n * chunk..src.len()).rev() {
        put(&mut out, &mut states[n - 1], i);
    }
    for i in (0..chunk).rev() {
        for j in (0..n).rev() {
            put(&mut out, &mut states[j], j * chunk + i);
        }
    }
    out.finish(states, dst);
}
