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
fn pack(src: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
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

/// Encoder output, written back to front in 16-bit words.
struct Reversed(Vec<u8>);

impl Reversed {
    #[inline]
    fn put(&mut self, state: &mut u32, freq: u32, start: u32, bits: u32) {
        let x_max = ((RANS_L >> bits) << 16) * freq;
        if *state >= x_max {
            self.0.extend_from_slice(&(*state as u16).to_be_bytes());
            *state >>= 16;
        }
        *state = ((*state / freq) << bits) + (*state % freq) + start;
    }

    fn finish(mut self, states: &[u32], dst: &mut Vec<u8>) {
        for &s in states.iter().rev() {
            self.0.extend_from_slice(&s.to_be_bytes());
        }
        self.0.reverse();
        dst.extend_from_slice(&self.0);
    }
}

fn cumulative(freq: &[u32; 256]) -> [u32; 256] {
    let mut cum = [0u32; 256];
    let mut x = 0;
    for (c, &f) in cum.iter_mut().zip(freq) {
        *c = x;
        x += f;
    }
    cum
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
    let cum = cumulative(&freq);

    let mut out = Reversed(Vec::with_capacity(src.len() + 4 * n));
    let mut states = vec![RANS_L; n];
    for (i, &b) in src.iter().enumerate().rev() {
        let s = usize::from(b);
        out.put(&mut states[i % n], freq[s], cum[s], 12);
    }
    out.finish(&states, dst);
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

    let cums: Vec<[u32; 256]> = freqs.iter().map(cumulative).collect();
    let mut out = Reversed(Vec::with_capacity(src.len() + 4 * n));
    let mut states = vec![RANS_L; n];
    let put = |out: &mut Reversed, state: &mut u32, i: usize| {
        let (ctx, s) = (context(i), usize::from(src[i]));
        out.put(state, freqs[ctx][s], cums[ctx][s], BITS);
    };
    for i in (n * chunk..src.len()).rev() {
        put(&mut out, &mut states[n - 1], i);
    }
    for i in (0..chunk).rev() {
        for j in (0..n).rev() {
            put(&mut out, &mut states[j], j * chunk + i);
        }
    }
    out.finish(&states, dst);
}
