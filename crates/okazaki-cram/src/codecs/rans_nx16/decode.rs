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

const ORDER0_BITS: u32 = 12;
const ORDER0_TOTAL: usize = 1 << ORDER0_BITS;
const PACKED_MASK_12: u32 = (1 << 12) - 1;
const MISSING_CTX: u32 = u32::MAX;
const EMPTY_CTX: u32 = u32::MAX - 1;

/// Packs a rANS Nx16 lookup entry into a single 32-bit word:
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
    (entry >> 8) & PACKED_MASK_12
}

#[inline(always)]
const fn entry_freq(entry: u32) -> u32 {
    (entry >> 20) + 1
}

/// Fills a flat packed lookup table of length `1 << bits` from normalised frequencies.
///
/// Returns `Ok(true)` if the frequencies sum to `1 << bits`, `Ok(false)` if every frequency is
/// zero (an empty table that errors on any symbol lookup), or `Err(InvalidData)` if the sum
/// exceeds `1 << bits` or falls strictly between `0` and `1 << bits`.
fn fill_packed_table(freq: &[u32; 256], bits: u32, out: &mut [u32]) -> io::Result<bool> {
    let total = 1usize << bits;
    debug_assert_eq!(out.len(), total);
    let mut x = 0usize;
    for (s, &f) in freq.iter().enumerate() {
        if f == 0 {
            continue;
        }
        let end = x + f as usize;
        if end > total {
            return Err(invalid_data("rANS Nx16 frequencies exceed the total"));
        }
        let entry = pack_entry(s as u8, x as u32, f);
        out[x..end].fill(entry);
        x = end;
    }
    if x == 0 {
        return Ok(false);
    }
    if x != total {
        return Err(invalid_data("rANS Nx16 frequencies do not sum to total"));
    }
    Ok(true)
}

#[inline(always)]
fn advance_state(lookup: &[u32], state: &mut u32, bits: u32, mask: u32) -> u8 {
    let m = *state & mask;
    // SAFETY: `lookup.len() == (1 << bits)` and `m = *state & ((1 << bits) - 1) < lookup.len()`.
    let entry = unsafe { *lookup.get_unchecked(m as usize) };
    // Initial states come straight from the stream, so the product can overflow on corrupt
    // input; wrapping matches the SIMD kernels and garbage decodes stay panic-free.
    *state = entry_freq(entry)
        .wrapping_mul(*state >> bits)
        .wrapping_add(m - entry_cum(entry));
    entry_sym(entry)
}

#[inline(always)]
fn renorm_checked(state: &mut u32, src: &mut &[u8]) {
    if *state < RANS_L {
        // The final renormalisations of a stream may run past its end; the decoded
        // symbols do not depend on those bytes.
        if let Ok(w) = read_u16_le(src) {
            *state = (*state << 16) | u32::from(w);
        }
    }
}

/// Branchless 16-bit renormalisation reading speculatively from `ptr`.
///
/// # Safety
///
/// `ptr` must be valid for reading at least 2 bytes (`ptr + 2 <= end`).
#[inline(always)]
unsafe fn renorm_fast_u16(state: &mut u32, ptr: &mut *const u8) {
    // SAFETY: Caller guarantees at least 2 readable bytes at `ptr`.
    let w = unsafe { u16::from_le_bytes((*ptr).cast::<[u8; 2]>().read_unaligned()) };
    let need = *state < RANS_L;
    *state = if need {
        (*state << 16) | u32::from(w)
    } else {
        *state
    };
    // SAFETY: When `need` is true, advancing by 2 stays within `end`; when false, offset is 0.
    *ptr = unsafe { (*ptr).add(usize::from(need) * 2) };
}

fn read_states_into(src: &mut &[u8], states: &mut [u32]) -> io::Result<()> {
    for s in states.iter_mut() {
        *s = read_u32_le(src)?;
    }
    Ok(())
}

/// Flattened order-1 tables for all populated contexts.
///
/// Valid offsets in `offsets` are multiples of `stride` strictly less than `256 * 4096` (bit 31
/// clear). Absent contexts store `MISSING_CTX` and zero-frequency contexts store `EMPTY_CTX`,
/// both of which have bit 31 set.
struct Order1Tables {
    data: Vec<u32>,
    offsets: [u32; 256],
    stride: usize,
}

impl Order1Tables {
    #[cold]
    fn context_error(off: u32) -> io::Error {
        if off == EMPTY_CTX {
            invalid_data("rANS Nx16 state decodes to a zero-frequency symbol")
        } else {
            invalid_data("rANS Nx16 order-1 context has no frequency table")
        }
    }
}

#[cfg(target_arch = "x86_64")]
const fn build_perm_lut_x8() -> [[u8; 16]; 256] {
    let mut lut = [[0x80u8; 16]; 256];
    let mut mask = 0usize;
    while mask < 256 {
        let mut src_byte = 0u8;
        let mut lane = 0usize;
        while lane < 8 {
            if (mask & (1 << lane)) != 0 {
                lut[mask][lane * 2] = src_byte;
                lut[mask][lane * 2 + 1] = src_byte + 1;
                src_byte += 2;
            }
            lane += 1;
        }
        mask += 1;
    }
    lut
}

#[cfg(target_arch = "x86_64")]
static PERM_LUT_X8: [[u8; 16]; 256] = build_perm_lut_x8();

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn renorm8_avx2(
    s: std::arch::x86_64::__m256i,
    zero: std::arch::x86_64::__m256i,
    ptr: &mut *const u8,
) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    // Unsigned `s < (1 << 15)` holds iff `(s >> 15) == 0`.
    let need = _mm256_cmpeq_epi32(_mm256_srli_epi32::<15>(s), zero);
    let mask = _mm256_movemask_ps(_mm256_castsi256_ps(need)) as usize;
    // SAFETY: Caller guarantees at least 16 readable bytes at `*ptr`; `mask` is in `0..256`.
    let (raw, shuf) = unsafe {
        (
            _mm_loadu_si128((*ptr).cast::<__m128i>()),
            _mm_loadu_si128(PERM_LUT_X8.get_unchecked(mask).as_ptr().cast::<__m128i>()),
        )
    };
    let words16 = _mm_shuffle_epi8(raw, shuf);
    let words32 = _mm256_cvtepu16_epi32(words16);
    let refilled = _mm256_or_si256(_mm256_slli_epi32::<16>(s), words32);
    // SAFETY: `mask.count_ones() <= 8`, so advancing by `2 * count_ones <= 16` stays within bounds.
    *ptr = unsafe { (*ptr).add((mask.count_ones() as usize) * 2) };
    _mm256_blendv_epi8(s, refilled, need)
}

/// 32-way AVX2 order-0 rANS Nx16 kernel processing 4 groups of 8 states per 32 output bytes.
///
/// Returns the number of decoded bytes written to `dst` (a multiple of 32) and advances `src`
/// past all consumed renormalisation bytes.
///
/// # Safety
///
/// Caller must verify AVX2 support via `is_x86_feature_detected!("avx2")`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn decode_order0_x32_avx2(
    table: &[u32; ORDER0_TOTAL],
    states: &mut [u32; 32],
    src: &mut &[u8],
    dst: &mut [u8],
) -> usize {
    use std::arch::x86_64::*;

    if dst.len() < 32 || src.len() < 64 {
        return 0;
    }

    let table_ptr = table.as_ptr().cast::<i32>();
    let mask_fff = _mm256_set1_epi32(PACKED_MASK_12 as i32);
    let mask_ff = _mm256_set1_epi32(0xff);
    let ones = _mm256_set1_epi32(1);
    let zero = _mm256_setzero_si256();
    let pack_perm = _mm256_setr_epi32(0, 4, 1, 5, 2, 6, 3, 7);

    // SAFETY: `states` has 32 `u32` elements (128 bytes); each unaligned load reads 32 bytes.
    let (mut s0, mut s1, mut s2, mut s3) = unsafe {
        (
            _mm256_loadu_si256(states.as_ptr().cast::<__m256i>()),
            _mm256_loadu_si256(states.as_ptr().add(8).cast::<__m256i>()),
            _mm256_loadu_si256(states.as_ptr().add(16).cast::<__m256i>()),
            _mm256_loadu_si256(states.as_ptr().add(24).cast::<__m256i>()),
        )
    };

    let base = src.as_ptr();
    let mut ptr = base;
    // SAFETY: Checked `src.len() >= 64` above, so `base + src.len() - 64` is in-bounds.
    let safe_end = unsafe { base.add(src.len() - 64) };
    let fast_end = dst.len() & !31;
    let mut pos = 0usize;

    while pos < fast_end && ptr <= safe_end {
        let m0 = _mm256_and_si256(s0, mask_fff);
        let m1 = _mm256_and_si256(s1, mask_fff);
        let m2 = _mm256_and_si256(s2, mask_fff);
        let m3 = _mm256_and_si256(s3, mask_fff);

        // SAFETY: Every lane of `m0..m3` is masked to `0..4096`, strictly within `table`.
        let (e0, e1, e2, e3) = unsafe {
            (
                _mm256_i32gather_epi32::<4>(table_ptr, m0),
                _mm256_i32gather_epi32::<4>(table_ptr, m1),
                _mm256_i32gather_epi32::<4>(table_ptr, m2),
                _mm256_i32gather_epi32::<4>(table_ptr, m3),
            )
        };

        let f0 = _mm256_add_epi32(_mm256_srli_epi32::<20>(e0), ones);
        let f1 = _mm256_add_epi32(_mm256_srli_epi32::<20>(e1), ones);
        let f2 = _mm256_add_epi32(_mm256_srli_epi32::<20>(e2), ones);
        let f3 = _mm256_add_epi32(_mm256_srli_epi32::<20>(e3), ones);

        let c0 = _mm256_and_si256(_mm256_srli_epi32::<8>(e0), mask_fff);
        let c1 = _mm256_and_si256(_mm256_srli_epi32::<8>(e1), mask_fff);
        let c2 = _mm256_and_si256(_mm256_srli_epi32::<8>(e2), mask_fff);
        let c3 = _mm256_and_si256(_mm256_srli_epi32::<8>(e3), mask_fff);

        s0 = _mm256_add_epi32(
            _mm256_mullo_epi32(f0, _mm256_srli_epi32::<12>(s0)),
            _mm256_sub_epi32(m0, c0),
        );
        s1 = _mm256_add_epi32(
            _mm256_mullo_epi32(f1, _mm256_srli_epi32::<12>(s1)),
            _mm256_sub_epi32(m1, c1),
        );
        s2 = _mm256_add_epi32(
            _mm256_mullo_epi32(f2, _mm256_srli_epi32::<12>(s2)),
            _mm256_sub_epi32(m2, c2),
        );
        s3 = _mm256_add_epi32(
            _mm256_mullo_epi32(f3, _mm256_srli_epi32::<12>(s3)),
            _mm256_sub_epi32(m3, c3),
        );

        let b0 = _mm256_and_si256(e0, mask_ff);
        let b1 = _mm256_and_si256(e1, mask_ff);
        let b2 = _mm256_and_si256(e2, mask_ff);
        let b3 = _mm256_and_si256(e3, mask_ff);
        let p01 = _mm256_packus_epi32(b0, b1);
        let p23 = _mm256_packus_epi32(b2, b3);
        let out = _mm256_permutevar8x32_epi32(_mm256_packus_epi16(p01, p23), pack_perm);

        // SAFETY: `pos + 32 <= fast_end <= dst.len()`.
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().add(pos).cast::<__m256i>(), out) };

        // SAFETY: `ptr <= safe_end = base + src.len() - 64`, so at least 64 bytes remain;
        // each `renorm8_avx2` reads 16 bytes and advances `ptr` by at most 16 bytes.
        unsafe {
            s0 = renorm8_avx2(s0, zero, &mut ptr);
            s1 = renorm8_avx2(s1, zero, &mut ptr);
            s2 = renorm8_avx2(s2, zero, &mut ptr);
            s3 = renorm8_avx2(s3, zero, &mut ptr);
        }

        pos += 32;
    }

    // SAFETY: `states` has 32 `u32` elements (128 bytes).
    unsafe {
        _mm256_storeu_si256(states.as_mut_ptr().cast::<__m256i>(), s0);
        _mm256_storeu_si256(states.as_mut_ptr().add(8).cast::<__m256i>(), s1);
        _mm256_storeu_si256(states.as_mut_ptr().add(16).cast::<__m256i>(), s2);
        _mm256_storeu_si256(states.as_mut_ptr().add(24).cast::<__m256i>(), s3);
    }
    // SAFETY: `ptr` started at `base` and advanced within `src`.
    let consumed = unsafe { ptr.offset_from(base) as usize };
    *src = &src[consumed..];
    pos
}

/// 32-way AVX2 order-1 rANS Nx16 kernel processing 4 groups of 8 lanes per iteration across
/// `0..chunk`.
///
/// # Safety
///
/// Caller must verify AVX2 support via `is_x86_feature_detected!("avx2")` and `bits in 1..=12`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn decode_order1_x32_avx2(
    tables: &Order1Tables,
    bits: u32,
    states: &mut [u32; 32],
    ctxs: &mut [u8; 32],
    src: &mut &[u8],
    dst: &mut [u8],
    chunk: usize,
) -> io::Result<usize> {
    use std::arch::x86_64::*;

    if chunk == 0 || src.len() < 64 {
        return Ok(0);
    }

    let offsets_ptr = tables.offsets.as_ptr().cast::<i32>();
    let data_ptr = tables.data.as_ptr().cast::<i32>();
    let slot_mask = _mm256_set1_epi32(((1u32 << bits) - 1) as i32);
    let mask_fff = _mm256_set1_epi32(PACKED_MASK_12 as i32);
    let mask_ff = _mm256_set1_epi32(0xff);
    let ones = _mm256_set1_epi32(1);
    let zero = _mm256_setzero_si256();
    let shift_bits = _mm_cvtsi32_si128(bits as i32);

    // SAFETY: `states` has 32 `u32` elements (128 bytes).
    let (mut s0, mut s1, mut s2, mut s3) = unsafe {
        (
            _mm256_loadu_si256(states.as_ptr().cast::<__m256i>()),
            _mm256_loadu_si256(states.as_ptr().add(8).cast::<__m256i>()),
            _mm256_loadu_si256(states.as_ptr().add(16).cast::<__m256i>()),
            _mm256_loadu_si256(states.as_ptr().add(24).cast::<__m256i>()),
        )
    };

    let mut ctx_u32 = [0u32; 32];
    for j in 0..32 {
        ctx_u32[j] = u32::from(ctxs[j]);
    }
    // SAFETY: `ctx_u32` has 32 `u32` elements (128 bytes).
    let (mut c0, mut c1, mut c2, mut c3) = unsafe {
        (
            _mm256_loadu_si256(ctx_u32.as_ptr().cast::<__m256i>()),
            _mm256_loadu_si256(ctx_u32.as_ptr().add(8).cast::<__m256i>()),
            _mm256_loadu_si256(ctx_u32.as_ptr().add(16).cast::<__m256i>()),
            _mm256_loadu_si256(ctx_u32.as_ptr().add(24).cast::<__m256i>()),
        )
    };

    let base = src.as_ptr();
    let mut ptr = base;
    // SAFETY: Checked `src.len() >= 64` above.
    let safe_end = unsafe { base.add(src.len() - 64) };
    let dst_ptr = dst.as_mut_ptr();
    let mut i = 0usize;

    while i < chunk && ptr <= safe_end {
        // SAFETY: Every lane of `c0..c3` is in `0..=255`, strictly within `tables.offsets`.
        let (o0, o1, o2, o3) = unsafe {
            (
                _mm256_i32gather_epi32::<4>(offsets_ptr, c0),
                _mm256_i32gather_epi32::<4>(offsets_ptr, c1),
                _mm256_i32gather_epi32::<4>(offsets_ptr, c2),
                _mm256_i32gather_epi32::<4>(offsets_ptr, c3),
            )
        };

        // Valid offsets have bit 31 clear (`< 256 * 4096`); `MISSING_CTX` and `EMPTY_CTX` set bit
        // 31.
        let any_err = _mm256_or_si256(_mm256_or_si256(o0, o1), _mm256_or_si256(o2, o3));
        if _mm256_movemask_ps(_mm256_castsi256_ps(any_err)) != 0 {
            let mut offs = [0u32; 32];
            // SAFETY: `offs` has 32 `u32` elements.
            unsafe {
                _mm256_storeu_si256(offs.as_mut_ptr().cast::<__m256i>(), o0);
                _mm256_storeu_si256(offs.as_mut_ptr().add(8).cast::<__m256i>(), o1);
                _mm256_storeu_si256(offs.as_mut_ptr().add(16).cast::<__m256i>(), o2);
                _mm256_storeu_si256(offs.as_mut_ptr().add(24).cast::<__m256i>(), o3);
            }
            for &off in &offs {
                if off >= EMPTY_CTX {
                    return Err(Order1Tables::context_error(off));
                }
            }
        }

        let m0 = _mm256_and_si256(s0, slot_mask);
        let m1 = _mm256_and_si256(s1, slot_mask);
        let m2 = _mm256_and_si256(s2, slot_mask);
        let m3 = _mm256_and_si256(s3, slot_mask);

        // SAFETY: Every `o` is a valid context offset `k * stride` with `k * stride + stride <=
        // data.len()` and every `m` is `< stride`, so `o + m < data.len() <= i32::MAX`.
        let (e0, e1, e2, e3) = unsafe {
            (
                _mm256_i32gather_epi32::<4>(data_ptr, _mm256_add_epi32(o0, m0)),
                _mm256_i32gather_epi32::<4>(data_ptr, _mm256_add_epi32(o1, m1)),
                _mm256_i32gather_epi32::<4>(data_ptr, _mm256_add_epi32(o2, m2)),
                _mm256_i32gather_epi32::<4>(data_ptr, _mm256_add_epi32(o3, m3)),
            )
        };

        let f0 = _mm256_add_epi32(_mm256_srli_epi32::<20>(e0), ones);
        let f1 = _mm256_add_epi32(_mm256_srli_epi32::<20>(e1), ones);
        let f2 = _mm256_add_epi32(_mm256_srli_epi32::<20>(e2), ones);
        let f3 = _mm256_add_epi32(_mm256_srli_epi32::<20>(e3), ones);

        let cum0 = _mm256_and_si256(_mm256_srli_epi32::<8>(e0), mask_fff);
        let cum1 = _mm256_and_si256(_mm256_srli_epi32::<8>(e1), mask_fff);
        let cum2 = _mm256_and_si256(_mm256_srli_epi32::<8>(e2), mask_fff);
        let cum3 = _mm256_and_si256(_mm256_srli_epi32::<8>(e3), mask_fff);

        s0 = _mm256_add_epi32(
            _mm256_mullo_epi32(f0, _mm256_srl_epi32(s0, shift_bits)),
            _mm256_sub_epi32(m0, cum0),
        );
        s1 = _mm256_add_epi32(
            _mm256_mullo_epi32(f1, _mm256_srl_epi32(s1, shift_bits)),
            _mm256_sub_epi32(m1, cum1),
        );
        s2 = _mm256_add_epi32(
            _mm256_mullo_epi32(f2, _mm256_srl_epi32(s2, shift_bits)),
            _mm256_sub_epi32(m2, cum2),
        );
        s3 = _mm256_add_epi32(
            _mm256_mullo_epi32(f3, _mm256_srl_epi32(s3, shift_bits)),
            _mm256_sub_epi32(m3, cum3),
        );

        c0 = _mm256_and_si256(e0, mask_ff);
        c1 = _mm256_and_si256(e1, mask_ff);
        c2 = _mm256_and_si256(e2, mask_ff);
        c3 = _mm256_and_si256(e3, mask_ff);

        // SAFETY: `ctx_u32` has 32 `u32` elements; `j * chunk + i < 32 * chunk <= dst.len()`.
        unsafe {
            _mm256_storeu_si256(ctx_u32.as_mut_ptr().cast::<__m256i>(), c0);
            _mm256_storeu_si256(ctx_u32.as_mut_ptr().add(8).cast::<__m256i>(), c1);
            _mm256_storeu_si256(ctx_u32.as_mut_ptr().add(16).cast::<__m256i>(), c2);
            _mm256_storeu_si256(ctx_u32.as_mut_ptr().add(24).cast::<__m256i>(), c3);
            for (j, &sym) in ctx_u32.iter().enumerate() {
                *dst_ptr.add(j * chunk + i) = sym as u8;
            }
        }

        // SAFETY: `ptr <= safe_end = base + src.len() - 64`; each group consumes at most 16 bytes.
        unsafe {
            s0 = renorm8_avx2(s0, zero, &mut ptr);
            s1 = renorm8_avx2(s1, zero, &mut ptr);
            s2 = renorm8_avx2(s2, zero, &mut ptr);
            s3 = renorm8_avx2(s3, zero, &mut ptr);
        }

        i += 1;
    }

    // SAFETY: `states` and `ctx_u32` have 32 `u32` elements.
    unsafe {
        _mm256_storeu_si256(states.as_mut_ptr().cast::<__m256i>(), s0);
        _mm256_storeu_si256(states.as_mut_ptr().add(8).cast::<__m256i>(), s1);
        _mm256_storeu_si256(states.as_mut_ptr().add(16).cast::<__m256i>(), s2);
        _mm256_storeu_si256(states.as_mut_ptr().add(24).cast::<__m256i>(), s3);
        _mm256_storeu_si256(ctx_u32.as_mut_ptr().cast::<__m256i>(), c0);
        _mm256_storeu_si256(ctx_u32.as_mut_ptr().add(8).cast::<__m256i>(), c1);
        _mm256_storeu_si256(ctx_u32.as_mut_ptr().add(16).cast::<__m256i>(), c2);
        _mm256_storeu_si256(ctx_u32.as_mut_ptr().add(24).cast::<__m256i>(), c3);
    }
    for j in 0..32 {
        ctxs[j] = ctx_u32[j] as u8;
    }
    // SAFETY: `ptr` started at `base` and advanced within `src`.
    let consumed = unsafe { ptr.offset_from(base) as usize };
    *src = &src[consumed..];
    Ok(i)
}

#[cfg(target_arch = "aarch64")]
const fn build_perm_lut_x4() -> [[u8; 8]; 16] {
    let mut lut = [[0xffu8; 8]; 16];
    let mut mask = 0usize;
    while mask < 16 {
        let mut src_byte = 0u8;
        let mut lane = 0usize;
        while lane < 4 {
            if (mask & (1 << lane)) != 0 {
                lut[mask][lane * 2] = src_byte;
                lut[mask][lane * 2 + 1] = src_byte + 1;
                src_byte += 2;
            }
            lane += 1;
        }
        mask += 1;
    }
    lut
}

#[cfg(target_arch = "aarch64")]
static PERM_LUT_X4: [[u8; 8]; 16] = build_perm_lut_x4();

/// Decodes one symbol on each of four states and renormalises them, reading the refill words in
/// lane order. Returns the packed table entries, whose low bytes are the symbols.
///
/// # Safety
///
/// `*ptr` must be valid for reading 8 bytes.
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[inline]
unsafe fn step4_neon(
    table: &[u32; ORDER0_TOTAL],
    s: &mut std::arch::aarch64::uint32x4_t,
    mask_fff: std::arch::aarch64::uint32x4_t,
    ones: std::arch::aarch64::uint32x4_t,
    bit_weights: std::arch::aarch64::uint32x4_t,
    ptr: &mut *const u8,
) -> std::arch::aarch64::uint32x4_t {
    use std::arch::aarch64::*;
    let m = vandq_u32(*s, mask_fff);
    // SAFETY: Each lane of `m` is masked to `0..4096`, strictly within `table`.
    let entries = unsafe {
        let e = [
            *table.get_unchecked(vgetq_lane_u32::<0>(m) as usize),
            *table.get_unchecked(vgetq_lane_u32::<1>(m) as usize),
            *table.get_unchecked(vgetq_lane_u32::<2>(m) as usize),
            *table.get_unchecked(vgetq_lane_u32::<3>(m) as usize),
        ];
        vld1q_u32(e.as_ptr())
    };
    let freq = vaddq_u32(vshrq_n_u32::<20>(entries), ones);
    let cum = vandq_u32(vshrq_n_u32::<8>(entries), mask_fff);
    let mut next_s = vaddq_u32(vmulq_u32(freq, vshrq_n_u32::<12>(*s)), vsubq_u32(m, cum));
    // Unsigned `next_s < (1 << 15)` holds iff `(next_s >> 15) == 0`.
    let need = vceqzq_u32(vshrq_n_u32::<15>(next_s));
    let mask = vaddvq_u32(vandq_u32(need, bit_weights)) as usize;
    // SAFETY: Caller guarantees at least 8 readable bytes at `*ptr`; `mask` is in `0..16`.
    let (raw, shuf) = unsafe {
        (
            vld1_u8(*ptr),
            vld1_u8(PERM_LUT_X4.get_unchecked(mask).as_ptr()),
        )
    };
    let words16 = vreinterpret_u16_u8(vtbl1_u8(raw, shuf));
    let words32 = vmovl_u16(words16);
    let refilled = vorrq_u32(vshlq_n_u32::<16>(next_s), words32);
    next_s = vbslq_u32(need, refilled, next_s);
    // SAFETY: `mask.count_ones() <= 4`, so advancing by `2 * count_ones <= 8` stays within bounds.
    *ptr = unsafe { (*ptr).add((mask.count_ones() as usize) * 2) };
    *s = next_s;
    entries
}

/// 32-way NEON order-0 rANS Nx16 kernel processing 8 groups of 4 states per 32 output bytes.
///
/// # Safety
///
/// Requires AArch64 NEON (baseline on `aarch64`).
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn decode_order0_x32_neon(
    table: &[u32; ORDER0_TOTAL],
    states: &mut [u32; 32],
    src: &mut &[u8],
    dst: &mut [u8],
) -> usize {
    use std::arch::aarch64::*;

    if dst.len() < 32 || src.len() < 64 {
        return 0;
    }

    let mask_fff = vdupq_n_u32(PACKED_MASK_12);
    let ones = vdupq_n_u32(1);
    let weights_arr = [1u32, 2, 4, 8];
    // SAFETY: `weights_arr` has 4 `u32` elements.
    let bit_weights = unsafe { vld1q_u32(weights_arr.as_ptr()) };

    // SAFETY: `states` has 32 `u32` elements; each load reads 4 `u32`s.
    let mut s = unsafe {
        [
            vld1q_u32(states.as_ptr()),
            vld1q_u32(states.as_ptr().add(4)),
            vld1q_u32(states.as_ptr().add(8)),
            vld1q_u32(states.as_ptr().add(12)),
            vld1q_u32(states.as_ptr().add(16)),
            vld1q_u32(states.as_ptr().add(20)),
            vld1q_u32(states.as_ptr().add(24)),
            vld1q_u32(states.as_ptr().add(28)),
        ]
    };

    let base = src.as_ptr();
    let mut ptr = base;
    // SAFETY: Checked `src.len() >= 64` above.
    let safe_end = unsafe { base.add(src.len() - 64) };
    let fast_end = dst.len() & !31;
    let mut pos = 0usize;

    while pos < fast_end && ptr <= safe_end {
        // SAFETY: `ptr <= safe_end = base + src.len() - 64`, so 8 groups * max 8 bytes = 64 bytes
        // are strictly readable.
        let (e0, e1, e2, e3, e4, e5, e6, e7) = unsafe {
            (
                step4_neon(table, &mut s[0], mask_fff, ones, bit_weights, &mut ptr),
                step4_neon(table, &mut s[1], mask_fff, ones, bit_weights, &mut ptr),
                step4_neon(table, &mut s[2], mask_fff, ones, bit_weights, &mut ptr),
                step4_neon(table, &mut s[3], mask_fff, ones, bit_weights, &mut ptr),
                step4_neon(table, &mut s[4], mask_fff, ones, bit_weights, &mut ptr),
                step4_neon(table, &mut s[5], mask_fff, ones, bit_weights, &mut ptr),
                step4_neon(table, &mut s[6], mask_fff, ones, bit_weights, &mut ptr),
                step4_neon(table, &mut s[7], mask_fff, ones, bit_weights, &mut ptr),
            )
        };

        let p01 = vcombine_u16(vmovn_u32(e0), vmovn_u32(e1));
        let p23 = vcombine_u16(vmovn_u32(e2), vmovn_u32(e3));
        let p45 = vcombine_u16(vmovn_u32(e4), vmovn_u32(e5));
        let p67 = vcombine_u16(vmovn_u32(e6), vmovn_u32(e7));
        let lo = vcombine_u8(vmovn_u16(p01), vmovn_u16(p23));
        let hi = vcombine_u8(vmovn_u16(p45), vmovn_u16(p67));

        // SAFETY: `pos + 32 <= fast_end <= dst.len()`.
        unsafe {
            vst1q_u8(dst.as_mut_ptr().add(pos), lo);
            vst1q_u8(dst.as_mut_ptr().add(pos + 16), hi);
        }
        pos += 32;
    }

    // SAFETY: `states` has 32 `u32` elements.
    unsafe {
        for (k, &v) in s.iter().enumerate() {
            vst1q_u32(states.as_mut_ptr().add(k * 4), v);
        }
    }
    // SAFETY: `ptr` started at `base` and advanced within `src`.
    let consumed = unsafe { ptr.offset_from(base) as usize };
    *src = &src[consumed..];
    pos
}

fn decode_order0_x4(
    table: &[u32; ORDER0_TOTAL],
    src: &mut &[u8],
    dst: &mut [u8],
) -> io::Result<()> {
    let mut states = [0u32; 4];
    read_states_into(src, &mut states)?;
    let [mut s0, mut s1, mut s2, mut s3] = states;

    let mut pos = 0usize;
    let fast_end = dst.len() & !3;
    if src.len() >= 8 {
        let base = src.as_ptr();
        let mut ptr = base;
        // SAFETY: Checked `src.len() >= 8` above.
        let safe_end = unsafe { base.add(src.len() - 8) };
        while pos < fast_end && ptr <= safe_end {
            let b0 = advance_state(table, &mut s0, ORDER0_BITS, PACKED_MASK_12);
            let b1 = advance_state(table, &mut s1, ORDER0_BITS, PACKED_MASK_12);
            let b2 = advance_state(table, &mut s2, ORDER0_BITS, PACKED_MASK_12);
            let b3 = advance_state(table, &mut s3, ORDER0_BITS, PACKED_MASK_12);
            // SAFETY: `pos + 4 <= fast_end <= dst.len()`.
            unsafe {
                *dst.get_unchecked_mut(pos) = b0;
                *dst.get_unchecked_mut(pos + 1) = b1;
                *dst.get_unchecked_mut(pos + 2) = b2;
                *dst.get_unchecked_mut(pos + 3) = b3;
            }
            // SAFETY: `ptr <= base + src.len() - 8`, so at least 8 bytes remain for 4 lanes
            // that each read at most 2 bytes (even speculatively on the last lane: max offset
            // 6..8).
            unsafe {
                renorm_fast_u16(&mut s0, &mut ptr);
                renorm_fast_u16(&mut s1, &mut ptr);
                renorm_fast_u16(&mut s2, &mut ptr);
                renorm_fast_u16(&mut s3, &mut ptr);
            }
            pos += 4;
        }
        // SAFETY: `ptr` started at `base` and advanced within `src`.
        let consumed = unsafe { ptr.offset_from(base) as usize };
        *src = &src[consumed..];
    }

    let mut states = [s0, s1, s2, s3];
    for chunk in dst[pos..].chunks_mut(4) {
        for (d, state) in chunk.iter_mut().zip(&mut states) {
            *d = advance_state(table, state, ORDER0_BITS, PACKED_MASK_12);
            renorm_checked(state, src);
        }
    }
    Ok(())
}

fn decode_order0_x32_scalar_tail(
    table: &[u32; ORDER0_TOTAL],
    states: &mut [u32; 32],
    src: &mut &[u8],
    dst: &mut [u8],
) {
    for chunk in dst.chunks_mut(32) {
        for (d, state) in chunk.iter_mut().zip(states.iter_mut()) {
            *d = advance_state(table, state, ORDER0_BITS, PACKED_MASK_12);
            renorm_checked(state, src);
        }
    }
}

fn decode_order0(src: &mut &[u8], dst: &mut [u8], n: usize) -> io::Result<()> {
    let alphabet = read_alphabet(src)?;
    let mut freq = [0u32; 256];
    for (f, _) in freq.iter_mut().zip(alphabet).filter(|(_, a)| *a) {
        *f = read_uint7_usize(src)? as u32;
    }
    normalize(&mut freq, ORDER0_BITS)?;
    let mut table = [0u32; ORDER0_TOTAL];
    let populated = fill_packed_table(&freq, ORDER0_BITS, &mut table)?;
    if !populated {
        let mut dummy = [0u32; 32];
        read_states_into(src, &mut dummy[..n])?;
        if !dst.is_empty() {
            return Err(invalid_data(
                "rANS Nx16 state decodes to a zero-frequency symbol",
            ));
        }
        return Ok(());
    }

    if n == 4 {
        return decode_order0_x4(&table, src, dst);
    }

    debug_assert_eq!(n, 32);
    let mut states = [0u32; 32];
    read_states_into(src, &mut states)?;

    #[cfg(target_arch = "x86_64")]
    let pos = if is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 availability was verified by `is_x86_feature_detected!("avx2")`.
        unsafe { decode_order0_x32_avx2(&table, &mut states, src, dst) }
    } else {
        0
    };
    #[cfg(target_arch = "aarch64")]
    // SAFETY: NEON is baseline on `aarch64`.
    let pos = unsafe { decode_order0_x32_neon(&table, &mut states, src, dst) };
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    let pos = 0;

    decode_order0_x32_scalar_tail(&table, &mut states, src, &mut dst[pos..]);
    Ok(())
}

fn decode_order1_x4(
    tables: &Order1Tables,
    bits: u32,
    src: &mut &[u8],
    dst: &mut [u8],
) -> io::Result<()> {
    let mut states = [0u32; 4];
    read_states_into(src, &mut states)?;
    let [mut s0, mut s1, mut s2, mut s3] = states;
    let (mut c0, mut c1, mut c2, mut c3) = (0u8, 0u8, 0u8, 0u8);
    let chunk = dst.len() / 4;
    let mask = (1u32 << bits) - 1;
    let stride = tables.stride;

    let mut i = 0usize;
    if src.len() >= 8 {
        let base = src.as_ptr();
        let mut ptr = base;
        // SAFETY: Checked `src.len() >= 8` above.
        let safe_end = unsafe { base.add(src.len() - 8) };
        while i < chunk && ptr <= safe_end {
            let o0 = tables.offsets[usize::from(c0)];
            let o1 = tables.offsets[usize::from(c1)];
            let o2 = tables.offsets[usize::from(c2)];
            let o3 = tables.offsets[usize::from(c3)];
            if (o0 | o1 | o2 | o3) >= EMPTY_CTX {
                for off in [o0, o1, o2, o3] {
                    if off >= EMPTY_CTX {
                        return Err(Order1Tables::context_error(off));
                    }
                }
            }
            // SAFETY: Non-sentinel offsets are valid multiples of `stride` inside `tables.data`.
            let (b0, b1, b2, b3) = unsafe {
                let t0 = tables.data.get_unchecked(o0 as usize..o0 as usize + stride);
                let t1 = tables.data.get_unchecked(o1 as usize..o1 as usize + stride);
                let t2 = tables.data.get_unchecked(o2 as usize..o2 as usize + stride);
                let t3 = tables.data.get_unchecked(o3 as usize..o3 as usize + stride);
                (
                    advance_state(t0, &mut s0, bits, mask),
                    advance_state(t1, &mut s1, bits, mask),
                    advance_state(t2, &mut s2, bits, mask),
                    advance_state(t3, &mut s3, bits, mask),
                )
            };
            // SAFETY: `i < chunk`, so `3 * chunk + i < 4 * chunk <= dst.len()`.
            unsafe {
                *dst.get_unchecked_mut(i) = b0;
                *dst.get_unchecked_mut(chunk + i) = b1;
                *dst.get_unchecked_mut(2 * chunk + i) = b2;
                *dst.get_unchecked_mut(3 * chunk + i) = b3;
            }
            c0 = b0;
            c1 = b1;
            c2 = b2;
            c3 = b3;
            // SAFETY: `ptr <= base + src.len() - 8`, so at least 8 bytes remain for 4 lanes.
            unsafe {
                renorm_fast_u16(&mut s0, &mut ptr);
                renorm_fast_u16(&mut s1, &mut ptr);
                renorm_fast_u16(&mut s2, &mut ptr);
                renorm_fast_u16(&mut s3, &mut ptr);
            }
            i += 1;
        }
        // SAFETY: `ptr` started at `base` and advanced within `src`.
        let consumed = unsafe { ptr.offset_from(base) as usize };
        *src = &src[consumed..];
    }

    let mut states = [s0, s1, s2, s3];
    let mut ctxs = [c0, c1, c2, c3];
    while i < chunk {
        for (j, (state, ctx)) in states.iter_mut().zip(&mut ctxs).enumerate() {
            let off = tables.offsets[usize::from(*ctx)];
            if off >= EMPTY_CTX {
                return Err(Order1Tables::context_error(off));
            }
            let table = &tables.data[off as usize..off as usize + stride];
            let sym = advance_state(table, state, bits, mask);
            renorm_checked(state, src);
            dst[j * chunk + i] = sym;
            *ctx = sym;
        }
        i += 1;
    }
    let (state, ctx) = (&mut states[3], &mut ctxs[3]);
    for d in &mut dst[4 * chunk..] {
        let off = tables.offsets[usize::from(*ctx)];
        if off >= EMPTY_CTX {
            return Err(Order1Tables::context_error(off));
        }
        let table = &tables.data[off as usize..off as usize + stride];
        let sym = advance_state(table, state, bits, mask);
        renorm_checked(state, src);
        *d = sym;
        *ctx = sym;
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

    if n == 4 {
        return decode_order1_x4(&tables, bits, src, dst);
    }

    debug_assert_eq!(n, 32);
    let mut states = [0u32; 32];
    read_states_into(src, &mut states)?;
    let mut ctxs = [0u8; 32];
    let chunk = dst.len() / 32;
    let mask = (1u32 << bits) - 1;
    let stride = tables.stride;

    #[allow(unused_mut)]
    let mut start = 0usize;

    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 availability verified above and `bits` is checked in `1..=12`.
        start = unsafe {
            decode_order1_x32_avx2(&tables, bits, &mut states, &mut ctxs, src, dst, chunk)?
        };
    }

    for i in start..chunk {
        for (j, (state, ctx)) in states.iter_mut().zip(&mut ctxs).enumerate() {
            let off = tables.offsets[usize::from(*ctx)];
            if off >= EMPTY_CTX {
                return Err(Order1Tables::context_error(off));
            }
            let table = &tables.data[off as usize..off as usize + stride];
            let sym = advance_state(table, state, bits, mask);
            renorm_checked(state, src);
            dst[j * chunk + i] = sym;
            *ctx = sym;
        }
    }
    let (state, ctx) = (&mut states[31], &mut ctxs[31]);
    for d in &mut dst[32 * chunk..] {
        let off = tables.offsets[usize::from(*ctx)];
        if off >= EMPTY_CTX {
            return Err(Order1Tables::context_error(off));
        }
        let table = &tables.data[off as usize..off as usize + stride];
        let sym = advance_state(table, state, bits, mask);
        renorm_checked(state, src);
        *d = sym;
        *ctx = sym;
    }
    Ok(())
}

/// Reads one frequency table per context in the alphabet into a flat packed table buffer.
/// Within a table a zero frequency is followed by a count of further zero entries that are
/// omitted.
fn read_order1_tables(src: &mut &[u8], bits: u32) -> io::Result<Order1Tables> {
    let alphabet = read_alphabet(src)?;
    let stride = 1usize << bits;
    let count = alphabet.iter().filter(|&&a| a).count();
    let mut data = Vec::with_capacity(count * stride);
    let mut offsets = [MISSING_CTX; 256];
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
        let off = data.len();
        data.resize(off + stride, 0);
        if fill_packed_table(&freq, bits, &mut data[off..off + stride])? {
            offsets[i] = off as u32;
        } else {
            data.truncate(off);
            offsets[i] = EMPTY_CTX;
        }
    }
    Ok(Order1Tables {
        data,
        offsets,
        stride,
    })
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

    #[test]
    fn packed_entry_handles_full_frequency_4096() {
        let entry = pack_entry(b'A', 0, 4096);
        assert_eq!(entry_sym(entry), b'A');
        assert_eq!(entry_cum(entry), 0);
        assert_eq!(entry_freq(entry), 4096);

        let entry2 = pack_entry(255, 4095, 1);
        assert_eq!(entry_sym(entry2), 255);
        assert_eq!(entry_cum(entry2), 4095);
        assert_eq!(entry_freq(entry2), 1);
    }

    #[test]
    fn x32_order0_and_order1_round_trip_varied_lengths() {
        let mut seed = 0x517c_c1b7_2722_0a95u64;
        let mut next = || {
            seed ^= seed >> 12;
            seed ^= seed << 25;
            seed ^= seed >> 27;
            seed.wrapping_mul(0x2545_f491_4f6c_dd1d)
        };
        for len in [1001usize, 1023, 1024, 1025, 1055, 1056, 1057, 4097, 8192] {
            let dna: Vec<u8> = (0..len).map(|_| b"ACGTN"[(next() % 5) as usize]).collect();
            let constant = vec![b'Q'; len];
            for data in [dna, constant] {
                for flags in [X32, X32 | ORDER] {
                    let encoded = super::super::encode(&data, flags).unwrap();
                    let decoded = decode(&encoded, 0).unwrap();
                    assert_eq!(decoded, data, "flags={flags:#04x}, len={len}");
                }
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn avx2_x32_matches_scalar_including_high_bit_states() {
        if !is_x86_feature_detected!("avx2") {
            return;
        }
        let mut freq = [0u32; 256];
        freq[b'A' as usize] = 1024;
        freq[b'C' as usize] = 1024;
        freq[b'G' as usize] = 1024;
        freq[b'T' as usize] = 1024;
        let mut table = [0u32; ORDER0_TOTAL];
        assert!(fill_packed_table(&freq, ORDER0_BITS, &mut table).unwrap());

        // Mix states below RANS_L, normal states, and states with bit 31 set (>= 0x8000_0000).
        let mut init_states = [0u32; 32];
        for (i, s) in init_states.iter_mut().enumerate() {
            *s = match i % 4 {
                0 => 100 + i as u32,
                1 => RANS_L + (i as u32) * 137,
                2 => 0x8000_0000 | ((i as u32) * 4099),
                _ => 0xffff_f000u32.wrapping_add(i as u32),
            };
        }
        let stream: Vec<u8> = (0..512).map(|i| ((i * 37 + 13) & 0xff) as u8).collect();

        for out_len in [0usize, 1, 31, 32, 33, 63, 64, 95, 96, 129, 257] {
            let mut s_scalar = init_states;
            let mut src_scalar = stream.as_slice();
            let mut dst_scalar = vec![0u8; out_len];
            decode_order0_x32_scalar_tail(&table, &mut s_scalar, &mut src_scalar, &mut dst_scalar);

            let mut s_avx2 = init_states;
            let mut src_avx2 = stream.as_slice();
            let mut dst_avx2 = vec![0u8; out_len];
            // SAFETY: Verified AVX2 support above.
            let done = unsafe {
                decode_order0_x32_avx2(&table, &mut s_avx2, &mut src_avx2, &mut dst_avx2)
            };
            decode_order0_x32_scalar_tail(
                &table,
                &mut s_avx2,
                &mut src_avx2,
                &mut dst_avx2[done..],
            );

            assert_eq!(dst_avx2, dst_scalar, "out_len={out_len}");
            assert_eq!(s_avx2, s_scalar, "states mismatch for out_len={out_len}");
            assert_eq!(
                src_avx2.len(),
                src_scalar.len(),
                "consumed mismatch for out_len={out_len}"
            );
        }
    }
}
