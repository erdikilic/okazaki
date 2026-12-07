//! BAM sequence and quality kernels with SIMD implementations.
//!
//! Sequences use the 4-bit BAM encoding: each byte holds two bases, the first in the high nibble,
//! and base codes index [`BAM_BASES`]. For an odd number of bases the low nibble of the last byte
//! is padding. Qualities are raw Phred scores (no +33 offset), with `0xFF` marking absent QUAL.
//!
//! On x86_64 the AVX2 or SSSE3 implementation is selected at runtime by CPU feature detection;
//! on aarch64 NEON is used where implemented; other targets use scalar code. All
//! implementations produce identical results.
#![allow(unsafe_op_in_unsafe_fn)]

/// Canonical BAM 4-bit base alphabet (indices 0..=15).
pub const BAM_BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// 256-entry pair lookup table for scalar 4-bit BAM sequence unpacking.
const UNPACK_PAIRS: [[u8; 2]; 256] = {
    let mut pairs = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        pairs[i] = [BAM_BASES[i >> 4], BAM_BASES[i & 0x0f]];
        i += 1;
    }
    pairs
};

/// 256-entry ASCII -> 4-bit BAM base lookup table (case-insensitive; unknown -> 15 'N').
const ASCII_TO_4BIT: [u8; 256] = {
    let mut t = [15u8; 256];
    t[b'=' as usize] = 0;
    t[b'A' as usize] = 1;
    t[b'a' as usize] = 1;
    t[b'C' as usize] = 2;
    t[b'c' as usize] = 2;
    t[b'M' as usize] = 3;
    t[b'm' as usize] = 3;
    t[b'G' as usize] = 4;
    t[b'g' as usize] = 4;
    t[b'R' as usize] = 5;
    t[b'r' as usize] = 5;
    t[b'S' as usize] = 6;
    t[b's' as usize] = 6;
    t[b'V' as usize] = 7;
    t[b'v' as usize] = 7;
    t[b'T' as usize] = 8;
    t[b't' as usize] = 8;
    t[b'W' as usize] = 9;
    t[b'w' as usize] = 9;
    t[b'Y' as usize] = 10;
    t[b'y' as usize] = 10;
    t[b'H' as usize] = 11;
    t[b'h' as usize] = 11;
    t[b'K' as usize] = 12;
    t[b'k' as usize] = 12;
    t[b'D' as usize] = 13;
    t[b'd' as usize] = 13;
    t[b'B' as usize] = 14;
    t[b'b' as usize] = 14;
    t[b'N' as usize] = 15;
    t[b'n' as usize] = 15;
    t
};

/// Unpacks `len` 4-bit BAM bases from `packed` into `dst` (clearing `dst` first).
///
/// Bases are written as uppercase ASCII from [`BAM_BASES`]. Only the first `len.div_ceil(2)`
/// bytes of `packed` are read. Uses AVX2 or SSSE3 table lookups on x86_64, NEON on aarch64, and
/// [`unpack_seq_scalar`] elsewhere.
///
/// # Panics
///
/// Panics if `packed` is shorter than `len.div_ceil(2)` bytes.
#[inline]
pub fn unpack_seq(packed: &[u8], len: usize, dst: &mut Vec<u8>) {
    dst.clear();
    if len == 0 {
        return;
    }
    let packed_len = len.div_ceil(2);
    debug_assert!(packed.len() >= packed_len);
    let src = &packed[..packed_len];

    // Reserve `packed_len * 2` so SIMD can write full pairs, then truncate to `len`.
    dst.reserve(packed_len * 2);

    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 verified at runtime; dst has >= packed_len * 2 spare capacity.
            unsafe {
                unpack_seq_avx2(src, dst);
            }
            dst.truncate(len);
            return;
        }
        if std::arch::is_x86_feature_detected!("ssse3") {
            // SAFETY: SSSE3 verified at runtime; dst has >= packed_len * 2 spare capacity.
            unsafe {
                unpack_seq_ssse3(src, dst);
            }
            dst.truncate(len);
            return;
        }
    }

    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is mandatory on aarch64; dst has >= packed_len * 2 spare capacity.
        unsafe {
            unpack_seq_neon(src, dst);
        }
        dst.truncate(len);
    }

    #[cfg(not(target_arch = "aarch64"))]
    {
        unpack_seq_scalar(src, dst);
        dst.truncate(len);
    }
}

/// Appends two ASCII bases per byte of `src` to `dst` using a 256-entry lookup table.
///
/// Always writes `2 * src.len()` bases, including the padding nibble of an odd-length
/// sequence; truncate `dst` to the sequence length afterwards. Unlike [`unpack_seq`], `dst` is
/// not cleared first.
#[inline]
pub fn unpack_seq_scalar(src: &[u8], dst: &mut Vec<u8>) {
    let start = dst.len();
    let out_len = src.len() * 2;
    dst.reserve(out_len);
    // SAFETY: We initialize every byte in `start..start + out_len` immediately below.
    unsafe {
        let mut p = dst.as_mut_ptr().add(start);
        for &b in src {
            let pair = UNPACK_PAIRS[usize::from(b)];
            std::ptr::write(p, pair[0]);
            std::ptr::write(p.add(1), pair[1]);
            p = p.add(2);
        }
        dst.set_len(start + out_len);
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn unpack_seq_avx2(src: &[u8], dst: &mut Vec<u8>) {
    use std::arch::x86_64::*;

    let lut128 = _mm_loadu_si128(BAM_BASES.as_ptr().cast());
    let lut256 = _mm256_broadcastsi128_si256(lut128);
    let mask_0f = _mm256_set1_epi8(0x0f);

    let mut i = 0usize;
    let len = src.len();
    let dst_ptr = dst.as_mut_ptr();

    while i + 32 <= len {
        let packed = _mm256_loadu_si256(src.as_ptr().add(i).cast());
        let lo = _mm256_and_si256(packed, mask_0f);
        let hi = _mm256_and_si256(_mm256_srli_epi16(packed, 4), mask_0f);

        let dec_hi = _mm256_shuffle_epi8(lut256, hi);
        let dec_lo = _mm256_shuffle_epi8(lut256, lo);

        // inter_lo: lane0 = bytes 0..8 (16 bases), lane1 = bytes 16..24 (16 bases)
        // inter_hi: lane0 = bytes 8..16 (16 bases), lane1 = bytes 24..32 (16 bases)
        let inter_lo = _mm256_unpacklo_epi8(dec_hi, dec_lo);
        let inter_hi = _mm256_unpackhi_epi8(dec_hi, dec_lo);

        // Permute 128-bit lanes back into linear sequential order.
        let out0 = _mm256_permute2x128_si256::<0x20>(inter_lo, inter_hi);
        let out1 = _mm256_permute2x128_si256::<0x31>(inter_lo, inter_hi);

        _mm256_storeu_si256(dst_ptr.add(i * 2).cast(), out0);
        _mm256_storeu_si256(dst_ptr.add(i * 2 + 32).cast(), out1);
        i += 32;
    }

    dst.set_len(i * 2);
    if i < len {
        unpack_seq_scalar(&src[i..], dst);
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "ssse3")]
unsafe fn unpack_seq_ssse3(src: &[u8], dst: &mut Vec<u8>) {
    use std::arch::x86_64::*;

    let lut = _mm_loadu_si128(BAM_BASES.as_ptr().cast());
    let mask_0f = _mm_set1_epi8(0x0f);

    let mut i = 0usize;
    let len = src.len();
    let dst_ptr = dst.as_mut_ptr();

    while i + 16 <= len {
        let packed = _mm_loadu_si128(src.as_ptr().add(i).cast());
        let lo = _mm_and_si128(packed, mask_0f);
        let hi = _mm_and_si128(_mm_srli_epi16(packed, 4), mask_0f);

        let dec_hi = _mm_shuffle_epi8(lut, hi);
        let dec_lo = _mm_shuffle_epi8(lut, lo);

        let out0 = _mm_unpacklo_epi8(dec_hi, dec_lo);
        let out1 = _mm_unpackhi_epi8(dec_hi, dec_lo);

        _mm_storeu_si128(dst_ptr.add(i * 2).cast(), out0);
        _mm_storeu_si128(dst_ptr.add(i * 2 + 16).cast(), out1);
        i += 16;
    }

    dst.set_len(i * 2);
    if i < len {
        unpack_seq_scalar(&src[i..], dst);
    }
}

#[cfg(target_arch = "aarch64")]
unsafe fn unpack_seq_neon(src: &[u8], dst: &mut Vec<u8>) {
    use std::arch::aarch64::*;

    let lut = vld1q_u8(BAM_BASES.as_ptr());
    let mask_0f = vdupq_n_u8(0x0f);
    let mut i = 0usize;
    let len = src.len();
    let dst_ptr = dst.as_mut_ptr();

    while i + 16 <= len {
        let packed = vld1q_u8(src.as_ptr().add(i));
        let lo = vandq_u8(packed, mask_0f);
        let hi = vshrq_n_u8::<4>(packed);
        let dec_hi = vqtbl1q_u8(lut, hi);
        let dec_lo = vqtbl1q_u8(lut, lo);
        let out0 = vzip1q_u8(dec_hi, dec_lo);
        let out1 = vzip2q_u8(dec_hi, dec_lo);
        vst1q_u8(dst_ptr.add(i * 2), out0);
        vst1q_u8(dst_ptr.add(i * 2 + 16), out1);
        i += 16;
    }

    dst.set_len(i * 2);
    if i < len {
        unpack_seq_scalar(&src[i..], dst);
    }
}

/// Packs ASCII bases into the 4-bit BAM sequence encoding, appending `ascii.len().div_ceil(2)`
/// bytes to `dst`.
///
/// Matching is case-insensitive; characters outside `=ACMGRSVTWYHKDBN` are encoded as `N`
/// (code 15). For an odd-length input the final low nibble is `0`.
#[inline]
pub fn pack_seq(ascii: &[u8], dst: &mut Vec<u8>) {
    let out_len = ascii.len().div_ceil(2);
    dst.reserve(out_len);
    let (pairs, rem) = ascii.as_chunks::<2>();
    for &[a, b] in pairs {
        dst.push((ASCII_TO_4BIT[usize::from(a)] << 4) | ASCII_TO_4BIT[usize::from(b)]);
    }
    if let [a] = rem {
        dst.push(ASCII_TO_4BIT[usize::from(*a)] << 4);
    }
}

/// Appends bases `[start, end)` from a 4-bit packed BAM sequence to `dst`, in packed form.
///
/// The output is identical to packing the corresponding ASCII bases with [`pack_seq`], so the
/// padding nibble of an odd-length result is `0`. An even `start` copies whole bytes; an odd
/// `start` shifts every output byte by one nibble, using AVX2 on x86_64 when available at
/// runtime and a scalar loop otherwise (including on aarch64).
///
/// Requires `start <= end`; the result is unspecified otherwise.
///
/// # Panics
///
/// Panics if `packed` is shorter than `end.div_ceil(2)` bytes, and on `start > end` when
/// overflow checks are enabled.
#[inline]
pub fn slice_packed_seq(packed: &[u8], start: usize, end: usize, dst: &mut Vec<u8>) {
    let n = end - start;
    if n == 0 {
        return;
    }
    let src = &packed[start / 2..end.div_ceil(2)];
    if start.is_multiple_of(2) {
        dst.extend_from_slice(src);
        if !n.is_multiple_of(2)
            && let Some(last) = dst.last_mut()
        {
            *last &= 0xf0;
        }
        return;
    }

    // Odd start: output has `full_pairs = n / 2` shifted bytes from `src[i]` and `src[i+1]`,
    // plus one final `(src[last] << 4)` byte when `n` is odd.
    let full_pairs = n / 2;
    let out_bytes = n.div_ceil(2);
    dst.reserve(out_bytes);

    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 checked; `src.len() >= full_pairs + 1` when `full_pairs > 0`.
            unsafe {
                shift_nibbles_avx2(src, full_pairs, dst);
            }
            if !n.is_multiple_of(2) {
                dst.push(src[full_pairs] << 4);
            }
            return;
        }
    }

    for i in 0..full_pairs {
        dst.push((src[i] << 4) | (src[i + 1] >> 4));
    }
    if !n.is_multiple_of(2) {
        dst.push(src[full_pairs] << 4);
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn shift_nibbles_avx2(src: &[u8], full_pairs: usize, dst: &mut Vec<u8>) {
    use std::arch::x86_64::*;

    let mask_f0 = _mm256_set1_epi8(0xf0u8 as i8);
    let mask_0f = _mm256_set1_epi8(0x0f);
    let base = dst.len();
    let dst_ptr = dst.as_mut_ptr().add(base);
    let mut i = 0usize;

    while i + 32 <= full_pairs {
        let a = _mm256_loadu_si256(src.as_ptr().add(i).cast());
        let b = _mm256_loadu_si256(src.as_ptr().add(i + 1).cast());
        let hi = _mm256_and_si256(_mm256_slli_epi16(a, 4), mask_f0);
        let lo = _mm256_and_si256(_mm256_srli_epi16(b, 4), mask_0f);
        let shifted = _mm256_or_si256(hi, lo);
        _mm256_storeu_si256(dst_ptr.add(i).cast(), shifted);
        i += 32;
    }
    dst.set_len(base + i);
    while i < full_pairs {
        dst.push((src[i] << 4) | (src[i + 1] >> 4));
        i += 1;
    }
}

/// Counts `G` (code 4) and `C` (code 2) bases among the first `len` bases of a 4-bit packed BAM
/// sequence, without unpacking to ASCII.
///
/// The padding nibble of an odd-length sequence is ignored. Ambiguity codes such as `S` are
/// not counted.
///
/// # Panics
///
/// Panics if `packed` is shorter than `len.div_ceil(2)` bytes.
#[inline]
pub fn count_gc_packed(packed: &[u8], len: usize) -> usize {
    if len == 0 {
        return 0;
    }
    let full_bytes = len / 2;
    let mut total = {
        #[cfg(target_arch = "x86_64")]
        {
            if std::arch::is_x86_feature_detected!("avx2") {
                // SAFETY: AVX2 verified at runtime.
                unsafe { count_gc_packed_avx2(&packed[..full_bytes]) }
            } else {
                count_gc_packed_scalar(&packed[..full_bytes])
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            count_gc_packed_scalar(&packed[..full_bytes])
        }
    };

    if !len.is_multiple_of(2) {
        let hi = packed[full_bytes] >> 4;
        if hi == 2 || hi == 4 {
            total += 1;
        }
    }
    total
}

/// Counts nibbles equal to `G` (code 4) or `C` (code 2) in every byte of `bytes`, using a
/// 256-entry lookup table.
///
/// Both nibbles of every byte are counted, so pass only whole base pairs; use
/// [`count_gc_packed`] for sequences of odd length.
#[inline]
pub fn count_gc_packed_scalar(bytes: &[u8]) -> usize {
    // 256-entry count table: number of nibbles in byte equal to 2 (C) or 4 (G).
    const GC_BYTE_LUT: [u8; 256] = {
        let mut t = [0u8; 256];
        let mut i = 0;
        while i < 256 {
            let hi = (i >> 4) as u8;
            let lo = (i & 0x0f) as u8;
            let mut c = 0u8;
            if hi == 2 || hi == 4 {
                c += 1;
            }
            if lo == 2 || lo == 4 {
                c += 1;
            }
            t[i] = c;
            i += 1;
        }
        t
    };
    bytes
        .iter()
        .map(|&b| usize::from(GC_BYTE_LUT[usize::from(b)]))
        .sum()
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn count_gc_packed_avx2(bytes: &[u8]) -> usize {
    use std::arch::x86_64::*;

    // Nibble codes: 2 = C, 4 = G -> 1; all others -> 0.
    const GC_NIBBLE_LUT: [u8; 16] = [0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];

    let lut128 = _mm_loadu_si128(GC_NIBBLE_LUT.as_ptr().cast());
    let lut256 = _mm256_broadcastsi128_si256(lut128);
    let mask_0f = _mm256_set1_epi8(0x0f);
    let zero = _mm256_setzero_si256();

    let mut total_vec = _mm256_setzero_si256();
    let mut i = 0usize;
    let len = bytes.len();

    // Inner loop accumulates up to 120 vectors of values in 0..=2 (max 240 <= 255).
    while i + 32 <= len {
        let mut inner = _mm256_setzero_si256();
        let limit = (i + 120 * 32).min(len - (len % 32));
        while i < limit {
            let v = _mm256_loadu_si256(bytes.as_ptr().add(i).cast());
            let lo = _mm256_and_si256(v, mask_0f);
            let hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), mask_0f);
            let c_lo = _mm256_shuffle_epi8(lut256, lo);
            let c_hi = _mm256_shuffle_epi8(lut256, hi);
            inner = _mm256_add_epi8(inner, _mm256_add_epi8(c_lo, c_hi));
            i += 32;
        }
        total_vec = _mm256_add_epi64(total_vec, _mm256_sad_epu8(inner, zero));
    }

    let mut lanes = [0u64; 4];
    _mm256_storeu_si256(lanes.as_mut_ptr().cast(), total_vec);
    let mut sum = (lanes[0] + lanes[1] + lanes[2] + lanes[3]) as usize;

    if i < len {
        sum += count_gc_packed_scalar(&bytes[i..]);
    }
    sum
}

/// Returns `true` if `qual` is non-empty and every byte equals `0xFF` (absent BAM QUAL `*`).
#[inline]
pub fn qual_is_absent(qual: &[u8]) -> bool {
    if qual.is_empty() {
        return false;
    }
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 checked.
            return unsafe { qual_all_eq_avx2(qual, 0xff) };
        }
    }
    qual.iter().all(|&q| q == 0xff)
}

/// Returns `true` if every byte in `qual` is `<= max_q`, for example `93`, the highest raw Phred
/// score representable as Phred+33 text. Returns `true` for an empty slice.
#[inline]
pub fn qual_all_le(qual: &[u8], max_q: u8) -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 checked.
            return unsafe { qual_all_le_avx2(qual, max_q) };
        }
    }
    qual.iter().all(|&q| q <= max_q)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn qual_all_eq_avx2(data: &[u8], target: u8) -> bool {
    use std::arch::x86_64::*;

    let pat = _mm256_set1_epi8(target as i8);
    let mut i = 0usize;
    let len = data.len();
    while i + 32 <= len {
        let v = _mm256_loadu_si256(data.as_ptr().add(i).cast());
        let eq = _mm256_cmpeq_epi8(v, pat);
        if _mm256_movemask_epi8(eq) != -1i32 {
            return false;
        }
        i += 32;
    }
    data[i..].iter().all(|&b| b == target)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn qual_all_le_avx2(data: &[u8], max_q: u8) -> bool {
    use std::arch::x86_64::*;

    let limit = _mm256_set1_epi8(max_q as i8);
    let mut i = 0usize;
    let len = data.len();
    while i + 32 <= len {
        let v = _mm256_loadu_si256(data.as_ptr().add(i).cast());
        // Unsigned max(v, limit) == limit iff every byte <= limit.
        let m = _mm256_max_epu8(v, limit);
        let eq = _mm256_cmpeq_epi8(m, limit);
        if _mm256_movemask_epi8(eq) != -1i32 {
            return false;
        }
        i += 32;
    }
    data[i..].iter().all(|&b| b <= max_q)
}
