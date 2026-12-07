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

/// 256-entry ASCII -> 4-bit BAM base lookup table, identical to htslib's `seq_nt16_table`:
/// case-insensitive, `U` is treated as `T`, the colour-space digits `0123` as `ACGT`, and any
/// other character as 15 (`N`).
pub(crate) const ASCII_TO_4BIT: [u8; 256] = {
    let mut t = [15u8; 256];
    t[b'=' as usize] = 0;
    t[b'0' as usize] = 1;
    t[b'1' as usize] = 2;
    t[b'2' as usize] = 4;
    t[b'3' as usize] = 8;
    t[b'U' as usize] = 8;
    t[b'u' as usize] = 8;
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

/// Complemented (`0x0f ^ code`) BAM 4-bit codes for ASCII bytes `0x30..=0x3f` (the digits
/// `0123` and `=`), indexed by the low nibble (`b & 0x0f`).
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
const PACK_INV_LUT_3: [u8; 16] = {
    let mut t = [0u8; 16];
    let mut lo = 0usize;
    while lo < 16 {
        t[lo] = 0x0f ^ ASCII_TO_4BIT[0x30 | lo];
        lo += 1;
    }
    t
};

/// Complemented (`0x0f ^ code`) BAM 4-bit codes for ASCII bytes `0x40..=0x4f` (and `0x60..=0x6f`),
/// indexed by the low nibble (`b & 0x0f`). Unknown characters map to `0`, so XOR with `0x0f`
/// restores code `15` (`N`).
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
const PACK_INV_LUT_4: [u8; 16] = {
    let mut t = [0u8; 16];
    let mut lo = 0usize;
    while lo < 16 {
        t[lo] = 0x0f ^ ASCII_TO_4BIT[0x40 | lo];
        lo += 1;
    }
    t
};

/// Complemented (`0x0f ^ code`) BAM 4-bit codes for ASCII bytes `0x50..=0x5f` (and `0x70..=0x7f`),
/// indexed by the low nibble (`b & 0x0f`).
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
const PACK_INV_LUT_5: [u8; 16] = {
    let mut t = [0u8; 16];
    let mut lo = 0usize;
    while lo < 16 {
        t[lo] = 0x0f ^ ASCII_TO_4BIT[0x50 | lo];
        lo += 1;
    }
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
    unpack_seq_append(packed, len, dst);
}

/// Appends `len` unpacked 4-bit BAM bases from `packed` to `dst` without clearing `dst` first.
///
/// Bases are written as uppercase ASCII from [`BAM_BASES`] directly into reserved spare capacity
/// using AVX2 or SSSE3 on x86_64, NEON on aarch64, and [`unpack_seq_scalar`] elsewhere.
///
/// # Panics
///
/// Panics if `packed` is shorter than `len.div_ceil(2)` bytes.
#[inline]
pub fn unpack_seq_append(packed: &[u8], len: usize, dst: &mut Vec<u8>) {
    if len == 0 {
        return;
    }
    let packed_len = len.div_ceil(2);
    debug_assert!(packed.len() >= packed_len);
    let src = &packed[..packed_len];
    let base = dst.len();

    // Reserve `packed_len * 2` so SIMD can write full pairs, then truncate to `base + len`.
    dst.reserve(packed_len * 2);

    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 verified at runtime; dst has >= packed_len * 2 spare capacity.
            unsafe {
                unpack_seq_avx2(src, dst);
            }
            dst.truncate(base + len);
            return;
        }
        if std::arch::is_x86_feature_detected!("ssse3") {
            // SAFETY: SSSE3 verified at runtime; dst has >= packed_len * 2 spare capacity.
            unsafe {
                unpack_seq_ssse3(src, dst);
            }
            dst.truncate(base + len);
            return;
        }
    }

    // SAFETY: NEON is mandatory on aarch64; dst has >= packed_len * 2 spare capacity.
    #[cfg(target_arch = "aarch64")]
    unsafe {
        unpack_seq_neon(src, dst);
    }
    #[cfg(not(target_arch = "aarch64"))]
    unpack_seq_scalar(src, dst);
    dst.truncate(base + len);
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
    let base = dst.len();
    let dst_ptr = dst.as_mut_ptr().add(base);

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

    if i + 16 <= len {
        let mask_0f_128 = _mm_set1_epi8(0x0f);
        let packed = _mm_loadu_si128(src.as_ptr().add(i).cast());
        let lo = _mm_and_si128(packed, mask_0f_128);
        let hi = _mm_and_si128(_mm_srli_epi16(packed, 4), mask_0f_128);
        let dec_hi = _mm_shuffle_epi8(lut128, hi);
        let dec_lo = _mm_shuffle_epi8(lut128, lo);
        _mm_storeu_si128(dst_ptr.add(i * 2).cast(), _mm_unpacklo_epi8(dec_hi, dec_lo));
        _mm_storeu_si128(
            dst_ptr.add(i * 2 + 16).cast(),
            _mm_unpackhi_epi8(dec_hi, dec_lo),
        );
        i += 16;
    }

    dst.set_len(base + i * 2);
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
    let base = dst.len();
    let dst_ptr = dst.as_mut_ptr().add(base);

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

    dst.set_len(base + i * 2);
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
    let base = dst.len();
    let dst_ptr = dst.as_mut_ptr().add(base);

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

    dst.set_len(base + i * 2);
    if i < len {
        unpack_seq_scalar(&src[i..], dst);
    }
}

/// Packs ASCII bases into the 4-bit BAM sequence encoding, appending `ascii.len().div_ceil(2)`
/// bytes to `dst`.
///
/// Characters are encoded as htslib's `seq_nt16_table` does: matching is case-insensitive, `U`
/// is encoded as `T`, the digits `0123` as `ACGT`, and any other character outside
/// `=ACMGRSVTWYHKDBN` as `N` (code 15). For an odd-length input the final low nibble is `0`. Uses
/// AVX2 or SSSE3 on x86_64, NEON on aarch64, and a scalar table lookup elsewhere.
#[inline]
pub fn pack_seq(ascii: &[u8], dst: &mut Vec<u8>) {
    if ascii.is_empty() {
        return;
    }
    let out_len = ascii.len().div_ceil(2);
    dst.reserve(out_len);

    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 verified at runtime; `dst` has at least `ascii.len().div_ceil(2)`
            // bytes of spare capacity.
            unsafe {
                pack_seq_avx2(ascii, dst);
            }
            return;
        }
        if std::arch::is_x86_feature_detected!("ssse3") {
            // SAFETY: SSSE3 verified at runtime; `dst` has at least `ascii.len().div_ceil(2)`
            // bytes of spare capacity.
            unsafe {
                pack_seq_ssse3(ascii, dst);
            }
            return;
        }
    }

    // SAFETY: NEON is mandatory on aarch64; `dst` has at least `ascii.len().div_ceil(2)` bytes
    // of spare capacity.
    #[cfg(target_arch = "aarch64")]
    unsafe {
        pack_seq_neon(ascii, dst);
    }
    #[cfg(not(target_arch = "aarch64"))]
    pack_seq_scalar(ascii, dst);
}

#[inline]
fn pack_seq_scalar(ascii: &[u8], dst: &mut Vec<u8>) {
    let (pairs, rem) = ascii.as_chunks::<2>();
    for &[a, b] in pairs {
        dst.push((ASCII_TO_4BIT[usize::from(a)] << 4) | ASCII_TO_4BIT[usize::from(b)]);
    }
    if let [a] = rem {
        dst.push(ASCII_TO_4BIT[usize::from(*a)] << 4);
    }
}

/// Encodes 16 ASCII bytes into 8 packed BAM bytes using SSSE3 `pshufb` lookup tables.
///
/// # Safety
///
/// Requires SSSE3; `src_ptr` must be valid for reading 16 bytes and `dst_ptr` must be valid for
/// writing 8 bytes.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "ssse3")]
#[inline]
unsafe fn pack_seq_block16_ssse3(
    src_ptr: *const u8,
    dst_ptr: *mut u8,
    lut3: std::arch::x86_64::__m128i,
    lut4: std::arch::x86_64::__m128i,
    lut5: std::arch::x86_64::__m128i,
) {
    use std::arch::x86_64::*;

    let mask_d0 = _mm_set1_epi8(0xd0u8 as i8);
    let mask_f0 = _mm_set1_epi8(0xf0u8 as i8);
    let mask_0f = _mm_set1_epi8(0x0f);
    let hi_30 = _mm_set1_epi8(0x30);
    let hi_40 = _mm_set1_epi8(0x40);
    let hi_50 = _mm_set1_epi8(0x50);
    let mul_pair = _mm_set1_epi16(0x0110);

    let v = _mm_loadu_si128(src_ptr.cast());
    let u_hi = _mm_and_si128(v, mask_d0);
    let lo = _mm_and_si128(v, mask_0f);
    let is_3 = _mm_cmpeq_epi8(_mm_and_si128(v, mask_f0), hi_30);
    let is_4 = _mm_cmpeq_epi8(u_hi, hi_40);
    let is_5 = _mm_cmpeq_epi8(u_hi, hi_50);

    let inv3 = _mm_and_si128(_mm_shuffle_epi8(lut3, lo), is_3);
    let inv4 = _mm_and_si128(_mm_shuffle_epi8(lut4, lo), is_4);
    let inv5 = _mm_and_si128(_mm_shuffle_epi8(lut5, lo), is_5);
    let nib = _mm_xor_si128(_mm_or_si128(_mm_or_si128(inv4, inv5), inv3), mask_0f);

    let pairs16 = _mm_maddubs_epi16(nib, mul_pair);
    let packed8 = _mm_packus_epi16(pairs16, pairs16);
    _mm_storel_epi64(dst_ptr.cast(), packed8);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn pack_seq_avx2(ascii: &[u8], dst: &mut Vec<u8>) {
    use std::arch::x86_64::*;

    let lut3_128 = _mm_loadu_si128(PACK_INV_LUT_3.as_ptr().cast());
    let lut4_128 = _mm_loadu_si128(PACK_INV_LUT_4.as_ptr().cast());
    let lut5_128 = _mm_loadu_si128(PACK_INV_LUT_5.as_ptr().cast());
    let lut3 = _mm256_broadcastsi128_si256(lut3_128);
    let lut4 = _mm256_broadcastsi128_si256(lut4_128);
    let lut5 = _mm256_broadcastsi128_si256(lut5_128);
    let mask_d0 = _mm256_set1_epi8(0xd0u8 as i8);
    let mask_f0 = _mm256_set1_epi8(0xf0u8 as i8);
    let mask_0f = _mm256_set1_epi8(0x0f);
    let hi_30 = _mm256_set1_epi8(0x30);
    let hi_40 = _mm256_set1_epi8(0x40);
    let hi_50 = _mm256_set1_epi8(0x50);
    let mul_pair = _mm256_set1_epi16(0x0110);

    let len = ascii.len();
    let base = dst.len();
    let dst_ptr = dst.as_mut_ptr().add(base);
    let mut i = 0usize;

    while i + 32 <= len {
        let v = _mm256_loadu_si256(ascii.as_ptr().add(i).cast());
        let u_hi = _mm256_and_si256(v, mask_d0);
        let lo = _mm256_and_si256(v, mask_0f);
        let is_3 = _mm256_cmpeq_epi8(_mm256_and_si256(v, mask_f0), hi_30);
        let is_4 = _mm256_cmpeq_epi8(u_hi, hi_40);
        let is_5 = _mm256_cmpeq_epi8(u_hi, hi_50);

        let inv3 = _mm256_and_si256(_mm256_shuffle_epi8(lut3, lo), is_3);
        let inv4 = _mm256_and_si256(_mm256_shuffle_epi8(lut4, lo), is_4);
        let inv5 = _mm256_and_si256(_mm256_shuffle_epi8(lut5, lo), is_5);
        let nib = _mm256_xor_si256(_mm256_or_si256(_mm256_or_si256(inv4, inv5), inv3), mask_0f);

        let pairs16 = _mm256_maddubs_epi16(nib, mul_pair);
        let lo128 = _mm256_castsi256_si128(pairs16);
        let hi128 = _mm256_extracti128_si256::<1>(pairs16);
        let packed16 = _mm_packus_epi16(lo128, hi128);
        _mm_storeu_si128(dst_ptr.add(i / 2).cast(), packed16);
        i += 32;
    }

    if i + 16 <= len {
        pack_seq_block16_ssse3(
            ascii.as_ptr().add(i),
            dst_ptr.add(i / 2),
            lut3_128,
            lut4_128,
            lut5_128,
        );
        i += 16;
    }

    dst.set_len(base + i / 2);
    if i < len {
        pack_seq_scalar(&ascii[i..], dst);
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "ssse3")]
unsafe fn pack_seq_ssse3(ascii: &[u8], dst: &mut Vec<u8>) {
    use std::arch::x86_64::*;

    let lut3 = _mm_loadu_si128(PACK_INV_LUT_3.as_ptr().cast());
    let lut4 = _mm_loadu_si128(PACK_INV_LUT_4.as_ptr().cast());
    let lut5 = _mm_loadu_si128(PACK_INV_LUT_5.as_ptr().cast());

    let len = ascii.len();
    let base = dst.len();
    let dst_ptr = dst.as_mut_ptr().add(base);
    let mut i = 0usize;

    while i + 16 <= len {
        pack_seq_block16_ssse3(ascii.as_ptr().add(i), dst_ptr.add(i / 2), lut3, lut4, lut5);
        i += 16;
    }

    dst.set_len(base + i / 2);
    if i < len {
        pack_seq_scalar(&ascii[i..], dst);
    }
}

#[cfg(target_arch = "aarch64")]
unsafe fn pack_seq_neon(ascii: &[u8], dst: &mut Vec<u8>) {
    use std::arch::aarch64::*;

    let lut3 = vld1q_u8(PACK_INV_LUT_3.as_ptr());
    let lut4 = vld1q_u8(PACK_INV_LUT_4.as_ptr());
    let lut5 = vld1q_u8(PACK_INV_LUT_5.as_ptr());
    let mask_d0 = vdupq_n_u8(0xd0);
    let mask_f0 = vdupq_n_u8(0xf0);
    let mask_0f = vdupq_n_u8(0x0f);
    let hi_30 = vdupq_n_u8(0x30);
    let hi_40 = vdupq_n_u8(0x40);
    let hi_50 = vdupq_n_u8(0x50);

    let len = ascii.len();
    let base = dst.len();
    let dst_ptr = dst.as_mut_ptr().add(base);
    let mut i = 0usize;

    while i + 16 <= len {
        let v = vld1q_u8(ascii.as_ptr().add(i));
        let u_hi = vandq_u8(v, mask_d0);
        let lo = vandq_u8(v, mask_0f);
        let is_3 = vceqq_u8(vandq_u8(v, mask_f0), hi_30);
        let is_4 = vceqq_u8(u_hi, hi_40);
        let is_5 = vceqq_u8(u_hi, hi_50);

        let inv3 = vandq_u8(vqtbl1q_u8(lut3, lo), is_3);
        let inv4 = vandq_u8(vqtbl1q_u8(lut4, lo), is_4);
        let inv5 = vandq_u8(vqtbl1q_u8(lut5, lo), is_5);
        let nib = veorq_u8(vorrq_u8(vorrq_u8(inv4, inv5), inv3), mask_0f);

        let even = vuzp1_u8(vget_low_u8(nib), vget_high_u8(nib));
        let odd = vuzp2_u8(vget_low_u8(nib), vget_high_u8(nib));
        let packed = vorr_u8(vshl_n_u8::<4>(even), odd);
        vst1_u8(dst_ptr.add(i / 2), packed);
        i += 16;
    }

    dst.set_len(base + i / 2);
    if i < len {
        pack_seq_scalar(&ascii[i..], dst);
    }
}

/// Appends bases `[start, end)` from a 4-bit packed BAM sequence to `dst`, in packed form.
///
/// The output is identical to packing the corresponding ASCII bases with [`pack_seq`], so the
/// padding nibble of an odd-length result is `0`. An even `start` copies whole bytes; an odd
/// `start` shifts every output byte by one nibble, using AVX2 on x86_64 when available at
/// runtime, NEON on aarch64, and a scalar loop elsewhere.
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
            // SAFETY: AVX2 checked; `src.len() >= full_pairs + 1` when `full_pairs > 0` and `dst`
            // has at least `out_bytes >= full_pairs` spare capacity.
            unsafe {
                shift_nibbles_avx2(src, full_pairs, dst);
            }
            if !n.is_multiple_of(2) {
                dst.push(src[full_pairs] << 4);
            }
            return;
        }
    }

    // SAFETY: NEON is mandatory on aarch64; `src.len() >= full_pairs + 1` when `full_pairs > 0`
    // and `dst` has at least `out_bytes >= full_pairs` spare capacity.
    #[cfg(target_arch = "aarch64")]
    unsafe {
        shift_nibbles_neon(src, full_pairs, dst);
    }
    #[cfg(not(target_arch = "aarch64"))]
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
    if i + 16 <= full_pairs {
        let mask_f0_128 = _mm_set1_epi8(0xf0u8 as i8);
        let mask_0f_128 = _mm_set1_epi8(0x0f);
        let a = _mm_loadu_si128(src.as_ptr().add(i).cast());
        let b = _mm_loadu_si128(src.as_ptr().add(i + 1).cast());
        let hi = _mm_and_si128(_mm_slli_epi16(a, 4), mask_f0_128);
        let lo = _mm_and_si128(_mm_srli_epi16(b, 4), mask_0f_128);
        _mm_storeu_si128(dst_ptr.add(i).cast(), _mm_or_si128(hi, lo));
        i += 16;
    }
    dst.set_len(base + i);
    while i < full_pairs {
        dst.push((src[i] << 4) | (src[i + 1] >> 4));
        i += 1;
    }
}

#[cfg(target_arch = "aarch64")]
unsafe fn shift_nibbles_neon(src: &[u8], full_pairs: usize, dst: &mut Vec<u8>) {
    use std::arch::aarch64::*;

    let base = dst.len();
    let dst_ptr = dst.as_mut_ptr().add(base);
    let mut i = 0usize;

    while i + 16 <= full_pairs {
        let a = vld1q_u8(src.as_ptr().add(i));
        let b = vld1q_u8(src.as_ptr().add(i + 1));
        let shifted = vorrq_u8(vshlq_n_u8::<4>(a), vshrq_n_u8::<4>(b));
        vst1q_u8(dst_ptr.add(i), shifted);
        i += 16;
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
        #[cfg(target_arch = "aarch64")]
        {
            // SAFETY: NEON is mandatory on aarch64.
            unsafe { count_gc_packed_neon(&packed[..full_bytes]) }
        }
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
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

    if i + 16 <= len {
        let mask_0f_128 = _mm_set1_epi8(0x0f);
        let zero_128 = _mm_setzero_si128();
        let v = _mm_loadu_si128(bytes.as_ptr().add(i).cast());
        let lo = _mm_and_si128(v, mask_0f_128);
        let hi = _mm_and_si128(_mm_srli_epi16(v, 4), mask_0f_128);
        let c = _mm_add_epi8(_mm_shuffle_epi8(lut128, lo), _mm_shuffle_epi8(lut128, hi));
        let sad = _mm_sad_epu8(c, zero_128);
        let hi64 = _mm_unpackhi_epi64(sad, sad);
        sum += _mm_cvtsi128_si64(_mm_add_epi64(sad, hi64)) as usize;
        i += 16;
    }

    if i < len {
        sum += count_gc_packed_scalar(&bytes[i..]);
    }
    sum
}

#[cfg(target_arch = "aarch64")]
unsafe fn count_gc_packed_neon(bytes: &[u8]) -> usize {
    use std::arch::aarch64::*;

    // Nibble codes: 2 = C, 4 = G -> 1; all others -> 0.
    const GC_NIBBLE_LUT: [u8; 16] = [0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];

    let lut = vld1q_u8(GC_NIBBLE_LUT.as_ptr());
    let mask_0f = vdupq_n_u8(0x0f);
    let mut sum = 0usize;
    let mut i = 0usize;
    let len = bytes.len();

    // Inner loop accumulates up to 120 vectors of values in 0..=2 (max 240 <= 255).
    while i + 16 <= len {
        let mut inner = vdupq_n_u8(0);
        let limit = (i + 120 * 16).min(len - (len % 16));
        while i < limit {
            let v = vld1q_u8(bytes.as_ptr().add(i));
            let lo = vandq_u8(v, mask_0f);
            let hi = vshrq_n_u8::<4>(v);
            let c_lo = vqtbl1q_u8(lut, lo);
            let c_hi = vqtbl1q_u8(lut, hi);
            inner = vaddq_u8(inner, vaddq_u8(c_lo, c_hi));
            i += 16;
        }
        sum += usize::from(vaddlvq_u8(inner));
    }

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
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is mandatory on aarch64.
        unsafe { qual_all_eq_neon(qual, 0xff) }
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        qual.iter().all(|&q| q == 0xff)
    }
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
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is mandatory on aarch64.
        unsafe { qual_all_le_neon(qual, max_q) }
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        qual.iter().all(|&q| q <= max_q)
    }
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
    if i + 16 <= len {
        let pat128 = _mm_set1_epi8(target as i8);
        let v = _mm_loadu_si128(data.as_ptr().add(i).cast());
        if _mm_movemask_epi8(_mm_cmpeq_epi8(v, pat128)) != 0xffff {
            return false;
        }
        i += 16;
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
    if i + 16 <= len {
        let limit128 = _mm_set1_epi8(max_q as i8);
        let v = _mm_loadu_si128(data.as_ptr().add(i).cast());
        let m = _mm_max_epu8(v, limit128);
        if _mm_movemask_epi8(_mm_cmpeq_epi8(m, limit128)) != 0xffff {
            return false;
        }
        i += 16;
    }
    data[i..].iter().all(|&b| b <= max_q)
}

#[cfg(target_arch = "aarch64")]
unsafe fn qual_all_eq_neon(data: &[u8], target: u8) -> bool {
    use std::arch::aarch64::*;

    let pat = vdupq_n_u8(target);
    let mut i = 0usize;
    let len = data.len();
    while i + 16 <= len {
        let v = vld1q_u8(data.as_ptr().add(i));
        if vminvq_u8(vceqq_u8(v, pat)) != 0xff {
            return false;
        }
        i += 16;
    }
    data[i..].iter().all(|&b| b == target)
}

#[cfg(target_arch = "aarch64")]
unsafe fn qual_all_le_neon(data: &[u8], max_q: u8) -> bool {
    use std::arch::aarch64::*;

    let limit = vdupq_n_u8(max_q);
    let mut i = 0usize;
    let len = data.len();
    while i + 16 <= len {
        let v = vld1q_u8(data.as_ptr().add(i));
        if vminvq_u8(vcleq_u8(v, limit)) != 0xff {
            return false;
        }
        i += 16;
    }
    data[i..].iter().all(|&b| b <= max_q)
}

/// Appends raw Phred quality scores in `qual` converted to Phred+33 ASCII directly into `dst`,
/// clamping values above `93` to `93` (`~`).
///
/// Writes directly into reserved spare capacity using AVX2 or SSE2 on x86_64, NEON on aarch64,
/// and a scalar loop elsewhere.
#[inline]
pub fn append_phred_as_ascii(qual: &[u8], dst: &mut Vec<u8>) {
    let len = qual.len();
    if len == 0 {
        return;
    }
    dst.reserve(len);
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 verified at runtime; `dst` has at least `len` bytes of spare capacity.
            unsafe {
                append_phred_as_ascii_avx2(qual, dst);
            }
            return;
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 verified at runtime; `dst` has at least `len` bytes of spare capacity.
            unsafe {
                append_phred_as_ascii_sse2(qual, dst);
            }
            return;
        }
    }
    // SAFETY: NEON is mandatory on aarch64; `dst` has at least `len` bytes of spare capacity.
    #[cfg(target_arch = "aarch64")]
    unsafe {
        append_phred_as_ascii_neon(qual, dst);
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        let base = dst.len();
        let spare = &mut dst.spare_capacity_mut()[..len];
        for (d, &q) in spare.iter_mut().zip(qual) {
            d.write(q.min(93) + 33);
        }
        // SAFETY: every element of `spare[..len]` was initialized in the loop above.
        unsafe {
            dst.set_len(base + len);
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn append_phred_as_ascii_avx2(qual: &[u8], dst: &mut Vec<u8>) {
    use std::arch::x86_64::*;

    let limit = _mm256_set1_epi8(93);
    let offset = _mm256_set1_epi8(33);
    let len = qual.len();
    let base = dst.len();
    let dst_ptr = dst.as_mut_ptr().add(base);
    let mut i = 0usize;

    while i + 32 <= len {
        let v = _mm256_loadu_si256(qual.as_ptr().add(i).cast());
        let clamped = _mm256_min_epu8(v, limit);
        let ascii = _mm256_add_epi8(clamped, offset);
        _mm256_storeu_si256(dst_ptr.add(i).cast(), ascii);
        i += 32;
    }
    if i + 16 <= len {
        let limit128 = _mm_set1_epi8(93);
        let offset128 = _mm_set1_epi8(33);
        let v = _mm_loadu_si128(qual.as_ptr().add(i).cast());
        let clamped = _mm_min_epu8(v, limit128);
        let ascii = _mm_add_epi8(clamped, offset128);
        _mm_storeu_si128(dst_ptr.add(i).cast(), ascii);
        i += 16;
    }
    while i < len {
        *dst_ptr.add(i) = (*qual.get_unchecked(i)).min(93) + 33;
        i += 1;
    }
    dst.set_len(base + len);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sse2")]
unsafe fn append_phred_as_ascii_sse2(qual: &[u8], dst: &mut Vec<u8>) {
    use std::arch::x86_64::*;

    let limit = _mm_set1_epi8(93);
    let offset = _mm_set1_epi8(33);
    let len = qual.len();
    let base = dst.len();
    let dst_ptr = dst.as_mut_ptr().add(base);
    let mut i = 0usize;

    while i + 16 <= len {
        let v = _mm_loadu_si128(qual.as_ptr().add(i).cast());
        let clamped = _mm_min_epu8(v, limit);
        let ascii = _mm_add_epi8(clamped, offset);
        _mm_storeu_si128(dst_ptr.add(i).cast(), ascii);
        i += 16;
    }
    while i < len {
        *dst_ptr.add(i) = (*qual.get_unchecked(i)).min(93) + 33;
        i += 1;
    }
    dst.set_len(base + len);
}

#[cfg(target_arch = "aarch64")]
unsafe fn append_phred_as_ascii_neon(qual: &[u8], dst: &mut Vec<u8>) {
    use std::arch::aarch64::*;

    let limit = vdupq_n_u8(93);
    let offset = vdupq_n_u8(33);
    let len = qual.len();
    let base = dst.len();
    let dst_ptr = dst.as_mut_ptr().add(base);
    let mut i = 0usize;

    while i + 16 <= len {
        let v = vld1q_u8(qual.as_ptr().add(i));
        let clamped = vminq_u8(v, limit);
        let ascii = vaddq_u8(clamped, offset);
        vst1q_u8(dst_ptr.add(i), ascii);
        i += 16;
    }
    while i < len {
        *dst_ptr.add(i) = (*qual.get_unchecked(i)).min(93) + 33;
        i += 1;
    }
    dst.set_len(base + len);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// htslib `seq_nt16_table` (`hts.c`).
    const SEQ_NT16_TABLE: [u8; 256] = {
        let rows: [[u8; 16]; 8] = [
            [15; 16],
            [15; 16],
            [15; 16],
            [1, 2, 4, 8, 15, 15, 15, 15, 15, 15, 15, 15, 15, 0, 15, 15],
            [15, 1, 14, 2, 13, 15, 15, 4, 11, 15, 15, 12, 15, 3, 15, 15],
            [15, 15, 5, 6, 8, 8, 7, 9, 15, 10, 15, 15, 15, 15, 15, 15],
            [15, 1, 14, 2, 13, 15, 15, 4, 11, 15, 15, 12, 15, 3, 15, 15],
            [15, 15, 5, 6, 8, 8, 7, 9, 15, 10, 15, 15, 15, 15, 15, 15],
        ];
        let mut t = [15u8; 256];
        let mut i = 0;
        while i < 128 {
            t[i] = rows[i / 16][i % 16];
            i += 1;
        }
        t
    };

    #[test]
    fn pack_seq_matches_htslib_seq_nt16_table() {
        assert_eq!(ASCII_TO_4BIT, SEQ_NT16_TABLE);
        // `ACGU0123u` packs as htslib stores it (`ACGTACGTT`), through the SIMD path too.
        let input: Vec<u8> = b"ACGU0123u".repeat(8);
        let mut packed = Vec::new();
        pack_seq(&input, &mut packed);
        let mut unpacked = Vec::new();
        unpack_seq(&packed, input.len(), &mut unpacked);
        assert_eq!(unpacked, b"ACGTACGTT".repeat(8));
    }

    #[test]
    fn pack_seq_matches_scalar_for_all_256_bytes_and_all_lengths() {
        // Test every byte value 0..=255 at both even and odd positions, plus shifted alignments.
        let all_bytes: Vec<u8> = (0..=255u8).collect();
        for start in 0..32 {
            let slice = &all_bytes[start..];
            let mut expected = Vec::new();
            pack_seq_scalar(slice, &mut expected);

            let mut actual = Vec::new();
            pack_seq(slice, &mut actual);
            assert_eq!(actual, expected, "all_bytes start={start}");

            #[cfg(target_arch = "x86_64")]
            if std::arch::is_x86_feature_detected!("ssse3") {
                let mut ssse3_out = Vec::with_capacity(slice.len().div_ceil(2));
                // SAFETY: SSSE3 verified above; spare capacity reserved.
                unsafe { pack_seq_ssse3(slice, &mut ssse3_out) };
                assert_eq!(ssse3_out, expected, "ssse3 start={start}");
            }

            #[cfg(target_arch = "x86_64")]
            if std::arch::is_x86_feature_detected!("avx2") {
                let mut avx2_out = Vec::with_capacity(slice.len().div_ceil(2));
                // SAFETY: AVX2 verified above; spare capacity reserved.
                unsafe { pack_seq_avx2(slice, &mut avx2_out) };
                assert_eq!(avx2_out, expected, "avx2 start={start}");
            }
        }

        // Test every length 0..=160 with mixed uppercase, lowercase, `=`, IUPAC, and non-base
        // bytes.
        let pattern: Vec<u8> = (0..200u16)
            .map(|i| match i % 5 {
                0 => BAM_BASES[(i as usize) % 16],
                1 => BAM_BASES[(i as usize) % 16].to_ascii_lowercase(),
                2 => b'=',
                3 => (i as u8).wrapping_mul(37),
                _ => b'A' + (i % 26) as u8,
            })
            .collect();

        for len in 0..=160 {
            let input = &pattern[..len];
            let mut expected = vec![0xaa, 0xbb];
            pack_seq_scalar(input, &mut expected);

            let mut actual = vec![0xaa, 0xbb];
            pack_seq(input, &mut actual);
            assert_eq!(actual, expected, "len={len}");

            #[cfg(target_arch = "x86_64")]
            if std::arch::is_x86_feature_detected!("ssse3") {
                let mut ssse3_out = vec![0xaa, 0xbb];
                ssse3_out.reserve(input.len().div_ceil(2));
                // SAFETY: SSSE3 verified above; spare capacity reserved.
                unsafe { pack_seq_ssse3(input, &mut ssse3_out) };
                assert_eq!(ssse3_out, expected, "ssse3 len={len}");
            }
        }
    }

    #[test]
    fn simd_tails_match_scalar_across_all_lengths_0_to_160() {
        let ascii: Vec<u8> = (0..160).map(|i| BAM_BASES[(i * 7 + 3) % 16]).collect();
        let mut packed_full = Vec::new();
        pack_seq(&ascii, &mut packed_full);

        for len in 0..=160 {
            // unpack_seq
            let mut unpacked = Vec::new();
            unpack_seq(&packed_full, len, &mut unpacked);
            assert_eq!(unpacked, &ascii[..len], "unpack len={len}");

            // count_gc_packed
            let expected_gc = ascii[..len]
                .iter()
                .filter(|&&b| b == b'G' || b == b'C')
                .count();
            assert_eq!(
                count_gc_packed(&packed_full, len),
                expected_gc,
                "gc len={len}"
            );

            // slice_packed_seq (odd start = 1, even start = 2)
            for start in [0usize, 1, 2, 3] {
                if start <= len {
                    let mut sliced = Vec::new();
                    slice_packed_seq(&packed_full, start, len, &mut sliced);
                    let mut expected = Vec::new();
                    pack_seq_scalar(&ascii[start..len], &mut expected);
                    assert_eq!(sliced, expected, "slice start={start} end={len}");
                }
            }

            // qual_is_absent / qual_all_le / append_phred_as_ascii
            let all_ff = vec![0xffu8; len];
            assert_eq!(qual_is_absent(&all_ff), len > 0, "absent all_ff len={len}");
            if len > 0 {
                for bad in [0, len / 2, len - 1] {
                    let mut almost = all_ff.clone();
                    almost[bad] = 40;
                    assert!(!qual_is_absent(&almost), "absent bad={bad} len={len}");
                }
            }

            let valid_q: Vec<u8> = (0..len).map(|i| (i % 94) as u8).collect();
            assert!(qual_all_le(&valid_q, 93), "all_le valid len={len}");
            if len > 0 {
                for bad in [0, len / 2, len - 1] {
                    let mut over = valid_q.clone();
                    over[bad] = 94;
                    assert!(!qual_all_le(&over, 93), "all_le bad={bad} len={len}");
                }
            }

            let raw_q: Vec<u8> = (0..len).map(|i| (i * 11) as u8).collect();
            let expected_q: Vec<u8> = raw_q.iter().map(|&q| q.min(93) + 33).collect();
            let mut got_q = Vec::new();
            append_phred_as_ascii(&raw_q, &mut got_q);
            assert_eq!(got_q, expected_q, "phred len={len}");
        }
    }
}
