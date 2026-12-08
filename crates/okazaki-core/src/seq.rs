//! SIMD-accelerated DNA sequence utilities: reverse complement, base counting, and 2-bit packing.
//!
//! Each kernel selects an implementation at runtime: AVX2 (32 bytes per iteration), SSSE3/SSE2
//! (16 bytes per iteration) on x86/x86_64, NEON (16 bytes per iteration) on AArch64, and a
//! portable scalar implementation otherwise. All backends produce identical outputs for every
//! byte value in `0..=255`.

use std::mem::MaybeUninit;

/// Full 256-byte IUPAC DNA complement lookup table preserving ASCII case.
///
/// Maps `A<->T`, `C<->G`, `M<->K`, `R<->Y`, `W<->W`, `S<->S`, `V<->B`, `H<->D`, `N<->N`, `U->A`
/// (in both upper and lower case) and leaves every other byte unchanged.
const COMPLEMENT_LUT: [u8; 256] = {
    let mut lut = [0u8; 256];
    let mut i = 0usize;
    while i < 256 {
        lut[i] = match i as u8 {
            b'A' => b'T',
            b'T' => b'A',
            b'U' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'M' => b'K',
            b'K' => b'M',
            b'R' => b'Y',
            b'Y' => b'R',
            b'W' => b'W',
            b'S' => b'S',
            b'V' => b'B',
            b'B' => b'V',
            b'H' => b'D',
            b'D' => b'H',
            b'N' => b'N',
            b'a' => b't',
            b't' => b'a',
            b'u' => b'a',
            b'c' => b'g',
            b'g' => b'c',
            b'm' => b'k',
            b'k' => b'm',
            b'r' => b'y',
            b'y' => b'r',
            b'w' => b'w',
            b's' => b's',
            b'v' => b'b',
            b'b' => b'v',
            b'h' => b'd',
            b'd' => b'h',
            b'n' => b'n',
            other => other,
        };
        i += 1;
    }
    lut
};

/// XOR deltas for letters `A..=P` (`idx = 0..16`), identical for uppercase and lowercase because
/// ASCII case bit `0x20` cancels out in XOR.
#[cfg(any(
    target_arch = "x86",
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
const COMP_XOR_LO: [u8; 16] = [
    b'A' ^ b'T', // A -> T
    b'B' ^ b'V', // B -> V
    b'C' ^ b'G', // C -> G
    b'D' ^ b'H', // D -> H
    0,           // E
    0,           // F
    b'G' ^ b'C', // G -> C
    b'H' ^ b'D', // H -> D
    0,           // I
    0,           // J
    b'K' ^ b'M', // K -> M
    0,           // L
    b'M' ^ b'K', // M -> K
    0,           // N -> N
    0,           // O
    0,           // P
];

/// XOR deltas for letters `Q..=Z` (`idx = 16..26`), padded with zeroes to 16 bytes.
#[cfg(any(
    target_arch = "x86",
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
const COMP_XOR_HI: [u8; 16] = [
    0,           // Q
    b'R' ^ b'Y', // R -> Y
    0,           // S -> S
    b'T' ^ b'A', // T -> A
    b'U' ^ b'A', // U -> A
    b'V' ^ b'B', // V -> B
    0,           // W -> W
    0,           // X
    b'Y' ^ b'R', // Y -> R
    0,           // Z
    0,
    0,
    0,
    0,
    0,
    0,
];

/// Lookup table mapping ASCII bytes to 2-bit DNA codes (`A/a=0, C/c=1, G/g=2, T/t/U/u=3`),
/// with `0xff` marking invalid bytes.
const ENCODE_2BIT_LUT: [u8; 256] = {
    let mut lut = [0xffu8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut[b'U' as usize] = 3;
    lut[b'u' as usize] = 3;
    lut
};

/// 4-base ASCII decoding table for every possible packed byte (`0..=255`), MSB-first.
const DECODE_2BIT_LUT: [[u8; 4]; 256] = {
    const BASES: [u8; 4] = *b"ACGT";
    let mut lut = [[0u8; 4]; 256];
    let mut byte = 0usize;
    while byte < 256 {
        lut[byte] = [
            BASES[(byte >> 6) & 3],
            BASES[(byte >> 4) & 3],
            BASES[(byte >> 2) & 3],
            BASES[byte & 3],
        ];
        byte += 1;
    }
    lut
};

/// Counts of canonical DNA bases (`A`, `C`, `G`, `T`, `N`, case-insensitive) and other bytes.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct BaseCounts {
    /// Count of `A` and `a`.
    pub a: u64,
    /// Count of `C` and `c`.
    pub c: u64,
    /// Count of `G` and `g`.
    pub g: u64,
    /// Count of `T` and `t`.
    pub t: u64,
    /// Count of `N` and `n`.
    pub n: u64,
    /// Count of all other bytes.
    pub other: u64,
}

impl BaseCounts {
    /// Returns the total number of bytes counted (`a + c + g + t + n + other`).
    #[inline]
    pub const fn total(&self) -> u64 {
        self.a + self.c + self.g + self.t + self.n + self.other
    }

    /// Returns the number of `G` and `C` bases (`c + g`).
    #[inline]
    pub const fn gc(&self) -> u64 {
        self.c + self.g
    }
}

/// Computes the IUPAC DNA reverse complement of `src` into `dst`, replacing `dst`'s contents.
///
/// Preserves ASCII case (`A<->T`, `C<->G`, `M<->K`, `R<->Y`, `W<->W`, `S<->S`, `V<->B`, `H<->D`,
/// `N<->N`, `U->A`) and copies all other bytes unchanged.
///
/// # Examples
///
/// ```
/// use okazaki_core::seq::reverse_complement_into;
///
/// let mut out = Vec::new();
/// reverse_complement_into(b"ACGTmrwsykvhdbnu", &mut out);
/// assert_eq!(out, b"anvhdbmrswykACGT");
/// ```
#[inline]
pub fn reverse_complement_into(src: &[u8], dst: &mut Vec<u8>) {
    let len = src.len();
    dst.clear();
    dst.reserve(len);
    reverse_complement_uninit(src, &mut dst.spare_capacity_mut()[..len]);
    // SAFETY: `reverse_complement_uninit` initializes all `len` elements of `dst`.
    unsafe {
        dst.set_len(len);
    }
}

/// Returns the IUPAC DNA reverse complement of `src` as a newly allocated `Vec<u8>`.
///
/// Preserves ASCII case and copies non-IUPAC bytes unchanged.
///
/// # Examples
///
/// ```
/// use okazaki_core::seq::reverse_complement;
///
/// assert_eq!(reverse_complement(b"AacGtN"), b"NaCgtT");
/// ```
#[inline]
pub fn reverse_complement(src: &[u8]) -> Vec<u8> {
    let mut dst = Vec::with_capacity(src.len());
    reverse_complement_into(src, &mut dst);
    dst
}

/// Reverse-complements `seq` in place using the full IUPAC DNA complement table.
///
/// Preserves ASCII case and leaves non-IUPAC bytes unchanged.
///
/// # Examples
///
/// ```
/// use okazaki_core::seq::reverse_complement_in_place;
///
/// let mut seq = b"ACGTNry".to_vec();
/// reverse_complement_in_place(&mut seq);
/// assert_eq!(seq, b"ryNACGT");
/// ```
#[inline]
pub fn reverse_complement_in_place(seq: &mut [u8]) {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was detected at runtime above; the kernel only accesses `seq`.
            unsafe { reverse_complement_in_place_avx2(seq) };
            return;
        }
        if std::arch::is_x86_feature_detected!("ssse3") {
            // SAFETY: SSSE3 support was detected at runtime above; the kernel only accesses `seq`.
            unsafe { reverse_complement_in_place_ssse3(seq) };
            return;
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 support was detected at runtime above; the kernel only accesses `seq`.
            unsafe { reverse_complement_in_place_sse2(seq) };
            return;
        }
    }
    #[cfg(all(target_arch = "aarch64", target_endian = "little"))]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; the kernel only accesses `seq`.
            unsafe { reverse_complement_in_place_neon(seq) };
            return;
        }
    }
    reverse_complement_in_place_scalar(seq);
}

#[inline]
fn reverse_complement_uninit(src: &[u8], dst: &mut [MaybeUninit<u8>]) {
    debug_assert_eq!(src.len(), dst.len());
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was detected at runtime above; `src.len() == dst.len()`.
            unsafe { reverse_complement_uninit_avx2(src, dst) };
            return;
        }
        if std::arch::is_x86_feature_detected!("ssse3") {
            // SAFETY: SSSE3 support was detected at runtime above; `src.len() == dst.len()`.
            unsafe { reverse_complement_uninit_ssse3(src, dst) };
            return;
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 support was detected at runtime above; `src.len() == dst.len()`.
            unsafe { reverse_complement_uninit_sse2(src, dst) };
            return;
        }
    }
    #[cfg(all(target_arch = "aarch64", target_endian = "little"))]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; `src.len() == dst.len()`.
            unsafe { reverse_complement_uninit_neon(src, dst) };
            return;
        }
    }
    reverse_complement_uninit_scalar(src, dst);
}

/// Counts `A`, `C`, `G`, `T`, `N` (case-insensitive) and all other bytes in `seq`.
///
/// # Examples
///
/// ```
/// use okazaki_core::seq::{BaseCounts, count_bases};
///
/// let counts = count_bases(b"AaCcGgTtNnX");
/// assert_eq!(
///     counts,
///     BaseCounts {
///         a: 2,
///         c: 2,
///         g: 2,
///         t: 2,
///         n: 2,
///         other: 1,
///     }
/// );
/// ```
#[inline]
pub fn count_bases(seq: &[u8]) -> BaseCounts {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was detected at runtime above; the kernel only reads `seq`.
            return unsafe { count_bases_avx2(seq) };
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 support was detected at runtime above; the kernel only reads `seq`.
            return unsafe { count_bases_sse2(seq) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; the kernel only reads `seq`.
            return unsafe { count_bases_neon(seq) };
        }
    }
    count_bases_scalar(seq)
}

/// Packs ASCII DNA bases from `src` into 2-bit representation in `dst` (4 bases per byte),
/// replacing `dst`'s contents.
///
/// Encoding is MSB-first: `(b0 << 6) | (b1 << 4) | (b2 << 2) | b3`, with `A/a = 0`, `C/c = 1`,
/// `G/g = 2`, `T/t/U/u = 3`. Unused low bits in the final byte (when `src.len() % 4 != 0`) are
/// zeroed. Returns `Ok(src.len())` on success.
///
/// # Errors
///
/// Returns `Err(index)` with the 0-based offset of the first byte in `src` that is not one of
/// `A`, `C`, `G`, `T`, `U` (upper or lower case). The contents of `dst` are unspecified on error.
///
/// # Examples
///
/// ```
/// use okazaki_core::seq::{decode_2bit_into, encode_2bit_into};
///
/// let mut packed = Vec::new();
/// let len = encode_2bit_into(b"ACGTa", &mut packed).unwrap();
/// assert_eq!(len, 5);
/// assert_eq!(packed, vec![0b00_01_10_11, 0b00_00_00_00]);
///
/// let mut decoded = Vec::new();
/// decode_2bit_into(&packed, len, &mut decoded);
/// assert_eq!(decoded, b"ACGTA");
/// ```
#[inline]
pub fn encode_2bit_into(src: &[u8], dst: &mut Vec<u8>) -> Result<usize, usize> {
    let out_len = src.len().div_ceil(4);
    dst.clear();
    dst.reserve(out_len);
    let out = &mut dst.spare_capacity_mut()[..out_len];
    encode_2bit_uninit(src, out)?;
    // SAFETY: `encode_2bit_uninit` initializes all `out_len` bytes on `Ok(())`.
    unsafe {
        dst.set_len(out_len);
    }
    Ok(src.len())
}

#[inline]
fn encode_2bit_uninit(src: &[u8], dst: &mut [MaybeUninit<u8>]) -> Result<(), usize> {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was detected at runtime above; `dst` has `src.len().div_ceil(4)`
            // elements.
            return unsafe { encode_2bit_uninit_avx2(src, dst) };
        }
    }
    #[cfg(all(target_arch = "aarch64", target_endian = "little"))]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; `dst` has `src.len().div_ceil(4)`
            // elements.
            return unsafe { encode_2bit_uninit_neon(src, dst) };
        }
    }
    encode_2bit_uninit_scalar(src, dst)
}

/// Decodes `len` 2-bit packed DNA bases from `packed` into uppercase ASCII (`A`, `C`, `G`, `T`)
/// in `dst`, replacing `dst`'s contents.
///
/// # Panics
///
/// Panics if `packed.len() < len.div_ceil(4)`.
///
/// # Examples
///
/// ```
/// use okazaki_core::seq::decode_2bit_into;
///
/// let mut dst = Vec::new();
/// decode_2bit_into(&[0b00_01_10_11, 0b11_10_00_00], 6, &mut dst);
/// assert_eq!(dst, b"ACGTTG");
/// ```
#[inline]
pub fn decode_2bit_into(packed: &[u8], len: usize, dst: &mut Vec<u8>) {
    let needed = len.div_ceil(4);
    assert!(
        packed.len() >= needed,
        "packed slice length {} is too short for {len} bases (need at least {needed} bytes)",
        packed.len()
    );
    dst.clear();
    dst.reserve(len);
    let full = len / 4;
    let rem = len % 4;
    let out_ptr = dst.as_mut_ptr();
    for (i, &byte) in packed[..full].iter().enumerate() {
        let quad = DECODE_2BIT_LUT[usize::from(byte)];
        // SAFETY: `dst` has capacity for at least `len >= full * 4` bytes, so `out_ptr.add(i * 4)`
        // has 4 writable bytes.
        unsafe {
            std::ptr::copy_nonoverlapping(quad.as_ptr(), out_ptr.add(i * 4), 4);
        }
    }
    if rem > 0 {
        let quad = DECODE_2BIT_LUT[usize::from(packed[full])];
        // SAFETY: `dst` has capacity for `len = full * 4 + rem` bytes.
        unsafe {
            std::ptr::copy_nonoverlapping(quad.as_ptr(), out_ptr.add(full * 4), rem);
        }
    }
    // SAFETY: all `len` bytes have been initialized above.
    unsafe {
        dst.set_len(len);
    }
}

/// Packs a DNA k-mer (`k <= 32`) into a `u64` in MSB-first base order (`A/a = 0`, `C/c = 1`,
/// `G/g = 2`, `T/t/U/u = 3`).
///
/// `kmer[0]` occupies bits `2 * (k - 1) .. 2 * k`, and `kmer[k - 1]` occupies bits `0..2`.
/// An empty slice encodes to `0`.
///
/// # Errors
///
/// Returns `Err(32)` if `kmer.len() > 32`, or `Err(index)` with the 0-based index of the first
/// invalid base in `kmer`.
///
/// # Examples
///
/// ```
/// use okazaki_core::seq::encode_2bit_kmer;
///
/// assert_eq!(encode_2bit_kmer(b"ACGT"), Ok(0b00_01_10_11));
/// assert_eq!(encode_2bit_kmer(b"ACNT"), Err(2));
/// assert_eq!(encode_2bit_kmer(&[b'A'; 33]), Err(32));
/// ```
#[inline]
pub fn encode_2bit_kmer(kmer: &[u8]) -> Result<u64, usize> {
    if kmer.len() > 32 {
        return Err(32);
    }
    let mut acc = 0u64;
    for (i, &b) in kmer.iter().enumerate() {
        let code = ENCODE_2BIT_LUT[usize::from(b)];
        if code == 0xff {
            return Err(i);
        }
        acc = (acc << 2) | u64::from(code);
    }
    Ok(acc)
}

// ============================================================================
// Scalar reference implementations
// ============================================================================

#[inline]
fn reverse_complement_uninit_scalar(src: &[u8], dst: &mut [MaybeUninit<u8>]) {
    for (&b, out) in src.iter().rev().zip(dst.iter_mut()) {
        out.write(COMPLEMENT_LUT[usize::from(b)]);
    }
}

#[inline]
fn reverse_complement_in_place_scalar(seq: &mut [u8]) {
    let mut lo = 0usize;
    let mut hi = seq.len();
    while lo < hi {
        hi -= 1;
        let a = COMPLEMENT_LUT[usize::from(seq[lo])];
        let b = COMPLEMENT_LUT[usize::from(seq[hi])];
        seq[lo] = b;
        seq[hi] = a;
        lo += 1;
    }
}

#[inline]
fn count_bases_scalar(seq: &[u8]) -> BaseCounts {
    let mut counts = BaseCounts::default();
    for &b in seq {
        match b & 0xdf {
            b'A' => counts.a += 1,
            b'C' => counts.c += 1,
            b'G' => counts.g += 1,
            b'T' => counts.t += 1,
            b'N' => counts.n += 1,
            _ => counts.other += 1,
        }
    }
    counts
}

#[inline]
fn encode_2bit_uninit_scalar(src: &[u8], dst: &mut [MaybeUninit<u8>]) -> Result<(), usize> {
    let full = src.len() / 4;
    for (i, slot) in dst.iter_mut().take(full).enumerate() {
        let base = i * 4;
        let c0 = ENCODE_2BIT_LUT[usize::from(src[base])];
        let c1 = ENCODE_2BIT_LUT[usize::from(src[base + 1])];
        let c2 = ENCODE_2BIT_LUT[usize::from(src[base + 2])];
        let c3 = ENCODE_2BIT_LUT[usize::from(src[base + 3])];
        if (c0 | c1 | c2 | c3) == 0xff {
            return Err(find_invalid_2bit(src, base));
        }
        slot.write((c0 << 6) | (c1 << 4) | (c2 << 2) | c3);
    }
    let rem_start = full * 4;
    let rem = src.len() - rem_start;
    if rem > 0 {
        let mut packed = 0u8;
        for j in 0..rem {
            let c = ENCODE_2BIT_LUT[usize::from(src[rem_start + j])];
            if c == 0xff {
                return Err(rem_start + j);
            }
            packed |= c << (6 - j * 2);
        }
        dst[full].write(packed);
    }
    Ok(())
}

#[cold]
fn find_invalid_2bit(src: &[u8], start: usize) -> usize {
    for (offset, &b) in src[start..].iter().enumerate() {
        if ENCODE_2BIT_LUT[usize::from(b)] == 0xff {
            return start + offset;
        }
    }
    unreachable!("called only after detecting an invalid 2-bit base")
}

// ============================================================================
// x86 / x86_64 AVX2, SSSE3 & SSE2 implementations
// ============================================================================

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn reverse_complement_uninit_avx2(src: &[u8], dst: &mut [MaybeUninit<u8>]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = src.len();
    if n < 32 {
        reverse_complement_uninit_scalar(src, dst);
        return;
    }

    let v_df = _mm256_set1_epi8(0xdfu8 as i8);
    let v_a = _mm256_set1_epi8(b'A' as i8);
    let v_15 = _mm256_set1_epi8(15);
    let v_16 = _mm256_set1_epi8(16);
    let v_25 = _mm256_set1_epi8(25);
    let zero = _mm256_setzero_si256();
    // SAFETY: `COMP_XOR_LO` is a 16-byte array.
    let lut_lo_128 = unsafe { _mm_loadu_si128(COMP_XOR_LO.as_ptr() as *const __m128i) };
    // SAFETY: `COMP_XOR_HI` is a 16-byte array.
    let lut_hi_128 = unsafe { _mm_loadu_si128(COMP_XOR_HI.as_ptr() as *const __m128i) };
    let lut_lo = _mm256_broadcastsi128_si256(lut_lo_128);
    let lut_hi = _mm256_broadcastsi128_si256(lut_hi_128);
    let rev16 = _mm256_setr_epi8(
        15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6,
        5, 4, 3, 2, 1, 0,
    );

    let revcomp = |v: __m256i| -> __m256i {
        // Map ASCII letters `A..=Z` / `a..=z` to `0..=25`; all other bytes map to `>= 26`.
        let idx = _mm256_sub_epi8(_mm256_and_si256(v, v_df), v_a);
        let is_letter = _mm256_cmpeq_epi8(_mm256_subs_epu8(idx, v_25), zero);
        let ge16 = _mm256_cmpgt_epi8(idx, v_15);
        let idx_lo = _mm256_or_si256(idx, ge16);
        let idx_hi = _mm256_sub_epi8(idx, v_16);
        let d_lo = _mm256_shuffle_epi8(lut_lo, idx_lo);
        let d_hi = _mm256_shuffle_epi8(lut_hi, idx_hi);
        let delta = _mm256_and_si256(_mm256_or_si256(d_lo, d_hi), is_letter);
        let comp = _mm256_xor_si256(v, delta);
        let rev_lanes = _mm256_shuffle_epi8(comp, rev16);
        _mm256_permute2x128_si256(rev_lanes, rev_lanes, 0x01)
    };

    let mut i = 0usize;
    while i + 32 <= n {
        let src_off = n - i - 32;
        // SAFETY: `src_off + 32 <= n`, so 32 bytes from `src[src_off..]` are readable.
        let v = unsafe { _mm256_loadu_si256(src.as_ptr().add(src_off) as *const __m256i) };
        let rc = revcomp(v);
        // SAFETY: `i + 32 <= n` and `n == dst.len()`, so 32 bytes at `dst[i..]` are writable.
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().add(i) as *mut __m256i, rc) };
        i += 32;
    }
    if i < n {
        // Tail overlaps safely with already-written prefix because we write `dst[n-32..n]`
        // from `src[0..32]`.
        // SAFETY: `n >= 32`, so 32 bytes at `src[0..32]` are readable.
        let v = unsafe { _mm256_loadu_si256(src.as_ptr() as *const __m256i) };
        let rc = revcomp(v);
        // SAFETY: `n >= 32` and `n == dst.len()`, so 32 bytes at `dst[n - 32..n]` are writable.
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().add(n - 32) as *mut __m256i, rc) };
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn reverse_complement_in_place_avx2(seq: &mut [u8]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let mut lo = 0usize;
    let mut hi = seq.len();
    if hi < 64 {
        reverse_complement_in_place_scalar(seq);
        return;
    }

    let v_df = _mm256_set1_epi8(0xdfu8 as i8);
    let v_a = _mm256_set1_epi8(b'A' as i8);
    let v_15 = _mm256_set1_epi8(15);
    let v_16 = _mm256_set1_epi8(16);
    let v_25 = _mm256_set1_epi8(25);
    let zero = _mm256_setzero_si256();
    // SAFETY: `COMP_XOR_LO` is a 16-byte array.
    let lut_lo_128 = unsafe { _mm_loadu_si128(COMP_XOR_LO.as_ptr() as *const __m128i) };
    // SAFETY: `COMP_XOR_HI` is a 16-byte array.
    let lut_hi_128 = unsafe { _mm_loadu_si128(COMP_XOR_HI.as_ptr() as *const __m128i) };
    let lut_lo = _mm256_broadcastsi128_si256(lut_lo_128);
    let lut_hi = _mm256_broadcastsi128_si256(lut_hi_128);
    let rev16 = _mm256_setr_epi8(
        15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6,
        5, 4, 3, 2, 1, 0,
    );

    let revcomp = |v: __m256i| -> __m256i {
        let idx = _mm256_sub_epi8(_mm256_and_si256(v, v_df), v_a);
        let is_letter = _mm256_cmpeq_epi8(_mm256_subs_epu8(idx, v_25), zero);
        let ge16 = _mm256_cmpgt_epi8(idx, v_15);
        let idx_lo = _mm256_or_si256(idx, ge16);
        let idx_hi = _mm256_sub_epi8(idx, v_16);
        let d_lo = _mm256_shuffle_epi8(lut_lo, idx_lo);
        let d_hi = _mm256_shuffle_epi8(lut_hi, idx_hi);
        let delta = _mm256_and_si256(_mm256_or_si256(d_lo, d_hi), is_letter);
        let comp = _mm256_xor_si256(v, delta);
        let rev_lanes = _mm256_shuffle_epi8(comp, rev16);
        _mm256_permute2x128_si256(rev_lanes, rev_lanes, 0x01)
    };

    let ptr = seq.as_mut_ptr();
    while hi - lo >= 64 {
        let hi_off = hi - 32;
        // SAFETY: `lo + 32 <= hi_off` and `hi_off + 32 <= seq.len()`, so both 32-byte windows
        // are in bounds and non-overlapping.
        let va = unsafe { _mm256_loadu_si256(ptr.add(lo) as *const __m256i) };
        // SAFETY: `hi_off + 32 <= seq.len()`.
        let vb = unsafe { _mm256_loadu_si256(ptr.add(hi_off) as *const __m256i) };
        let rc_a = revcomp(va);
        let rc_b = revcomp(vb);
        // SAFETY: both 32-byte windows are in bounds and writable.
        unsafe {
            _mm256_storeu_si256(ptr.add(lo) as *mut __m256i, rc_b);
            _mm256_storeu_si256(ptr.add(hi_off) as *mut __m256i, rc_a);
        }
        lo += 32;
        hi = hi_off;
    }
    reverse_complement_in_place_scalar(&mut seq[lo..hi]);
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "ssse3")]
unsafe fn reverse_complement_uninit_ssse3(src: &[u8], dst: &mut [MaybeUninit<u8>]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = src.len();
    if n < 16 {
        reverse_complement_uninit_scalar(src, dst);
        return;
    }

    let v_df = _mm_set1_epi8(0xdfu8 as i8);
    let v_a = _mm_set1_epi8(b'A' as i8);
    let v_15 = _mm_set1_epi8(15);
    let v_16 = _mm_set1_epi8(16);
    let v_25 = _mm_set1_epi8(25);
    let zero = _mm_setzero_si128();
    // SAFETY: `COMP_XOR_LO` and `COMP_XOR_HI` are 16-byte arrays.
    let lut_lo = unsafe { _mm_loadu_si128(COMP_XOR_LO.as_ptr() as *const __m128i) };
    // SAFETY: `COMP_XOR_HI` is a 16-byte array.
    let lut_hi = unsafe { _mm_loadu_si128(COMP_XOR_HI.as_ptr() as *const __m128i) };
    let rev16 = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);

    let mut i = 0usize;
    while i + 16 <= n {
        let src_off = n - i - 16;
        // SAFETY: `src_off + 16 <= n`.
        let v = unsafe { _mm_loadu_si128(src.as_ptr().add(src_off) as *const __m128i) };
        let idx = _mm_sub_epi8(_mm_and_si128(v, v_df), v_a);
        let is_letter = _mm_cmpeq_epi8(_mm_subs_epu8(idx, v_25), zero);
        let ge16 = _mm_cmpgt_epi8(idx, v_15);
        let idx_lo = _mm_or_si128(idx, ge16);
        let idx_hi = _mm_sub_epi8(idx, v_16);
        let delta = _mm_and_si128(
            _mm_or_si128(
                _mm_shuffle_epi8(lut_lo, idx_lo),
                _mm_shuffle_epi8(lut_hi, idx_hi),
            ),
            is_letter,
        );
        let rc = _mm_shuffle_epi8(_mm_xor_si128(v, delta), rev16);
        // SAFETY: `i + 16 <= dst.len()`.
        unsafe { _mm_storeu_si128(dst.as_mut_ptr().add(i) as *mut __m128i, rc) };
        i += 16;
    }
    if i < n {
        // SAFETY: `n >= 16`.
        let v = unsafe { _mm_loadu_si128(src.as_ptr() as *const __m128i) };
        let idx = _mm_sub_epi8(_mm_and_si128(v, v_df), v_a);
        let is_letter = _mm_cmpeq_epi8(_mm_subs_epu8(idx, v_25), zero);
        let ge16 = _mm_cmpgt_epi8(idx, v_15);
        let idx_lo = _mm_or_si128(idx, ge16);
        let idx_hi = _mm_sub_epi8(idx, v_16);
        let delta = _mm_and_si128(
            _mm_or_si128(
                _mm_shuffle_epi8(lut_lo, idx_lo),
                _mm_shuffle_epi8(lut_hi, idx_hi),
            ),
            is_letter,
        );
        let rc = _mm_shuffle_epi8(_mm_xor_si128(v, delta), rev16);
        // SAFETY: `n >= 16` and `n == dst.len()`, so 16 bytes at `dst[n - 16..n]` are writable.
        unsafe { _mm_storeu_si128(dst.as_mut_ptr().add(n - 16) as *mut __m128i, rc) };
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "ssse3")]
unsafe fn reverse_complement_in_place_ssse3(seq: &mut [u8]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let mut lo = 0usize;
    let mut hi = seq.len();
    if hi < 32 {
        reverse_complement_in_place_scalar(seq);
        return;
    }

    let v_df = _mm_set1_epi8(0xdfu8 as i8);
    let v_a = _mm_set1_epi8(b'A' as i8);
    let v_15 = _mm_set1_epi8(15);
    let v_16 = _mm_set1_epi8(16);
    let v_25 = _mm_set1_epi8(25);
    let zero = _mm_setzero_si128();
    // SAFETY: `COMP_XOR_LO` is a 16-byte array.
    let lut_lo = unsafe { _mm_loadu_si128(COMP_XOR_LO.as_ptr() as *const __m128i) };
    // SAFETY: `COMP_XOR_HI` is a 16-byte array.
    let lut_hi = unsafe { _mm_loadu_si128(COMP_XOR_HI.as_ptr() as *const __m128i) };
    let rev16 = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);

    let ptr = seq.as_mut_ptr();
    while hi - lo >= 32 {
        let hi_off = hi - 16;
        // SAFETY: `lo + 16 <= hi_off` and `hi_off + 16 <= seq.len()`.
        let va = unsafe { _mm_loadu_si128(ptr.add(lo) as *const __m128i) };
        // SAFETY: `hi_off + 16 <= seq.len()`.
        let vb = unsafe { _mm_loadu_si128(ptr.add(hi_off) as *const __m128i) };

        let idx_a = _mm_sub_epi8(_mm_and_si128(va, v_df), v_a);
        let is_la = _mm_cmpeq_epi8(_mm_subs_epu8(idx_a, v_25), zero);
        let delta_a = _mm_and_si128(
            _mm_or_si128(
                _mm_shuffle_epi8(lut_lo, _mm_or_si128(idx_a, _mm_cmpgt_epi8(idx_a, v_15))),
                _mm_shuffle_epi8(lut_hi, _mm_sub_epi8(idx_a, v_16)),
            ),
            is_la,
        );
        let rc_a = _mm_shuffle_epi8(_mm_xor_si128(va, delta_a), rev16);

        let idx_b = _mm_sub_epi8(_mm_and_si128(vb, v_df), v_a);
        let is_lb = _mm_cmpeq_epi8(_mm_subs_epu8(idx_b, v_25), zero);
        let delta_b = _mm_and_si128(
            _mm_or_si128(
                _mm_shuffle_epi8(lut_lo, _mm_or_si128(idx_b, _mm_cmpgt_epi8(idx_b, v_15))),
                _mm_shuffle_epi8(lut_hi, _mm_sub_epi8(idx_b, v_16)),
            ),
            is_lb,
        );
        let rc_b = _mm_shuffle_epi8(_mm_xor_si128(vb, delta_b), rev16);

        // SAFETY: both 16-byte windows are in bounds and writable.
        unsafe {
            _mm_storeu_si128(ptr.add(lo) as *mut __m128i, rc_b);
            _mm_storeu_si128(ptr.add(hi_off) as *mut __m128i, rc_a);
        }
        lo += 16;
        hi = hi_off;
    }
    reverse_complement_in_place_scalar(&mut seq[lo..hi]);
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn reverse_complement_uninit_sse2(src: &[u8], dst: &mut [MaybeUninit<u8>]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = src.len();
    if n < 16 {
        reverse_complement_uninit_scalar(src, dst);
        return;
    }

    let v_df = _mm_set1_epi8(0xdfu8 as i8);
    let v_a = _mm_set1_epi8(b'A' as i8);
    let v_t = _mm_set1_epi8(b'T' as i8);
    let v_c = _mm_set1_epi8(b'C' as i8);
    let v_g = _mm_set1_epi8(b'G' as i8);
    let v_n = _mm_set1_epi8(b'N' as i8);
    let v_at_xor = _mm_set1_epi8((b'A' ^ b'T') as i8);
    let v_cg_xor = _mm_set1_epi8((b'C' ^ b'G') as i8);

    let mut i = 0usize;
    while i + 16 <= n {
        let src_off = n - i - 16;
        // SAFETY: `src_off + 16 <= n`.
        let v = unsafe { _mm_loadu_si128(src.as_ptr().add(src_off) as *const __m128i) };
        let upper = _mm_and_si128(v, v_df);
        let is_at = _mm_or_si128(_mm_cmpeq_epi8(upper, v_a), _mm_cmpeq_epi8(upper, v_t));
        let is_cg = _mm_or_si128(_mm_cmpeq_epi8(upper, v_c), _mm_cmpeq_epi8(upper, v_g));
        let is_acgtn = _mm_or_si128(_mm_or_si128(is_at, is_cg), _mm_cmpeq_epi8(upper, v_n));
        if _mm_movemask_epi8(is_acgtn) == 0xffff {
            let delta = _mm_or_si128(
                _mm_and_si128(is_at, v_at_xor),
                _mm_and_si128(is_cg, v_cg_xor),
            );
            let comp = _mm_xor_si128(v, delta);
            // Reverse 16 bytes using SSE2 word swaps and shuffles.
            let bswap = _mm_or_si128(_mm_slli_epi16(comp, 8), _mm_srli_epi16(comp, 8));
            let wrev = _mm_shufflehi_epi16(_mm_shufflelo_epi16(bswap, 0x1b), 0x1b);
            let rc = _mm_shuffle_epi32(wrev, 0x4e);
            // SAFETY: `i + 16 <= dst.len()`.
            unsafe { _mm_storeu_si128(dst.as_mut_ptr().add(i) as *mut __m128i, rc) };
        } else {
            reverse_complement_uninit_scalar(&src[src_off..src_off + 16], &mut dst[i..i + 16]);
        }
        i += 16;
    }
    if i < n {
        reverse_complement_uninit_scalar(&src[..n - i], &mut dst[i..n]);
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn reverse_complement_in_place_sse2(seq: &mut [u8]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let mut lo = 0usize;
    let mut hi = seq.len();
    if hi < 32 {
        reverse_complement_in_place_scalar(seq);
        return;
    }

    let v_df = _mm_set1_epi8(0xdfu8 as i8);
    let v_a = _mm_set1_epi8(b'A' as i8);
    let v_t = _mm_set1_epi8(b'T' as i8);
    let v_c = _mm_set1_epi8(b'C' as i8);
    let v_g = _mm_set1_epi8(b'G' as i8);
    let v_n = _mm_set1_epi8(b'N' as i8);
    let v_at_xor = _mm_set1_epi8((b'A' ^ b'T') as i8);
    let v_cg_xor = _mm_set1_epi8((b'C' ^ b'G') as i8);

    let ptr = seq.as_mut_ptr();
    while hi - lo >= 32 {
        let hi_off = hi - 16;
        // SAFETY: `lo + 16 <= hi_off` and `hi_off + 16 <= seq.len()`.
        let va = unsafe { _mm_loadu_si128(ptr.add(lo) as *const __m128i) };
        // SAFETY: `hi_off + 16 <= seq.len()`.
        let vb = unsafe { _mm_loadu_si128(ptr.add(hi_off) as *const __m128i) };

        let ua = _mm_and_si128(va, v_df);
        let at_a = _mm_or_si128(_mm_cmpeq_epi8(ua, v_a), _mm_cmpeq_epi8(ua, v_t));
        let cg_a = _mm_or_si128(_mm_cmpeq_epi8(ua, v_c), _mm_cmpeq_epi8(ua, v_g));
        let ok_a = _mm_or_si128(_mm_or_si128(at_a, cg_a), _mm_cmpeq_epi8(ua, v_n));

        let ub = _mm_and_si128(vb, v_df);
        let at_b = _mm_or_si128(_mm_cmpeq_epi8(ub, v_a), _mm_cmpeq_epi8(ub, v_t));
        let cg_b = _mm_or_si128(_mm_cmpeq_epi8(ub, v_c), _mm_cmpeq_epi8(ub, v_g));
        let ok_b = _mm_or_si128(_mm_or_si128(at_b, cg_b), _mm_cmpeq_epi8(ub, v_n));

        if _mm_movemask_epi8(_mm_and_si128(ok_a, ok_b)) == 0xffff {
            let ca = _mm_xor_si128(
                va,
                _mm_or_si128(_mm_and_si128(at_a, v_at_xor), _mm_and_si128(cg_a, v_cg_xor)),
            );
            let ba = _mm_or_si128(_mm_slli_epi16(ca, 8), _mm_srli_epi16(ca, 8));
            let rc_a = _mm_shuffle_epi32(
                _mm_shufflehi_epi16(_mm_shufflelo_epi16(ba, 0x1b), 0x1b),
                0x4e,
            );

            let cb = _mm_xor_si128(
                vb,
                _mm_or_si128(_mm_and_si128(at_b, v_at_xor), _mm_and_si128(cg_b, v_cg_xor)),
            );
            let bb = _mm_or_si128(_mm_slli_epi16(cb, 8), _mm_srli_epi16(cb, 8));
            let rc_b = _mm_shuffle_epi32(
                _mm_shufflehi_epi16(_mm_shufflelo_epi16(bb, 0x1b), 0x1b),
                0x4e,
            );

            // SAFETY: both 16-byte windows are in bounds and writable.
            unsafe {
                _mm_storeu_si128(ptr.add(lo) as *mut __m128i, rc_b);
                _mm_storeu_si128(ptr.add(hi_off) as *mut __m128i, rc_a);
            }
        } else {
            // SAFETY: `lo + 16 <= hi_off = hi - 16` and `hi <= seq.len()`, so `lo + k` and
            // `hi - 1 - k` are disjoint in-bounds offsets reachable through `ptr`.
            unsafe {
                for k in 0..16 {
                    let lo_ptr = ptr.add(lo + k);
                    let hi_ptr = ptr.add(hi - 1 - k);
                    let a = COMPLEMENT_LUT[usize::from(lo_ptr.read())];
                    let b = COMPLEMENT_LUT[usize::from(hi_ptr.read())];
                    lo_ptr.write(b);
                    hi_ptr.write(a);
                }
            }
        }
        lo += 16;
        hi = hi_off;
    }
    reverse_complement_in_place_scalar(&mut seq[lo..hi]);
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn count_bases_avx2(seq: &[u8]) -> BaseCounts {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v_df = _mm256_set1_epi8(0xdfu8 as i8);
    let v_a = _mm256_set1_epi8(b'A' as i8);
    let v_c = _mm256_set1_epi8(b'C' as i8);
    let v_g = _mm256_set1_epi8(b'G' as i8);
    let v_t = _mm256_set1_epi8(b'T' as i8);
    let v_n = _mm256_set1_epi8(b'N' as i8);
    let zero = _mm256_setzero_si256();

    let (mut a, mut c, mut g, mut t, mut n_cnt) = (0u64, 0u64, 0u64, 0u64, 0u64);
    let len = seq.len();
    let mut i = 0usize;

    let sum_acc = |acc: __m256i| -> u64 {
        let sad = _mm256_sad_epu8(acc, zero);
        let mut lanes = [0u64; 4];
        // SAFETY: `lanes` is 32 bytes, matching an unaligned 256-bit store.
        unsafe { _mm256_storeu_si256(lanes.as_mut_ptr() as *mut __m256i, sad) };
        lanes[0] + lanes[1] + lanes[2] + lanes[3]
    };

    while i + 32 <= len {
        let (mut acc_a, mut acc_c, mut acc_g, mut acc_t, mut acc_n) =
            (zero, zero, zero, zero, zero);
        let end = (i + 255 * 32).min(len - (len % 32));
        while i + 32 <= end {
            // SAFETY: `i + 32 <= end <= seq.len()`.
            let v = unsafe { _mm256_loadu_si256(seq.as_ptr().add(i) as *const __m256i) };
            let upper = _mm256_and_si256(v, v_df);
            acc_a = _mm256_sub_epi8(acc_a, _mm256_cmpeq_epi8(upper, v_a));
            acc_c = _mm256_sub_epi8(acc_c, _mm256_cmpeq_epi8(upper, v_c));
            acc_g = _mm256_sub_epi8(acc_g, _mm256_cmpeq_epi8(upper, v_g));
            acc_t = _mm256_sub_epi8(acc_t, _mm256_cmpeq_epi8(upper, v_t));
            acc_n = _mm256_sub_epi8(acc_n, _mm256_cmpeq_epi8(upper, v_n));
            i += 32;
        }
        a += sum_acc(acc_a);
        c += sum_acc(acc_c);
        g += sum_acc(acc_g);
        t += sum_acc(acc_t);
        n_cnt += sum_acc(acc_n);
    }

    let tail = count_bases_scalar(&seq[i..]);
    a += tail.a;
    c += tail.c;
    g += tail.g;
    t += tail.t;
    n_cnt += tail.n;
    let other = (len as u64) - (a + c + g + t + n_cnt);
    BaseCounts {
        a,
        c,
        g,
        t,
        n: n_cnt,
        other,
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn count_bases_sse2(seq: &[u8]) -> BaseCounts {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v_df = _mm_set1_epi8(0xdfu8 as i8);
    let v_a = _mm_set1_epi8(b'A' as i8);
    let v_c = _mm_set1_epi8(b'C' as i8);
    let v_g = _mm_set1_epi8(b'G' as i8);
    let v_t = _mm_set1_epi8(b'T' as i8);
    let v_n = _mm_set1_epi8(b'N' as i8);
    let zero = _mm_setzero_si128();

    let (mut a, mut c, mut g, mut t, mut n_cnt) = (0u64, 0u64, 0u64, 0u64, 0u64);
    let len = seq.len();
    let mut i = 0usize;

    let sum_acc = |acc: __m128i| -> u64 {
        let sad = _mm_sad_epu8(acc, zero);
        let mut lanes = [0u64; 2];
        // SAFETY: `lanes` is 16 bytes, matching an unaligned 128-bit store.
        unsafe { _mm_storeu_si128(lanes.as_mut_ptr() as *mut __m128i, sad) };
        lanes[0] + lanes[1]
    };

    while i + 16 <= len {
        let (mut acc_a, mut acc_c, mut acc_g, mut acc_t, mut acc_n) =
            (zero, zero, zero, zero, zero);
        let end = (i + 255 * 16).min(len - (len % 16));
        while i + 16 <= end {
            // SAFETY: `i + 16 <= end <= seq.len()`.
            let v = unsafe { _mm_loadu_si128(seq.as_ptr().add(i) as *const __m128i) };
            let upper = _mm_and_si128(v, v_df);
            acc_a = _mm_sub_epi8(acc_a, _mm_cmpeq_epi8(upper, v_a));
            acc_c = _mm_sub_epi8(acc_c, _mm_cmpeq_epi8(upper, v_c));
            acc_g = _mm_sub_epi8(acc_g, _mm_cmpeq_epi8(upper, v_g));
            acc_t = _mm_sub_epi8(acc_t, _mm_cmpeq_epi8(upper, v_t));
            acc_n = _mm_sub_epi8(acc_n, _mm_cmpeq_epi8(upper, v_n));
            i += 16;
        }
        a += sum_acc(acc_a);
        c += sum_acc(acc_c);
        g += sum_acc(acc_g);
        t += sum_acc(acc_t);
        n_cnt += sum_acc(acc_n);
    }

    let tail = count_bases_scalar(&seq[i..]);
    a += tail.a;
    c += tail.c;
    g += tail.g;
    t += tail.t;
    n_cnt += tail.n;
    let other = (len as u64) - (a + c + g + t + n_cnt);
    BaseCounts {
        a,
        c,
        g,
        t,
        n: n_cnt,
        other,
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn encode_2bit_uninit_avx2(src: &[u8], dst: &mut [MaybeUninit<u8>]) -> Result<(), usize> {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = src.len();
    let v_df = _mm256_set1_epi8(0xdfu8 as i8);
    let v_a = _mm256_set1_epi8(b'A' as i8);
    let v_c = _mm256_set1_epi8(b'C' as i8);
    let v_g = _mm256_set1_epi8(b'G' as i8);
    let v_t = _mm256_set1_epi8(b'T' as i8);
    let v_u = _mm256_set1_epi8(b'U' as i8);
    let v_one = _mm256_set1_epi8(1);
    let v_two = _mm256_set1_epi8(2);
    let mul_pair = _mm256_set1_epi16(0x0104);
    let mul_quad = _mm256_set1_epi32(0x0001_0010);
    let pack_shuf = _mm256_setr_epi8(
        0, 4, 8, 12, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 4, 8, 12, -1, -1, -1, -1,
        -1, -1, -1, -1, -1, -1, -1, -1,
    );

    let mut i = 0usize;
    let mut out_i = 0usize;
    while i + 32 <= n {
        // SAFETY: `i + 32 <= src.len()`.
        let v = unsafe { _mm256_loadu_si256(src.as_ptr().add(i) as *const __m256i) };
        let upper = _mm256_and_si256(v, v_df);
        let is_a = _mm256_cmpeq_epi8(upper, v_a);
        let is_c = _mm256_cmpeq_epi8(upper, v_c);
        let is_g = _mm256_cmpeq_epi8(upper, v_g);
        let is_tu = _mm256_or_si256(_mm256_cmpeq_epi8(upper, v_t), _mm256_cmpeq_epi8(upper, v_u));
        let valid = _mm256_or_si256(_mm256_or_si256(is_a, is_c), _mm256_or_si256(is_g, is_tu));
        if _mm256_movemask_epi8(valid) != -1 {
            return Err(find_invalid_2bit(src, i));
        }

        let b0 = _mm256_and_si256(_mm256_or_si256(is_c, is_tu), v_one);
        let b1 = _mm256_and_si256(_mm256_or_si256(is_g, is_tu), v_two);
        let codes = _mm256_or_si256(b0, b1);

        let pairs = _mm256_maddubs_epi16(codes, mul_pair);
        let quads = _mm256_madd_epi16(pairs, mul_quad);
        let packed_lanes = _mm256_shuffle_epi8(quads, pack_shuf);
        let lo = _mm256_cvtsi256_si32(packed_lanes) as u32;
        let hi = _mm_cvtsi128_si32(_mm256_extracti128_si256(packed_lanes, 1)) as u32;
        let combined = u64::from(lo) | (u64::from(hi) << 32);
        // SAFETY: `out_i + 8 <= dst.len()` because `i + 32 <= n` and `out_i == i / 4`.
        unsafe {
            std::ptr::write_unaligned(
                dst.as_mut_ptr().add(out_i).cast::<[u8; 8]>(),
                combined.to_le_bytes(),
            );
        }
        i += 32;
        out_i += 8;
    }

    if i < n {
        encode_2bit_uninit_scalar(&src[i..], &mut dst[out_i..]).map_err(|off| i + off)?;
    }
    Ok(())
}

// ============================================================================
// AArch64 NEON implementations
// ============================================================================

#[cfg(all(target_arch = "aarch64", target_endian = "little"))]
#[target_feature(enable = "neon")]
unsafe fn reverse_complement_uninit_neon(src: &[u8], dst: &mut [MaybeUninit<u8>]) {
    use std::arch::aarch64::*;

    let n = src.len();
    if n < 16 {
        reverse_complement_uninit_scalar(src, dst);
        return;
    }

    let v_df = vdupq_n_u8(0xdf);
    let v_a = vdupq_n_u8(b'A');
    // SAFETY: `COMP_XOR_LO` and `COMP_XOR_HI` are 16-byte arrays.
    let lut = unsafe {
        uint8x16x2_t(
            vld1q_u8(COMP_XOR_LO.as_ptr()),
            vld1q_u8(COMP_XOR_HI.as_ptr()),
        )
    };

    let mut i = 0usize;
    while i + 16 <= n {
        let src_off = n - i - 16;
        // SAFETY: `src_off + 16 <= n`.
        let v = unsafe { vld1q_u8(src.as_ptr().add(src_off)) };
        let idx = vsubq_u8(vandq_u8(v, v_df), v_a);
        let comp = veorq_u8(v, vqtbl2q_u8(lut, idx));
        let rev64 = vrev64q_u8(comp);
        let rc = vextq_u8(rev64, rev64, 8);
        // SAFETY: `i + 16 <= dst.len()`.
        unsafe { vst1q_u8(dst.as_mut_ptr().add(i).cast::<u8>(), rc) };
        i += 16;
    }
    if i < n {
        // SAFETY: `n >= 16`.
        let v = unsafe { vld1q_u8(src.as_ptr()) };
        let idx = vsubq_u8(vandq_u8(v, v_df), v_a);
        let comp = veorq_u8(v, vqtbl2q_u8(lut, idx));
        let rev64 = vrev64q_u8(comp);
        let rc = vextq_u8(rev64, rev64, 8);
        // SAFETY: `n >= 16` and `n == dst.len()`, so 16 bytes at `dst[n - 16..n]` are writable.
        unsafe { vst1q_u8(dst.as_mut_ptr().add(n - 16).cast::<u8>(), rc) };
    }
}

#[cfg(all(target_arch = "aarch64", target_endian = "little"))]
#[target_feature(enable = "neon")]
unsafe fn reverse_complement_in_place_neon(seq: &mut [u8]) {
    use std::arch::aarch64::*;

    let mut lo = 0usize;
    let mut hi = seq.len();
    if hi < 32 {
        reverse_complement_in_place_scalar(seq);
        return;
    }

    let v_df = vdupq_n_u8(0xdf);
    let v_a = vdupq_n_u8(b'A');
    // SAFETY: `COMP_XOR_LO` and `COMP_XOR_HI` are 16-byte arrays.
    let lut = unsafe {
        uint8x16x2_t(
            vld1q_u8(COMP_XOR_LO.as_ptr()),
            vld1q_u8(COMP_XOR_HI.as_ptr()),
        )
    };

    let ptr = seq.as_mut_ptr();
    while hi - lo >= 32 {
        let hi_off = hi - 16;
        // SAFETY: `lo + 16 <= hi_off` and `hi_off + 16 <= seq.len()`.
        let va = unsafe { vld1q_u8(ptr.add(lo)) };
        // SAFETY: `hi_off + 16 <= seq.len()`.
        let vb = unsafe { vld1q_u8(ptr.add(hi_off)) };

        let ca = veorq_u8(va, vqtbl2q_u8(lut, vsubq_u8(vandq_u8(va, v_df), v_a)));
        let ra = vrev64q_u8(ca);
        let rc_a = vextq_u8(ra, ra, 8);

        let cb = veorq_u8(vb, vqtbl2q_u8(lut, vsubq_u8(vandq_u8(vb, v_df), v_a)));
        let rb = vrev64q_u8(cb);
        let rc_b = vextq_u8(rb, rb, 8);

        // SAFETY: both 16-byte windows are in bounds and writable.
        unsafe {
            vst1q_u8(ptr.add(lo), rc_b);
            vst1q_u8(ptr.add(hi_off), rc_a);
        }
        lo += 16;
        hi = hi_off;
    }
    reverse_complement_in_place_scalar(&mut seq[lo..hi]);
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn count_bases_neon(seq: &[u8]) -> BaseCounts {
    use std::arch::aarch64::*;

    let v_df = vdupq_n_u8(0xdf);
    let v_a = vdupq_n_u8(b'A');
    let v_c = vdupq_n_u8(b'C');
    let v_g = vdupq_n_u8(b'G');
    let v_t = vdupq_n_u8(b'T');
    let v_n = vdupq_n_u8(b'N');

    let (mut a, mut c, mut g, mut t, mut n_cnt) = (0u64, 0u64, 0u64, 0u64, 0u64);
    let len = seq.len();
    let mut i = 0usize;

    while i + 16 <= len {
        let (mut acc_a, mut acc_c, mut acc_g, mut acc_t, mut acc_n) = (
            vdupq_n_u8(0),
            vdupq_n_u8(0),
            vdupq_n_u8(0),
            vdupq_n_u8(0),
            vdupq_n_u8(0),
        );
        let end = (i + 255 * 16).min(len - (len % 16));
        while i + 16 <= end {
            // SAFETY: `i + 16 <= end <= seq.len()`.
            let v = unsafe { vld1q_u8(seq.as_ptr().add(i)) };
            let upper = vandq_u8(v, v_df);
            acc_a = vsubq_u8(acc_a, vceqq_u8(upper, v_a));
            acc_c = vsubq_u8(acc_c, vceqq_u8(upper, v_c));
            acc_g = vsubq_u8(acc_g, vceqq_u8(upper, v_g));
            acc_t = vsubq_u8(acc_t, vceqq_u8(upper, v_t));
            acc_n = vsubq_u8(acc_n, vceqq_u8(upper, v_n));
            i += 16;
        }
        a += u64::from(vaddlvq_u8(acc_a));
        c += u64::from(vaddlvq_u8(acc_c));
        g += u64::from(vaddlvq_u8(acc_g));
        t += u64::from(vaddlvq_u8(acc_t));
        n_cnt += u64::from(vaddlvq_u8(acc_n));
    }

    let tail = count_bases_scalar(&seq[i..]);
    a += tail.a;
    c += tail.c;
    g += tail.g;
    t += tail.t;
    n_cnt += tail.n;
    let other = (len as u64) - (a + c + g + t + n_cnt);
    BaseCounts {
        a,
        c,
        g,
        t,
        n: n_cnt,
        other,
    }
}

#[cfg(all(target_arch = "aarch64", target_endian = "little"))]
#[target_feature(enable = "neon")]
unsafe fn encode_2bit_uninit_neon(src: &[u8], dst: &mut [MaybeUninit<u8>]) -> Result<(), usize> {
    use std::arch::aarch64::*;

    let n = src.len();
    let v_df = vdupq_n_u8(0xdf);
    let v_a = vdupq_n_u8(b'A');
    let v_c = vdupq_n_u8(b'C');
    let v_g = vdupq_n_u8(b'G');
    let v_t = vdupq_n_u8(b'T');
    let v_u = vdupq_n_u8(b'U');
    let v_one = vdupq_n_u8(1);
    let v_two = vdupq_n_u8(2);

    let mut i = 0usize;
    let mut out_i = 0usize;
    while i + 16 <= n {
        // SAFETY: `i + 16 <= src.len()`.
        let v = unsafe { vld1q_u8(src.as_ptr().add(i)) };
        let upper = vandq_u8(v, v_df);
        let is_a = vceqq_u8(upper, v_a);
        let is_c = vceqq_u8(upper, v_c);
        let is_g = vceqq_u8(upper, v_g);
        let is_tu = vorrq_u8(vceqq_u8(upper, v_t), vceqq_u8(upper, v_u));
        let valid = vorrq_u8(vorrq_u8(is_a, is_c), vorrq_u8(is_g, is_tu));
        if vminvq_u8(valid) == 0 {
            return Err(find_invalid_2bit(src, i));
        }

        let codes = vorrq_u8(
            vandq_u8(vorrq_u8(is_c, is_tu), v_one),
            vandq_u8(vorrq_u8(is_g, is_tu), v_two),
        );
        let evens = vuzp1q_u8(codes, codes);
        let odds = vuzp2q_u8(codes, codes);
        let pairs = vorrq_u8(vshlq_n_u8::<2>(evens), odds);
        let p_evens = vuzp1q_u8(pairs, pairs);
        let p_odds = vuzp2q_u8(pairs, pairs);
        let quads = vorrq_u8(vshlq_n_u8::<4>(p_evens), p_odds);
        let word = vgetq_lane_u32::<0>(vreinterpretq_u32_u8(quads));
        // SAFETY: `out_i + 4 <= dst.len()`.
        unsafe {
            std::ptr::write_unaligned(
                dst.as_mut_ptr().add(out_i).cast::<[u8; 4]>(),
                word.to_le_bytes(),
            );
        }
        i += 16;
        out_i += 4;
    }

    if i < n {
        encode_2bit_uninit_scalar(&src[i..], &mut dst[out_i..]).map_err(|off| i + off)?;
    }
    Ok(())
}

/// Returns the read identifier `id` without a trailing `/1` or `/2` mate suffix, the rule that
/// matches the two reads of a pair (`samtools`, `umi_tools --ignore-read-pair-suffixes`, fgbio).
///
/// Only the suffix is removed; split a FASTQ header at its first space or tab first.
///
/// ```
/// use okazaki_core::seq::strip_mate_suffix;
///
/// assert_eq!(strip_mate_suffix(b"read7/1"), b"read7");
/// assert_eq!(strip_mate_suffix(b"read7/2"), b"read7");
/// assert_eq!(strip_mate_suffix(b"read7/3"), b"read7/3");
/// assert_eq!(strip_mate_suffix(b"read7"), b"read7");
/// ```
#[inline]
#[must_use]
pub fn strip_mate_suffix(id: &[u8]) -> &[u8] {
    match id {
        [rest @ .., b'/', b'1' | b'2'] => rest,
        _ => id,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reverse_complement_all_256_bytes_and_lengths() {
        let all: Vec<u8> = (0u8..=255).collect();
        let mut expected = vec![0u8; all.len()];
        for (i, &b) in all.iter().rev().enumerate() {
            expected[i] = COMPLEMENT_LUT[usize::from(b)];
        }
        assert_eq!(reverse_complement(&all), expected);

        let mut in_place = all;
        reverse_complement_in_place(&mut in_place);
        assert_eq!(in_place, expected);

        // Verify IUPAC pairs explicitly.
        assert_eq!(
            reverse_complement(b"ACGTRYKMSWBDHVNacgtrykmswbdhvnuU"),
            b"AanbdhvwskmryacgtNBDHVWSKMRYACGT"
        );

        // Check every length 0..=130 across mixed IUPAC + non-letter bytes.
        for len in 0..=130 {
            let input: Vec<u8> = (0..len).map(|i| ((i * 37 + 13) & 0xff) as u8).collect();
            let mut scalar = input.clone();
            reverse_complement_in_place_scalar(&mut scalar);

            let mut out = vec![b'X'; 7];
            reverse_complement_into(&input, &mut out);
            assert_eq!(out, scalar, "into mismatch at len={len}");

            let mut ip = input.clone();
            reverse_complement_in_place(&mut ip);
            assert_eq!(ip, scalar, "in_place mismatch at len={len}");

            // Pure ACGTN (exercises SSE2 fast path too).
            let dna: Vec<u8> = (0..len).map(|i| b"ACGTNacgtn"[i % 10]).collect();
            let mut dna_scalar = dna.clone();
            reverse_complement_in_place_scalar(&mut dna_scalar);
            assert_eq!(reverse_complement(&dna), dna_scalar, "dna len={len}");
            let mut dna_ip = dna.clone();
            reverse_complement_in_place(&mut dna_ip);
            assert_eq!(dna_ip, dna_scalar, "dna in_place len={len}");

            // Double reverse complement restores original (for DNA without U/u).
            reverse_complement_in_place(&mut dna_ip);
            assert_eq!(dna_ip, dna, "double rc len={len}");
        }
    }

    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    #[test]
    fn x86_backends_match_scalar_directly() {
        let all: Vec<u8> = (0u8..=255).collect();
        let mut scalar_rc = all.clone();
        reverse_complement_in_place_scalar(&mut scalar_rc);
        let scalar_counts = count_bases_scalar(&all);

        if std::arch::is_x86_feature_detected!("sse2") {
            let mut dst = vec![MaybeUninit::uninit(); all.len()];
            // SAFETY: SSE2 detected.
            unsafe { reverse_complement_uninit_sse2(&all, &mut dst) };
            let got: Vec<u8> = dst
                .into_iter()
                .map(|m| {
                    // SAFETY: `reverse_complement_uninit_sse2` initialized all elements of `dst`.
                    unsafe { m.assume_init() }
                })
                .collect();
            assert_eq!(got, scalar_rc);

            let mut ip = all.clone();
            // SAFETY: SSE2 detected.
            unsafe { reverse_complement_in_place_sse2(&mut ip) };
            assert_eq!(ip, scalar_rc);

            // Outer 16-byte windows containing non-ACGTN IUPAC bytes followed by inner ACGTN
            // iterations exercise the scalar fallback path and subsequent SIMD iterations.
            let mut mixed = b"ACGTacgtNn"
                .iter()
                .copied()
                .cycle()
                .take(160)
                .collect::<Vec<_>>();
            mixed[3] = b'R';
            mixed[155] = b'y';
            mixed[12] = b'K';
            let mut mixed_scalar = mixed.clone();
            reverse_complement_in_place_scalar(&mut mixed_scalar);
            let mut mixed_sse2 = mixed.clone();
            // SAFETY: SSE2 detected.
            unsafe { reverse_complement_in_place_sse2(&mut mixed_sse2) };
            assert_eq!(mixed_sse2, mixed_scalar);
            let mut mixed_dispatch = mixed;
            reverse_complement_in_place(&mut mixed_dispatch);
            assert_eq!(mixed_dispatch, mixed_scalar);

            // SAFETY: SSE2 detected.
            let c = unsafe { count_bases_sse2(&all) };
            assert_eq!(c, scalar_counts);
        }

        if std::arch::is_x86_feature_detected!("ssse3") {
            let mut dst = vec![MaybeUninit::uninit(); all.len()];
            // SAFETY: SSSE3 detected.
            unsafe { reverse_complement_uninit_ssse3(&all, &mut dst) };
            let got: Vec<u8> = dst
                .into_iter()
                .map(|m| {
                    // SAFETY: `reverse_complement_uninit_ssse3` initialized all elements of `dst`.
                    unsafe { m.assume_init() }
                })
                .collect();
            assert_eq!(got, scalar_rc);

            let mut ip = all;
            // SAFETY: SSSE3 detected.
            unsafe { reverse_complement_in_place_ssse3(&mut ip) };
            assert_eq!(ip, scalar_rc);
        }
    }

    #[test]
    fn count_bases_all_bytes_and_long_runs() {
        let all: Vec<u8> = (0u8..=255).collect();
        let counts = count_bases(&all);
        assert_eq!(
            counts,
            BaseCounts {
                a: 2,
                c: 2,
                g: 2,
                t: 2,
                n: 2,
                other: 246,
            }
        );
        assert_eq!(counts.total(), 256);
        assert_eq!(counts.gc(), 4);

        for len in 0..=130 {
            let seq: Vec<u8> = (0..len).map(|i| ((i * 29 + 5) & 0xff) as u8).collect();
            assert_eq!(count_bases(&seq), count_bases_scalar(&seq), "len={len}");
        }

        // Span multiple 255-vector accumulation windows.
        let long: Vec<u8> = b"AaCcGgTtNnUuXx!"
            .iter()
            .copied()
            .cycle()
            .take(256 * 40 + 19)
            .collect();
        assert_eq!(count_bases(&long), count_bases_scalar(&long));
    }

    #[test]
    fn two_bit_encode_decode_round_trip_and_errors() {
        const ALPHABET: &[u8] = b"ACGTUacgtu";
        // Under Miri, the lengths around the 16- and 32-byte kernel boundaries only.
        let lens: Vec<usize> = if cfg!(miri) {
            vec![0, 1, 3, 4, 15, 16, 17, 31, 32, 33, 63, 64, 65, 130]
        } else {
            (0..=130).collect()
        };
        for len in lens {
            let seq: Vec<u8> = (0..len)
                .map(|i| ALPHABET[(i * 7 + 3) % ALPHABET.len()])
                .collect();
            let expected_upper: Vec<u8> = seq
                .iter()
                .map(|&b| match b.to_ascii_uppercase() {
                    b'U' => b'T',
                    other => other,
                })
                .collect();

            let mut packed = vec![0xff; 5];
            assert_eq!(encode_2bit_into(&seq, &mut packed), Ok(len));
            assert_eq!(packed.len(), len.div_ceil(4));

            let mut decoded = vec![b'Z'; 3];
            decode_2bit_into(&packed, len, &mut decoded);
            assert_eq!(decoded, expected_upper, "len={len}");

            // Inject an invalid byte at start, middle, end, and SIMD boundaries.
            for bad in [b'N', b'n', b'R', b' ', 0u8, 255u8] {
                for pos in [0, 1, 3, 4, 15, 16, 31, 32, len / 2, len.saturating_sub(1)] {
                    if pos >= len {
                        continue;
                    }
                    let mut invalid = seq.clone();
                    invalid[pos] = bad;
                    assert_eq!(
                        encode_2bit_into(&invalid, &mut packed),
                        Err(pos),
                        "len={len} pos={pos} bad={bad}"
                    );
                }
            }
        }
    }

    #[test]
    fn encode_2bit_kmer_edge_cases() {
        assert_eq!(encode_2bit_kmer(b""), Ok(0));
        assert_eq!(encode_2bit_kmer(b"A"), Ok(0));
        assert_eq!(encode_2bit_kmer(b"C"), Ok(1));
        assert_eq!(encode_2bit_kmer(b"G"), Ok(2));
        assert_eq!(encode_2bit_kmer(b"T"), Ok(3));
        assert_eq!(encode_2bit_kmer(b"u"), Ok(3));
        assert_eq!(encode_2bit_kmer(b"acgt"), Ok(0b00_01_10_11));
        assert_eq!(encode_2bit_kmer(&[b'T'; 32]), Ok(u64::MAX));
        assert_eq!(encode_2bit_kmer(&[b'A'; 32]), Ok(0));
        assert_eq!(encode_2bit_kmer(&[b'A'; 33]), Err(32));
        assert_eq!(encode_2bit_kmer(b"ACGX"), Err(3));
        assert_eq!(encode_2bit_kmer(b"NACGT"), Err(0));
    }
}
