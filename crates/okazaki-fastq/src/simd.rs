//! Runtime-dispatched SIMD kernels for FASTQ quality validation/conversion and ASCII GC counting.
//!
//! Each public kernel selects an implementation at runtime: AVX2 (32 bytes per iteration) or SSE2
//! (16 bytes per iteration) on x86/x86_64, NEON (16 bytes per iteration) on AArch64, and a
//! portable scalar loop otherwise. All implementations produce identical results; the `_scalar`
//! functions are the reference versions.

/// Highest raw Phred quality score representable in Phred+33 (`~`, ASCII 126 = 93 + 33).
pub const MAX_PHRED33: u8 = 93;

/// Validates that every byte in `qual` is a valid Phred+33 ASCII character (`33..=126`).
///
/// # Errors
///
/// Returns `Err(index)` with the 0-based byte offset of the first invalid quality byte.
#[inline]
pub fn validate_phred33(qual: &[u8]) -> Result<(), usize> {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            return unsafe { validate_phred33_avx2(qual) };
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            return unsafe { validate_phred33_sse2(qual) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            return unsafe { validate_phred33_neon(qual) };
        }
    }
    validate_phred33_scalar(qual)
}

/// Validates Phred+33 bytes in `src` (`33..=126`) and converts them to raw Phred scores (`0..=93`)
/// in `dst` in a single pass.
///
/// # Errors
///
/// Returns `Err(index)` with the 0-based offset of the first byte outside `33..=126`. The
/// contents of `dst` are unspecified in that case.
///
/// # Panics
///
/// Panics if `dst.len() != src.len()`.
#[inline]
pub fn phred33_to_raw_validate(src: &[u8], dst: &mut [u8]) -> Result<(), usize> {
    assert_eq!(src.len(), dst.len(), "src and dst length mismatch");
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            return unsafe { phred33_to_raw_validate_avx2(src, dst) };
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            return unsafe { phred33_to_raw_validate_sse2(src, dst) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            return unsafe { phred33_to_raw_validate_neon(src, dst) };
        }
    }
    phred33_to_raw_validate_scalar(src, dst)
}

/// Converts raw Phred quality scores in `src` to Phred+33 ASCII in `dst`, clamping values
/// above 93 to 93 (`~`, ASCII 126).
///
/// # Panics
///
/// Panics if `dst.len() != src.len()`.
#[inline]
pub fn raw_to_phred33_clamped(src: &[u8], dst: &mut [u8]) {
    assert_eq!(src.len(), dst.len(), "src and dst length mismatch");
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            unsafe { raw_to_phred33_clamped_avx2(src, dst) };
            return;
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            unsafe { raw_to_phred33_clamped_sse2(src, dst) };
            return;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            unsafe { raw_to_phred33_clamped_neon(src, dst) };
            return;
        }
    }
    raw_to_phred33_clamped_scalar(src, dst);
}

/// Counts `G`, `C`, `g`, `c` bases in an ASCII nucleotide sequence.
#[inline]
pub fn count_gc_ascii(seq: &[u8]) -> usize {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            return unsafe { count_gc_ascii_avx2(seq) };
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            return unsafe { count_gc_ascii_sse2(seq) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; the kernel only
            // reads and writes within the given slices.
            return unsafe { count_gc_ascii_neon(seq) };
        }
    }
    count_gc_ascii_scalar(seq)
}

// ============================================================================
// Scalar reference implementations
// ============================================================================

/// Scalar reference implementation of [`validate_phred33`].
///
/// # Errors
///
/// Returns `Err(index)` with the 0-based byte offset of the first byte outside `33..=126`.
#[inline]
pub fn validate_phred33_scalar(qual: &[u8]) -> Result<(), usize> {
    for (i, &b) in qual.iter().enumerate() {
        if b.wrapping_sub(33) > MAX_PHRED33 {
            return Err(i);
        }
    }
    Ok(())
}

/// Scalar reference implementation of [`phred33_to_raw_validate`].
///
/// Converts the bytes of `src` into `dst` up to the shorter of the two lengths; unlike
/// [`phred33_to_raw_validate`], it does not panic on a length mismatch.
///
/// # Errors
///
/// Returns `Err(index)` with the 0-based offset of the first byte outside `33..=126`; bytes
/// before that offset have already been written to `dst`.
#[inline]
pub fn phred33_to_raw_validate_scalar(src: &[u8], dst: &mut [u8]) -> Result<(), usize> {
    for (i, (&b, out)) in src.iter().zip(dst.iter_mut()).enumerate() {
        let q = b.wrapping_sub(33);
        if q > MAX_PHRED33 {
            return Err(i);
        }
        *out = q;
    }
    Ok(())
}

/// Scalar reference implementation of [`raw_to_phred33_clamped`].
///
/// Converts up to the shorter of the two lengths; unlike [`raw_to_phred33_clamped`], it does not
/// panic on a length mismatch.
#[inline]
pub fn raw_to_phred33_clamped_scalar(src: &[u8], dst: &mut [u8]) {
    for (&q, out) in src.iter().zip(dst.iter_mut()) {
        *out = q.min(MAX_PHRED33) + 33;
    }
}

/// Scalar reference implementation of [`count_gc_ascii`].
#[inline]
pub fn count_gc_ascii_scalar(seq: &[u8]) -> usize {
    let mut gc = 0usize;
    for &b in seq {
        let u = b & 0xdf;
        gc += usize::from(u == b'G' || u == b'C');
    }
    gc
}

// ============================================================================
// x86 / x86_64 AVX2 & SSE2 implementations
// ============================================================================

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn validate_phred33_avx2(qual: &[u8]) -> Result<(), usize> {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v33 = _mm256_set1_epi8(33);
    let v93 = _mm256_set1_epi8(MAX_PHRED33 as i8);
    let mut i = 0usize;
    let n = qual.len();

    while i + 32 <= n {
        // SAFETY: `i + 32 <= qual.len()`, so 32 bytes from `qual[i..]` are readable.
        let v = unsafe { _mm256_loadu_si256(qual.as_ptr().add(i) as *const __m256i) };
        let q = _mm256_sub_epi8(v, v33);
        let clamped = _mm256_min_epu8(q, v93);
        let ok = _mm256_cmpeq_epi8(q, clamped);
        let mask = _mm256_movemask_epi8(ok) as u32;
        if mask != u32::MAX {
            return Err(i + (!mask).trailing_zeros() as usize);
        }
        i += 32;
    }
    validate_phred33_scalar(&qual[i..]).map_err(|off| i + off)
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn validate_phred33_sse2(qual: &[u8]) -> Result<(), usize> {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v33 = _mm_set1_epi8(33);
    let v93 = _mm_set1_epi8(MAX_PHRED33 as i8);
    let mut i = 0usize;
    let n = qual.len();

    while i + 16 <= n {
        // SAFETY: `i + 16 <= qual.len()`, so 16 bytes from `qual[i..]` are readable.
        let v = unsafe { _mm_loadu_si128(qual.as_ptr().add(i) as *const __m128i) };
        let q = _mm_sub_epi8(v, v33);
        let clamped = _mm_min_epu8(q, v93);
        let ok = _mm_cmpeq_epi8(q, clamped);
        let mask = _mm_movemask_epi8(ok) as u32;
        if mask != 0xffff {
            return Err(i + ((!mask) & 0xffff).trailing_zeros() as usize);
        }
        i += 16;
    }
    validate_phred33_scalar(&qual[i..]).map_err(|off| i + off)
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn phred33_to_raw_validate_avx2(src: &[u8], dst: &mut [u8]) -> Result<(), usize> {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v33 = _mm256_set1_epi8(33);
    let v93 = _mm256_set1_epi8(MAX_PHRED33 as i8);
    let mut i = 0usize;
    let n = src.len();

    while i + 32 <= n {
        // SAFETY: `i + 32 <= src.len()`, so 32 bytes from `src[i..]` are readable.
        let v = unsafe { _mm256_loadu_si256(src.as_ptr().add(i) as *const __m256i) };
        let q = _mm256_sub_epi8(v, v33);
        let clamped = _mm256_min_epu8(q, v93);
        let ok = _mm256_cmpeq_epi8(q, clamped);
        let mask = _mm256_movemask_epi8(ok) as u32;
        if mask != u32::MAX {
            return Err(i + (!mask).trailing_zeros() as usize);
        }
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 32 <= n`.
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().add(i) as *mut __m256i, q) };
        i += 32;
    }
    phred33_to_raw_validate_scalar(&src[i..], &mut dst[i..]).map_err(|off| i + off)
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn phred33_to_raw_validate_sse2(src: &[u8], dst: &mut [u8]) -> Result<(), usize> {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v33 = _mm_set1_epi8(33);
    let v93 = _mm_set1_epi8(MAX_PHRED33 as i8);
    let mut i = 0usize;
    let n = src.len();

    while i + 16 <= n {
        // SAFETY: `i + 16 <= src.len()`, so 16 bytes from `src[i..]` are readable.
        let v = unsafe { _mm_loadu_si128(src.as_ptr().add(i) as *const __m128i) };
        let q = _mm_sub_epi8(v, v33);
        let clamped = _mm_min_epu8(q, v93);
        let ok = _mm_cmpeq_epi8(q, clamped);
        let mask = _mm_movemask_epi8(ok) as u32;
        if mask != 0xffff {
            return Err(i + ((!mask) & 0xffff).trailing_zeros() as usize);
        }
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 16 <= n`.
        unsafe { _mm_storeu_si128(dst.as_mut_ptr().add(i) as *mut __m128i, q) };
        i += 16;
    }
    phred33_to_raw_validate_scalar(&src[i..], &mut dst[i..]).map_err(|off| i + off)
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn raw_to_phred33_clamped_avx2(src: &[u8], dst: &mut [u8]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v33 = _mm256_set1_epi8(33);
    let v93 = _mm256_set1_epi8(MAX_PHRED33 as i8);
    let mut i = 0usize;
    let n = src.len();

    while i + 32 <= n {
        // SAFETY: `i + 32 <= src.len()`, so 32 bytes from `src[i..]` are readable.
        let v = unsafe { _mm256_loadu_si256(src.as_ptr().add(i) as *const __m256i) };
        let clamped = _mm256_min_epu8(v, v93);
        let ascii = _mm256_add_epi8(clamped, v33);
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 32 <= n`.
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().add(i) as *mut __m256i, ascii) };
        i += 32;
    }
    raw_to_phred33_clamped_scalar(&src[i..], &mut dst[i..]);
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn raw_to_phred33_clamped_sse2(src: &[u8], dst: &mut [u8]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v33 = _mm_set1_epi8(33);
    let v93 = _mm_set1_epi8(MAX_PHRED33 as i8);
    let mut i = 0usize;
    let n = src.len();

    while i + 16 <= n {
        // SAFETY: `i + 16 <= src.len()`, so 16 bytes from `src[i..]` are readable.
        let v = unsafe { _mm_loadu_si128(src.as_ptr().add(i) as *const __m128i) };
        let clamped = _mm_min_epu8(v, v93);
        let ascii = _mm_add_epi8(clamped, v33);
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 16 <= n`.
        unsafe { _mm_storeu_si128(dst.as_mut_ptr().add(i) as *mut __m128i, ascii) };
        i += 16;
    }
    raw_to_phred33_clamped_scalar(&src[i..], &mut dst[i..]);
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn count_gc_ascii_avx2(seq: &[u8]) -> usize {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v_df = _mm256_set1_epi8(0xdfu8 as i8);
    let v_g = _mm256_set1_epi8(b'G' as i8);
    let v_c = _mm256_set1_epi8(b'C' as i8);
    let zero = _mm256_setzero_si256();

    let mut total = 0usize;
    let mut i = 0usize;
    let n = seq.len();

    while i + 32 <= n {
        let mut acc = zero;
        let end = (i + 255 * 32).min(n - (n % 32));
        while i + 32 <= end {
            // SAFETY: `i + 32 <= end <= seq.len()`, so 32 bytes from `seq[i..]` are readable.
            let v = unsafe { _mm256_loadu_si256(seq.as_ptr().add(i) as *const __m256i) };
            let upper = _mm256_and_si256(v, v_df);
            let is_gc =
                _mm256_or_si256(_mm256_cmpeq_epi8(upper, v_g), _mm256_cmpeq_epi8(upper, v_c));
            acc = _mm256_sub_epi8(acc, is_gc);
            i += 32;
        }
        let sad = _mm256_sad_epu8(acc, zero);
        let mut lanes = [0u64; 4];
        // SAFETY: `lanes` is 32 bytes (`[u64; 4]`), matching an unaligned 256-bit store.
        unsafe { _mm256_storeu_si256(lanes.as_mut_ptr() as *mut __m256i, sad) };
        total += (lanes[0] + lanes[1] + lanes[2] + lanes[3]) as usize;
    }

    total + count_gc_ascii_scalar(&seq[i..])
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn count_gc_ascii_sse2(seq: &[u8]) -> usize {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v_df = _mm_set1_epi8(0xdfu8 as i8);
    let v_g = _mm_set1_epi8(b'G' as i8);
    let v_c = _mm_set1_epi8(b'C' as i8);
    let zero = _mm_setzero_si128();

    let mut total = 0usize;
    let mut i = 0usize;
    let n = seq.len();

    while i + 16 <= n {
        let mut acc = zero;
        let end = (i + 255 * 16).min(n - (n % 16));
        while i + 16 <= end {
            // SAFETY: `i + 16 <= end <= seq.len()`, so 16 bytes from `seq[i..]` are readable.
            let v = unsafe { _mm_loadu_si128(seq.as_ptr().add(i) as *const __m128i) };
            let upper = _mm_and_si128(v, v_df);
            let is_gc = _mm_or_si128(_mm_cmpeq_epi8(upper, v_g), _mm_cmpeq_epi8(upper, v_c));
            acc = _mm_sub_epi8(acc, is_gc);
            i += 16;
        }
        let sad = _mm_sad_epu8(acc, zero);
        let mut lanes = [0u64; 2];
        // SAFETY: `lanes` is 16 bytes (`[u64; 2]`), matching an unaligned 128-bit store.
        unsafe { _mm_storeu_si128(lanes.as_mut_ptr() as *mut __m128i, sad) };
        total += (lanes[0] + lanes[1]) as usize;
    }

    total + count_gc_ascii_scalar(&seq[i..])
}

// ============================================================================
// AArch64 NEON implementations
// ============================================================================

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn validate_phred33_neon(qual: &[u8]) -> Result<(), usize> {
    use std::arch::aarch64::*;

    let v33 = vdupq_n_u8(33);
    let mut i = 0usize;
    let n = qual.len();

    while i + 16 <= n {
        // SAFETY: `i + 16 <= qual.len()`, so 16 bytes from `qual[i..]` are readable.
        let v = unsafe { vld1q_u8(qual.as_ptr().add(i)) };
        let q = vsubq_u8(v, v33);
        if vmaxvq_u8(q) > MAX_PHRED33 {
            return validate_phred33_scalar(&qual[i..]).map_err(|off| i + off);
        }
        i += 16;
    }
    validate_phred33_scalar(&qual[i..]).map_err(|off| i + off)
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn phred33_to_raw_validate_neon(src: &[u8], dst: &mut [u8]) -> Result<(), usize> {
    use std::arch::aarch64::*;

    let v33 = vdupq_n_u8(33);
    let mut i = 0usize;
    let n = src.len();

    while i + 16 <= n {
        // SAFETY: `i + 16 <= src.len()`, so 16 bytes from `src[i..]` are readable.
        let v = unsafe { vld1q_u8(src.as_ptr().add(i)) };
        let q = vsubq_u8(v, v33);
        if vmaxvq_u8(q) > MAX_PHRED33 {
            return phred33_to_raw_validate_scalar(&src[i..], &mut dst[i..]).map_err(|off| i + off);
        }
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 16 <= n`.
        unsafe { vst1q_u8(dst.as_mut_ptr().add(i), q) };
        i += 16;
    }
    phred33_to_raw_validate_scalar(&src[i..], &mut dst[i..]).map_err(|off| i + off)
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn raw_to_phred33_clamped_neon(src: &[u8], dst: &mut [u8]) {
    use std::arch::aarch64::*;

    let v33 = vdupq_n_u8(33);
    let v93 = vdupq_n_u8(MAX_PHRED33);
    let mut i = 0usize;
    let n = src.len();

    while i + 16 <= n {
        // SAFETY: `i + 16 <= src.len()`, so 16 bytes from `src[i..]` are readable.
        let v = unsafe { vld1q_u8(src.as_ptr().add(i)) };
        let clamped = vminq_u8(v, v93);
        let ascii = vaddq_u8(clamped, v33);
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 16 <= n`.
        unsafe { vst1q_u8(dst.as_mut_ptr().add(i), ascii) };
        i += 16;
    }
    raw_to_phred33_clamped_scalar(&src[i..], &mut dst[i..]);
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn count_gc_ascii_neon(seq: &[u8]) -> usize {
    use std::arch::aarch64::*;

    let v_df = vdupq_n_u8(0xdf);
    let v_g = vdupq_n_u8(b'G');
    let v_c = vdupq_n_u8(b'C');
    let v_one = vdupq_n_u8(1);

    let mut total = 0usize;
    let mut i = 0usize;
    let n = seq.len();

    while i + 16 <= n {
        let mut acc = vdupq_n_u8(0);
        let end = (i + 255 * 16).min(n - (n % 16));
        while i + 16 <= end {
            // SAFETY: `i + 16 <= end <= seq.len()`, so 16 bytes from `seq[i..]` are readable.
            let v = unsafe { vld1q_u8(seq.as_ptr().add(i)) };
            let upper = vandq_u8(v, v_df);
            let is_gc = vorrq_u8(vceqq_u8(upper, v_g), vceqq_u8(upper, v_c));
            acc = vaddq_u8(acc, vandq_u8(is_gc, v_one));
            i += 16;
        }
        total += vaddlvq_u8(acc) as usize;
    }

    total + count_gc_ascii_scalar(&seq[i..])
}
