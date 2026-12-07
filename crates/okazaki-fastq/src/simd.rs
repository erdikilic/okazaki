//! Runtime-dispatched SIMD kernels for FASTQ quality validation/conversion and ASCII GC counting.
//!
//! Each public kernel selects an implementation at runtime: AVX2 (32 bytes per iteration) or SSE2
//! (16 bytes per iteration) on x86/x86_64, NEON (16 bytes per iteration) on AArch64, and a
//! portable scalar loop otherwise. All implementations produce identical results; the `_scalar`
//! functions are the reference versions.

use std::mem::MaybeUninit;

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
            // reads within `qual`.
            return unsafe { validate_phred33_avx2(qual) };
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 support was detected at runtime above; the kernel only
            // reads within `qual`.
            return unsafe { validate_phred33_sse2(qual) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; the kernel only
            // reads within `qual`.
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
    // SAFETY: `MaybeUninit<u8>` has the same layout as `u8`, and `phred33_to_raw_validate_uninit`
    // only writes initialized `u8` values into `dst`.
    let uninit = unsafe {
        std::slice::from_raw_parts_mut(dst.as_mut_ptr().cast::<MaybeUninit<u8>>(), dst.len())
    };
    phred33_to_raw_validate_uninit(src, uninit)
}

/// Validates Phred+33 bytes in `src` (`33..=126`) and writes raw Phred scores (`0..=93`) into
/// uninitialized output buffer `dst` in a single pass.
///
/// On `Ok(())`, every element of `dst` has been initialized.
///
/// # Errors
///
/// Returns `Err(index)` with the 0-based offset of the first byte outside `33..=126`. Which
/// elements of `dst` have been initialized is unspecified in that case.
///
/// # Panics
///
/// Panics if `dst.len() != src.len()`.
#[inline]
pub fn phred33_to_raw_validate_uninit(
    src: &[u8],
    dst: &mut [MaybeUninit<u8>],
) -> Result<(), usize> {
    assert_eq!(src.len(), dst.len(), "src and dst length mismatch");
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was detected at runtime above; the kernel only
            // reads within `src` and writes within `dst`.
            return unsafe { phred33_to_raw_validate_uninit_avx2(src, dst) };
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 support was detected at runtime above; the kernel only
            // reads within `src` and writes within `dst`.
            return unsafe { phred33_to_raw_validate_uninit_sse2(src, dst) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; the kernel only
            // reads within `src` and writes within `dst`.
            return unsafe { phred33_to_raw_validate_uninit_neon(src, dst) };
        }
    }
    phred33_to_raw_validate_uninit_scalar(src, dst)
}

/// Converts raw Phred quality scores in `src` to Phred+33 ASCII in `dst`, clamping values
/// above 93 to 93 (`~`, ASCII 126).
///
/// # Panics
///
/// Panics if `dst.len() != src.len()`.
#[inline]
pub fn raw_to_phred33_clamped(src: &[u8], dst: &mut [u8]) {
    // SAFETY: `MaybeUninit<u8>` has the same layout as `u8`, and `raw_to_phred33_clamped_uninit`
    // only writes initialized `u8` values into `dst`.
    let uninit = unsafe {
        std::slice::from_raw_parts_mut(dst.as_mut_ptr().cast::<MaybeUninit<u8>>(), dst.len())
    };
    raw_to_phred33_clamped_uninit(src, uninit);
}

/// Converts raw Phred quality scores in `src` to Phred+33 ASCII in uninitialized output buffer
/// `dst`, clamping values above 93 to 93 (`~`, ASCII 126).
///
/// On return, every element of `dst` has been initialized.
///
/// # Panics
///
/// Panics if `dst.len() != src.len()`.
#[inline]
pub fn raw_to_phred33_clamped_uninit(src: &[u8], dst: &mut [MaybeUninit<u8>]) {
    assert_eq!(src.len(), dst.len(), "src and dst length mismatch");
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was detected at runtime above; the kernel only
            // reads within `src` and writes within `dst`.
            unsafe { raw_to_phred33_clamped_uninit_avx2(src, dst) };
            return;
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 support was detected at runtime above; the kernel only
            // reads within `src` and writes within `dst`.
            unsafe { raw_to_phred33_clamped_uninit_sse2(src, dst) };
            return;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; the kernel only
            // reads within `src` and writes within `dst`.
            unsafe { raw_to_phred33_clamped_uninit_neon(src, dst) };
            return;
        }
    }
    raw_to_phred33_clamped_uninit_scalar(src, dst);
}

/// Counts `G`, `C`, `g`, `c` bases in an ASCII nucleotide sequence.
#[inline]
pub fn count_gc_ascii(seq: &[u8]) -> usize {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was detected at runtime above; the kernel only
            // reads within `seq`.
            return unsafe { count_gc_ascii_avx2(seq) };
        }
        if std::arch::is_x86_feature_detected!("sse2") {
            // SAFETY: SSE2 support was detected at runtime above; the kernel only
            // reads within `seq`.
            return unsafe { count_gc_ascii_sse2(seq) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON support was detected at runtime above; the kernel only
            // reads within `seq`.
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

/// Cold error path locating the first invalid Phred+33 byte after SIMD detects an error.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cold]
fn find_invalid_phred33(qual: &[u8]) -> Result<(), usize> {
    validate_phred33_scalar(qual)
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

#[inline]
fn phred33_to_raw_validate_uninit_scalar(
    src: &[u8],
    dst: &mut [MaybeUninit<u8>],
) -> Result<(), usize> {
    for (i, (&b, out)) in src.iter().zip(dst.iter_mut()).enumerate() {
        let q = b.wrapping_sub(33);
        if q > MAX_PHRED33 {
            return Err(i);
        }
        out.write(q);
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

#[inline]
fn raw_to_phred33_clamped_uninit_scalar(src: &[u8], dst: &mut [MaybeUninit<u8>]) {
    for (&q, out) in src.iter().zip(dst.iter_mut()) {
        out.write(q.min(MAX_PHRED33) + 33);
    }
}

/// Scalar reference implementation of [`count_gc_ascii`].
#[inline]
pub fn count_gc_ascii_scalar(seq: &[u8]) -> usize {
    let mut gc = 0usize;
    for &b in seq {
        // Masking off bits 2 (`0x04`) and 5 (`0x20`) maps `C`, `G`, `c`, `g` — and no other byte
        // value in `0..=255` — to `b'C'`.
        gc += usize::from((b & 0xdb) == b'C');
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

    let n = qual.len();
    if n < 32 {
        return validate_phred33_scalar(qual);
    }

    let v33 = _mm256_set1_epi8(33);
    let v93 = _mm256_set1_epi8(MAX_PHRED33 as i8);
    let mut bad = _mm256_setzero_si256();
    let mut i = 0usize;

    while i + 32 <= n {
        // SAFETY: `i + 32 <= qual.len()`, so 32 bytes from `qual[i..]` are readable.
        let v = unsafe { _mm256_loadu_si256(qual.as_ptr().add(i) as *const __m256i) };
        let q = _mm256_sub_epi8(v, v33);
        bad = _mm256_or_si256(bad, _mm256_subs_epu8(q, v93));
        i += 32;
    }
    if i < n {
        // SAFETY: `n >= 32`, so 32 bytes starting at `n - 32` lie within `qual`.
        let v = unsafe { _mm256_loadu_si256(qual.as_ptr().add(n - 32) as *const __m256i) };
        let q = _mm256_sub_epi8(v, v33);
        bad = _mm256_or_si256(bad, _mm256_subs_epu8(q, v93));
    }
    if _mm256_testz_si256(bad, bad) == 0 {
        return find_invalid_phred33(qual);
    }
    Ok(())
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn validate_phred33_sse2(qual: &[u8]) -> Result<(), usize> {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = qual.len();
    if n < 16 {
        return validate_phred33_scalar(qual);
    }

    let v33 = _mm_set1_epi8(33);
    let v93 = _mm_set1_epi8(MAX_PHRED33 as i8);
    let zero = _mm_setzero_si128();
    let mut bad = zero;
    let mut i = 0usize;

    while i + 16 <= n {
        // SAFETY: `i + 16 <= qual.len()`, so 16 bytes from `qual[i..]` are readable.
        let v = unsafe { _mm_loadu_si128(qual.as_ptr().add(i) as *const __m128i) };
        let q = _mm_sub_epi8(v, v33);
        bad = _mm_or_si128(bad, _mm_subs_epu8(q, v93));
        i += 16;
    }
    if i < n {
        // SAFETY: `n >= 16`, so 16 bytes starting at `n - 16` lie within `qual`.
        let v = unsafe { _mm_loadu_si128(qual.as_ptr().add(n - 16) as *const __m128i) };
        let q = _mm_sub_epi8(v, v33);
        bad = _mm_or_si128(bad, _mm_subs_epu8(q, v93));
    }
    if _mm_movemask_epi8(_mm_cmpeq_epi8(bad, zero)) != 0xffff {
        return find_invalid_phred33(qual);
    }
    Ok(())
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn phred33_to_raw_validate_uninit_avx2(
    src: &[u8],
    dst: &mut [MaybeUninit<u8>],
) -> Result<(), usize> {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = src.len();
    if n < 32 {
        return phred33_to_raw_validate_uninit_scalar(src, dst);
    }

    let v33 = _mm256_set1_epi8(33);
    let v93 = _mm256_set1_epi8(MAX_PHRED33 as i8);
    let mut bad = _mm256_setzero_si256();
    let mut i = 0usize;

    while i + 32 <= n {
        // SAFETY: `i + 32 <= src.len()`, so 32 bytes from `src[i..]` are readable.
        let v = unsafe { _mm256_loadu_si256(src.as_ptr().add(i) as *const __m256i) };
        let q = _mm256_sub_epi8(v, v33);
        bad = _mm256_or_si256(bad, _mm256_subs_epu8(q, v93));
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 32 <= n`.
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().add(i) as *mut __m256i, q) };
        i += 32;
    }
    if i < n {
        let tail = n - 32;
        // SAFETY: `n >= 32`, so 32 bytes starting at `tail` lie within both `src` and `dst`.
        let v = unsafe { _mm256_loadu_si256(src.as_ptr().add(tail) as *const __m256i) };
        let q = _mm256_sub_epi8(v, v33);
        bad = _mm256_or_si256(bad, _mm256_subs_epu8(q, v93));
        // SAFETY: caller verified `dst.len() == src.len()` and `tail + 32 == n`.
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().add(tail) as *mut __m256i, q) };
    }
    if _mm256_testz_si256(bad, bad) == 0 {
        return find_invalid_phred33(src);
    }
    Ok(())
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn phred33_to_raw_validate_uninit_sse2(
    src: &[u8],
    dst: &mut [MaybeUninit<u8>],
) -> Result<(), usize> {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = src.len();
    if n < 16 {
        return phred33_to_raw_validate_uninit_scalar(src, dst);
    }

    let v33 = _mm_set1_epi8(33);
    let v93 = _mm_set1_epi8(MAX_PHRED33 as i8);
    let zero = _mm_setzero_si128();
    let mut bad = zero;
    let mut i = 0usize;

    while i + 16 <= n {
        // SAFETY: `i + 16 <= src.len()`, so 16 bytes from `src[i..]` are readable.
        let v = unsafe { _mm_loadu_si128(src.as_ptr().add(i) as *const __m128i) };
        let q = _mm_sub_epi8(v, v33);
        bad = _mm_or_si128(bad, _mm_subs_epu8(q, v93));
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 16 <= n`.
        unsafe { _mm_storeu_si128(dst.as_mut_ptr().add(i) as *mut __m128i, q) };
        i += 16;
    }
    if i < n {
        let tail = n - 16;
        // SAFETY: `n >= 16`, so 16 bytes starting at `tail` lie within both `src` and `dst`.
        let v = unsafe { _mm_loadu_si128(src.as_ptr().add(tail) as *const __m128i) };
        let q = _mm_sub_epi8(v, v33);
        bad = _mm_or_si128(bad, _mm_subs_epu8(q, v93));
        // SAFETY: caller verified `dst.len() == src.len()` and `tail + 16 == n`.
        unsafe { _mm_storeu_si128(dst.as_mut_ptr().add(tail) as *mut __m128i, q) };
    }
    if _mm_movemask_epi8(_mm_cmpeq_epi8(bad, zero)) != 0xffff {
        return find_invalid_phred33(src);
    }
    Ok(())
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn raw_to_phred33_clamped_uninit_avx2(src: &[u8], dst: &mut [MaybeUninit<u8>]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = src.len();
    if n < 32 {
        raw_to_phred33_clamped_uninit_scalar(src, dst);
        return;
    }

    let v33 = _mm256_set1_epi8(33);
    let v93 = _mm256_set1_epi8(MAX_PHRED33 as i8);
    let mut i = 0usize;

    while i + 32 <= n {
        // SAFETY: `i + 32 <= src.len()`, so 32 bytes from `src[i..]` are readable.
        let v = unsafe { _mm256_loadu_si256(src.as_ptr().add(i) as *const __m256i) };
        let clamped = _mm256_min_epu8(v, v93);
        let ascii = _mm256_add_epi8(clamped, v33);
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 32 <= n`.
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().add(i) as *mut __m256i, ascii) };
        i += 32;
    }
    if i < n {
        let tail = n - 32;
        // SAFETY: `n >= 32`, so 32 bytes starting at `tail` lie within both `src` and `dst`.
        let v = unsafe { _mm256_loadu_si256(src.as_ptr().add(tail) as *const __m256i) };
        let clamped = _mm256_min_epu8(v, v93);
        let ascii = _mm256_add_epi8(clamped, v33);
        // SAFETY: caller verified `dst.len() == src.len()` and `tail + 32 == n`.
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().add(tail) as *mut __m256i, ascii) };
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn raw_to_phred33_clamped_uninit_sse2(src: &[u8], dst: &mut [MaybeUninit<u8>]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = src.len();
    if n < 16 {
        raw_to_phred33_clamped_uninit_scalar(src, dst);
        return;
    }

    let v33 = _mm_set1_epi8(33);
    let v93 = _mm_set1_epi8(MAX_PHRED33 as i8);
    let mut i = 0usize;

    while i + 16 <= n {
        // SAFETY: `i + 16 <= src.len()`, so 16 bytes from `src[i..]` are readable.
        let v = unsafe { _mm_loadu_si128(src.as_ptr().add(i) as *const __m128i) };
        let clamped = _mm_min_epu8(v, v93);
        let ascii = _mm_add_epi8(clamped, v33);
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 16 <= n`.
        unsafe { _mm_storeu_si128(dst.as_mut_ptr().add(i) as *mut __m128i, ascii) };
        i += 16;
    }
    if i < n {
        let tail = n - 16;
        // SAFETY: `n >= 16`, so 16 bytes starting at `tail` lie within both `src` and `dst`.
        let v = unsafe { _mm_loadu_si128(src.as_ptr().add(tail) as *const __m128i) };
        let clamped = _mm_min_epu8(v, v93);
        let ascii = _mm_add_epi8(clamped, v33);
        // SAFETY: caller verified `dst.len() == src.len()` and `tail + 16 == n`.
        unsafe { _mm_storeu_si128(dst.as_mut_ptr().add(tail) as *mut __m128i, ascii) };
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn count_gc_ascii_avx2(seq: &[u8]) -> usize {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v_db = _mm256_set1_epi8(0xdbu8 as i8);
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
            let is_gc = _mm256_cmpeq_epi8(_mm256_and_si256(v, v_db), v_c);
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

    let v_db = _mm_set1_epi8(0xdbu8 as i8);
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
            let is_gc = _mm_cmpeq_epi8(_mm_and_si128(v, v_db), v_c);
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

    let n = qual.len();
    if n < 16 {
        return validate_phred33_scalar(qual);
    }

    let v33 = vdupq_n_u8(33);
    let mut max_q = vdupq_n_u8(0);
    let mut i = 0usize;

    while i + 16 <= n {
        // SAFETY: `i + 16 <= qual.len()`, so 16 bytes from `qual[i..]` are readable.
        let v = unsafe { vld1q_u8(qual.as_ptr().add(i)) };
        let q = vsubq_u8(v, v33);
        max_q = vmaxq_u8(max_q, q);
        i += 16;
    }
    if i < n {
        // SAFETY: `n >= 16`, so 16 bytes starting at `n - 16` lie within `qual`.
        let v = unsafe { vld1q_u8(qual.as_ptr().add(n - 16)) };
        let q = vsubq_u8(v, v33);
        max_q = vmaxq_u8(max_q, q);
    }
    if vmaxvq_u8(max_q) > MAX_PHRED33 {
        return find_invalid_phred33(qual);
    }
    Ok(())
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn phred33_to_raw_validate_uninit_neon(
    src: &[u8],
    dst: &mut [MaybeUninit<u8>],
) -> Result<(), usize> {
    use std::arch::aarch64::*;

    let n = src.len();
    if n < 16 {
        return phred33_to_raw_validate_uninit_scalar(src, dst);
    }

    let v33 = vdupq_n_u8(33);
    let mut max_q = vdupq_n_u8(0);
    let mut i = 0usize;

    while i + 16 <= n {
        // SAFETY: `i + 16 <= src.len()`, so 16 bytes from `src[i..]` are readable.
        let v = unsafe { vld1q_u8(src.as_ptr().add(i)) };
        let q = vsubq_u8(v, v33);
        max_q = vmaxq_u8(max_q, q);
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 16 <= n`.
        unsafe { vst1q_u8(dst.as_mut_ptr().add(i).cast::<u8>(), q) };
        i += 16;
    }
    if i < n {
        let tail = n - 16;
        // SAFETY: `n >= 16`, so 16 bytes starting at `tail` lie within both `src` and `dst`.
        let v = unsafe { vld1q_u8(src.as_ptr().add(tail)) };
        let q = vsubq_u8(v, v33);
        max_q = vmaxq_u8(max_q, q);
        // SAFETY: caller verified `dst.len() == src.len()` and `tail + 16 == n`.
        unsafe { vst1q_u8(dst.as_mut_ptr().add(tail).cast::<u8>(), q) };
    }
    if vmaxvq_u8(max_q) > MAX_PHRED33 {
        return find_invalid_phred33(src);
    }
    Ok(())
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn raw_to_phred33_clamped_uninit_neon(src: &[u8], dst: &mut [MaybeUninit<u8>]) {
    use std::arch::aarch64::*;

    let n = src.len();
    if n < 16 {
        raw_to_phred33_clamped_uninit_scalar(src, dst);
        return;
    }

    let v33 = vdupq_n_u8(33);
    let v93 = vdupq_n_u8(MAX_PHRED33);
    let mut i = 0usize;

    while i + 16 <= n {
        // SAFETY: `i + 16 <= src.len()`, so 16 bytes from `src[i..]` are readable.
        let v = unsafe { vld1q_u8(src.as_ptr().add(i)) };
        let clamped = vminq_u8(v, v93);
        let ascii = vaddq_u8(clamped, v33);
        // SAFETY: caller verified `dst.len() == src.len()` and `i + 16 <= n`.
        unsafe { vst1q_u8(dst.as_mut_ptr().add(i).cast::<u8>(), ascii) };
        i += 16;
    }
    if i < n {
        let tail = n - 16;
        // SAFETY: `n >= 16`, so 16 bytes starting at `tail` lie within both `src` and `dst`.
        let v = unsafe { vld1q_u8(src.as_ptr().add(tail)) };
        let clamped = vminq_u8(v, v93);
        let ascii = vaddq_u8(clamped, v33);
        // SAFETY: caller verified `dst.len() == src.len()` and `tail + 16 == n`.
        unsafe { vst1q_u8(dst.as_mut_ptr().add(tail).cast::<u8>(), ascii) };
    }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn count_gc_ascii_neon(seq: &[u8]) -> usize {
    use std::arch::aarch64::*;

    let v_db = vdupq_n_u8(0xdb);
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
            let is_gc = vceqq_u8(vandq_u8(v, v_db), v_c);
            acc = vaddq_u8(acc, vandq_u8(is_gc, v_one));
            i += 16;
        }
        total += vaddlvq_u8(acc) as usize;
    }

    total + count_gc_ascii_scalar(&seq[i..])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gc_bit_mask_matches_exact_set_across_all_bytes() {
        let all: Vec<u8> = (0u8..=255).collect();
        for &b in &all {
            let expected = matches!(b, b'C' | b'G' | b'c' | b'g');
            assert_eq!((b & 0xdb) == b'C', expected, "byte 0x{b:02x}");
            assert_eq!(
                count_gc_ascii(&[b]),
                usize::from(expected),
                "byte 0x{b:02x}"
            );
        }
        assert_eq!(count_gc_ascii(&all), 4);
        assert_eq!(count_gc_ascii_scalar(&all), 4);
        // Span multiple 255-vector accumulation windows.
        let repeated: Vec<u8> = all.iter().copied().cycle().take(256 * 40 + 19).collect();
        assert_eq!(count_gc_ascii(&repeated), count_gc_ascii_scalar(&repeated));
    }

    #[test]
    fn phred33_kernels_match_scalar_across_lengths_and_error_positions() {
        for len in [0, 1, 15, 16, 17, 31, 32, 33, 47, 63, 64, 65, 150, 300] {
            let valid: Vec<u8> = (0..len).map(|i| 33 + (i % 94) as u8).collect();
            assert_eq!(validate_phred33(&valid), Ok(()));

            let mut dst = vec![0u8; len];
            let mut dst_scalar = vec![0u8; len];
            assert_eq!(phred33_to_raw_validate(&valid, &mut dst), Ok(()));
            assert_eq!(
                phred33_to_raw_validate_scalar(&valid, &mut dst_scalar),
                Ok(())
            );
            assert_eq!(dst, dst_scalar);

            let raw: Vec<u8> = (0..len).map(|i| (i * 7) as u8).collect();
            let mut ascii = vec![0u8; len];
            let mut ascii_scalar = vec![0u8; len];
            raw_to_phred33_clamped(&raw, &mut ascii);
            raw_to_phred33_clamped_scalar(&raw, &mut ascii_scalar);
            assert_eq!(ascii, ascii_scalar);

            for bad_byte in [0u8, 32, 127, 255] {
                for pos in [0, len / 2, len.saturating_sub(1)] {
                    if pos >= len {
                        continue;
                    }
                    let mut invalid = valid.clone();
                    invalid[pos] = bad_byte;
                    assert_eq!(validate_phred33(&invalid), Err(pos));
                    assert_eq!(phred33_to_raw_validate(&invalid, &mut dst), Err(pos));
                }
            }
        }
    }
}
