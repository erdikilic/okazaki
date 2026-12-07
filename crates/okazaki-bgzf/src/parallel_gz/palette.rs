//! L2-tiled palette encoding and SIMD marker resolution for speculative `Resolve` chunks.
//!
//! Each tile covers up to [`PALETTE_TILE_SYMS`] (64 Ki) decoded symbols:
//! - ASCII literals `0x00..=0x7F` are stored directly as 1 byte (`0..=127`).
//! - Up to [`PALETTE_MAX_MARKERS`] (127) distinct active window markers in the tile are mapped to
//!   bytes `0x80..=0xFE` through a compact `[u16; 127]` palette (<= 254 bytes, L1-resident).
//! - Byte `0xFF` (`PALETTE_ESCAPE`) escapes a following little-endian `u16` literal (`0x80..=0xFF`)
//!   or overflow marker.
//! - If a tile's escape count exceeds `syms.len() / 4`, the tile falls back to [`TileKind::RawU16`]
//!   so binary/non-ASCII data never expands past 2 bytes per symbol.

use std::cell::RefCell;

use super::WINDOW_SIZE;
use super::inflate::MARKER;

/// Escape byte in a [`PaletteBytes`] tile, followed by a 2-byte little-endian `u16` symbol.
pub(super) const PALETTE_ESCAPE: u8 = 0xff;

/// Maximum distinct window markers encoded directly as `0x80..=0xFE` in one tile.
pub(super) const PALETTE_MAX_MARKERS: usize = 127;

/// Maximum symbols per tile in [`PaletteBytes`] so each tile's encoded bytes, resolved output,
/// predecessor window, and 256-byte lookup table remain L1/L2 cache-resident.
pub(super) const PALETTE_TILE_SYMS: usize = 64 << 10;

/// Encoding format of one tile in [`PaletteBytes`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum TileKind {
    /// Pure ASCII literals `0x00..=0x7F` (no markers, no escapes): `data[data_start..data_end]`
    /// is already the exact resolved byte slice of length `sym_count`.
    AsciiLiteral,
    /// ASCII literals plus up to 127 palette-mapped markers (`0x80..=0xFE`), with no `0xFF`
    /// escapes: `data_end - data_start == sym_count`.
    PaletteNoEscape,
    /// ASCII literals, palette-mapped markers, and `0xFF`-escaped 16-bit symbols.
    PaletteEscaped,
    /// Raw little-endian `u16` symbols (fallback for high-escape / binary tiles):
    /// `data_end - data_start == sym_count * 2`.
    RawU16,
}

/// Descriptor for one tile stored inside [`PaletteBytes`].
#[derive(Clone, Copy, Debug)]
pub(super) struct PaletteTile {
    pub(super) kind: TileKind,
    pub(super) sym_count: u32,
    pub(super) data_start: usize,
    pub(super) data_end: usize,
    pub(super) pal_start: u32,
    pub(super) pal_len: u8,
    /// Minimum window index (`0..WINDOW_SIZE`) referenced by any marker in this tile, or
    /// `u16::MAX` if this tile contains no window markers.
    pub(super) min_win_idx: u16,
}

/// Compact tiled representation of a speculative chunk's symbol stream.
pub(super) struct PaletteBytes {
    /// Flat byte storage across all tiles (recycled through [`super::chunk::ByteBufPool`]).
    pub(super) data: Vec<u8>,
    /// Flat marker-palette storage across all tiles (each entry is a window index
    /// `0..WINDOW_SIZE`).
    pub(super) palettes: Vec<u16>,
    /// Tile descriptors in stream order.
    pub(super) tiles: Vec<PaletteTile>,
    /// Total symbol count across all tiles.
    pub(super) total_syms: usize,
    /// Trailing up to `WINDOW_SIZE` `u16` symbols of the chunk, used by `window_after`.
    pub(super) tail: Vec<u16>,
    /// Remaining tiles to emit directly as [`TileKind::RawU16`] after an overflow before probing
    /// palette encoding again.
    raw_skip: u8,
}

impl PaletteBytes {
    /// Creates an empty [`PaletteBytes`] backed by a pre-reserved (or recycled) `data` buffer.
    pub(super) fn new(data: Vec<u8>) -> Self {
        Self {
            data,
            palettes: Vec::new(),
            tiles: Vec::new(),
            total_syms: 0,
            tail: Vec::new(),
            raw_skip: 0,
        }
    }

    /// Appends `syms` directly as a [`TileKind::RawU16`] tile.
    fn push_raw_u16_tile(&mut self, syms: &[u16]) {
        let data_start = self.data.len();
        self.data.reserve(syms.len() * 2);
        let full_min = min_marker_index(syms);
        #[cfg(target_endian = "little")]
        {
            // SAFETY: `syms` is a valid slice of `u16`, so reinterpreting its backing bytes as
            // `&[u8]` of length `syms.len() * 2` is valid on little-endian targets.
            let raw =
                unsafe { std::slice::from_raw_parts(syms.as_ptr().cast::<u8>(), syms.len() * 2) };
            self.data.extend_from_slice(raw);
        }
        #[cfg(not(target_endian = "little"))]
        {
            for &sym in syms {
                self.data.extend_from_slice(&sym.to_le_bytes());
            }
        }
        self.tiles.push(PaletteTile {
            kind: TileKind::RawU16,
            sym_count: syms.len() as u32,
            data_start,
            data_end: self.data.len(),
            pal_start: 0,
            pal_len: 0,
            min_win_idx: full_min,
        });
        self.total_syms += syms.len();
    }

    /// Encodes `syms` into one or more tiles of at most [`PALETTE_TILE_SYMS`] symbols each.
    pub(super) fn push_syms(&mut self, syms: &[u16], scratch: &mut PaletteEncoderScratch) {
        for chunk in syms.chunks(PALETTE_TILE_SYMS) {
            self.push_tile(chunk, scratch);
        }
    }

    /// Encodes a single tile (`<= PALETTE_TILE_SYMS` symbols) into `self`.
    fn push_tile(&mut self, syms: &[u16], scratch: &mut PaletteEncoderScratch) {
        if syms.is_empty() {
            return;
        }
        if self.raw_skip > 0 {
            self.raw_skip -= 1;
            self.push_raw_u16_tile(syms);
            return;
        }
        let data_start = self.data.len();
        let max_escapes = syms.len() / 4;
        let max_bytes = syms.len() + max_escapes.saturating_mul(2);
        self.data.reserve(max_bytes);

        let mut palette = [0u16; PALETTE_MAX_MARKERS];
        let mut pal_len = 0usize;
        let mut escapes = 0usize;
        let mut min_win_idx = u16::MAX;

        // SAFETY: `self.data.reserve(max_bytes)` ensures at least `max_bytes` spare bytes after
        // `data_start`. `encode_tile_body` writes at most `1` byte per non-escaped symbol and `3`
        // bytes per escaped symbol while stopping before writing when `escapes > max_escapes`, so
        // total bytes written never exceeds `syms.len() + max_escapes * 2 == max_bytes`.
        let (written, overflowed) = unsafe {
            let dst = self.data.as_mut_ptr().add(data_start);
            encode_tile_body(
                syms,
                dst,
                max_escapes,
                &mut scratch.slot,
                &mut palette,
                &mut pal_len,
                &mut escapes,
                &mut min_win_idx,
            )
        };

        // Restore `scratch.slot` invariant (`0xFF` everywhere) in O(pal_len <= 127).
        for &idx in &palette[..pal_len] {
            scratch.slot[usize::from(idx)] = PALETTE_ESCAPE;
        }

        if overflowed {
            self.raw_skip = 15;
            self.push_raw_u16_tile(syms);
        } else {
            // SAFETY: `encode_tile_body` initialized `written <= max_bytes` bytes starting at
            // `data_start`, all within `self.data.capacity()`.
            unsafe {
                self.data.set_len(data_start + written);
            }
            let (kind, pal_start) = if pal_len == 0 && escapes == 0 {
                (TileKind::AsciiLiteral, 0)
            } else {
                let pal_start = self.palettes.len() as u32;
                self.palettes.extend_from_slice(&palette[..pal_len]);
                let kind = if escapes == 0 {
                    TileKind::PaletteNoEscape
                } else {
                    TileKind::PaletteEscaped
                };
                (kind, pal_start)
            };
            self.tiles.push(PaletteTile {
                kind,
                sym_count: syms.len() as u32,
                data_start,
                data_end: self.data.len(),
                pal_start,
                pal_len: pal_len as u8,
                min_win_idx,
            });
            self.total_syms += syms.len();
        }
    }

    /// Number of symbols after the last tile containing any window marker plus `WINDOW_SIZE`
    /// (for pipeline statistics).
    pub(super) fn marker_free_symbols(&self) -> usize {
        let mut syms_after_last_marker = 0usize;
        for tile in self.tiles.iter().rev() {
            if tile.min_win_idx != u16::MAX {
                break;
            }
            syms_after_last_marker += tile.sym_count as usize;
        }
        syms_after_last_marker.saturating_sub(WINDOW_SIZE)
    }
}

/// Scalar fallback encoding a slice of symbols into `dst` (starting at `out_ptr`).
///
/// # Safety
/// `out_ptr` must have capacity for at least `syms.len() + (max_escapes - *escapes) * 2` bytes.
#[inline]
#[allow(clippy::too_many_arguments)]
unsafe fn encode_tile_scalar_slice(
    syms: &[u16],
    mut out_ptr: *mut u8,
    max_escapes: usize,
    slot: &mut [u8; WINDOW_SIZE],
    palette: &mut [u16; PALETTE_MAX_MARKERS],
    pal_len: &mut usize,
    escapes: &mut usize,
    min_win_idx: &mut u16,
) -> (*mut u8, bool) {
    for &sym in syms {
        if sym < 0x80 {
            // SAFETY: caller guarantees capacity for 1 byte per non-escaped symbol.
            unsafe {
                *out_ptr = sym as u8;
                out_ptr = out_ptr.add(1);
            }
        } else if sym & MARKER != 0 {
            let idx = usize::from(sym & !MARKER);
            let idx_u16 = idx as u16;
            if idx_u16 < *min_win_idx {
                *min_win_idx = idx_u16;
            }
            let code = slot[idx];
            if code != PALETTE_ESCAPE {
                // SAFETY: caller guarantees capacity for 1 byte per palette-mapped symbol.
                unsafe {
                    *out_ptr = code;
                    out_ptr = out_ptr.add(1);
                }
            } else if *pal_len < PALETTE_MAX_MARKERS {
                let code = 0x80 + *pal_len as u8;
                slot[idx] = code;
                palette[*pal_len] = idx_u16;
                *pal_len += 1;
                // SAFETY: caller guarantees capacity for 1 byte per palette-mapped symbol.
                unsafe {
                    *out_ptr = code;
                    out_ptr = out_ptr.add(1);
                }
            } else {
                *escapes += 1;
                if *escapes > max_escapes {
                    return (out_ptr, true);
                }
                let le = sym.to_le_bytes();
                // SAFETY: `*escapes <= max_escapes`, so 3 bytes fit within reserved capacity.
                unsafe {
                    *out_ptr = PALETTE_ESCAPE;
                    *out_ptr.add(1) = le[0];
                    *out_ptr.add(2) = le[1];
                    out_ptr = out_ptr.add(3);
                }
            }
        } else {
            *escapes += 1;
            if *escapes > max_escapes {
                return (out_ptr, true);
            }
            // SAFETY: `*escapes <= max_escapes`, so 3 bytes fit within reserved capacity.
            unsafe {
                *out_ptr = PALETTE_ESCAPE;
                *out_ptr.add(1) = sym as u8;
                *out_ptr.add(2) = 0;
                out_ptr = out_ptr.add(3);
            }
        }
    }
    (out_ptr, false)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn encode_tile_body_avx2(
    syms: &[u16],
    dst: *mut u8,
    max_escapes: usize,
    slot: &mut [u8; WINDOW_SIZE],
    palette: &mut [u16; PALETTE_MAX_MARKERS],
    pal_len: &mut usize,
    escapes: &mut usize,
    min_win_idx: &mut u16,
) -> (usize, bool) {
    use std::arch::x86_64::{
        _mm_and_si128, _mm_cmpeq_epi16, _mm_loadu_si128, _mm_movemask_epi8, _mm_or_si128,
        _mm_packus_epi16, _mm_set1_epi16, _mm_setzero_si128, _mm_storeu_si128, _mm256_loadu_si256,
        _mm256_or_si256, _mm256_packus_epi16, _mm256_permute4x64_epi64, _mm256_set1_epi16,
        _mm256_storeu_si256, _mm256_testz_si256,
    };

    let len = syms.len();
    let src_ptr = syms.as_ptr();
    let mut out_ptr = dst;
    let hi_mask = _mm256_set1_epi16(0xff80u16 as i16);
    let mut i = 0usize;
    while i + 32 <= len {
        // SAFETY: `i + 32 <= len`, so loading 32 `u16`s from `src_ptr + i` is in bounds; when
        // all 32 symbols are `< 0x80`, storing 32 narrowed bytes at `out_ptr` fits in capacity.
        unsafe {
            let v0 = _mm256_loadu_si256(src_ptr.add(i).cast());
            let v1 = _mm256_loadu_si256(src_ptr.add(i + 16).cast());
            if _mm256_testz_si256(_mm256_or_si256(v0, v1), hi_mask) != 0 {
                let packed = _mm256_packus_epi16(v0, v1);
                let ordered = _mm256_permute4x64_epi64::<0xd8>(packed);
                _mm256_storeu_si256(out_ptr.cast(), ordered);
                out_ptr = out_ptr.add(32);
            } else {
                let (next_out, overflowed) = encode_tile_scalar_slice(
                    &syms[i..i + 32],
                    out_ptr,
                    max_escapes,
                    slot,
                    palette,
                    pal_len,
                    escapes,
                    min_win_idx,
                );
                if overflowed {
                    return (0, true);
                }
                out_ptr = next_out;
            }
        }
        i += 32;
    }
    if i + 16 <= len {
        let hi_mask_128 = _mm_set1_epi16(0xff80u16 as i16);
        let zero = _mm_setzero_si128();
        // SAFETY: `i + 16 <= len`, so loading 16 `u16`s and storing 16 narrowed bytes is in bounds.
        unsafe {
            let v0 = _mm_loadu_si128(src_ptr.add(i).cast());
            let v1 = _mm_loadu_si128(src_ptr.add(i + 8).cast());
            let hi = _mm_and_si128(_mm_or_si128(v0, v1), hi_mask_128);
            if _mm_movemask_epi8(_mm_cmpeq_epi16(hi, zero)) == 0xffff {
                let packed = _mm_packus_epi16(v0, v1);
                _mm_storeu_si128(out_ptr.cast(), packed);
                out_ptr = out_ptr.add(16);
            } else {
                let (next_out, overflowed) = encode_tile_scalar_slice(
                    &syms[i..i + 16],
                    out_ptr,
                    max_escapes,
                    slot,
                    palette,
                    pal_len,
                    escapes,
                    min_win_idx,
                );
                if overflowed {
                    return (0, true);
                }
                out_ptr = next_out;
            }
        }
        i += 16;
    }
    if i < len {
        // SAFETY: remaining capacity covers `&syms[i..]`.
        let (next_out, overflowed) = unsafe {
            encode_tile_scalar_slice(
                &syms[i..],
                out_ptr,
                max_escapes,
                slot,
                palette,
                pal_len,
                escapes,
                min_win_idx,
            )
        };
        if overflowed {
            return (0, true);
        }
        out_ptr = next_out;
    }
    // SAFETY: `out_ptr >= dst` within the same allocation.
    (unsafe { out_ptr.offset_from(dst) as usize }, false)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sse2")]
#[allow(clippy::too_many_arguments)]
unsafe fn encode_tile_body_sse2(
    syms: &[u16],
    dst: *mut u8,
    max_escapes: usize,
    slot: &mut [u8; WINDOW_SIZE],
    palette: &mut [u16; PALETTE_MAX_MARKERS],
    pal_len: &mut usize,
    escapes: &mut usize,
    min_win_idx: &mut u16,
) -> (usize, bool) {
    use std::arch::x86_64::{
        _mm_and_si128, _mm_cmpeq_epi16, _mm_loadu_si128, _mm_movemask_epi8, _mm_or_si128,
        _mm_packus_epi16, _mm_set1_epi16, _mm_setzero_si128, _mm_storeu_si128,
    };

    let len = syms.len();
    let src_ptr = syms.as_ptr();
    let mut out_ptr = dst;
    let hi_mask = _mm_set1_epi16(0xff80u16 as i16);
    let zero = _mm_setzero_si128();
    let mut i = 0usize;
    while i + 16 <= len {
        // SAFETY: `i + 16 <= len`, so loading 16 `u16`s and storing 16 narrowed bytes is in bounds.
        unsafe {
            let v0 = _mm_loadu_si128(src_ptr.add(i).cast());
            let v1 = _mm_loadu_si128(src_ptr.add(i + 8).cast());
            let hi = _mm_and_si128(_mm_or_si128(v0, v1), hi_mask);
            if _mm_movemask_epi8(_mm_cmpeq_epi16(hi, zero)) == 0xffff {
                let packed = _mm_packus_epi16(v0, v1);
                _mm_storeu_si128(out_ptr.cast(), packed);
                out_ptr = out_ptr.add(16);
            } else {
                let (next_out, overflowed) = encode_tile_scalar_slice(
                    &syms[i..i + 16],
                    out_ptr,
                    max_escapes,
                    slot,
                    palette,
                    pal_len,
                    escapes,
                    min_win_idx,
                );
                if overflowed {
                    return (0, true);
                }
                out_ptr = next_out;
            }
        }
        i += 16;
    }
    if i < len {
        // SAFETY: remaining capacity covers `&syms[i..]`.
        let (next_out, overflowed) = unsafe {
            encode_tile_scalar_slice(
                &syms[i..],
                out_ptr,
                max_escapes,
                slot,
                palette,
                pal_len,
                escapes,
                min_win_idx,
            )
        };
        if overflowed {
            return (0, true);
        }
        out_ptr = next_out;
    }
    // SAFETY: `out_ptr >= dst` within the same allocation.
    (unsafe { out_ptr.offset_from(dst) as usize }, false)
}

#[cfg(not(target_arch = "x86_64"))]
#[allow(clippy::too_many_arguments)]
unsafe fn encode_tile_body_swar(
    syms: &[u16],
    dst: *mut u8,
    max_escapes: usize,
    slot: &mut [u8; WINDOW_SIZE],
    palette: &mut [u16; PALETTE_MAX_MARKERS],
    pal_len: &mut usize,
    escapes: &mut usize,
    min_win_idx: &mut u16,
) -> (usize, bool) {
    let mut out_ptr = dst;
    let (chunks, rest) = syms.as_chunks::<8>();
    for c in chunks {
        let or = c[0] | c[1] | c[2] | c[3] | c[4] | c[5] | c[6] | c[7];
        if or < 0x80 {
            // SAFETY: caller guarantees capacity for 8 bytes for these 8 ASCII symbols.
            unsafe {
                for (k, &v) in c.iter().enumerate() {
                    *out_ptr.add(k) = v as u8;
                }
                out_ptr = out_ptr.add(8);
            }
        } else {
            // SAFETY: remaining capacity covers `c`.
            let (next_out, overflowed) = unsafe {
                encode_tile_scalar_slice(
                    c,
                    out_ptr,
                    max_escapes,
                    slot,
                    palette,
                    pal_len,
                    escapes,
                    min_win_idx,
                )
            };
            if overflowed {
                return (0, true);
            }
            out_ptr = next_out;
        }
    }
    if !rest.is_empty() {
        // SAFETY: remaining capacity covers `rest`.
        let (next_out, overflowed) = unsafe {
            encode_tile_scalar_slice(
                rest,
                out_ptr,
                max_escapes,
                slot,
                palette,
                pal_len,
                escapes,
                min_win_idx,
            )
        };
        if overflowed {
            return (0, true);
        }
        out_ptr = next_out;
    }
    // SAFETY: `out_ptr >= dst` within the same allocation.
    (unsafe { out_ptr.offset_from(dst) as usize }, false)
}

#[allow(clippy::too_many_arguments)]
unsafe fn encode_tile_body(
    syms: &[u16],
    dst: *mut u8,
    max_escapes: usize,
    slot: &mut [u8; WINDOW_SIZE],
    palette: &mut [u16; PALETTE_MAX_MARKERS],
    pal_len: &mut usize,
    escapes: &mut usize,
    min_win_idx: &mut u16,
) -> (usize, bool) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 availability was verified above; `dst` meets caller capacity contract.
            return unsafe {
                encode_tile_body_avx2(
                    syms,
                    dst,
                    max_escapes,
                    slot,
                    palette,
                    pal_len,
                    escapes,
                    min_win_idx,
                )
            };
        }
        // SAFETY: SSE2 is guaranteed on x86_64; `dst` meets caller capacity contract.
        unsafe {
            encode_tile_body_sse2(
                syms,
                dst,
                max_escapes,
                slot,
                palette,
                pal_len,
                escapes,
                min_win_idx,
            )
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        // SAFETY: `dst` meets caller capacity contract.
        unsafe {
            encode_tile_body_swar(
                syms,
                dst,
                max_escapes,
                slot,
                palette,
                pal_len,
                escapes,
                min_win_idx,
            )
        }
    }
}

/// Reusable O(1) direct-map table mapping window index `0..WINDOW_SIZE` to palette byte
/// `0x80..=0xFE` (`PALETTE_ESCAPE` when unmapped).
pub(super) struct PaletteEncoderScratch {
    slot: Box<[u8; WINDOW_SIZE]>,
}

impl PaletteEncoderScratch {
    pub(super) fn new() -> Self {
        Self {
            slot: Box::new([PALETTE_ESCAPE; WINDOW_SIZE]),
        }
    }
}

thread_local! {
    static ENCODER_SCRATCH: RefCell<Option<PaletteEncoderScratch>> = const { RefCell::new(None) };
}

/// Runs `f` with a reusable thread-local [`PaletteEncoderScratch`].
pub(super) fn with_encoder_scratch<R>(f: impl FnOnce(&mut PaletteEncoderScratch) -> R) -> R {
    ENCODER_SCRATCH.with(|cell| {
        let mut owned = None;
        let mut guard = cell.try_borrow_mut().ok();
        let scratch = match guard.as_deref_mut() {
            Some(s) => s.get_or_insert_with(PaletteEncoderScratch::new),
            None => owned.insert(PaletteEncoderScratch::new()),
        };
        f(scratch)
    })
}

/// Initializes a 256-byte lookup table with identity mapping for ASCII `0x00..=0x7F`.
pub(super) fn init_ascii_lut() -> [u8; 256] {
    let mut lut = [0u8; 256];
    for (i, slot) in lut[..128].iter_mut().enumerate() {
        *slot = i as u8;
    }
    lut
}

/// Populates palette slots `0x80..0x80 + palette.len()` of `lut` from `window`.
#[inline]
pub(super) fn fill_palette_lut(lut: &mut [u8; 256], palette: &[u16], window: &[u8; WINDOW_SIZE]) {
    debug_assert!(palette.len() <= PALETTE_MAX_MARKERS);
    for (slot, &win_idx) in lut[0x80..0x80 + palette.len()].iter_mut().zip(palette) {
        *slot = window[usize::from(win_idx)];
    }
}

/// Resolves a [`TileKind::PaletteNoEscape`] slice into `dst` using the L1-resident 256-byte
/// `lut`, dispatching to AVX2 / SSE2 / NEON when available.
#[inline]
pub(super) fn resolve_palette_no_escape(dst: &mut [u8], src: &[u8], lut: &[u8; 256]) {
    assert_eq!(dst.len(), src.len());
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 availability was verified at runtime above; `dst.len() == src.len()`.
            unsafe { resolve_palette_no_escape_avx2(dst, src, lut) };
            return;
        }
        // SAFETY: SSE2 is guaranteed on all x86_64 targets; `dst.len() == src.len()`.
        unsafe { resolve_palette_no_escape_sse2(dst, src, lut) };
    }
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is guaranteed on all aarch64 targets; `dst.len() == src.len()`.
        unsafe { resolve_palette_no_escape_neon(dst, src, lut) };
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    {
        resolve_palette_no_escape_scalar(dst, src, lut);
    }
}

/// Scalar 8-byte SWAR fallback for [`resolve_palette_no_escape`].
#[cfg_attr(any(target_arch = "x86_64", target_arch = "aarch64"), allow(dead_code))]
pub(super) fn resolve_palette_no_escape_scalar(dst: &mut [u8], src: &[u8], lut: &[u8; 256]) {
    assert_eq!(dst.len(), src.len());
    let (d_chunks, d_rest) = dst.as_chunks_mut::<8>();
    let (s_chunks, s_rest) = src.as_chunks::<8>();
    for (d, s) in d_chunks.iter_mut().zip(s_chunks) {
        let w = u64::from_ne_bytes(*s);
        if (w & 0x8080_8080_8080_8080) == 0 {
            *d = *s;
        } else {
            for (o, &b) in d.iter_mut().zip(s) {
                *o = lut[usize::from(b)];
            }
        }
    }
    for (o, &b) in d_rest.iter_mut().zip(s_rest) {
        *o = lut[usize::from(b)];
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn resolve_palette_no_escape_avx2(dst: &mut [u8], src: &[u8], lut: &[u8; 256]) {
    use std::arch::x86_64::{_mm256_loadu_si256, _mm256_movemask_epi8, _mm256_storeu_si256};

    let len = src.len();
    let src_ptr = src.as_ptr();
    let dst_ptr = dst.as_mut_ptr();
    let mut i = 0usize;
    while i + 32 <= len {
        // SAFETY: `i + 32 <= len`, so 32-byte unaligned load/store on `src_ptr + i` and
        // `dst_ptr + i` are within bounds, and `usize::from(b) < 256 == lut.len()`.
        unsafe {
            let v = _mm256_loadu_si256(src_ptr.add(i).cast());
            if _mm256_movemask_epi8(v) == 0 {
                _mm256_storeu_si256(dst_ptr.add(i).cast(), v);
            } else {
                for k in 0..32 {
                    let b = *src_ptr.add(i + k);
                    *dst_ptr.add(i + k) = *lut.get_unchecked(usize::from(b));
                }
            }
        }
        i += 32;
    }
    if i < len {
        // SAFETY: `i < len`, SSE2 is guaranteed on x86_64, and `dst[i..].len() == src[i..].len()`.
        unsafe { resolve_palette_no_escape_sse2(&mut dst[i..], &src[i..], lut) };
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sse2")]
unsafe fn resolve_palette_no_escape_sse2(dst: &mut [u8], src: &[u8], lut: &[u8; 256]) {
    use std::arch::x86_64::{_mm_loadu_si128, _mm_movemask_epi8, _mm_storeu_si128};

    let len = src.len();
    let src_ptr = src.as_ptr();
    let dst_ptr = dst.as_mut_ptr();
    let mut i = 0usize;
    while i + 16 <= len {
        // SAFETY: `i + 16 <= len`, so 16-byte unaligned load/store on `src_ptr + i` and
        // `dst_ptr + i` are within bounds, and `usize::from(b) < 256 == lut.len()`.
        unsafe {
            let v = _mm_loadu_si128(src_ptr.add(i).cast());
            if _mm_movemask_epi8(v) == 0 {
                _mm_storeu_si128(dst_ptr.add(i).cast(), v);
            } else {
                for k in 0..16 {
                    let b = *src_ptr.add(i + k);
                    *dst_ptr.add(i + k) = *lut.get_unchecked(usize::from(b));
                }
            }
        }
        i += 16;
    }
    while i < len {
        // SAFETY: `i < len` and `usize::from(b) < 256 == lut.len()`.
        unsafe {
            let b = *src_ptr.add(i);
            *dst_ptr.add(i) = *lut.get_unchecked(usize::from(b));
        }
        i += 1;
    }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn resolve_palette_no_escape_neon(dst: &mut [u8], src: &[u8], lut: &[u8; 256]) {
    use std::arch::aarch64::{vld1q_u8, vmaxvq_u8, vst1q_u8};

    let len = src.len();
    let src_ptr = src.as_ptr();
    let dst_ptr = dst.as_mut_ptr();
    let mut i = 0usize;
    while i + 16 <= len {
        // SAFETY: `i + 16 <= len`, so 16-byte load/store on `src_ptr + i` and `dst_ptr + i` are
        // within bounds, and `usize::from(b) < 256 == lut.len()`.
        unsafe {
            let v = vld1q_u8(src_ptr.add(i));
            if vmaxvq_u8(v) < 0x80 {
                vst1q_u8(dst_ptr.add(i), v);
            } else {
                for k in 0..16 {
                    let b = *src_ptr.add(i + k);
                    *dst_ptr.add(i + k) = *lut.get_unchecked(usize::from(b));
                }
            }
        }
        i += 16;
    }
    while i < len {
        // SAFETY: `i < len` and `usize::from(b) < 256 == lut.len()`.
        unsafe {
            let b = *src_ptr.add(i);
            *dst_ptr.add(i) = *lut.get_unchecked(usize::from(b));
        }
        i += 1;
    }
}

/// Resolves a [`TileKind::PaletteEscaped`] stream into `dst`, returning the number of resolved
/// bytes written.
#[inline]
pub(super) fn resolve_palette_escaped(
    dst: &mut [u8],
    src: &[u8],
    lut: &[u8; 256],
    window: &[u8; WINDOW_SIZE],
) -> usize {
    let mut si = 0usize;
    let mut di = 0usize;
    while si < src.len() {
        if si + 8 <= src.len() && di + 8 <= dst.len() {
            let w = u64::from_ne_bytes(src[si..si + 8].try_into().unwrap());
            if (w & 0x8080_8080_8080_8080) == 0 {
                dst[di..di + 8].copy_from_slice(&src[si..si + 8]);
                si += 8;
                di += 8;
                continue;
            }
        }
        let b = src[si];
        if b != PALETTE_ESCAPE {
            dst[di] = lut[usize::from(b)];
            si += 1;
            di += 1;
        } else {
            let sym = u16::from_le_bytes([src[si + 1], src[si + 2]]);
            dst[di] = if sym & MARKER != 0 {
                window[usize::from(sym & !MARKER)]
            } else {
                sym as u8
            };
            si += 3;
            di += 1;
        }
    }
    di
}

/// Returns the smallest window index (`0..WINDOW_SIZE`) referenced by any marker in `syms`, or
/// `u16::MAX` if `syms` contains no markers.
///
/// XORing each symbol with `MARKER` (`0x8000`) maps markers `0x8000 | idx` to `idx < 0x8000` and
/// literals `0..256` to `0x8000..0x8100`, allowing a branchless unsigned minimum reduction.
#[inline]
fn min_marker_index(syms: &[u16]) -> u16 {
    let mut best = [u16::MAX; 16];
    let (chunks, rest) = syms.as_chunks::<16>();
    for c in chunks {
        for k in 0..16 {
            let v = c[k] ^ MARKER;
            if v < best[k] {
                best[k] = v;
            }
        }
    }
    let mut m = u16::MAX;
    for &b in &best {
        if b < m {
            m = b;
        }
    }
    for &s in rest {
        let v = s ^ MARKER;
        if v < m {
            m = v;
        }
    }
    if m < MARKER { m } else { u16::MAX }
}

/// Resolves a [`TileKind::RawU16`] little-endian `u16` byte slice into `dst` against `window`.
#[inline]
pub(super) fn resolve_raw_u16_bytes(dst: &mut [u8], src_bytes: &[u8], window: &[u8; WINDOW_SIZE]) {
    assert_eq!(src_bytes.len(), dst.len() * 2);
    let len = dst.len();
    let dst_ptr = dst.as_mut_ptr();
    let src_ptr = src_bytes.as_ptr();
    let win_ptr = window.as_ptr();
    let mut i = 0usize;
    while i + 16 <= len {
        // SAFETY: `i + 16 <= len` and `src_bytes.len() == len * 2`, so reading 16 unaligned
        // little-endian `u16`s from `src_ptr + 2 * i` and writing 16 bytes at `dst_ptr + i` are
        // in bounds. Masking `v & 0x7fff` guarantees the window index is `< 32768 == WINDOW_SIZE`.
        unsafe {
            let mut syms = [0u16; 16];
            let mut or = 0u16;
            for (k, slot) in syms.iter_mut().enumerate() {
                let v = u16::from_le(src_ptr.add((i + k) * 2).cast::<u16>().read_unaligned());
                *slot = v;
                or |= v;
            }
            if or < MARKER {
                for (k, &v) in syms.iter().enumerate() {
                    *dst_ptr.add(i + k) = v as u8;
                }
            } else {
                for (k, &v) in syms.iter().enumerate() {
                    let w = *win_ptr.add(usize::from(v & 0x7fff));
                    *dst_ptr.add(i + k) = if v >= MARKER { w } else { v as u8 };
                }
            }
        }
        i += 16;
    }
    while i < len {
        // SAFETY: `i < len`, `src_bytes.len() == len * 2`, and `(v & 0x7fff) < WINDOW_SIZE`.
        unsafe {
            let v = u16::from_le(src_ptr.add(i * 2).cast::<u16>().read_unaligned());
            let w = *win_ptr.add(usize::from(v & 0x7fff));
            *dst_ptr.add(i) = if v >= MARKER { w } else { v as u8 };
        }
        i += 1;
    }
}
