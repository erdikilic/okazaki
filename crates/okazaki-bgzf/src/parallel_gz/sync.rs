//! Sync-point finder: locates verified Dynamic-Huffman block starts, or symbol boundaries
//! inside fixed-Huffman blocks, where a speculative chunk can start decoding.

use std::cell::RefCell;
use std::fs::File;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};

use super::WINDOW_SIZE;
use super::bits::WideBits;
use super::chunk::{Pos, read_at};
use super::huffman::{read_dynamic_lengths_wide, validate_kraft};
use super::inflate::{
    DIST_TABLE_BITS, DIST_TABLE_MASK, DecodeTables, KIND_DISTANCE, KIND_END, KIND_LENGTH,
    KIND_LITERAL, KIND_LITERAL2, KIND_SUBTABLE, LIT_TABLE_BITS, LIT_TABLE_MASK, decode_fixed_body,
    entry_extra, entry_kind, entry_len, entry_value, with_decode_tables,
};
use super::stats::{self, ParallelGzStats};

/// Maximum bytes to scan forward when searching for a Dynamic Huffman DEFLATE block boundary.
const MAX_SYNC_SCAN_BYTES: usize = 512 << 10;

/// Number of concrete/marker symbols decoded cleanly to confirm a true DEFLATE block boundary.
const SYNC_VERIFY_SYMBOLS: usize = 24 * 1024;

/// Maximum decoded tokens/blocks in a trial decode before locating the second Dynamic-Huffman
/// block.
const MAX_VERIFY_STEPS_BEFORE_SPLIT: usize = 512 << 10;

/// Maximum decoded tokens/blocks in a trial decode overall, including verification after `split`.
const MAX_VERIFY_STEPS_TOTAL: usize = MAX_VERIFY_STEPS_BEFORE_SPLIT + (64 << 10);

/// Compressed bytes read past the scan range so a trial decode that starts near its end can
/// cover the candidate block, the following block, and `SYNC_VERIFY_SYMBOLS` symbols.
const SYNC_TRIAL_MARGIN: usize = 256 << 10;

/// Progressive read sizes for sync-point search: most Dynamic-Huffman streams sync inside the
/// first 64 KiB, avoiding full 768 KiB reads on the common path.
const SYNC_READ_STAGES: [usize; 3] = [64 << 10, 256 << 10, MAX_SYNC_SCAN_BYTES + SYNC_TRIAL_MARGIN];

/// Fixed-point Kraft weights for 3-bit code lengths `0..=7`: `l == 0` contributes 0,
/// `l in 1..=7` contributes `2^(7 - l)`. A complete tree sums to `128`.
const CL_WEIGHT: [u8; 8] = [0, 64, 32, 16, 8, 4, 2, 1];

/// 6-bit fixed-point Kraft LUT summing two adjacent 3-bit code-length weights in one lookup.
const KRAFT6_LUT: [u8; 64] = {
    let mut lut = [0u8; 64];
    let mut i = 0usize;
    while i < 64 {
        lut[i] = CL_WEIGHT[i & 7] + CL_WEIGHT[(i >> 3) & 7];
        i += 1;
    }
    lut
};

/// Exact Kraft check on `hclen` (`4..=19`) 3-bit code lengths starting at `cl_bit_pos` using
/// [`KRAFT6_LUT`]. Requires `(cl_bit_pos >> 3) + 8 <= data.len()`.
#[inline(always)]
fn check_cl_kraft_lut(data: &[u8], cl_bit_pos: usize, hclen: u32) -> bool {
    let cl_byte = cl_bit_pos >> 3;
    let cl_shift = (cl_bit_pos & 7) as u32;
    // `hclen <= 19` => `3 * hclen <= 57`, and `64 - cl_shift >= 57`, so all code lengths fit in
    // one 64-bit load.
    let raw = u64::from_le_bytes(data[cl_byte..cl_byte + 8].try_into().unwrap()) >> cl_shift;
    let mut v = raw & ((1u64 << (3 * hclen)) - 1);
    let mut sum = 0u32;
    while v != 0 {
        sum += u32::from(KRAFT6_LUT[(v & 63) as usize]);
        if sum > 128 {
            return false;
        }
        v >>= 6;
    }
    sum == 128
}

/// Stack-only pre-filter checking `BFINAL=0, BTYPE=10`, valid `HLIT/HDIST`,
/// and exact code-length Kraft equality before touching full tree decoding.
#[inline]
pub(super) fn quick_dynamic_header_check(data: &[u8], bit_pos: usize) -> bool {
    let byte_pos = bit_pos >> 3;
    if byte_pos + 16 > data.len() {
        return false;
    }
    let shift = bit_pos & 7;
    let w0 = u64::from_le_bytes(data[byte_pos..byte_pos + 8].try_into().unwrap()) >> shift;
    // Bit 0: BFINAL == 0; Bits 1..2: BTYPE == 2 (0b10) => (w0 & 7) == 4
    if (w0 & 7) != 4 {
        return false;
    }
    let hlit_raw = (w0 >> 3) & 0x1f;
    let hdist_raw = (w0 >> 8) & 0x1f;
    if hlit_raw > 29 || hdist_raw > 29 {
        return false;
    }
    let hclen = (((w0 >> 13) & 0x0f) as u32) + 4;
    check_cl_kraft_lut(data, bit_pos + 17, hclen)
}

/// Verifies a candidate block start by trial-decoding from it and returns the split point it
/// vouches for, or `None` if the candidate is rejected.
///
/// The split point is not the candidate itself but the start of the next Dynamic-Huffman
/// block in the candidate's parse, and at least `SYNC_VERIFY_SYMBOLS` symbols must decode
/// cleanly after it (or the member must end exactly 8 bytes before the end of `data`, where
/// its trailer would be). A bit position inside a fixed-Huffman block can masquerade as a
/// block start when the bogus block's end-of-block code is followed by bits that parse as a
/// fixed-Huffman header: fixed-Huffman codes resynchronize within a few symbols, after which
/// the parse runs in step with the real stream until the real end of block. Every block start
/// the parse reaches after that point is genuine, so moving the split point to the next
/// dynamic block turns such a candidate into a correct split point. A false split point needs a
/// second bogus Dynamic-Huffman header, with complete code-length, literal/length, and distance
/// codes, before the parse falls in step with the stream.
///
/// Three plausibility rules apply on top of RFC 1951 validity:
///
/// - The candidate block must emit at least one symbol before its end-of-block code. zlib, zlib-ng
///   / zlib-rs, and libdeflate pick the cheapest of the stored, fixed, and dynamic encodings for
///   every block, and for an empty block the 10-bit fixed encoding always beats a dynamic header
///   (at least 30 bits); their flushes write empty stored or fixed blocks. igzip also flushes with
///   empty stored blocks, but at level 0 it writes its block header before looking at the input, so
///   a flush without pending input can leave an empty dynamic block. An empty dynamic block, in
///   turn, is the shortest bogus header that can precede the resynchronization described above.
///   Rejecting a genuine empty block only skips that candidate; the scan goes on to the next block
///   start.
/// - A back-reference may reach at most `WINDOW_SIZE` bytes before the candidate, the same bound
///   [`decode_dynamic_body`](super::inflate::decode_dynamic_body) enforces. DEFLATE distances are
///   limited to 32 KiB, so for a trial that starts at the candidate this restates the format limit.
/// - Every literal/length code must be complete. The decoder also accepts a code made of a single
///   one-bit end-of-block code, as zlib does, but such a block is empty and, like an empty dynamic
///   candidate, cheaper as a fixed block; a trial that meets one only skips its candidate.
#[cfg(test)]
pub(super) fn verify_sync_candidate(
    data: &[u8],
    bit_pos: usize,
    max_end_bit: usize,
    abort: &AtomicBool,
) -> Option<usize> {
    with_decode_tables(|tables| {
        verify_sync_candidate_with(data, bit_pos, max_end_bit, abort, tables)
    })
}

/// Zero-allocation trial decoder backed by [`WideBits`] and a reusable [`DecodeTables`].
fn verify_sync_candidate_with(
    data: &[u8],
    bit_pos: usize,
    max_end_bit: usize,
    abort: &AtomicBool,
    tables: &mut DecodeTables,
) -> Option<usize> {
    let mut wb = WideBits::new(data, bit_pos);
    // Symbols decoded since the candidate, and the split point with the count at that point.
    let mut produced = 0usize;
    let mut steps = 0usize;
    let mut next_abort_check = 4096usize;
    let mut split: Option<(usize, usize)> = None;
    let verified = |split: Option<(usize, usize)>, produced: usize| match split {
        Some((bit, at)) if produced - at >= SYNC_VERIFY_SYMBOLS => Some(bit),
        _ => None,
    };

    for blocks in 0usize.. {
        steps += 1;
        if abort.load(Ordering::Relaxed)
            || steps > MAX_VERIFY_STEPS_TOTAL
            || (split.is_none() && steps > MAX_VERIFY_STEPS_BEFORE_SPLIT)
        {
            return None;
        }
        if let Some(bit) = verified(split, produced) {
            return Some(bit);
        }
        let header_bit = wb.bit_pos();
        if header_bit >= max_end_bit {
            return None;
        }
        let bfinal = wb.read_bits(1)?;
        let btype = wb.read_bits(2)?;
        if wb.bit_pos() > max_end_bit {
            return None;
        }
        if btype == 2 && blocks > 0 && split.is_none() {
            split = Some((header_bit, produced));
        }
        match btype {
            0 => {
                wb.align_to_byte();
                let len = wb.read_u16_aligned()?;
                let nlen = wb.read_u16_aligned()?;
                if len != !nlen {
                    return None;
                }
                let next_bit = wb.bit_pos() + (usize::from(len) << 3);
                if next_bit > max_end_bit {
                    return None;
                }
                wb = WideBits::new(data, next_bit);
                produced += usize::from(len);
            },
            1 | 2 => {
                let active: &DecodeTables = if btype == 1 {
                    DecodeTables::fixed()
                } else {
                    let d = read_dynamic_lengths_wide(&mut wb)?;
                    if wb.bit_pos() > max_end_bit {
                        return None;
                    }
                    // A trial accepts complete literal/length codes only.
                    if !validate_kraft(&d.lens[..d.hlit], false) {
                        return None;
                    }
                    tables.rebuild_dynamic(&d);
                    tables
                };
                let litlen = active.litlen.as_slice();
                let dist = active.dist.as_slice();
                let block_start = produced;
                loop {
                    if steps >= next_abort_check {
                        if abort.load(Ordering::Relaxed) {
                            return None;
                        }
                        next_abort_check = steps + 4096;
                    }
                    if steps > MAX_VERIFY_STEPS_TOTAL
                        || (split.is_none() && steps > MAX_VERIFY_STEPS_BEFORE_SPLIT)
                    {
                        return None;
                    }
                    if wb.left < 48 {
                        wb.refill();
                        if wb.bit_pos() > max_end_bit {
                            return None;
                        }
                    }
                    // SAFETY: masked index `< LIT_ROOT_SIZE <= litlen.len()`.
                    let mut e =
                        unsafe { *litlen.get_unchecked((wb.buf as usize) & LIT_TABLE_MASK) };
                    let mut kind = entry_kind(e);
                    if kind == KIND_LITERAL2 {
                        wb.consume(entry_len(e));
                        if wb.bit_pos() > max_end_bit {
                            return None;
                        }
                        produced += 2;
                        steps += 2;
                        if let Some(bit) = verified(split, produced) {
                            return Some(bit);
                        }
                        continue;
                    }
                    if kind == KIND_SUBTABLE {
                        wb.consume(LIT_TABLE_BITS);
                        let sub_idx = entry_value(e) as usize + wb.peek(entry_extra(e));
                        // SAFETY: `build_decode_table_into` asserts every subtable fits in
                        // `litlen`.
                        e = unsafe { *litlen.get_unchecked(sub_idx) };
                        kind = entry_kind(e);
                    }
                    wb.consume(entry_len(e));
                    steps += 1;
                    match kind {
                        KIND_LITERAL => {
                            if wb.bit_pos() > max_end_bit {
                                return None;
                            }
                            produced += 1;
                        },
                        KIND_END => {
                            if wb.bit_pos() > max_end_bit {
                                return None;
                            }
                            if blocks == 0 && produced == block_start {
                                return None;
                            }
                            break;
                        },
                        KIND_LENGTH => {
                            let length = entry_value(e) as usize + wb.peek(entry_extra(e));
                            wb.consume(entry_extra(e));
                            // SAFETY: masked index `< DIST_ROOT_SIZE <= dist.len()`.
                            let mut d =
                                unsafe { *dist.get_unchecked((wb.buf as usize) & DIST_TABLE_MASK) };
                            if entry_kind(d) == KIND_SUBTABLE {
                                wb.consume(DIST_TABLE_BITS);
                                let sub_idx = entry_value(d) as usize + wb.peek(entry_extra(d));
                                // SAFETY: `build_decode_table_into` asserts every subtable fits in
                                // `dist`.
                                d = unsafe { *dist.get_unchecked(sub_idx) };
                            }
                            if entry_kind(d) != KIND_DISTANCE {
                                return None;
                            }
                            wb.consume(entry_len(d));
                            let distance = entry_value(d) as usize + wb.peek(entry_extra(d));
                            wb.consume(entry_extra(d));
                            if wb.bit_pos() > max_end_bit || distance > produced + WINDOW_SIZE {
                                return None;
                            }
                            produced += length;
                        },
                        _ => return None,
                    }
                    if let Some(bit) = verified(split, produced) {
                        return Some(bit);
                    }
                }
            },
            _ => return None,
        }
        if bfinal == 1 {
            // Reached end of DEFLATE member cleanly: only accept if near file trailer (8 bytes
            // left).
            wb.align_to_byte();
            if wb.bit_pos() > max_end_bit {
                return None;
            }
            let end_byte = wb.bit_pos() >> 3;
            return split
                .filter(|_| end_byte + 8 == data.len())
                .map(|(bit, _)| bit);
        }
    }
    None
}

/// Scans candidate Dynamic Huffman block starts from `approx_bit_pos` using a 64-bit SWAR header
/// filter plus 6-bit fixed-point Kraft LUT, and returns the split point vouched for by the first
/// one that passes trial decoding.
#[cfg(test)]
pub(super) fn find_deflate_block_start(
    data: &[u8],
    approx_bit_pos: usize,
    hard_limit_bit: usize,
    abort: &AtomicBool,
) -> Option<usize> {
    with_decode_tables(|tables| {
        find_deflate_block_start_with(data, approx_bit_pos, hard_limit_bit, abort, tables)
    })
}

fn find_deflate_block_start_with(
    data: &[u8],
    approx_bit_pos: usize,
    hard_limit_bit: usize,
    abort: &AtomicBool,
    tables: &mut DecodeTables,
) -> Option<usize> {
    let scan_end = (approx_bit_pos + (MAX_SYNC_SCAN_BYTES << 3)).min(hard_limit_bit);
    let scan_limit = scan_end.saturating_sub(128);
    if approx_bit_pos >= scan_limit || data.len() < 16 {
        return None;
    }

    // 48-bit (6-byte) SWAR scan: for each bit `k in 0..48` of a 64-bit little-endian word `w`,
    // bits `k..k+17` (BFINAL, BTYPE, HLIT, HDIST, HCLEN) all lie within `w`.
    let mut byte_pos = approx_bit_pos >> 3;
    let swar_end_byte = data.len().saturating_sub(21);
    while byte_pos <= swar_end_byte && (byte_pos << 3) < scan_limit {
        if (byte_pos & 511) < 6 && abort.load(Ordering::Relaxed) {
            return None;
        }
        let w = u64::from_le_bytes(data[byte_pos..byte_pos + 8].try_into().unwrap());
        // (w >> k) & 7 == 0b100 (BFINAL=0, BTYPE=10)
        // hlit_raw <= 29 iff bits (k+4..k+8) are not all 1
        // hdist_raw <= 29 iff bits (k+9..k+13) are not all 1
        let hlit_ok = !((w >> 4) & (w >> 5) & (w >> 6) & (w >> 7));
        let hdist_ok = !((w >> 9) & (w >> 10) & (w >> 11) & (w >> 12));
        let mut mask = (!w) & !(w >> 1) & (w >> 2) & hlit_ok & hdist_ok & ((1u64 << 48) - 1);

        let base_bit = byte_pos << 3;
        if base_bit < approx_bit_pos {
            mask &= !((1u64 << (approx_bit_pos - base_bit)) - 1);
        }
        if base_bit + 48 > scan_limit {
            let rem = scan_limit - base_bit;
            mask &= (1u64 << rem) - 1;
        }

        while mask != 0 {
            let tz = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            let cand_bit = base_bit + tz;
            let hclen = (((w >> (tz + 13)) & 0x0f) as u32) + 4;
            if check_cl_kraft_lut(data, cand_bit + 17, hclen)
                && let Some(split) =
                    verify_sync_candidate_with(data, cand_bit, data.len() << 3, abort, tables)
            {
                return Some(split);
            }
        }
        byte_pos += 6;
    }

    // Scalar tail for the final <= 5 bytes before `data.len() - 16`.
    let mut bit_pos = (byte_pos << 3).max(approx_bit_pos);
    while bit_pos < scan_limit {
        if (bit_pos & 4095) == 0 && abort.load(Ordering::Relaxed) {
            return None;
        }
        if quick_dynamic_header_check(data, bit_pos)
            && let Some(split) =
                verify_sync_candidate_with(data, bit_pos, data.len() << 3, abort, tables)
        {
            return Some(split);
        }
        bit_pos += 1;
    }
    None
}

/// Sync point of one chunk: a verified Dynamic-Huffman block start or, failing that, a symbol
/// boundary inside a fixed-Huffman block, at or after the chunk's planned start. Computed once,
/// by whichever of the chunk and its predecessor asks first, so that the predecessor can end
/// exactly where the chunk starts.
pub(super) struct SyncCell {
    from_byte: u64,
    pub(super) cell: OnceLock<Option<Pos>>,
    stats: Option<Arc<ParallelGzStats>>,
}

impl SyncCell {
    pub(super) fn new(from_byte: u64, stats: Option<Arc<ParallelGzStats>>) -> Self {
        Self {
            from_byte,
            cell: OnceLock::new(),
            stats,
        }
    }

    pub(super) fn get(&self, file: &File, file_len: u64, abort: &AtomicBool) -> Option<Pos> {
        if let Some(&pos) = self.cell.get() {
            return pos;
        }
        if abort.load(Ordering::Relaxed) {
            return None;
        }
        let stats = self.stats.as_deref();
        let t0 = stats::start(stats);
        let mut found_ns = None;
        let pos = *self.cell.get_or_init(|| {
            let t1 = stats::start(stats);
            let pos = find_sync_from(file, file_len, self.from_byte, abort);
            found_ns = t1.map(stats::ns_since);
            pos
        });
        if let (Some(s), Some(t0)) = (stats, t0) {
            let total = stats::ns_since(t0);
            match found_ns {
                Some(ns) => stats::add(&s.sync_find_ns, ns),
                None => stats::add(&s.sync_wait_ns, total),
            }
        }
        pos
    }
}

/// Fixed-Huffman symbols a candidate must decode cleanly before the symbol boundary after them
/// is used as a sync point. Fixed-Huffman parses resynchronize within a few symbols, so the
/// boundary is on the stream unless the candidate is not inside a fixed-Huffman block at all.
const FIXED_SYNC_SYMBOLS: usize = 4096;

/// Bit offsets tried as fixed-Huffman candidates before giving up.
const FIXED_SYNC_TRIES: usize = 64;

thread_local! {
    /// Reusable per-thread sync read buffer grown progressively across stages.
    static SYNC_BUF: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

/// Scans up to `MAX_SYNC_SCAN_BYTES` from `from_byte` using progressive `pread` stages
/// (64 KiB -> 256 KiB -> 768 KiB) and returns the first verified split point, or a symbol
/// boundary inside a fixed-Huffman block if no Dynamic-Huffman block start is found.
fn find_sync_from(file: &File, file_len: u64, from_byte: u64, abort: &AtomicBool) -> Option<Pos> {
    if abort.load(Ordering::Relaxed) {
        return None;
    }
    let avail = file_len.saturating_sub(from_byte);
    let max_len = avail.min((MAX_SYNC_SCAN_BYTES + SYNC_TRIAL_MARGIN) as u64) as usize;
    if max_len < 64 {
        return None;
    }
    let base = from_byte << 3;

    SYNC_BUF.with(|cell| {
        let mut owned = Vec::new();
        let mut guard = cell.try_borrow_mut().ok();
        let buf = guard.as_deref_mut().unwrap_or(&mut owned);

        with_decode_tables(|tables| {
            let mut loaded = 0usize;
            for &stage_cap in &SYNC_READ_STAGES {
                if abort.load(Ordering::Relaxed) {
                    return None;
                }
                let target = stage_cap.min(max_len);
                if target <= loaded {
                    continue;
                }
                buf.resize(target, 0);
                read_at(file, &mut buf[loaded..target], from_byte + loaded as u64).ok()?;
                loaded = target;

                let at_eof = from_byte + loaded as u64 >= file_len;
                let scan_bytes = if at_eof {
                    loaded.saturating_sub(8)
                } else if loaded >= max_len {
                    MAX_SYNC_SCAN_BYTES.min(loaded)
                } else {
                    loaded.saturating_sub(16 << 10)
                };
                if let Some(local) =
                    find_deflate_block_start_with(&buf[..loaded], 0, scan_bytes << 3, abort, tables)
                {
                    return Some(Pos::Block(base + local as u64));
                }
                if loaded >= max_len {
                    break;
                }
            }

            let mut out = Vec::new();
            (0..FIXED_SYNC_TRIES).find_map(|start| {
                if abort.load(Ordering::Relaxed) {
                    return None;
                }
                out.clear();
                match decode_fixed_body::<u16>(
                    &buf[..loaded],
                    start,
                    &mut out,
                    0,
                    true,
                    usize::MAX,
                    FIXED_SYNC_SYMBOLS,
                ) {
                    Ok((false, bit)) if out.len() >= FIXED_SYNC_SYMBOLS => {
                        Some(Pos::InFixed(base + bit as u64))
                    },
                    _ => None,
                }
            })
        })
    })
}
