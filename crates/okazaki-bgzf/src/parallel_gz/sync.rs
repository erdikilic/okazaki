//! Sync-point finder: locates verified Dynamic-Huffman block starts, or symbol boundaries
//! inside fixed-Huffman blocks, where a speculative chunk can start decoding.

use std::fs::File;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};

use super::WINDOW_SIZE;
use super::bits::BitReader;
use super::chunk::{Pos, read_at};
use super::huffman::{DIST_BASE, DIST_EXTRA, HuffTable, LEN_BASE, LEN_EXTRA, decode_dynamic_trees};
use super::inflate::decode_fixed_body;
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
    let hclen = (((w0 >> 13) & 0x0f) as usize) + 4;

    // Kraft check on the `hclen` 3-bit code lengths.
    let mut br = BitReader::from_bit_offset(data, bit_pos + 17);
    let mut bl_count = [0u8; 8];
    for _ in 0..hclen {
        let Some(v) = br.read_bits(3) else {
            return false;
        };
        bl_count[v as usize] += 1;
    }
    let mut left: i32 = 1;
    for &c in &bl_count[1..=7] {
        left = (left << 1) - i32::from(c);
        if left < 0 {
            return false;
        }
    }
    left == 0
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
pub(super) fn verify_sync_candidate(
    data: &[u8],
    bit_pos: usize,
    max_end_bit: usize,
    abort: &AtomicBool,
) -> Option<usize> {
    let mut br = BitReader::from_bit_offset(data, bit_pos);
    // Symbols decoded since the candidate, and the split point with the count at that point.
    let mut produced = 0usize;
    let mut steps = 0usize;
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
        let header_bit = br.bit_pos();
        if header_bit >= max_end_bit {
            return None;
        }
        let bfinal = br.read_bits(1)?;
        let btype = br.read_bits(2)?;
        if btype == 2 && blocks > 0 && split.is_none() {
            split = Some((header_bit, produced));
        }
        match btype {
            0 => {
                br.align_to_byte();
                let len = br.read_u16_aligned()?;
                let nlen = br.read_u16_aligned()?;
                if len != !nlen {
                    return None;
                }
                let next_bit = br.bit_pos() + (usize::from(len) << 3);
                if next_bit > max_end_bit {
                    return None;
                }
                br = BitReader::from_bit_offset(data, next_bit);
                produced += usize::from(len);
            },
            1 | 2 => {
                let (litlen, dist) = if btype == 1 {
                    (HuffTable::fixed_litlen(), HuffTable::fixed_dist())
                } else {
                    let (litlen, dist) = decode_dynamic_trees(&mut br)?;
                    // A trial accepts complete literal/length codes only (see the doc comment).
                    if litlen.is_single_code() {
                        return None;
                    }
                    (litlen, dist)
                };
                let block_start = produced;
                loop {
                    steps += 1;
                    if (steps & 4095) == 0 && abort.load(Ordering::Relaxed) {
                        return None;
                    }
                    if steps > MAX_VERIFY_STEPS_TOTAL
                        || (split.is_none() && steps > MAX_VERIFY_STEPS_BEFORE_SPLIT)
                    {
                        return None;
                    }
                    let sym = litlen.decode(&mut br)?;
                    if sym < 256 {
                        produced += 1;
                    } else if sym == 256 {
                        if blocks == 0 && produced == block_start {
                            return None;
                        }
                        break;
                    } else {
                        let lidx = (sym - 257) as usize;
                        if lidx >= 29 {
                            return None;
                        }
                        let length = usize::from(LEN_BASE[lidx])
                            + br.read_bits(u32::from(LEN_EXTRA[lidx]))? as usize;
                        let dsym = dist.decode(&mut br)? as usize;
                        if dsym >= 30 {
                            return None;
                        }
                        let distance = usize::from(DIST_BASE[dsym])
                            + br.read_bits(u32::from(DIST_EXTRA[dsym]))? as usize;
                        if distance > produced + WINDOW_SIZE {
                            return None;
                        }
                        produced += length;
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
            br.align_to_byte();
            let end_byte = br.bit_pos() >> 3;
            return split
                .filter(|_| end_byte + 8 == data.len())
                .map(|(bit, _)| bit);
        }
    }
    None
}

/// Scans candidate Dynamic Huffman block starts from `approx_bit_pos` and returns the split
/// point vouched for by the first one that passes [`verify_sync_candidate`].
pub(super) fn find_deflate_block_start(
    data: &[u8],
    approx_bit_pos: usize,
    hard_limit_bit: usize,
    abort: &AtomicBool,
) -> Option<usize> {
    let scan_end = (approx_bit_pos + (MAX_SYNC_SCAN_BYTES << 3)).min(hard_limit_bit);
    let mut bit_pos = approx_bit_pos;
    while bit_pos + 128 < scan_end {
        if (bit_pos & 4095) == 0 && abort.load(Ordering::Relaxed) {
            return None;
        }
        if quick_dynamic_header_check(data, bit_pos)
            && let Some(split) = verify_sync_candidate(data, bit_pos, data.len() << 3, abort)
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

/// Scans `MAX_SYNC_SCAN_BYTES` from `from_byte` and returns the first verified split point, or
/// a symbol boundary inside a fixed-Huffman block if no Dynamic-Huffman block start is found.
fn find_sync_from(file: &File, file_len: u64, from_byte: u64, abort: &AtomicBool) -> Option<Pos> {
    if abort.load(Ordering::Relaxed) {
        return None;
    }
    let avail = file_len.saturating_sub(from_byte);
    let len = avail.min((MAX_SYNC_SCAN_BYTES + SYNC_TRIAL_MARGIN) as u64) as usize;
    if len < 64 {
        return None;
    }
    let mut buf = vec![0u8; len];
    read_at(file, &mut buf, from_byte).ok()?;
    let scan = if from_byte + len as u64 >= file_len {
        len - 8
    } else {
        MAX_SYNC_SCAN_BYTES.min(len)
    };
    let base = from_byte << 3;
    if let Some(local) = find_deflate_block_start(&buf, 0, scan << 3, abort) {
        return Some(Pos::Block(base + local as u64));
    }
    let mut out = Vec::new();
    (0..FIXED_SYNC_TRIES).find_map(|start| {
        if abort.load(Ordering::Relaxed) {
            return None;
        }
        out.clear();
        match decode_fixed_body::<u16>(
            &buf,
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
}
