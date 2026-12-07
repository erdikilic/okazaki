//! Table-driven DEFLATE decoding: into 16-bit symbols, where bytes of the unknown history before
//! a chunk become window markers, or into bytes after a known history; and a bit-serial
//! reference decoder that tests compare it against.

use std::cell::RefCell;
use std::mem::size_of;
use std::ptr;
use std::sync::OnceLock;

use super::WINDOW_SIZE;
use super::bits::{BitReader, WideBits};
use super::huffman::{
    DIST_BASE, DIST_EXTRA, DynamicLengths, LEN_BASE, LEN_EXTRA, read_dynamic_lengths,
};
#[cfg(test)]
use super::huffman::{HuffTable, decode_dynamic_trees};

/// Marker symbol for byte `idx` of the 32 KiB window preceding a speculative chunk.
pub(super) const MARKER: u16 = 0x8000;

/// Output symbol of the Huffman body decoder: `u16` marker-decoder symbols, or `u8` bytes when
/// the history before the output is known.
pub(super) trait Symbol: Copy + Default {
    /// Whether references into the unknown 32 KiB window before the output are representable,
    /// as window markers.
    const MARKERS: bool;
    /// The symbol of literal byte `b`.
    fn literal(b: u8) -> Self;
    /// The window marker of byte `idx` of the window before the output. Called only if
    /// [`Self::MARKERS`] holds.
    fn marker(idx: usize) -> Self;
    /// Low byte of this symbol (exact for `u8`).
    fn as_u8(self) -> u8;
}

impl Symbol for u16 {
    const MARKERS: bool = true;

    #[inline(always)]
    fn literal(b: u8) -> Self {
        u16::from(b)
    }

    #[inline(always)]
    fn marker(idx: usize) -> Self {
        MARKER | idx as u16
    }

    #[inline(always)]
    fn as_u8(self) -> u8 {
        self as u8
    }
}

impl Symbol for u8 {
    const MARKERS: bool = false;

    #[inline(always)]
    fn literal(b: u8) -> Self {
        b
    }

    #[inline(always)]
    fn marker(_idx: usize) -> Self {
        0
    }

    #[inline(always)]
    fn as_u8(self) -> u8 {
        self
    }
}

/// Why a block body did not decode.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum BodyError {
    /// Invalid or truncated data.
    Invalid,
    /// A back-reference reaches below the output's floor, where no window applies.
    BelowFloor,
}

/// Root-table bits of the literal/length decode table; longer codes use subtables.
pub(super) const LIT_TABLE_BITS: u32 = 11;
const LIT_ROOT_SIZE: usize = 1 << LIT_TABLE_BITS;
pub(super) const LIT_TABLE_MASK: usize = LIT_ROOT_SIZE - 1;
/// Worst-case total entries for a 288-symbol, 15-bit Huffman tree with an 11-bit root:
/// 2048 root entries plus at most floor(288 * 16 / 5) = 921 subtable entries (2969 <= 3072).
const ENOUGH_LENS: usize = 3072;

/// Root-table bits of the distance decode table; longer codes use subtables.
pub(super) const DIST_TABLE_BITS: u32 = 9;
const DIST_ROOT_SIZE: usize = 1 << DIST_TABLE_BITS;
pub(super) const DIST_TABLE_MASK: usize = DIST_ROOT_SIZE - 1;
/// Worst-case total entries for a 32-symbol, 15-bit Huffman tree with a 9-bit root:
/// 512 root entries plus at most floor(32 * 64 / 7) = 292 subtable entries (804 <= 1024).
const ENOUGH_DISTS: usize = 1024;

// Decode-table entry layout: code length in bits 0..5, extra-bit count in bits 5..10, kind in
// bits 10..13, and the symbol value (byte, two packed literal bytes, length base, distance base,
// or subtable offset) in bits 16..32.
//
// For a subtable pointer, `len` is the root-table bit count and `extra` is the subtable's index
// width. For `KIND_LITERAL2`, `len` is the combined bit length `l1 + l2`, `extra` is the first
// symbol's bit length `l1`, bits 16..24 hold the first literal byte, and bits 24..32 hold the
// second literal byte.
pub(super) const KIND_LITERAL: u32 = 0;
pub(super) const KIND_LENGTH: u32 = 1;
pub(super) const KIND_END: u32 = 2;
pub(super) const KIND_SUBTABLE: u32 = 3;
pub(super) const KIND_INVALID: u32 = 4;
pub(super) const KIND_DISTANCE: u32 = 5;
pub(super) const KIND_LITERAL2: u32 = 6;

const fn table_entry(len: u32, extra: u32, kind: u32, value: u32) -> u32 {
    len | (extra << 5) | (kind << 10) | (value << 16)
}

#[inline(always)]
pub(super) const fn entry_len(e: u32) -> u32 {
    e & 31
}

#[inline(always)]
pub(super) const fn entry_extra(e: u32) -> u32 {
    (e >> 5) & 31
}

#[inline(always)]
pub(super) const fn entry_kind(e: u32) -> u32 {
    (e >> 10) & 7
}

#[inline(always)]
pub(super) const fn entry_value(e: u32) -> u32 {
    e >> 16
}

const INVALID_ENTRY: u32 = table_entry(0, 0, KIND_INVALID, 0);

fn litlen_entry(sym: usize) -> u32 {
    match sym {
        0..=255 => table_entry(0, 0, KIND_LITERAL, sym as u32),
        256 => table_entry(0, 0, KIND_END, 0),
        257..=285 => {
            let i = sym - 257;
            table_entry(
                0,
                u32::from(LEN_EXTRA[i]),
                KIND_LENGTH,
                u32::from(LEN_BASE[i]),
            )
        },
        _ => INVALID_ENTRY,
    }
}

fn distance_entry(sym: usize) -> u32 {
    if sym < 30 {
        table_entry(
            0,
            u32::from(DIST_EXTRA[sym]),
            KIND_DISTANCE,
            u32::from(DIST_BASE[sym]),
        )
    } else {
        INVALID_ENTRY
    }
}

/// Builds a two-level decode table in-place into `table` with zero heap allocations for code
/// lengths that already passed [`validate_kraft`](super::huffman::validate_kraft). Slots not
/// reached by any code hold [`INVALID_ENTRY`].
fn build_decode_table_into<const ROOT_BITS: u32, const ROOT_SIZE: usize, const MAX_SYMS: usize>(
    lens: &[u8],
    table: &mut [u32],
    symbol_entry: fn(usize) -> u32,
) {
    debug_assert_eq!(ROOT_SIZE, 1usize << ROOT_BITS);
    debug_assert!(lens.len() <= MAX_SYMS);

    let mut count = [0u32; 16];
    for &l in lens {
        count[usize::from(l)] += 1;
    }
    count[0] = 0;
    let mut next = [0u32; 16];
    let mut code = 0u32;
    for len in 1..16 {
        code = (code + count[len - 1]) << 1;
        next[len] = code;
    }

    let root_mask = (1u32 << ROOT_BITS) - 1;
    table[..ROOT_SIZE].fill(INVALID_ENTRY);
    let mut longest = [0u8; ROOT_SIZE];
    let mut codes = [(0u16, 0u8, 0u16); MAX_SYMS];
    let mut num_codes = 0usize;
    for (sym, &l) in lens.iter().enumerate() {
        if l == 0 {
            continue;
        }
        let lu = u32::from(l);
        let c = next[lu as usize];
        next[lu as usize] += 1;
        let rev = c.reverse_bits() >> (32 - lu);
        codes[num_codes] = (sym as u16, l, rev as u16);
        num_codes += 1;
        if lu > ROOT_BITS {
            let p = (rev & root_mask) as usize;
            if l > longest[p] {
                longest[p] = l;
            }
        }
    }

    let mut sub_offset = [0u16; ROOT_SIZE];
    let mut next_slot = ROOT_SIZE;
    for p in 0..ROOT_SIZE {
        if longest[p] > 0 {
            let bits = u32::from(longest[p]) - ROOT_BITS;
            let size = 1usize << bits;
            assert!(next_slot + size <= table.len());
            sub_offset[p] = next_slot as u16;
            table[p] = table_entry(ROOT_BITS, bits, KIND_SUBTABLE, next_slot as u32);
            table[next_slot..next_slot + size].fill(INVALID_ENTRY);
            next_slot += size;
        }
    }

    for &(sym, l, rev) in &codes[..num_codes] {
        let base = symbol_entry(usize::from(sym));
        let lu = u32::from(l);
        let rev = u32::from(rev);
        if lu <= ROOT_BITS {
            let e = base | lu;
            let step = 1usize << lu;
            let mut i = rev as usize;
            while i < ROOT_SIZE {
                table[i] = e;
                i += step;
            }
        } else {
            let p = (rev & root_mask) as usize;
            let sub_bits = u32::from(longest[p]) - ROOT_BITS;
            let size = 1usize << sub_bits;
            let sub_len = lu - ROOT_BITS;
            let e = base | sub_len;
            let step = 1usize << sub_len;
            let base_off = usize::from(sub_offset[p]);
            let mut i = (rev >> ROOT_BITS) as usize;
            while i < size {
                table[base_off + i] = e;
                i += step;
            }
        }
    }
}

/// Fuses pairs of consecutive short literals that both fit within [`LIT_TABLE_BITS`] bits into
/// [`KIND_LITERAL2`] root-table entries.
///
/// Iterates root slots in reverse order so `table[i >> l1]` still holds its single-symbol entry
/// whenever `i >> l1 <= i` is inspected.
fn build_double_literal_root(table: &mut [u32]) {
    for i in (0..LIT_ROOT_SIZE).rev() {
        let e1 = table[i];
        if entry_kind(e1) == KIND_LITERAL {
            let l1 = entry_len(e1);
            if l1 < LIT_TABLE_BITS {
                let e2 = table[i >> l1];
                if entry_kind(e2) == KIND_LITERAL {
                    let l2 = entry_len(e2);
                    let total = l1 + l2;
                    if total <= LIT_TABLE_BITS {
                        let b1 = entry_value(e1);
                        let b2 = entry_value(e2);
                        table[i] = table_entry(total, l1, KIND_LITERAL2, b1 | (b2 << 8));
                    }
                }
            }
        }
    }
}

/// Reusable literal/length and distance decode tables with fixed-capacity inline storage.
pub(super) struct DecodeTables {
    pub(super) litlen: [u32; ENOUGH_LENS],
    pub(super) dist: [u32; ENOUGH_DISTS],
}

impl DecodeTables {
    /// Allocates a blank table set on the heap (intended to be created once and reused across
    /// blocks via [`rebuild_dynamic`](Self::rebuild_dynamic)).
    pub(super) fn new_boxed() -> Box<Self> {
        Box::new(Self {
            litlen: [INVALID_ENTRY; ENOUGH_LENS],
            dist: [INVALID_ENTRY; ENOUGH_DISTS],
        })
    }

    pub(super) fn fixed() -> &'static Self {
        static FIXED: OnceLock<Box<DecodeTables>> = OnceLock::new();
        FIXED.get_or_init(|| {
            let mut lens = [0u8; 288];
            lens[0..144].fill(8);
            lens[144..256].fill(9);
            lens[256..280].fill(7);
            lens[280..288].fill(8);
            let mut t = Self::new_boxed();
            build_decode_table_into::<LIT_TABLE_BITS, LIT_ROOT_SIZE, 288>(
                &lens,
                &mut t.litlen,
                litlen_entry,
            );
            build_double_literal_root(&mut t.litlen);
            build_decode_table_into::<DIST_TABLE_BITS, DIST_ROOT_SIZE, 32>(
                &[5u8; 32],
                &mut t.dist,
                distance_entry,
            );
            t
        })
    }

    /// Rebuilds both tables in-place from validated dynamic block code lengths with zero heap
    /// allocations.
    pub(super) fn rebuild_dynamic(&mut self, d: &DynamicLengths) {
        build_decode_table_into::<LIT_TABLE_BITS, LIT_ROOT_SIZE, 288>(
            &d.lens[..d.hlit],
            &mut self.litlen,
            litlen_entry,
        );
        build_double_literal_root(&mut self.litlen);
        build_decode_table_into::<DIST_TABLE_BITS, DIST_ROOT_SIZE, 32>(
            &d.lens[d.hlit..d.total],
            &mut self.dist,
            distance_entry,
        );
    }
}

thread_local! {
    /// Per-thread reusable decode tables to avoid per-block and per-chunk heap allocations.
    static THREAD_TABLES: RefCell<Option<Box<DecodeTables>>> = const { RefCell::new(None) };
}

/// Runs `f` with a reusable [`DecodeTables`] buffer borrowed from thread-local storage, falling
/// back to a fresh heap buffer if this thread is already inside a re-entrant call.
pub(super) fn with_decode_tables<R>(f: impl FnOnce(&mut DecodeTables) -> R) -> R {
    THREAD_TABLES.with(|cell| {
        let mut owned = None;
        let mut guard = cell.try_borrow_mut().ok();
        let tables = match guard.as_deref_mut() {
            Some(slot) => slot.get_or_insert_with(DecodeTables::new_boxed).as_mut(),
            None => owned.insert(DecodeTables::new_boxed()).as_mut(),
        };
        f(tables)
    })
}

/// Kind of block body announced by a DEFLATE block header.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum BlockKind {
    Stored,
    Fixed,
    Dynamic,
}

/// Reads a block header (`BFINAL`, `BTYPE` and, for a Dynamic-Huffman block, its code lengths
/// rebuilt in-place into `tables`) and returns `BFINAL` and the body kind. For a stored block,
/// `br` is left after `BTYPE`.
pub(super) fn read_block_header_into(
    br: &mut BitReader<'_>,
    tables: &mut DecodeTables,
) -> Option<(bool, BlockKind)> {
    let bfinal = br.read_bits(1)? == 1;
    let kind = match br.read_bits(2)? {
        0 => BlockKind::Stored,
        1 => BlockKind::Fixed,
        2 => {
            let d = read_dynamic_lengths(br)?;
            tables.rebuild_dynamic(&d);
            BlockKind::Dynamic
        },
        _ => return None,
    };
    Some((bfinal, kind))
}

/// Decodes one DEFLATE block into 16-bit marker-decoder symbols: literals `0..=255` and
/// window markers (`MARKER | win_idx`) for bytes of the unknown 32 KiB history before `out[0]`.
/// Copies keep the symbol they copy.
///
/// Back-references may reach down to `out[floor]`; below that they are invalid unless
/// `window_ok` is set, in which case `floor` must be 0 and references into the 32 KiB before
/// `out[0]` yield markers. Returns `Some(bfinal)` on success; on `None` the contents of `out`
/// past its original length are unspecified.
#[cfg(test)]
pub(super) fn decode_one_block_markers(
    br: &mut BitReader<'_>,
    out: &mut Vec<u16>,
    floor: usize,
    window_ok: bool,
) -> Option<bool> {
    with_decode_tables(|dynamic| {
        let block_header = br.bit_pos();
        let (bfinal, kind) = read_block_header_into(br, dynamic)?;
        let tables: &DecodeTables = match kind {
            // Stored blocks carry no codes; the bit-serial path handles them directly.
            BlockKind::Stored => {
                *br = BitReader::from_bit_offset(br.data, block_header);
                return decode_stored_block(br, out);
            },
            BlockKind::Fixed => DecodeTables::fixed(),
            BlockKind::Dynamic => dynamic,
        };

        let (eob, bit) = decode_body::<u16, false>(
            br.data,
            br.bit_pos(),
            tables,
            out,
            floor,
            window_ok,
            usize::MAX,
            usize::MAX,
        )
        .ok()?;
        debug_assert!(eob);
        *br = BitReader::from_bit_offset(br.data, bit);
        Some(bfinal)
    })
}

/// How [`decode_body`] ended.
const BODY_END_OF_BLOCK: bool = true;

/// Minimum free capacity required at the start of any loop iteration in [`decode_body`].
/// Every iteration writes at most 2 literals + 258 match symbols + 16 wild-overcopy slack
/// (276 <= 512).
const FAST_OUT_SLACK: usize = 512;

/// Copies an LZ77 match of `length` symbols from `dst - distance` to `dst`, using wild word
/// copies into reserved output slack past `dst + length`.
///
/// # Safety
///
/// - `distance >= 1` and `dst.sub(distance)..dst` must be initialized, valid readable memory within
///   the same allocation as `dst`.
/// - `dst..dst.add(length + 16)` (and at least `dst..dst.add(16)`) must be valid writable memory
///   within the same allocation.
#[inline(always)]
unsafe fn copy_match<T: Symbol>(dst: *mut T, distance: usize, length: usize) {
    if distance >= 16 {
        // SAFETY: `distance >= 16`, so `src..src + 16` never overlaps `d..d + 16` and reads only
        // initialized symbols strictly before `d`. Surplus writes past `end` stay within the
        // 16-symbol slack guaranteed by the caller.
        unsafe {
            let mut src = dst.sub(distance);
            let mut d = dst;
            let end = dst.add(length);
            loop {
                ptr::copy_nonoverlapping(src, d, 16);
                src = src.add(16);
                d = d.add(16);
                if d >= end {
                    break;
                }
            }
        }
    } else if distance >= 8 {
        // SAFETY: `distance >= 8`, so each 8-symbol copy is non-overlapping and reads only
        // initialized symbols strictly before `d`; surplus writes stay within the 16-symbol slack.
        unsafe {
            let mut src = dst.sub(distance);
            let mut d = dst;
            let end = dst.add(length);
            loop {
                ptr::copy_nonoverlapping(src, d, 8);
                src = src.add(8);
                d = d.add(8);
                if d >= end {
                    break;
                }
            }
        }
    } else if distance == 1 {
        // Run of a single symbol (e.g. binned quality runs).
        // SAFETY: `dst.sub(1)` is initialized and `dst..dst.add(length + 8)` is writable.
        unsafe {
            let v = *dst.sub(1);
            if size_of::<T>() == 1 {
                ptr::write_bytes(dst, v.as_u8(), length);
            } else {
                let pattern = [v; 8];
                let mut d = dst;
                let end = dst.add(length);
                while d < end {
                    ptr::copy_nonoverlapping(pattern.as_ptr(), d, 8);
                    d = d.add(8);
                }
            }
        }
    } else {
        // Short period `distance in 2..8`: double the period in `dst` until `period >= 8`
        // (writing at most 14 symbols), then stream 8-symbol non-overlapping copies.
        // SAFETY: `dst.sub(distance)..dst` is initialized; doubling writes at most `2 * 7 = 14`
        // symbols (within the 16-symbol slack even for `length == 3`), and the subsequent 8-symbol
        // loop maintains `d - s == period >= 8` so source and destination never overlap.
        unsafe {
            let src = dst.sub(distance);
            ptr::copy_nonoverlapping(src, dst, distance);
            let mut period = distance;
            while period < 8 {
                ptr::copy_nonoverlapping(dst, dst.add(period), period);
                period <<= 1;
            }
            let end = dst.add(length);
            let mut d = dst.add(period);
            let mut s = dst;
            while d < end {
                ptr::copy_nonoverlapping(s, d, 8);
                s = s.add(8);
                d = d.add(8);
            }
        }
    }
}

/// Decodes the symbols of a Huffman-coded block body starting at bit `bit` of `data` into
/// marker-decoder symbols: literals `0..=255` and window markers (`MARKER | win_idx`) for bytes
/// of the unknown 32 KiB history before `out[0]`. Copies keep the symbol they copy. With `u8`
/// symbols the output holds bytes, and the known history is part of `out`.
///
/// Back-references may reach down to `out[floor]`; below that they are invalid
/// ([`BodyError::BelowFloor`]) unless `window_ok` is set, in which case `floor` must be 0, the
/// symbol type must have [`Symbol::MARKERS`], and references into the 32 KiB before `out[0]`
/// yield markers.
///
/// Decoding also ends at a symbol boundary once it reaches `stop_bit` or `out` holds `cap`
/// symbols. With `STOPPABLE` both bounds are exact: decoding ends at the first symbol boundary at
/// or after `stop_bit`, or as soon as `out` holds at least `cap` symbols. Without it they are
/// checked between batches of symbols: decoding ends at a symbol boundary at or after `stop_bit`
/// without reading any bit at or past `stop_bit + 64`, or once `out` holds at least `cap`
/// symbols, at most 64 Ki symbols later.
///
/// Returns whether the end-of-block code was decoded ([`BODY_END_OF_BLOCK`]) and the bit
/// position after the last decoded symbol. On an error the contents of `out` past its original
/// length are unspecified.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn decode_body<T: Symbol, const STOPPABLE: bool>(
    data: &[u8],
    bit: usize,
    tables: &DecodeTables,
    out: &mut Vec<T>,
    floor: usize,
    window_ok: bool,
    stop_bit: usize,
    cap: usize,
) -> Result<(bool, usize), BodyError> {
    debug_assert!(!window_ok || floor == 0);
    let end_bit = data.len() << 3;
    // A refill at or past `pause` ends decoding: past `end_bit` the data ran out, otherwise the
    // unstoppable decoder has reached `stop_bit`. Every iteration consumes at most 55 bits and a
    // refill leaves at least 56 bits buffered, so at most 64 bits are read past the last checked
    // refill.
    let pause = if STOPPABLE {
        end_bit + 1
    } else {
        stop_bit.min(end_bit + 1)
    };
    let fast_in_bytes = (pause >> 3).min(data.len()).saturating_sub(16);
    let data_ptr = data.as_ptr();
    // SAFETY: `fast_in_bytes <= data.len()`, so `in_fast_end` lies within `data` (or at its end).
    let in_fast_end = unsafe { data_ptr.add(fast_in_bytes) };

    let litlen = tables.litlen.as_slice();
    let dist = tables.dist.as_slice();
    let mut b = WideBits::new(data, bit);
    let mut pos = out.len();
    if out.capacity() - pos < (16 << 10) {
        out.reserve(16 << 10);
    }
    let mut out_base = out.as_mut_ptr();
    let mut out_cap = out.capacity();

    let result = 'outer: loop {
        if out_cap - pos <= FAST_OUT_SLACK {
            if !STOPPABLE && pos >= cap {
                break Ok(!BODY_END_OF_BLOCK);
            }
            // SAFETY: all symbols in `0..pos` have been initialized and `pos <= out_cap`.
            unsafe { out.set_len(pos) };
            out.reserve(64 << 10);
            out_base = out.as_mut_ptr();
            out_cap = out.capacity();
        }
        if !STOPPABLE && pos >= cap {
            break Ok(!BODY_END_OF_BLOCK);
        }

        // Fast loop: unconditional branchless 8-byte LE refill, double-literal root lookup with
        // 4-literal unroll and length carry-over, and unchecked fixed-size root indexing.
        if !STOPPABLE && fast_in_bytes > 0 && b.pos <= fast_in_bytes {
            let out_fast_limit = cap.min(out_cap - FAST_OUT_SLACK);
            debug_assert!(pos < out_fast_limit);
            // SAFETY: `b.pos <= fast_in_bytes <= data.len().saturating_sub(16) <= data.len()`.
            let mut in_ptr = unsafe { data_ptr.add(b.pos) };
            let mut buf = b.buf;
            let mut left = b.left;

            while in_ptr <= in_fast_end && pos < out_fast_limit {
                // SAFETY: `in_ptr <= in_fast_end` leaves at least 16 readable bytes in `data`, so
                // an 8-byte unaligned load is in bounds and advancing by at most 7 bytes stays
                // strictly within `data`.
                let word = unsafe { in_ptr.cast::<u64>().read_unaligned().to_le() };
                buf |= word << left;
                // SAFETY: `((63 - left) >> 3) <= 7`, keeping `in_ptr` within `data`.
                in_ptr = unsafe { in_ptr.add(((63 - left) >> 3) as usize) };
                left |= 56;

                // SAFETY: masked index `< LIT_ROOT_SIZE <= litlen.len()`.
                let mut e = unsafe { *litlen.get_unchecked((buf as usize) & LIT_TABLE_MASK) };
                let mut kind = entry_kind(e);

                if kind == KIND_LITERAL2 {
                    let val = entry_value(e);
                    let len = entry_len(e);
                    buf >>= len;
                    left -= len;
                    // SAFETY: `pos < out_fast_limit <= out_cap - FAST_OUT_SLACK`.
                    unsafe {
                        out_base.add(pos).write(T::literal(val as u8));
                        out_base.add(pos + 1).write(T::literal((val >> 8) as u8));
                    }
                    pos += 2;

                    // Second root lookup: up to 4 literals per refill, or carry-over into a match
                    // with `left >= 56 - 11 = 45 >= 11 + 5 + 15 + 13 = 44`.
                    // SAFETY: masked index `< LIT_ROOT_SIZE <= litlen.len()`.
                    e = unsafe { *litlen.get_unchecked((buf as usize) & LIT_TABLE_MASK) };
                    kind = entry_kind(e);
                    if kind == KIND_LITERAL2 {
                        let val2 = entry_value(e);
                        let len2 = entry_len(e);
                        buf >>= len2;
                        left -= len2;
                        // SAFETY: `pos + 2 <= prev_pos + 4 < out_cap`.
                        unsafe {
                            out_base.add(pos).write(T::literal(val2 as u8));
                            out_base.add(pos + 1).write(T::literal((val2 >> 8) as u8));
                        }
                        pos += 2;
                        continue;
                    } else if kind == KIND_LITERAL {
                        let len2 = entry_len(e);
                        buf >>= len2;
                        left -= len2;
                        // SAFETY: `pos + 1 <= prev_pos + 3 < out_cap`.
                        unsafe {
                            out_base.add(pos).write(T::literal(entry_value(e) as u8));
                        }
                        pos += 1;
                        continue;
                    } else if kind != KIND_LENGTH {
                        continue;
                    }
                } else if kind == KIND_LITERAL {
                    let len = entry_len(e);
                    buf >>= len;
                    left -= len;
                    // SAFETY: `pos < out_fast_limit <= out_cap - FAST_OUT_SLACK`.
                    unsafe {
                        out_base.add(pos).write(T::literal(entry_value(e) as u8));
                    }
                    pos += 1;

                    // SAFETY: masked index `< LIT_ROOT_SIZE <= litlen.len()`.
                    e = unsafe { *litlen.get_unchecked((buf as usize) & LIT_TABLE_MASK) };
                    kind = entry_kind(e);
                    if kind == KIND_LITERAL2 {
                        let val2 = entry_value(e);
                        let len2 = entry_len(e);
                        buf >>= len2;
                        left -= len2;
                        // SAFETY: `pos + 2 <= prev_pos + 3 < out_cap`.
                        unsafe {
                            out_base.add(pos).write(T::literal(val2 as u8));
                            out_base.add(pos + 1).write(T::literal((val2 >> 8) as u8));
                        }
                        pos += 2;
                        continue;
                    } else if kind == KIND_LITERAL {
                        let len2 = entry_len(e);
                        buf >>= len2;
                        left -= len2;
                        // SAFETY: `pos + 1 <= prev_pos + 2 < out_cap`.
                        unsafe {
                            out_base.add(pos).write(T::literal(entry_value(e) as u8));
                        }
                        pos += 1;
                        continue;
                    } else if kind != KIND_LENGTH {
                        continue;
                    }
                } else if kind == KIND_SUBTABLE {
                    buf >>= LIT_TABLE_BITS;
                    left -= LIT_TABLE_BITS;
                    let sub_idx =
                        entry_value(e) as usize + ((buf & ((1u64 << entry_extra(e)) - 1)) as usize);
                    // SAFETY: `build_decode_table_into` asserts every subtable slice fits in
                    // `litlen`.
                    e = unsafe { *litlen.get_unchecked(sub_idx) };
                    kind = entry_kind(e);
                    if kind == KIND_LITERAL {
                        let len = entry_len(e);
                        buf >>= len;
                        left -= len;
                        // SAFETY: `pos < out_fast_limit <= out_cap - FAST_OUT_SLACK`.
                        unsafe {
                            out_base.add(pos).write(T::literal(entry_value(e) as u8));
                        }
                        pos += 1;
                        continue;
                    }
                }

                if kind == KIND_LENGTH {
                    let len_bits = entry_len(e);
                    buf >>= len_bits;
                    left -= len_bits;
                    let extra = entry_extra(e);
                    let length = entry_value(e) as usize + ((buf & ((1u64 << extra) - 1)) as usize);
                    buf >>= extra;
                    left -= extra;

                    // SAFETY: masked index `< DIST_ROOT_SIZE <= dist.len()`.
                    let mut d = unsafe { *dist.get_unchecked((buf as usize) & DIST_TABLE_MASK) };
                    if entry_kind(d) == KIND_SUBTABLE {
                        buf >>= DIST_TABLE_BITS;
                        left -= DIST_TABLE_BITS;
                        let sub_idx = entry_value(d) as usize
                            + ((buf & ((1u64 << entry_extra(d)) - 1)) as usize);
                        // SAFETY: `build_decode_table_into` asserts every subtable slice fits in
                        // `dist`.
                        d = unsafe { *dist.get_unchecked(sub_idx) };
                    }
                    if entry_kind(d) != KIND_DISTANCE {
                        // SAFETY: `in_ptr` stays within `data` and `>= data_ptr`.
                        b.pos = unsafe { in_ptr.offset_from(data_ptr) as usize };
                        b.buf = buf;
                        b.left = left;
                        break 'outer Err(BodyError::Invalid);
                    }
                    let d_len = entry_len(d);
                    buf >>= d_len;
                    left -= d_len;
                    let d_extra = entry_extra(d);
                    let distance =
                        entry_value(d) as usize + ((buf & ((1u64 << d_extra) - 1)) as usize);
                    buf >>= d_extra;
                    left -= d_extra;

                    if distance <= pos - floor {
                        // SAFETY: `distance >= 1` (`DIST_BASE[0] == 1`), `distance <= pos`, and
                        // `out_cap - pos >= FAST_OUT_SLACK - 2 >= 258 + 16`.
                        unsafe { copy_match(out_base.add(pos), distance, length) };
                    } else {
                        if !window_ok || !T::MARKERS {
                            // SAFETY: `in_ptr` stays within `data` and `>= data_ptr`.
                            b.pos = unsafe { in_ptr.offset_from(data_ptr) as usize };
                            b.buf = buf;
                            b.left = left;
                            break 'outer Err(BodyError::BelowFloor);
                        }
                        let back = distance - pos;
                        if back > WINDOW_SIZE {
                            // SAFETY: `in_ptr` stays within `data` and `>= data_ptr`.
                            b.pos = unsafe { in_ptr.offset_from(data_ptr) as usize };
                            b.buf = buf;
                            b.left = left;
                            break 'outer Err(BodyError::Invalid);
                        }
                        let in_window = back.min(length);
                        // SAFETY: `pos + length <= out_cap` and `pos + k >= distance` for `k >=
                        // in_window`.
                        unsafe {
                            for k in 0..in_window {
                                out_base
                                    .add(pos + k)
                                    .write(T::marker(WINDOW_SIZE - (back - k)));
                            }
                            for k in in_window..length {
                                let v = *out_base.add(pos + k - distance);
                                out_base.add(pos + k).write(v);
                            }
                        }
                    }
                    pos += length;
                } else if kind == KIND_END {
                    let len = entry_len(e);
                    buf >>= len;
                    left -= len;
                    // SAFETY: `in_ptr` stays within `data` and `>= data_ptr`.
                    b.pos = unsafe { in_ptr.offset_from(data_ptr) as usize };
                    b.buf = buf;
                    b.left = left;
                    break 'outer Ok(BODY_END_OF_BLOCK);
                } else {
                    // SAFETY: `in_ptr` stays within `data` and `>= data_ptr`.
                    b.pos = unsafe { in_ptr.offset_from(data_ptr) as usize };
                    b.buf = buf;
                    b.left = left;
                    break 'outer Err(BodyError::Invalid);
                }
            }

            // SAFETY: `in_ptr` stays within `data` and `>= data_ptr`.
            b.pos = unsafe { in_ptr.offset_from(data_ptr) as usize };
            b.buf = buf;
            b.left = left;
            continue;
        }

        // Safe tail / exact-stop path: handles the last <= 16 bytes before `pause`/`end_bit` and
        // all `STOPPABLE` single-symbol-bounded decodes.
        if STOPPABLE && (b.bit_pos() >= stop_bit || pos >= cap) {
            break Ok(!BODY_END_OF_BLOCK);
        }
        // A length/distance pair needs at most 15 + 5 + 15 + 13 = 48 bits.
        if b.left < 48 {
            b.refill();
            let at = b.bit_pos();
            if at >= pause {
                break if at > end_bit {
                    Err(BodyError::Invalid)
                } else {
                    Ok(!BODY_END_OF_BLOCK)
                };
            }
        }
        // SAFETY: masked index `< LIT_ROOT_SIZE <= litlen.len()`.
        let mut e = unsafe { *litlen.get_unchecked((b.buf as usize) & LIT_TABLE_MASK) };
        let kind = entry_kind(e);
        if kind == KIND_LITERAL2 {
            // Decode only the first literal of the packed pair so exact stop/EOF boundaries
            // are checked between every symbol.
            b.consume(entry_extra(e));
            // SAFETY: `out_cap - pos >= FAST_OUT_SLACK`.
            unsafe {
                out_base.add(pos).write(T::literal(entry_value(e) as u8));
            }
            pos += 1;
            continue;
        }
        if kind == KIND_SUBTABLE {
            b.consume(LIT_TABLE_BITS);
            let sub_idx = entry_value(e) as usize + b.peek(entry_extra(e));
            // SAFETY: `build_decode_table_into` asserts every subtable slice fits in `litlen`.
            e = unsafe { *litlen.get_unchecked(sub_idx) };
        }
        b.consume(entry_len(e));
        match entry_kind(e) {
            KIND_LITERAL => {
                // SAFETY: `out_cap - pos >= FAST_OUT_SLACK`.
                unsafe {
                    out_base.add(pos).write(T::literal(entry_value(e) as u8));
                }
                pos += 1;
            },
            KIND_LENGTH => {
                let length = entry_value(e) as usize + b.peek(entry_extra(e));
                b.consume(entry_extra(e));
                // SAFETY: masked index `< DIST_ROOT_SIZE <= dist.len()`.
                let mut d = unsafe { *dist.get_unchecked((b.buf as usize) & DIST_TABLE_MASK) };
                if entry_kind(d) == KIND_SUBTABLE {
                    b.consume(DIST_TABLE_BITS);
                    let sub_idx = entry_value(d) as usize + b.peek(entry_extra(d));
                    // SAFETY: `build_decode_table_into` asserts every subtable slice fits in
                    // `dist`.
                    d = unsafe { *dist.get_unchecked(sub_idx) };
                }
                if entry_kind(d) != KIND_DISTANCE {
                    break Err(BodyError::Invalid);
                }
                b.consume(entry_len(d));
                let distance = entry_value(d) as usize + b.peek(entry_extra(d));
                b.consume(entry_extra(d));
                if distance <= pos - floor {
                    // SAFETY: `distance >= 1`, `distance <= pos`, and `out_cap - pos >= 512 >=
                    // 274`.
                    unsafe { copy_match(out_base.add(pos), distance, length) };
                } else {
                    if !window_ok || !T::MARKERS {
                        break Err(BodyError::BelowFloor);
                    }
                    let back = distance - pos;
                    if back > WINDOW_SIZE {
                        break Err(BodyError::Invalid);
                    }
                    let in_window = back.min(length);
                    // SAFETY: `pos + length <= out_cap` and `pos + k >= distance` for `k >=
                    // in_window`.
                    unsafe {
                        for k in 0..in_window {
                            out_base
                                .add(pos + k)
                                .write(T::marker(WINDOW_SIZE - (back - k)));
                        }
                        for k in in_window..length {
                            let v = *out_base.add(pos + k - distance);
                            out_base.add(pos + k).write(v);
                        }
                    }
                }
                pos += length;
            },
            KIND_END => break Ok(BODY_END_OF_BLOCK),
            _ => break Err(BodyError::Invalid),
        }
    };
    // SAFETY: every element in `0..pos` was written before reaching this point and `pos <=
    // out_cap`.
    unsafe { out.set_len(pos) };
    let eob = result?;
    if b.bit_pos() > end_bit {
        return Err(BodyError::Invalid);
    }
    Ok((eob, b.bit_pos()))
}

/// Decodes Dynamic-Huffman symbols with `tables` from inside a block body; see
/// [`decode_body`] without `STOPPABLE`.
#[allow(clippy::too_many_arguments)]
pub(super) fn decode_dynamic_body<T: Symbol>(
    data: &[u8],
    bit: usize,
    tables: &DecodeTables,
    out: &mut Vec<T>,
    floor: usize,
    window_ok: bool,
    stop_bit: usize,
    cap: usize,
) -> Result<(bool, usize), BodyError> {
    decode_body::<T, false>(data, bit, tables, out, floor, window_ok, stop_bit, cap)
}

/// Decodes Dynamic-Huffman symbols with `tables` from inside a block body, ending exactly at
/// the first symbol boundary at or after `stop_bit`; see [`decode_body`] with `STOPPABLE`.
#[allow(clippy::too_many_arguments)]
pub(super) fn decode_dynamic_body_exact<T: Symbol>(
    data: &[u8],
    bit: usize,
    tables: &DecodeTables,
    out: &mut Vec<T>,
    floor: usize,
    window_ok: bool,
    stop_bit: usize,
    cap: usize,
) -> Result<(bool, usize), BodyError> {
    decode_body::<T, true>(data, bit, tables, out, floor, window_ok, stop_bit, cap)
}

/// Decodes fixed-Huffman symbols from inside a block body; see [`decode_body`] with
/// `STOPPABLE`.
pub(super) fn decode_fixed_body<T: Symbol>(
    data: &[u8],
    bit: usize,
    out: &mut Vec<T>,
    floor: usize,
    window_ok: bool,
    stop_bit: usize,
    cap: usize,
) -> Result<(bool, usize), BodyError> {
    decode_body::<T, true>(
        data,
        bit,
        DecodeTables::fixed(),
        out,
        floor,
        window_ok,
        stop_bit,
        cap,
    )
}

/// Decodes one stored block (positioned at its header) into literal symbols.
pub(super) fn decode_stored_block<T: Symbol>(
    br: &mut BitReader<'_>,
    out: &mut Vec<T>,
) -> Option<bool> {
    let bfinal = br.read_bits(1)? == 1;
    br.read_bits(2)?;
    br.align_to_byte();
    let len = br.read_u16_aligned()?;
    let nlen = br.read_u16_aligned()?;
    if len != !nlen {
        return None;
    }
    let start_byte = br.bit_pos() >> 3;
    let end_byte = start_byte + usize::from(len);
    let bytes = br.data.get(start_byte..end_byte)?;
    out.extend(bytes.iter().map(|&b| T::literal(b)));
    *br = BitReader::from_bit_offset(br.data, end_byte << 3);
    Some(bfinal)
}

/// Bit-serial reference for [`decode_one_block_markers`], used to cross-check it in tests.
#[cfg(test)]
pub(super) fn decode_one_block_markers_reference(
    br: &mut BitReader<'_>,
    out: &mut Vec<u16>,
    floor: usize,
    window_ok: bool,
) -> Option<bool> {
    let bfinal = br.read_bits(1)? == 1;
    let btype = br.read_bits(2)?;

    match btype {
        0 => {
            br.align_to_byte();
            let len = br.read_u16_aligned()?;
            let nlen = br.read_u16_aligned()?;
            if len != !nlen {
                return None;
            }
            let start_byte = br.bit_pos() >> 3;
            let end_byte = start_byte + usize::from(len);
            if end_byte > br.data.len() {
                return None;
            }
            out.reserve(usize::from(len));
            for &b in &br.data[start_byte..end_byte] {
                out.push(u16::from(b));
            }
            *br = BitReader::from_bit_offset(br.data, end_byte << 3);
            Some(bfinal)
        },
        1 | 2 => {
            let (litlen, dist) = if btype == 1 {
                (HuffTable::fixed_litlen(), HuffTable::fixed_dist())
            } else {
                decode_dynamic_trees(br)?
            };
            loop {
                let sym = litlen.decode(br)?;
                if sym < 256 {
                    out.push(sym);
                } else if sym == 256 {
                    return Some(bfinal);
                } else {
                    let lidx = (sym - 257) as usize;
                    if lidx >= 29 {
                        return None;
                    }
                    let length = usize::from(LEN_BASE[lidx])
                        + br.read_bits(u32::from(LEN_EXTRA[lidx]))? as usize;
                    let dsym = dist.decode(br)? as usize;
                    if dsym >= 30 {
                        return None;
                    }
                    let distance = usize::from(DIST_BASE[dsym])
                        + br.read_bits(u32::from(DIST_EXTRA[dsym]))? as usize;

                    for _ in 0..length {
                        let c = out.len();
                        let val = if distance <= c - floor {
                            out[c - distance]
                        } else {
                            if !window_ok {
                                return None;
                            }
                            let back = distance - c;
                            if back > WINDOW_SIZE {
                                return None;
                            }
                            MARKER | (WINDOW_SIZE - back) as u16
                        };
                        out.push(val);
                    }
                }
            }
        },
        _ => None,
    }
}
