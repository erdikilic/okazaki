//! Table-driven DEFLATE decoding: into 16-bit symbols, where bytes of the unknown history before
//! a chunk become window markers, or into bytes after a known history; and a bit-serial
//! reference decoder that tests compare it against.

use std::sync::OnceLock;

use super::WINDOW_SIZE;
use super::bits::BitReader;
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
const LIT_TABLE_BITS: u32 = 11;
/// Root-table bits of the distance decode table; longer codes use subtables.
const DIST_TABLE_BITS: u32 = 8;

// Decode-table entry layout: code length in bits 0..5, extra-bit count in bits 5..10, kind in
// bits 10..13, and the symbol value (byte, length base, distance base, or subtable offset) in
// bits 16..32. For a subtable pointer, the length is the root-table bit count and the extra-bit
// count is the subtable's index width.
const KIND_LITERAL: u32 = 0;
const KIND_LENGTH: u32 = 1;
const KIND_END: u32 = 2;
const KIND_SUBTABLE: u32 = 3;
const KIND_INVALID: u32 = 4;
const KIND_DISTANCE: u32 = 5;

const fn table_entry(len: u32, extra: u32, kind: u32, value: u32) -> u32 {
    len | (extra << 5) | (kind << 10) | (value << 16)
}

#[inline(always)]
const fn entry_len(e: u32) -> u32 {
    e & 31
}

#[inline(always)]
const fn entry_extra(e: u32) -> u32 {
    (e >> 5) & 31
}

#[inline(always)]
const fn entry_kind(e: u32) -> u32 {
    (e >> 10) & 7
}

#[inline(always)]
const fn entry_value(e: u32) -> u32 {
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

/// Builds a two-level decode table for code lengths that already passed
/// [`HuffTable::build`](super::huffman::HuffTable::build). Slots not reached by any code hold
/// [`INVALID_ENTRY`].
fn build_decode_table(lens: &[u8], root_bits: u32, symbol_entry: fn(usize) -> u32) -> Vec<u32> {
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

    let root = 1usize << root_bits;
    let root_mask = (1u32 << root_bits) - 1;
    let mut table = vec![INVALID_ENTRY; root];
    let mut longest = vec![0u32; root];
    let mut codes = Vec::with_capacity(lens.len());
    for (sym, &l) in lens.iter().enumerate() {
        if l == 0 {
            continue;
        }
        let l = u32::from(l);
        let c = next[l as usize];
        next[l as usize] += 1;
        let rev = c.reverse_bits() >> (32 - l);
        codes.push((sym, l, rev));
        if l > root_bits {
            let p = (rev & root_mask) as usize;
            longest[p] = longest[p].max(l);
        }
    }

    let mut sub_offset = vec![0usize; root];
    for p in 0..root {
        if longest[p] > 0 {
            let bits = longest[p] - root_bits;
            sub_offset[p] = table.len();
            table[p] = table_entry(root_bits, bits, KIND_SUBTABLE, table.len() as u32);
            table.resize(table.len() + (1 << bits), INVALID_ENTRY);
        }
    }

    for (sym, l, rev) in codes {
        let base = symbol_entry(sym);
        if l <= root_bits {
            let e = base | l;
            let mut i = rev as usize;
            while i < root {
                table[i] = e;
                i += 1 << l;
            }
        } else {
            let p = (rev & root_mask) as usize;
            let size = 1usize << (longest[p] - root_bits);
            let e = base | (l - root_bits);
            let mut i = (rev >> root_bits) as usize;
            while i < size {
                table[sub_offset[p] + i] = e;
                i += 1 << (l - root_bits);
            }
        }
    }
    table
}

/// Literal/length and distance decode tables of one block.
pub(super) struct DecodeTables {
    litlen: Vec<u32>,
    dist: Vec<u32>,
}

impl DecodeTables {
    fn fixed() -> &'static Self {
        static FIXED: OnceLock<DecodeTables> = OnceLock::new();
        FIXED.get_or_init(|| {
            let mut lens = [0u8; 288];
            lens[0..144].fill(8);
            lens[144..256].fill(9);
            lens[256..280].fill(7);
            lens[280..288].fill(8);
            Self {
                litlen: build_decode_table(&lens, LIT_TABLE_BITS, litlen_entry),
                dist: build_decode_table(&[5u8; 32], DIST_TABLE_BITS, distance_entry),
            }
        })
    }

    fn dynamic(d: &DynamicLengths) -> Self {
        Self {
            litlen: build_decode_table(&d.lens[..d.hlit], LIT_TABLE_BITS, litlen_entry),
            dist: build_decode_table(&d.lens[d.hlit..d.total], DIST_TABLE_BITS, distance_entry),
        }
    }
}

/// Bit reader that refills eight bytes at a time and pads with zeros past the end of the data.
/// [`WideBits::bit_pos`] beyond `data.len() * 8` means the stream ran out.
struct WideBits<'a> {
    data: &'a [u8],
    pos: usize,
    buf: u64,
    left: u32,
}

impl<'a> WideBits<'a> {
    fn new(data: &'a [u8], bit: usize) -> Self {
        let mut b = Self {
            data,
            pos: bit >> 3,
            buf: 0,
            left: 0,
        };
        b.refill();
        let skip = (bit & 7) as u32;
        b.consume(skip);
        b
    }

    /// Ensures at least 56 bits are buffered. Bits above `left` always hold the following stream
    /// bits, so overlapping eight-byte loads are idempotent.
    #[inline(always)]
    fn refill(&mut self) {
        if let Some(bytes) = self.data.get(self.pos..self.pos + 8) {
            let w = u64::from_le_bytes(bytes.try_into().unwrap());
            self.buf |= w << self.left;
            self.pos += ((63 - self.left) >> 3) as usize;
            self.left |= 56;
        } else {
            while self.left <= 56 {
                if let Some(&byte) = self.data.get(self.pos) {
                    self.buf |= u64::from(byte) << self.left;
                }
                self.pos += 1;
                self.left += 8;
            }
        }
    }

    #[inline(always)]
    fn consume(&mut self, n: u32) {
        self.buf >>= n;
        self.left -= n;
    }

    #[inline(always)]
    fn peek(&self, n: u32) -> usize {
        (self.buf & ((1u64 << n) - 1)) as usize
    }

    fn bit_pos(&self) -> usize {
        (self.pos << 3) - self.left as usize
    }
}

/// Body of a block, as announced by its header.
pub(super) enum BlockBody {
    Stored,
    Fixed,
    Dynamic(DecodeTables),
}

/// Reads a block header (`BFINAL`, `BTYPE` and, for a Dynamic-Huffman block, its code lengths)
/// and returns `BFINAL` and the body kind. For a stored block, `br` is left after `BTYPE`.
pub(super) fn read_block_header(br: &mut BitReader<'_>) -> Option<(bool, BlockBody)> {
    let bfinal = br.read_bits(1)? == 1;
    let body = match br.read_bits(2)? {
        0 => BlockBody::Stored,
        1 => BlockBody::Fixed,
        2 => BlockBody::Dynamic(DecodeTables::dynamic(&read_dynamic_lengths(br)?)),
        _ => return None,
    };
    Some((bfinal, body))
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
    let block_header = br.bit_pos();
    let (bfinal, body) = read_block_header(br)?;
    let dynamic;
    let tables = match body {
        // Stored blocks carry no codes; the bit-serial path handles them directly.
        BlockBody::Stored => {
            *br = BitReader::from_bit_offset(br.data, block_header);
            return decode_stored_block(br, out);
        },
        BlockBody::Fixed => DecodeTables::fixed(),
        BlockBody::Dynamic(t) => {
            dynamic = t;
            &dynamic
        },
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
}

/// How [`decode_body`] ended.
const BODY_END_OF_BLOCK: bool = true;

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
    let end_bit = data.len() << 3;
    // A refill at or past `pause` ends decoding: past `end_bit` the data ran out, otherwise the
    // unstoppable decoder has reached `stop_bit`. Every iteration consumes at most 48 bits and a
    // refill happens whenever fewer than 48 are buffered, so at most 64 bits are read past the
    // last refill that was checked.
    let pause = if STOPPABLE {
        end_bit + 1
    } else {
        stop_bit.min(end_bit + 1)
    };
    let litlen = tables.litlen.as_slice();
    let dist = tables.dist.as_slice();
    let mut b = WideBits::new(data, bit);
    let mut pos = out.len();
    out.resize(pos + (16 << 10), T::default());

    // Each iteration writes at most 258 symbols plus a 16-symbol overcopy, inside the slack below.
    let result = loop {
        if out.len() - pos < 1024 {
            if !STOPPABLE && pos >= cap {
                break Ok(!BODY_END_OF_BLOCK);
            }
            out.resize(pos + (64 << 10), T::default());
        }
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
        let mut e = litlen[b.peek(LIT_TABLE_BITS)];
        if entry_kind(e) == KIND_SUBTABLE {
            b.consume(LIT_TABLE_BITS);
            e = litlen[entry_value(e) as usize + b.peek(entry_extra(e))];
        }
        b.consume(entry_len(e));
        match entry_kind(e) {
            KIND_LITERAL => {
                out[pos] = T::literal(entry_value(e) as u8);
                pos += 1;
                // Up to two more literals while a full 15-bit code is still buffered. A
                // stoppable decode checks its bounds before every symbol instead.
                for _ in 0..if STOPPABLE { 0 } else { 2 } {
                    if b.left < 15 {
                        break;
                    }
                    let e2 = litlen[b.peek(LIT_TABLE_BITS)];
                    if entry_kind(e2) != KIND_LITERAL {
                        break;
                    }
                    b.consume(entry_len(e2));
                    out[pos] = T::literal(entry_value(e2) as u8);
                    pos += 1;
                }
            },
            KIND_LENGTH => {
                let length = entry_value(e) as usize + b.peek(entry_extra(e));
                b.consume(entry_extra(e));
                let mut d = dist[b.peek(DIST_TABLE_BITS)];
                if entry_kind(d) == KIND_SUBTABLE {
                    b.consume(DIST_TABLE_BITS);
                    d = dist[entry_value(d) as usize + b.peek(entry_extra(d))];
                }
                if entry_kind(d) != KIND_DISTANCE {
                    break Err(BodyError::Invalid);
                }
                b.consume(entry_len(d));
                let distance = entry_value(d) as usize + b.peek(entry_extra(d));
                b.consume(entry_extra(d));
                if distance <= pos - floor {
                    let src = pos - distance;
                    if distance >= 16 {
                        // Copies 16 symbols per step through a register. Every step reads
                        // symbols that precede its own destination, and the surplus past
                        // `length` lies inside the slack and is overwritten later.
                        let mut k = 0;
                        while k < length {
                            let tmp: [T; 16] = out[src + k..src + k + 16].try_into().unwrap();
                            out[pos + k..pos + k + 16].copy_from_slice(&tmp);
                            k += 16;
                        }
                    } else if distance == 1 {
                        // Run of one symbol, e.g. PacBio HiFi `~` quality runs.
                        let v = out[pos - 1];
                        out[pos..pos + length].fill(v);
                    } else {
                        // Short period: each symbol repeats the one `distance` before it.
                        for k in 0..length {
                            out[pos + k] = out[src + k];
                        }
                    }
                } else {
                    // The copy starts before `out[floor]`: valid only as a reference into the
                    // unknown window before the chunk, where `floor` is 0.
                    if !window_ok || !T::MARKERS {
                        break Err(BodyError::BelowFloor);
                    }
                    let back = distance - pos;
                    if back > WINDOW_SIZE {
                        break Err(BodyError::Invalid);
                    }
                    let in_window = back.min(length);
                    for k in 0..in_window {
                        out[pos + k] = T::marker(WINDOW_SIZE - (back - k));
                    }
                    for k in in_window..length {
                        out[pos + k] = out[pos + k - distance];
                    }
                }
                pos += length;
            },
            KIND_END => break Ok(BODY_END_OF_BLOCK),
            _ => break Err(BodyError::Invalid),
        }
    };
    out.truncate(pos);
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
