//! RFC 1951 code tables, the canonical Huffman decoder (`FAST_BITS`-bit root table plus an exact
//! fallback for longer codes), and Dynamic-Huffman block header parsing.

use super::bits::BitReader;

/// RFC 1951 §3.2.7 code-length alphabet permutation order.
pub(super) const CL_ORDER: [usize; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];

/// RFC 1951 §3.2.5 length base values for symbols 257..=285.
pub(super) const LEN_BASE: [u16; 29] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131,
    163, 195, 227, 258,
];

/// RFC 1951 §3.2.5 length extra bits for symbols 257..=285.
pub(super) const LEN_EXTRA: [u8; 29] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];

/// RFC 1951 §3.2.5 distance base values for symbols 0..=29.
pub(super) const DIST_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
    2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
];

/// RFC 1951 §3.2.5 distance extra bits for symbols 0..=29.
pub(super) const DIST_EXTRA: [u8; 30] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13,
    13,
];

const FAST_BITS: u32 = 10;
const FAST_SIZE: usize = 1 << FAST_BITS;
const FAST_MASK: usize = FAST_SIZE - 1;

#[inline]
pub(super) fn reverse_bits(mut v: u32, n: u32) -> u32 {
    v = v.reverse_bits();
    v >> (32 - n)
}

pub(super) struct HuffTable {
    /// Entry: `(symbol << 5) | len`, or `0` if code length > `FAST_BITS` or invalid.
    fast: [u16; FAST_SIZE],
    /// Canonical decode tables for codes of length 1..=15 (MSB-first).
    count: [u16; 16],
    first_code: [u32; 16],
    first_sym: [u16; 16],
    symbols: [u16; 288],
    max_len: u8,
}

impl HuffTable {
    /// Validates Kraft inequality and constructs a canonical Huffman decoder.
    /// `allow_incomplete_single` permits 0-symbol or 1-symbol trees, where the single code is one
    /// bit long (RFC 1951 allows this for distance codes, and zlib also accepts a literal/length
    /// code that consists of the end-of-block code alone).
    fn build(lengths: &[u8], allow_incomplete_single: bool) -> Option<Self> {
        let mut count = [0u16; 16];
        let mut max_len = 0u8;
        let mut total_syms = 0usize;
        for &l in lengths {
            if l > 15 {
                return None;
            }
            if l > 0 {
                count[l as usize] += 1;
                if l > max_len {
                    max_len = l;
                }
                total_syms += 1;
            }
        }

        if total_syms == 0 {
            if allow_incomplete_single {
                return Some(Self {
                    fast: [0; FAST_SIZE],
                    count,
                    first_code: [0; 16],
                    first_sym: [0; 16],
                    symbols: [0; 288],
                    max_len: 0,
                });
            }
            return None;
        }

        // Exact Kraft inequality check.
        let mut left: i32 = 1;
        for &c in &count[1..=15] {
            left <<= 1;
            left -= i32::from(c);
            if left < 0 {
                return None; // Oversubscribed.
            }
        }
        if left > 0 && !(allow_incomplete_single && total_syms == 1 && count[1] == 1) {
            return None; // Undersubscribed.
        }

        let mut next_code = [0u32; 16];
        let mut first_code = [0u32; 16];
        let mut first_sym = [0u16; 16];
        let mut code = 0u32;
        let mut sym_off = 0u16;
        for len in 1..=15 {
            code = (code + u32::from(count[len - 1])) << 1;
            next_code[len] = code;
            first_code[len] = code;
            first_sym[len] = sym_off;
            sym_off += count[len];
        }

        let mut fast = [0u16; FAST_SIZE];
        let mut symbols = [0u16; 288];
        let mut offsets = first_sym;

        for (sym, &l) in lengths.iter().enumerate() {
            if l == 0 {
                continue;
            }
            let len = l as usize;
            let c = next_code[len];
            next_code[len] += 1;

            let idx = offsets[len] as usize;
            offsets[len] += 1;
            symbols[idx] = sym as u16;

            if u32::from(l) <= FAST_BITS {
                let rev = reverse_bits(c, u32::from(l)) as usize;
                let entry = ((sym as u16) << 5) | u16::from(l);
                let step = 1usize << len;
                let mut slot = rev;
                while slot < FAST_SIZE {
                    fast[slot] = entry;
                    slot += step;
                }
            }
        }

        Some(Self {
            fast,
            count,
            first_code,
            first_sym,
            symbols,
            max_len,
        })
    }

    pub(super) fn fixed_litlen() -> Self {
        let mut lens = [0u8; 288];
        lens[0..144].fill(8);
        lens[144..256].fill(9);
        lens[256..280].fill(7);
        lens[280..288].fill(8);
        Self::build(&lens, false).unwrap()
    }

    pub(super) fn fixed_dist() -> Self {
        let lens = [5u8; 32];
        Self::build(&lens, false).unwrap()
    }

    /// Whether the code has a single symbol (a one-bit code).
    pub(super) fn is_single_code(&self) -> bool {
        self.max_len == 1 && self.count[1] == 1
    }

    #[inline]
    pub(super) fn decode(&self, br: &mut BitReader<'_>) -> Option<u16> {
        if self.max_len == 0 {
            return None;
        }
        if br.bits_avail < 15 {
            br.refill();
        }
        let peek = (br.bit_buf as usize) & FAST_MASK;
        let entry = self.fast[peek];
        if entry != 0 {
            let len = u32::from(entry & 0x1f);
            if br.bits_avail < len {
                return None;
            }
            br.drop_bits(len);
            return Some(entry >> 5);
        }
        // Codes longer than `FAST_BITS`: assemble the code MSB-first, one bit at a time.
        let mut code = 0u32;
        for len in 1..=(self.max_len as usize) {
            let bit = br.read_bits(1)?;
            code = (code << 1) | bit;
            let cnt = u32::from(self.count[len]);
            if cnt > 0 {
                let base = self.first_code[len];
                if code >= base && code - base < cnt {
                    let idx = self.first_sym[len] as usize + (code - base) as usize;
                    return Some(self.symbols[idx]);
                }
            }
        }
        None
    }
}

/// Code lengths of one Dynamic-Huffman block header: literal/length lengths followed by distance
/// lengths, with `hlit` literal/length entries. Both trees are validated.
pub(super) struct DynamicLengths {
    pub(super) lens: [u8; 320],
    pub(super) hlit: usize,
    pub(super) total: usize,
}

/// Reads a Dynamic-Huffman block header (after `BFINAL` and `BTYPE`) and validates both trees.
pub(super) fn read_dynamic_lengths(br: &mut BitReader<'_>) -> Option<DynamicLengths> {
    let hdr = br.read_bits(14)?;
    let hlit = ((hdr & 0x1f) as usize) + 257;
    let hdist = (((hdr >> 5) & 0x1f) as usize) + 1;
    let hclen = (((hdr >> 10) & 0x0f) as usize) + 4;
    if hlit > 286 || hdist > 30 {
        return None;
    }

    let mut cl_lens = [0u8; 19];
    for &idx in &CL_ORDER[..hclen] {
        cl_lens[idx] = br.read_bits(3)? as u8;
    }
    let cl_table = HuffTable::build(&cl_lens, false)?;

    let total = hlit + hdist;
    let mut lens = [0u8; 320];
    let mut i = 0usize;
    while i < total {
        let sym = cl_table.decode(br)? as u8;
        match sym {
            0..=15 => {
                lens[i] = sym;
                i += 1;
            },
            16 => {
                if i == 0 {
                    return None;
                }
                let prev = lens[i - 1];
                let rep = (br.read_bits(2)? as usize) + 3;
                if i + rep > total {
                    return None;
                }
                lens[i..i + rep].fill(prev);
                i += rep;
            },
            17 => {
                let rep = (br.read_bits(3)? as usize) + 3;
                if i + rep > total {
                    return None;
                }
                lens[i..i + rep].fill(0);
                i += rep;
            },
            18 => {
                let rep = (br.read_bits(7)? as usize) + 11;
                if i + rep > total {
                    return None;
                }
                lens[i..i + rep].fill(0);
                i += rep;
            },
            _ => return None,
        }
    }

    // EOB (symbol 256) must have a non-zero code length in any valid DEFLATE block. A
    // literal/length code with EOB as its only symbol (one bit long) describes an empty block.
    if lens[256] == 0 {
        return None;
    }

    HuffTable::build(&lens[..hlit], true)?;
    HuffTable::build(&lens[hlit..total], true)?;
    Some(DynamicLengths { lens, hlit, total })
}

pub(super) fn decode_dynamic_trees(br: &mut BitReader<'_>) -> Option<(HuffTable, HuffTable)> {
    let d = read_dynamic_lengths(br)?;
    let litlen = HuffTable::build(&d.lens[..d.hlit], true)?;
    let dist = HuffTable::build(&d.lens[d.hlit..d.total], true)?;
    Some((litlen, dist))
}
