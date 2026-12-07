//! fqzcomp quality score decoder (CRAM 3.1 block compression method 7).
//!
//! Quality values are arithmetic coded with a context built from the previous qualities of the
//! read, the position within the read, the number of quality changes so far and an optional
//! per-read selector. Read lengths, duplicate flags and reversal flags are coded in the same
//! stream, so the block decodes without information from the CRAM records.

use std::io;

use super::arith::{Model, RangeDecoder};
use crate::num::{invalid_data, read_u8, read_u16_le, read_uint7_usize, split_off, stream_size};

const VERSION: u8 = 5;

const GFLAG_MULTI_PARAM: u8 = 0x01;
const GFLAG_HAVE_STAB: u8 = 0x02;
const GFLAG_DO_REV: u8 = 0x04;

const PFLAG_DO_DEDUP: u8 = 0x02;
const PFLAG_DO_LEN: u8 = 0x04;
const PFLAG_DO_SEL: u8 = 0x08;
const PFLAG_HAVE_QMAP: u8 = 0x10;
const PFLAG_HAVE_PTAB: u8 = 0x20;
const PFLAG_HAVE_DTAB: u8 = 0x40;
const PFLAG_HAVE_QTAB: u8 = 0x80;

const CTX_SIZE: usize = 1 << 16;

/// One parameter block; tables are stored already shifted into their context position.
struct Param {
    context: u32,
    flags: u8,
    qbits: u32,
    qshift: u32,
    qloc: u32,
    sloc: u32,
    qmap: [u8; 256],
    qtab: [u32; 256],
    ptab: Vec<u32>,
    dtab: [u32; 256],
}

/// RLE decoder for the byte stream of an fqzcomp lookup table.
///
/// Whenever two consecutive bytes are equal, the following byte gives the number of additional
/// copies of that byte. State is preserved across all bytes read, including continuation bytes
/// after a `255` run segment.
struct TableRle<'a, 'b> {
    src: &'a mut &'b [u8],
    last: Option<u8>,
    pending: u8,
}

impl TableRle<'_, '_> {
    fn next_byte(&mut self) -> io::Result<u8> {
        if self.pending > 0 {
            self.pending -= 1;
            return Ok(self.last.expect("pending copies have a previous byte"));
        }
        let b = read_u8(self.src)?;
        if self.last == Some(b) {
            self.pending = read_u8(self.src)?;
        }
        self.last = Some(b);
        Ok(b)
    }
}

/// Reads a run-length encoded lookup table of `n` entries. Entry values increase from 0; the
/// stream gives the run length of each value, with 255 meaning "255 and continue", and a run
/// length equal to the previous one is followed by a count of further repeats.
fn read_table(src: &mut &[u8], n: usize) -> io::Result<Vec<u32>> {
    let mut rle = TableRle {
        src,
        last: None,
        pending: 0,
    };
    let mut table = Vec::with_capacity(n);
    let mut value = 0u32;
    while table.len() < n {
        let mut len = 0usize;
        loop {
            let part = rle.next_byte()?;
            len = len
                .checked_add(usize::from(part))
                .ok_or_else(|| invalid_data("fqzcomp table run overflow"))?;
            if part != 255 {
                break;
            }
            if len > n - table.len() {
                return Err(invalid_data("fqzcomp table run exceeds table size"));
            }
        }
        if len > n - table.len() {
            return Err(invalid_data("fqzcomp table run exceeds table size"));
        }
        table.resize(table.len() + len, value);
        value += 1;
        if value > CTX_SIZE as u32 && table.len() < n {
            return Err(invalid_data("fqzcomp table has too many values"));
        }
    }
    if rle.pending > 0 {
        return Err(invalid_data("fqzcomp table has trailing RLE copies"));
    }
    Ok(table)
}

fn read_param(src: &mut &[u8]) -> io::Result<(Param, usize)> {
    let context = u32::from(read_u16_le(src)?);
    let flags = read_u8(src)?;
    let max_sym = usize::from(read_u8(src)?);
    let b = read_u8(src)?;
    let (qbits, qshift) = (u32::from(b >> 4), u32::from(b & 15));
    let b = read_u8(src)?;
    let (qloc, sloc) = (u32::from(b >> 4), u32::from(b & 15));
    let b = read_u8(src)?;
    let (ploc, dloc) = (u32::from(b >> 4), u32::from(b & 15));

    let mut qmap = [0u8; 256];
    if flags & PFLAG_HAVE_QMAP != 0 {
        qmap[..max_sym].copy_from_slice(split_off(src, max_sym)?);
    } else {
        for (i, q) in qmap.iter_mut().enumerate() {
            *q = i as u8;
        }
    }

    let mut qtab = [0u32; 256];
    if qbits > 0 {
        if flags & PFLAG_HAVE_QTAB != 0 {
            qtab.copy_from_slice(&read_table(src, 256)?);
        } else {
            for (i, q) in qtab.iter_mut().enumerate() {
                *q = i as u32;
            }
        }
    }

    let ptab = if flags & PFLAG_HAVE_PTAB != 0 {
        read_table(src, 1024)?
            .into_iter()
            .map(|v| v.wrapping_shl(ploc))
            .collect()
    } else {
        vec![0; 1024]
    };

    let mut dtab = [0u32; 256];
    if flags & PFLAG_HAVE_DTAB != 0 {
        for (d, v) in dtab.iter_mut().zip(read_table(src, 256)?) {
            *d = v.wrapping_shl(dloc);
        }
    }

    let param = Param {
        context,
        flags,
        qbits,
        qshift,
        qloc,
        sloc,
        qmap,
        qtab,
        ptab,
        dtab,
    };
    Ok((param, max_sym))
}

/// Per-read decoding state.
#[derive(Default)]
struct State {
    qctx: u32,
    pos: usize,
    delta: u32,
    prev_q: u32,
    sel: u32,
}

impl State {
    #[inline]
    fn update(&mut self, p: &Param, q: u8) -> usize {
        let q32 = u32::from(q);
        self.qctx = (self.qctx.wrapping_shl(p.qshift)).wrapping_add(p.qtab[usize::from(q)]);
        let mut ctx = (self.qctx & ((1u32 << p.qbits) - 1)).wrapping_shl(p.qloc);
        ctx = ctx.wrapping_add(p.ptab[self.pos.min(1023)]);
        ctx = ctx.wrapping_add(p.dtab[self.delta.min(255) as usize]);
        ctx = ctx.wrapping_add(self.sel.wrapping_shl(p.sloc));
        self.delta += u32::from(self.prev_q != q32);
        self.prev_q = q32;
        self.pos -= 1;
        ctx as usize & (CTX_SIZE - 1)
    }
}

/// Decodes an fqzcomp quality stream into raw quality values, concatenated over all reads.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] for an unsupported version or malformed stream and
/// [`io::ErrorKind::UnexpectedEof`] for truncated input.
pub(crate) fn decode(mut src: &[u8]) -> io::Result<Vec<u8>> {
    let len = stream_size(read_uint7_usize(&mut src)?)?;

    let version = read_u8(&mut src)?;
    if version != VERSION {
        return Err(invalid_data(format!(
            "unsupported fqzcomp version {version} (expected {VERSION})"
        )));
    }
    let gflags = read_u8(&mut src)?;
    let nparam = if gflags & GFLAG_MULTI_PARAM != 0 {
        usize::from(read_u8(&mut src)?)
    } else {
        1
    };
    if nparam == 0 {
        return Err(invalid_data("fqzcomp stream has no parameter blocks"));
    }
    let mut max_sel = if nparam > 1 { nparam } else { 0 };
    let stab: Vec<u32> = if gflags & GFLAG_HAVE_STAB != 0 {
        max_sel = usize::from(read_u8(&mut src)?);
        read_table(&mut src, 256)?
    } else {
        (0..256).map(|i| i.min(nparam as u32 - 1)).collect()
    };

    let mut params = Vec::with_capacity(nparam);
    let mut max_sym = 0;
    for _ in 0..nparam {
        let (p, m) = read_param(&mut src)?;
        if p.flags & PFLAG_DO_SEL != 0 && max_sel == 0 {
            return Err(invalid_data("fqzcomp parameter selects without a selector"));
        }
        max_sym = max_sym.max(m);
        params.push(p);
    }

    let mut dst = vec![0u8; len];
    if len == 0 {
        return Ok(dst);
    }

    // Models are created on first use; most of the 65536 contexts are never visited.
    let mut quals: Vec<Option<Model>> = vec![None; CTX_SIZE];
    let mut lens: [Model; 4] = std::array::from_fn(|_| Model::new(256));
    let mut rev_model = Model::new(2);
    let mut dup_model = Model::new(2);
    let mut sel_model = Model::new(max_sel + 1);
    let mut rc = RangeDecoder::new(src)?;

    let mut reversed: Vec<(usize, usize)> = Vec::new();
    let mut state = State::default();
    let mut first_len = true;
    let mut last_len = 0usize;
    let mut ctx = 0usize;
    let mut i = 0usize;

    // As in htscodecs, the first parameter block decides whether reads carry a selector and
    // supplies the quality map and context tables for every read. The block a read selects
    // only sets its fixed-length and duplicate flags and its initial context.
    let first = &params[0];
    let do_sel = first.flags & PFLAG_DO_SEL != 0;
    while i < len {
        if state.pos == 0 {
            // Start of a new read.
            let sel = if do_sel {
                u32::from(sel_model.decode(&mut rc)?)
            } else {
                0
            };
            let x = stab[(sel as usize).min(255)] as usize;
            let p = params
                .get(x)
                .ok_or_else(|| invalid_data("fqzcomp selector names a missing parameter block"))?;
            state.sel = sel;

            if p.flags & PFLAG_DO_LEN == 0 || first_len {
                let mut n = 0u32;
                for (k, m) in lens.iter_mut().enumerate() {
                    n |= u32::from(m.decode(&mut rc)?) << (8 * k);
                }
                first_len = false;
                last_len = n as usize;
            }
            let read_len = last_len;
            if read_len == 0 || read_len > len - i {
                return Err(invalid_data("fqzcomp read length exceeds the block"));
            }

            if gflags & GFLAG_DO_REV != 0 && rev_model.decode(&mut rc)? != 0 {
                reversed.push((i, read_len));
            }

            if p.flags & PFLAG_DO_DEDUP != 0 && dup_model.decode(&mut rc)? != 0 {
                if read_len > i {
                    return Err(invalid_data("fqzcomp duplicate of a missing read"));
                }
                dst.copy_within(i - read_len..i, i);
                i += read_len;
                continue;
            }

            state.pos = read_len;
            state.delta = 0;
            state.prev_q = 0;
            state.qctx = 0;
            ctx = p.context as usize & (CTX_SIZE - 1);
        }

        let q = quals[ctx]
            .get_or_insert_with(|| Model::new(max_sym + 1))
            .decode(&mut rc)?;
        ctx = state.update(first, q);
        dst[i] = first.qmap[usize::from(q)];
        i += 1;
    }

    for (start, n) in reversed {
        dst[start..start + n].reverse();
    }
    Ok(dst)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::num::write_uint7;

    #[test]
    fn read_table_handles_exact_multiples_of_255() {
        // Value 0 has run 1, value 1 has run 255 -> [1, 255, 0], followed by a sentinel byte.
        let raw = [1u8, 255, 0, 0xaa];
        let mut src = raw.as_slice();
        let table = read_table(&mut src, 256).unwrap();
        assert_eq!(table.len(), 256);
        assert_eq!(table[0], 0);
        assert!(table[1..].iter().all(|&v| v == 1));
        assert_eq!(src, &[0xaa]);

        // Value 0 has run 510, value 1 has run 0, value 2 has run 514:
        // Raw runs: [255, 255, 0, 0, 255, 255, 4]
        // RLE stream: [255, 255, 0, 0, 0, 0, 255, 255, 0, 4]
        let raw = [255u8, 255, 0, 0, 0, 0, 255, 255, 0, 4, 0xbb];
        let mut src = raw.as_slice();
        let table = read_table(&mut src, 1024).unwrap();
        assert!(table[..510].iter().all(|&v| v == 0));
        assert!(table[510..].iter().all(|&v| v == 2));
        assert_eq!(src, &[0xbb]);

        // Value 0 has run 4, value 1 has run 510, value 2 has run 510:
        // Raw runs: [4, 255, 255, 0, 255, 255, 0]
        // RLE stream: [4, 255, 255, 0, 0, 255, 255, 0, 0]
        let raw = [4u8, 255, 255, 0, 0, 255, 255, 0, 0, 0xcc];
        let mut src = raw.as_slice();
        let table = read_table(&mut src, 1024).unwrap();
        assert!(table[..4].iter().all(|&v| v == 0));
        assert!(table[4..514].iter().all(|&v| v == 1));
        assert!(table[514..].iter().all(|&v| v == 2));
        assert_eq!(src, &[0xcc]);
    }

    /// Minimal carry-less range encoder matching `arith::RangeDecoder` and `arith::Model`.
    struct TestRangeEncoder {
        low: u64,
        range: u32,
        cache: u8,
        ff_num: usize,
        out: Vec<u8>,
    }

    impl TestRangeEncoder {
        fn new() -> Self {
            Self {
                low: 0,
                range: u32::MAX,
                cache: 0,
                ff_num: 0,
                out: Vec::new(),
            }
        }

        fn shift_low(&mut self) {
            let carry = (self.low >> 32) as u8;
            if (self.low as u32) < 0xff00_0000 || carry != 0 {
                self.out.push(self.cache.wrapping_add(carry));
                let fill = if carry != 0 { 0x00 } else { 0xff };
                for _ in 0..self.ff_num {
                    self.out.push(fill);
                }
                self.ff_num = 0;
                self.cache = ((self.low >> 24) & 0xff) as u8;
            } else {
                self.ff_num += 1;
            }
            self.low = u64::from((self.low as u32) << 8);
        }

        fn encode(&mut self, cum: u32, freq: u32, total: u32) {
            self.range /= total;
            self.low += u64::from(cum) * u64::from(self.range);
            self.range *= freq;
            while self.range < (1 << 24) {
                self.range <<= 8;
                self.shift_low();
            }
        }

        fn finish(mut self) -> Vec<u8> {
            for _ in 0..5 {
                self.shift_low();
            }
            self.out
        }
    }

    struct TestModel {
        syms: Vec<u8>,
        freqs: Vec<u32>,
        total: u32,
    }

    impl TestModel {
        fn new(n: usize) -> Self {
            Self {
                syms: (0..n).map(|i| i as u8).collect(),
                freqs: vec![1; n],
                total: n as u32,
            }
        }

        fn encode(&mut self, rc: &mut TestRangeEncoder, sym: u8) {
            let mut acc = 0u32;
            let mut x = 0;
            while self.syms[x] != sym {
                acc += self.freqs[x];
                x += 1;
            }
            rc.encode(acc, self.freqs[x], self.total);
            self.freqs[x] += 16;
            self.total += 16;
            if self.total > (1 << 16) - 17 {
                self.total = 0;
                for f in &mut self.freqs {
                    *f -= *f >> 1;
                    self.total += *f;
                }
            }
            if x > 0 && self.freqs[x] > self.freqs[x - 1] {
                self.freqs.swap(x, x - 1);
                self.syms.swap(x, x - 1);
            }
        }
    }

    #[test]
    fn multi_param_selector_follows_htscodecs() {
        // Two parameter blocks: param 0 sets PFLAG_DO_SEL and param 1 does not. Three reads of
        // length 2 use selectors 0, 1, 0. As in htscodecs' `decompress_new_read`, param 0 decides
        // that every read has a selector and supplies the quality map and context update; the
        // selected block only sets the initial context.
        let mut stream = Vec::new();
        write_uint7(&mut stream, 6);
        stream.push(VERSION);
        stream.push(GFLAG_MULTI_PARAM);
        stream.push(2); // nparam = 2 -> max_sel = 2

        // Param 0: context=0, flags=PFLAG_DO_SEL|PFLAG_HAVE_QMAP, max_sym=2, qmap=[10, 11].
        stream.extend_from_slice(&0u16.to_le_bytes());
        stream.push(PFLAG_DO_SEL | PFLAG_HAVE_QMAP);
        stream.push(2);
        stream.extend_from_slice(&[0, 0, 0]); // qbits/qshift, qloc/sloc, ploc/dloc
        stream.extend_from_slice(&[10, 11]);

        // Param 1: context=1, flags=PFLAG_HAVE_QMAP (no PFLAG_DO_SEL), max_sym=2, qmap=[20, 21].
        stream.extend_from_slice(&1u16.to_le_bytes());
        stream.push(PFLAG_HAVE_QMAP);
        stream.push(2);
        stream.extend_from_slice(&[0, 0, 0]);
        stream.extend_from_slice(&[20, 21]);

        let mut rc = TestRangeEncoder::new();
        let mut sel_model = TestModel::new(3); // max_sel + 1
        let mut lens: [TestModel; 4] = std::array::from_fn(|_| TestModel::new(256));
        let mut q_ctx0 = TestModel::new(3); // max_sym + 1
        let mut q_ctx1 = TestModel::new(3);

        let encode_len = |rc: &mut TestRangeEncoder, lens: &mut [TestModel; 4], n: u32| {
            for (k, m) in lens.iter_mut().enumerate() {
                m.encode(rc, ((n >> (8 * k)) & 0xff) as u8);
            }
        };

        // Read 1: selector 0 -> param 0 (context 0, then state.update -> ctx 0), symbols [0, 1] ->
        // [10, 11].
        sel_model.encode(&mut rc, 0);
        encode_len(&mut rc, &mut lens, 2);
        q_ctx0.encode(&mut rc, 0);
        q_ctx0.encode(&mut rc, 1);

        // Read 2: selector 1 -> initial context 1 from param 1; the update uses param 0's tables
        // and adds the selector (sloc 0), so the next context is 1. Param 0's qmap gives [11, 10].
        sel_model.encode(&mut rc, 1);
        encode_len(&mut rc, &mut lens, 2);
        q_ctx1.encode(&mut rc, 1);
        q_ctx1.encode(&mut rc, 0);

        // Read 3: selector 0 -> param 0, symbols [1, 1] -> [11, 11].
        sel_model.encode(&mut rc, 0);
        encode_len(&mut rc, &mut lens, 2);
        q_ctx0.encode(&mut rc, 1);
        q_ctx0.encode(&mut rc, 1);

        stream.extend_from_slice(&rc.finish());
        assert_eq!(decode(&stream).unwrap(), [10, 11, 11, 10, 11, 11]);
    }
}
