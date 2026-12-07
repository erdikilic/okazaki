//! fqzcomp quality score encoder and decoder (CRAM 3.1 block compression method 7).
//!
//! Quality values are arithmetic coded with a context built from the previous qualities of the
//! read, the position within the read, the number of quality changes so far and an optional
//! per-read selector. Read lengths, duplicate flags and reversal flags are coded in the same
//! stream, so the block decodes without information from the CRAM records.

use std::cell::RefCell;
use std::io;

use super::arith::{MAX_FREQ, Model, RangeDecoder, RangeEncoder, STEP};
use crate::num::{
    invalid_data, read_u8, read_u16_le, read_uint7_usize, split_off, stream_size, write_uint7,
};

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
const UNINIT_SLOT: u32 = u32::MAX;
const MAX_RETAINED_FREQS: usize = 4 * 1024 * 1024;

const IDENTITY_SYMS: [u8; 256] = {
    let mut arr = [0u8; 256];
    let mut i = 0usize;
    while i < 256 {
        arr[i] = i as u8;
        i += 1;
    }
    arr
};

/// Flat contiguous arena of compact `u16`-frequency adaptive quality models.
///
/// Each active context occupies `stride` contiguous entries in `syms` and `freqs` and one entry
/// in `totals`. Frequencies and totals never exceed `MAX_FREQ + STEP == 65535 == u16::MAX`.
/// Resetting between slices touches only contexts activated during the slice.
struct FqzArena {
    ctx_slot: Vec<u32>,
    touched: Vec<u32>,
    syms: Vec<u8>,
    freqs: Vec<u16>,
    totals: Vec<u16>,
    stride: usize,
}

impl FqzArena {
    fn new() -> Self {
        Self {
            ctx_slot: vec![UNINIT_SLOT; CTX_SIZE],
            touched: Vec::new(),
            syms: Vec::new(),
            freqs: Vec::new(),
            totals: Vec::new(),
            stride: 1,
        }
    }

    fn prepare(&mut self, model_n: usize) {
        self.clear_touched();
        self.stride = model_n.clamp(1, 256);
    }

    fn clear_touched(&mut self) {
        for &ctx in &self.touched {
            self.ctx_slot[ctx as usize] = UNINIT_SLOT;
        }
        self.touched.clear();
        self.syms.clear();
        self.freqs.clear();
        self.totals.clear();
        if self.freqs.capacity() > MAX_RETAINED_FREQS {
            self.syms.shrink_to(MAX_RETAINED_FREQS);
            self.freqs.shrink_to(MAX_RETAINED_FREQS);
            self.totals.shrink_to(CTX_SIZE);
        }
    }

    #[inline(always)]
    fn get_or_init(&mut self, ctx: usize) -> usize {
        let slot = self.ctx_slot[ctx];
        if slot != UNINIT_SLOT {
            return slot as usize;
        }
        self.init_context(ctx)
    }

    #[cold]
    fn init_context(&mut self, ctx: usize) -> usize {
        let slot = self.totals.len();
        self.ctx_slot[ctx] = slot as u32;
        self.touched.push(ctx as u32);
        let n = self.stride;
        self.syms.extend_from_slice(&IDENTITY_SYMS[..n]);
        self.freqs.resize(self.freqs.len() + n, 1);
        self.totals.push(n as u16);
        slot
    }

    #[inline]
    fn decode(&mut self, ctx: usize, rc: &mut RangeDecoder<'_>) -> io::Result<u8> {
        let slot = self.get_or_init(ctx);
        let n = self.stride;
        let base = slot * n;
        let freqs = &mut self.freqs[base..base + n];
        let syms = &mut self.syms[base..base + n];
        let total = &mut self.totals[slot];

        let target = rc.get_freq(u32::from(*total))?;
        let mut acc = 0u32;
        let mut x = 0usize;
        loop {
            let Some(&f) = freqs.get(x) else {
                return Err(invalid_data("arithmetic-coded symbol outside the model"));
            };
            let f32 = u32::from(f);
            if acc + f32 > target {
                break;
            }
            acc += f32;
            x += 1;
        }
        rc.decode(acc, u32::from(freqs[x]))?;
        freqs[x] += STEP as u16;
        *total += STEP as u16;
        if u32::from(*total) > MAX_FREQ {
            let mut new_total = 0u16;
            for f in freqs.iter_mut() {
                *f -= *f >> 1;
                new_total += *f;
            }
            *total = new_total;
        }
        let sym = syms[x];
        if x > 0 && freqs[x] > freqs[x - 1] {
            freqs.swap(x, x - 1);
            syms.swap(x, x - 1);
        }
        Ok(sym)
    }

    #[inline]
    fn encode(&mut self, ctx: usize, rc: &mut RangeEncoder, sym: u8) {
        let slot = self.get_or_init(ctx);
        let n = self.stride;
        let base = slot * n;
        let freqs = &mut self.freqs[base..base + n];
        let syms = &mut self.syms[base..base + n];
        let total = &mut self.totals[slot];

        let mut acc = 0u32;
        let mut x = 0usize;
        while syms[x] != sym {
            acc += u32::from(freqs[x]);
            x += 1;
        }
        rc.encode(acc, u32::from(freqs[x]), u32::from(*total));
        freqs[x] += STEP as u16;
        *total += STEP as u16;
        if u32::from(*total) > MAX_FREQ {
            let mut new_total = 0u16;
            for f in freqs.iter_mut() {
                *f -= *f >> 1;
                new_total += *f;
            }
            *total = new_total;
        }
        if x > 0 && freqs[x] > freqs[x - 1] {
            freqs.swap(x, x - 1);
            syms.swap(x, x - 1);
        }
    }
}

thread_local! {
    static FQZ_ARENA: RefCell<FqzArena> = RefCell::new(FqzArena::new());
}

struct ArenaGuard<'a>(&'a mut FqzArena);

impl Drop for ArenaGuard<'_> {
    fn drop(&mut self) {
        self.0.clear_touched();
    }
}

fn with_fqz_arena<T>(model_n: usize, f: impl FnOnce(&mut FqzArena) -> T) -> T {
    FQZ_ARENA.with(|cell| {
        if let Ok(mut borrowed) = cell.try_borrow_mut() {
            borrowed.prepare(model_n);
            let guard = ArenaGuard(&mut borrowed);
            f(guard.0)
        } else {
            let mut local = FqzArena::new();
            local.prepare(model_n);
            f(&mut local)
        }
    })
}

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

/// [`decode_limited`] with the global stream size limit.
#[cfg(test)]
pub(crate) fn decode(src: &[u8]) -> io::Result<Vec<u8>> {
    decode_limited(src, crate::num::MAX_STREAM_SIZE)
}

/// Decodes an fqzcomp quality stream into raw quality values, concatenated over all reads.
///
/// A stream that declares more than `max` decoded bytes is rejected before its output is
/// allocated.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] for an unsupported version or malformed stream and
/// [`io::ErrorKind::UnexpectedEof`] for truncated input.
pub(crate) fn decode_limited(mut src: &[u8], max: usize) -> io::Result<Vec<u8>> {
    let len = stream_size(read_uint7_usize(&mut src)?)?;
    if len > max {
        return Err(invalid_data(format!(
            "fqzcomp stream declares {len} bytes, more than the {max} expected"
        )));
    }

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
    with_fqz_arena(max_sym + 1, |quals| -> io::Result<()> {
        while i < len {
            if state.pos == 0 {
                // Start of a new read.
                let sel = if do_sel {
                    u32::from(sel_model.decode(&mut rc)?)
                } else {
                    0
                };
                let x = stab[(sel as usize).min(255)] as usize;
                let p = params.get(x).ok_or_else(|| {
                    invalid_data("fqzcomp selector names a missing parameter block")
                })?;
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

            let q = quals.decode(ctx, &mut rc)?;
            ctx = state.update(first, q);
            dst[i] = first.qmap[usize::from(q)];
            i += 1;
        }
        Ok(())
    })?;

    for (start, n) in reversed {
        dst[start..start + n].reverse();
    }
    Ok(dst)
}

/// Encodes a monotonic non-decreasing lookup table with values starting at 0 using the inverse of
/// [`read_table`] and [`TableRle`].
fn write_table(dst: &mut Vec<u8>, table: &[u32]) {
    let mut raw_runs: Vec<u8> = Vec::with_capacity(64);
    let mut i = 0usize;
    let mut val = 0u32;
    while i < table.len() {
        let mut run = 0usize;
        while i < table.len() && table[i] == val {
            run += 1;
            i += 1;
        }
        while run >= 255 {
            raw_runs.push(255);
            run -= 255;
        }
        raw_runs.push(run as u8);
        val += 1;
    }

    let mut j = 0usize;
    let mut last: Option<u8> = None;
    while j < raw_runs.len() {
        let b = raw_runs[j];
        dst.push(b);
        j += 1;
        if last == Some(b) {
            let mut extra = 0u8;
            while j < raw_runs.len() && raw_runs[j] == b && extra < 255 {
                extra += 1;
                j += 1;
            }
            dst.push(extra);
        }
        last = Some(b);
    }
}

/// Encodes raw quality scores as a CRAM 3.1 `fqzcomp` (version 5) stream.
///
/// `read_lengths` lists the quality-score length of each read in the slice; zero entries (reads
/// without a sequence) are skipped, and the sum of the remaining lengths must equal `quals.len()`.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if `quals.len()` exceeds `u32::MAX` or the sum of
/// `read_lengths` does not equal `quals.len()`.
pub(crate) fn encode(quals: &[u8], read_lengths: &[usize]) -> io::Result<Vec<u8>> {
    let len = u32::try_from(quals.len()).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "fqzcomp input exceeds u32::MAX",
        )
    })?;

    let mut lengths: Vec<usize> = Vec::with_capacity(read_lengths.len());
    let mut total_len = 0usize;
    for &n in read_lengths {
        if n == 0 {
            continue;
        }
        if u32::try_from(n).is_err() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "fqzcomp read length exceeds u32::MAX",
            ));
        }
        total_len = total_len.checked_add(n).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "fqzcomp read length overflow")
        })?;
        lengths.push(n);
    }
    if total_len != quals.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "fqzcomp read lengths sum to {total_len}, expected {} quality bytes",
                quals.len()
            ),
        ));
    }

    let mut out = Vec::with_capacity(quals.len() / 2 + 128);
    write_uint7(&mut out, len);
    out.push(VERSION);
    out.push(0); // gflags: single parameter block, no selector table, no reversal

    if quals.is_empty() {
        // Minimal empty parameter block (7 bytes) followed by 5 range-coder priming bytes.
        out.extend_from_slice(&[0; 7]);
        out.extend_from_slice(&[0; 5]);
        return Ok(out);
    }

    // Collect distinct quality symbols.
    let mut present = [false; 256];
    for &q in quals {
        present[usize::from(q)] = true;
    }
    let sym_list: Vec<u8> = (0..=255u8).filter(|&b| present[usize::from(b)]).collect();
    let max_raw = *sym_list.last().expect("quals is non-empty");
    let use_qmap = sym_list.len() < 256 && sym_list.len() <= usize::from(max_raw);

    let mut qmap = [0u8; 256];
    let mut inv_qmap = [0u8; 256];
    let max_sym: u8 = if use_qmap {
        for (i, &sym) in sym_list.iter().enumerate() {
            qmap[i] = sym;
            inv_qmap[usize::from(sym)] = i as u8;
        }
        sym_list.len() as u8
    } else {
        for i in 0..256 {
            qmap[i] = i as u8;
            inv_qmap[i] = i as u8;
        }
        max_raw
    };
    let eff_syms = if use_qmap {
        sym_list.len()
    } else {
        usize::from(max_sym) + 1
    };

    let uniform_len = lengths.windows(2).all(|w| w[0] == w[1]);
    let mut has_dup = false;
    {
        let mut off = 0usize;
        for &rlen in &lengths {
            if off >= rlen && quals[off - rlen..off] == quals[off..off + rlen] {
                has_dup = true;
                break;
            }
            off += rlen;
        }
    }

    let mut pflags = 0u8;
    if uniform_len {
        pflags |= PFLAG_DO_LEN;
    }
    if has_dup {
        pflags |= PFLAG_DO_DEDUP;
    }
    if use_qmap {
        pflags |= PFLAG_HAVE_QMAP;
    }

    let max_read_len = lengths.iter().copied().max().unwrap_or(1);
    let (qbits, qshift, qloc, ploc, dloc, qtab_raw, ptab_raw, dtab_raw) = if eff_syms <= 1 {
        (0u32, 0u32, 0u32, 0u32, 0u32, None, None, None)
    } else {
        let dloc = 0u32;
        let ploc = 3u32;
        pflags |= PFLAG_HAVE_PTAB | PFLAG_HAVE_DTAB;

        let step = (max_read_len.min(1024) / 16).max(1);
        let ptab_raw: Vec<u32> = (0..1024).map(|pos| (pos / step).min(15) as u32).collect();
        let dtab_raw: Vec<u32> = (0..256)
            .map(|d| match d {
                0 => 0,
                1 => 1,
                2 => 2,
                3 => 3,
                4..=5 => 4,
                6..=9 => 5,
                10..=17 => 6,
                _ => 7,
            })
            .collect();

        if eff_syms <= 8 {
            (9, 3, 7, ploc, dloc, None, Some(ptab_raw), Some(dtab_raw))
        } else if eff_syms <= 16 {
            (8, 4, 8, ploc, dloc, None, Some(ptab_raw), Some(dtab_raw))
        } else {
            pflags |= PFLAG_HAVE_QTAB;
            let qtab_raw: Vec<u32> = (0..256)
                .map(|i| ((i * 16) / eff_syms).min(15) as u32)
                .collect();
            (
                8,
                4,
                8,
                ploc,
                dloc,
                Some(qtab_raw),
                Some(ptab_raw),
                Some(dtab_raw),
            )
        }
    };

    // Serialize the parameter block.
    let context = 0u16;
    out.extend_from_slice(&context.to_le_bytes());
    out.push(pflags);
    out.push(max_sym);
    out.push(((qbits as u8) << 4) | (qshift as u8));
    out.push((qloc as u8) << 4); // sloc = 0
    out.push(((ploc as u8) << 4) | (dloc as u8));
    if use_qmap {
        out.extend_from_slice(&qmap[..usize::from(max_sym)]);
    }
    if let Some(ref qt) = qtab_raw {
        write_table(&mut out, qt);
    }
    if let Some(ref pt) = ptab_raw {
        write_table(&mut out, pt);
    }
    if let Some(ref dt) = dtab_raw {
        write_table(&mut out, dt);
    }

    // Build runtime Param matching read_param().
    let mut qtab = [0u32; 256];
    if qbits > 0 {
        if let Some(ref qt) = qtab_raw {
            qtab.copy_from_slice(qt);
        } else {
            for (i, q) in qtab.iter_mut().enumerate() {
                *q = i as u32;
            }
        }
    }
    let ptab = match ptab_raw {
        Some(pt) => pt.into_iter().map(|v| v.wrapping_shl(ploc)).collect(),
        None => vec![0u32; 1024],
    };
    let mut dtab = [0u32; 256];
    if let Some(dt) = dtab_raw {
        for (d, v) in dtab.iter_mut().zip(dt) {
            *d = v.wrapping_shl(dloc);
        }
    }
    let param = Param {
        context: u32::from(context),
        flags: pflags,
        qbits,
        qshift,
        qloc,
        sloc: 0,
        qmap,
        qtab,
        ptab,
        dtab,
    };

    let mut lens_models: [Model; 4] = std::array::from_fn(|_| Model::new(256));
    let mut dup_model = Model::new(2);
    let mut rc = RangeEncoder::with_capacity(quals.len() / 2 + 64);

    let mut first_len = true;
    let mut offset = 0usize;
    let model_n = usize::from(max_sym) + 1;

    with_fqz_arena(model_n, |quals_models| {
        for &read_len in &lengths {
            if param.flags & PFLAG_DO_LEN == 0 || first_len {
                let n = read_len as u32;
                for (k, m) in lens_models.iter_mut().enumerate() {
                    m.encode(&mut rc, ((n >> (8 * k)) & 0xff) as u8);
                }
                first_len = false;
            }

            if param.flags & PFLAG_DO_DEDUP != 0 {
                let is_dup = offset >= read_len
                    && quals[offset - read_len..offset] == quals[offset..offset + read_len];
                dup_model.encode(&mut rc, u8::from(is_dup));
                if is_dup {
                    offset += read_len;
                    continue;
                }
            }

            let mut state = State {
                qctx: 0,
                pos: read_len,
                delta: 0,
                prev_q: 0,
                sel: 0,
            };
            let mut ctx = param.context as usize & (CTX_SIZE - 1);
            for &raw_q in &quals[offset..offset + read_len] {
                let q = inv_qmap[usize::from(raw_q)];
                quals_models.encode(ctx, &mut rc, q);
                ctx = state.update(&param, q);
            }
            offset += read_len;
        }
    });

    out.extend_from_slice(&rc.finish());
    Ok(out)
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

    /// Minimal range encoder with carry propagation, read by `arith::RangeDecoder` and
    /// `arith::Model`.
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

    #[test]
    fn write_table_round_trips_through_read_table() {
        for table in [
            vec![0u32; 256],
            (0..256).map(|i| (i / 16) as u32).collect(),
            (0..1024).map(|i| (i / 64) as u32).collect(),
            (0..1024).map(|i| if i < 510 { 0 } else { 2 }).collect(),
            (0..256).map(|i| i as u32).collect(),
        ] {
            let mut buf = Vec::new();
            write_table(&mut buf, &table);
            buf.push(0xee);
            let mut src = buf.as_slice();
            let decoded = read_table(&mut src, table.len()).unwrap();
            assert_eq!(decoded, table);
            assert_eq!(src, &[0xee]);
        }
    }

    #[test]
    fn encode_round_trips_illumina_variable_constant_dup_and_random_quals() {
        // Empty input emits at least 10 post-length bytes (header + 5 range-coder priming bytes).
        let empty = encode(&[], &[]).unwrap();
        assert_eq!(empty.len(), 15);
        assert_eq!(decode(&empty).unwrap(), Vec::<u8>::new());
        let empty_zero_reads = encode(&[], &[0, 0]).unwrap();
        assert_eq!(empty_zero_reads.len(), 15);
        assert_eq!(decode(&empty_zero_reads).unwrap(), Vec::<u8>::new());

        // Uniform Illumina-like binned qualities with duplicate runs.
        let mut illumina = Vec::new();
        let mut il_lens = Vec::new();
        let bins = [2u8, 12, 23, 37];
        for r in 0..80usize {
            let mut read = vec![37u8; 150];
            if r % 5 == 0 {
                // Consecutive duplicate of previous read when r > 0.
                if let Some(prev) = illumina.get(illumina.len().saturating_sub(150)..)
                    && prev.len() == 150
                {
                    read.copy_from_slice(prev);
                }
            } else {
                for (j, q) in read.iter_mut().enumerate() {
                    *q = if j > 130 {
                        bins[(r + j) % 3]
                    } else if (r + j) % 19 == 0 {
                        23
                    } else {
                        37
                    };
                }
            }
            illumina.extend_from_slice(&read);
            il_lens.push(150);
        }
        let packed = encode(&illumina, &il_lens).unwrap();
        assert!(
            packed.len() < illumina.len() / 5,
            "illumina qualities should compress strongly ({} vs {})",
            packed.len(),
            illumina.len()
        );
        assert_eq!(decode(&packed).unwrap(), illumina);

        // Variable-length ONT/HiFi-like qualities with many distinct levels + zero-length skips.
        let mut rng = crate::codecs::test_data::Rng(0xfeed_face_cafe_babe);
        let mut var_quals = Vec::new();
        let mut var_lens = Vec::new();
        for &rlen in &[0usize, 50, 312, 0, 1200, 7, 450, 450, 19] {
            var_lens.push(rlen);
            if rlen == 450 && var_quals.len() >= 450 {
                let start = var_quals.len() - 450;
                var_quals.extend_from_within(start..start + 450);
            } else {
                for _ in 0..rlen {
                    var_quals.push((rng.next() % 50) as u8);
                }
            }
        }
        let packed = encode(&var_quals, &var_lens).unwrap();
        assert_eq!(decode(&packed).unwrap(), var_quals);

        // Constant quality slice (including 0xff missing-quality sentinel).
        let const_q = vec![0xffu8; 2000];
        let const_lens = vec![100usize; 20];
        let packed = encode(&const_q, &const_lens).unwrap();
        assert!(packed.len() < 64);
        assert_eq!(decode(&packed).unwrap(), const_q);

        // Full 256-byte alphabet random qualities.
        let mut full_alpha: Vec<u8> = (0..=255u8).collect();
        for _ in 0..244 {
            full_alpha.push((rng.next() & 0xff) as u8);
        }
        let packed = encode(&full_alpha, &[250, 250]).unwrap();
        assert_eq!(decode(&packed).unwrap(), full_alpha);

        // Mismatched read_lengths rejected.
        assert_eq!(
            encode(&[30, 30, 30], &[2]).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
    }
}
