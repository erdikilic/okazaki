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

/// Reads a run-length encoded lookup table of `n` entries. Entry values increase from 0; the
/// stream gives the run length of each value, with 255 meaning "255 and continue", and a run
/// length equal to the previous one is followed by a count of further repeats.
fn read_table(src: &mut &[u8], n: usize) -> io::Result<Vec<u32>> {
    let mut runs = Vec::with_capacity(n);
    let mut total = 0usize;
    let mut last = None;
    while total < n {
        let run = read_u8(src)?;
        runs.push(run);
        total += usize::from(run);
        if last == Some(run) {
            let copies = read_u8(src)?;
            for _ in 0..copies {
                runs.push(run);
            }
            total += usize::from(run) * usize::from(copies);
        }
        last = Some(run);
    }
    let mut table = Vec::with_capacity(n);
    let mut value = 0u32;
    let mut runs = runs.into_iter();
    while table.len() < n {
        let mut len = 0usize;
        loop {
            let part = runs
                .next()
                .ok_or_else(|| invalid_data("truncated fqzcomp table"))?;
            len += usize::from(part);
            if part != 255 {
                break;
            }
        }
        for _ in 0..len.min(n - table.len()) {
            table.push(value);
        }
        value += 1;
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
    let mut x = 0usize;
    let mut first_len = true;
    let mut last_len = 0usize;
    let mut ctx = 0usize;
    let mut i = 0usize;

    while i < len {
        if state.pos == 0 {
            // Start of a new read.
            state.sel = if params[x].flags & PFLAG_DO_SEL != 0 {
                u32::from(sel_model.decode(&mut rc)?)
            } else {
                0
            };
            x = stab[(state.sel as usize).min(255)] as usize;
            let p = params
                .get(x)
                .ok_or_else(|| invalid_data("fqzcomp selector names a missing parameter block"))?;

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

        let p = &params[x];
        let q = quals[ctx]
            .get_or_insert_with(|| Model::new(max_sym + 1))
            .decode(&mut rc)?;
        ctx = state.update(p, q);
        dst[i] = p.qmap[usize::from(q)];
        i += 1;
    }

    for (start, n) in reversed {
        dst[start..start + n].reverse();
    }
    Ok(dst)
}
