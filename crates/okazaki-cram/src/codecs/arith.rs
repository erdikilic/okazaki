//! Adaptive arithmetic coder (CRAM 3.1 block compression method 6), and the range coder and
//! frequency model shared with fqzcomp.
//!
//! The flag byte uses the same layout as rANS Nx16, except that `0x04` (EXT) selects bzip2 for
//! the payload. The coder adapts symbol frequencies as it decodes, so no frequency tables are
//! stored.

use std::io::{self, Read};

use super::rans_nx16::{Pack, decode_stripes};
use crate::num::{eof, invalid_data, read_u8, read_uint7_usize, stream_size};

const ORDER: u8 = 0x01;
const EXT: u8 = 0x04;
const STRIPE: u8 = 0x08;
const NOSZ: u8 = 0x10;
const CAT: u8 = 0x20;
const RLE: u8 = 0x40;
const PACK: u8 = 0x80;

/// Frequencies are halved when their total exceeds this value.
const MAX_FREQ: u32 = (1 << 16) - 17;
const STEP: u32 = 16;
const TOP: u32 = 1 << 24;

/// Carry-less range decoder as used by htscodecs.
#[derive(Debug)]
pub(crate) struct RangeDecoder<'a> {
    src: &'a [u8],
    range: u32,
    code: u32,
}

impl<'a> RangeDecoder<'a> {
    pub(crate) fn new(mut src: &'a [u8]) -> io::Result<Self> {
        let mut code = 0u32;
        // The first of the five priming bytes is always shifted out of the 32-bit code.
        for _ in 0..5 {
            code = (code << 8) | u32::from(read_u8(&mut src)?);
        }
        Ok(Self {
            src,
            range: u32::MAX,
            code,
        })
    }

    #[inline]
    fn get_freq(&mut self, total: u32) -> io::Result<u32> {
        if total == 0 || self.range < total {
            return Err(invalid_data("arithmetic coder range underflow"));
        }
        self.range /= total;
        Ok(self.code / self.range)
    }

    #[inline]
    fn decode(&mut self, low: u32, freq: u32) -> io::Result<()> {
        self.code = self.code.wrapping_sub(low.wrapping_mul(self.range));
        self.range = self.range.wrapping_mul(freq);
        while self.range < TOP {
            let (&b, rest) = self
                .src
                .split_first()
                .ok_or_else(|| eof("an arithmetic-coded stream"))?;
            self.src = rest;
            self.code = (self.code << 8) | u32::from(b);
            self.range <<= 8;
        }
        Ok(())
    }
}

/// Adaptive frequency model over `n` symbols, kept approximately sorted by frequency.
#[derive(Debug, Clone)]
pub(crate) struct Model {
    syms: Vec<u8>,
    freqs: Vec<u32>,
    total: u32,
}

impl Model {
    pub(crate) fn new(n: usize) -> Self {
        let n = n.clamp(1, 256);
        Self {
            syms: (0..n).map(|i| i as u8).collect(),
            freqs: vec![1; n],
            total: n as u32,
        }
    }

    #[inline]
    pub(crate) fn decode(&mut self, rc: &mut RangeDecoder<'_>) -> io::Result<u8> {
        let target = rc.get_freq(self.total)?;
        let mut acc = 0u32;
        let mut x = 0;
        loop {
            let f = *self
                .freqs
                .get(x)
                .ok_or_else(|| invalid_data("arithmetic-coded symbol outside the model"))?;
            if acc + f > target {
                break;
            }
            acc += f;
            x += 1;
        }
        rc.decode(acc, self.freqs[x])?;
        self.freqs[x] += STEP;
        self.total += STEP;
        if self.total > MAX_FREQ {
            self.total = 0;
            for f in &mut self.freqs {
                *f -= *f >> 1;
                self.total += *f;
            }
        }
        let sym = self.syms[x];
        if x > 0 && self.freqs[x] > self.freqs[x - 1] {
            self.freqs.swap(x, x - 1);
            self.syms.swap(x, x - 1);
        }
        Ok(sym)
    }
}

/// [`decode_limited`] with the global stream size limit.
#[cfg(test)]
pub(crate) fn decode(src: &[u8], size: usize) -> io::Result<Vec<u8>> {
    decode_limited(src, size, crate::num::MAX_STREAM_SIZE)
}

/// Decodes an adaptive arithmetic coder stream.
///
/// `size` is the uncompressed size, used only when the stream does not store its own.
///
/// A stream that declares more than `max` decoded bytes is rejected before its output is
/// allocated.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] for malformed streams and
/// [`io::ErrorKind::UnexpectedEof`] for truncated input.
pub(crate) fn decode_limited(src: &[u8], size: usize, max: usize) -> io::Result<Vec<u8>> {
    decode_inner(src, size, max, true)
}

/// Decodes one stripe, whose length is known exactly.
fn decode_no_stripe(src: &[u8], size: usize) -> io::Result<Vec<u8>> {
    decode_inner(src, size, size, false)
}

fn decode_inner(
    mut src: &[u8],
    size: usize,
    max: usize,
    allow_stripe: bool,
) -> io::Result<Vec<u8>> {
    let flags = read_u8(&mut src)?;

    let total = stream_size(if flags & NOSZ == 0 {
        read_uint7_usize(&mut src)?
    } else {
        size
    })?;
    if total > max {
        return Err(invalid_data(format!(
            "arithmetic coder stream declares {total} bytes, more than the {max} expected"
        )));
    }

    if flags & STRIPE != 0 {
        if !allow_stripe {
            return Err(invalid_data("nested arithmetic coder stripe stream"));
        }
        return decode_stripes(&mut src, total, decode_no_stripe);
    }
    let mut len = total;
    let pack = if flags & PACK != 0 {
        let pack = Pack::read(&mut src)?;
        // Packing only shrinks the data.
        len = read_uint7_usize(&mut src)?;
        if len > total {
            return Err(invalid_data(
                "arithmetic coder packed size exceeds the stream size",
            ));
        }
        Some(pack)
    } else {
        None
    };

    let mut data = vec![0; len];
    if src.is_empty() {
        data.clear();
    } else if flags & CAT != 0 {
        if src.len() < len {
            return Err(eof("an uncompressed arithmetic coder payload"));
        }
        data.copy_from_slice(&src[..len]);
    } else if flags & EXT != 0 {
        bzip2::read::BzDecoder::new(src)
            .read_exact(&mut data)
            .map_err(|e| invalid_data(format!("invalid bzip2 payload in arithmetic coder: {e}")))?;
    } else if len > 0 {
        let n = match read_u8(&mut src)? {
            0 => 256,
            n => usize::from(n),
        };
        let mut rc = RangeDecoder::new(src)?;
        match (flags & ORDER != 0, flags & RLE != 0) {
            (false, false) => decode_order0(&mut rc, n, &mut data)?,
            (true, false) => decode_order1(&mut rc, n, &mut data)?,
            (false, true) => decode_rle(&mut rc, n, &mut data, false)?,
            (true, true) => decode_rle(&mut rc, n, &mut data, true)?,
        }
    }

    if let Some(pack) = pack {
        data = pack.unpack(&data, total)?;
    }
    if data.len() != total {
        return Err(invalid_data("arithmetic coder output size mismatch"));
    }
    Ok(data)
}

fn decode_order0(rc: &mut RangeDecoder<'_>, n: usize, dst: &mut [u8]) -> io::Result<()> {
    let mut model = Model::new(n);
    for d in dst {
        *d = model.decode(rc)?;
    }
    Ok(())
}

fn decode_order1(rc: &mut RangeDecoder<'_>, n: usize, dst: &mut [u8]) -> io::Result<()> {
    let mut models = vec![Model::new(n); n];
    let mut last = 0usize;
    for d in dst {
        let model = models
            .get_mut(last)
            .ok_or_else(|| invalid_data("arithmetic coder context outside the model"))?;
        *d = model.decode(rc)?;
        last = usize::from(*d);
    }
    Ok(())
}

/// Decodes literals each followed by a run length. Runs are coded as a sequence of symbols in
/// `0..=3`, continuing while the symbol is 3; the first uses a context per literal and the rest
/// share two continuation contexts (256 and 257).
fn decode_rle(rc: &mut RangeDecoder<'_>, n: usize, dst: &mut [u8], order1: bool) -> io::Result<()> {
    let mut models = vec![Model::new(n); if order1 { n } else { 1 }];
    let mut runs = vec![Model::new(4); 258];
    let mut last = 0usize;
    let len = dst.len();
    let mut i = 0;
    while i < len {
        let ctx = if order1 { last } else { 0 };
        let model = models
            .get_mut(ctx)
            .ok_or_else(|| invalid_data("arithmetic coder context outside the model"))?;
        let sym = model.decode(rc)?;
        dst[i] = sym;
        i += 1;

        let mut run = 0usize;
        let mut rctx = usize::from(sym);
        loop {
            let r = usize::from(runs[rctx].decode(rc)?);
            rctx = if rctx == usize::from(sym) {
                256
            } else {
                (rctx + 1).min(257)
            };
            run += r;
            if r != 3 || run >= len {
                break;
            }
        }
        let run = run.min(len - i);
        dst[i..i + run].fill(sym);
        i += run;
        last = usize::from(sym);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::num::write_uint7;

    #[test]
    fn stripe_with_nosz_uses_caller_size() {
        let original = b"0123456789";
        let s0 = [CAT | NOSZ, b'0', b'2', b'4', b'6', b'8'];
        let s1 = [CAT | NOSZ, b'1', b'3', b'5', b'7', b'9'];
        let mut stream = vec![STRIPE | NOSZ, 2];
        write_uint7(&mut stream, s0.len() as u32);
        write_uint7(&mut stream, s1.len() as u32);
        stream.extend_from_slice(&s0);
        stream.extend_from_slice(&s1);

        let decoded = decode(&stream, original.len()).unwrap();
        assert_eq!(decoded, original);
    }

    #[test]
    fn nested_stripe_is_rejected() {
        let inner_stripe = [CAT | NOSZ, b'x', b'y'];
        let mut inner = vec![STRIPE | NOSZ, 1];
        write_uint7(&mut inner, inner_stripe.len() as u32);
        inner.extend_from_slice(&inner_stripe);

        let mut outer = vec![STRIPE];
        write_uint7(&mut outer, 2);
        outer.push(1);
        write_uint7(&mut outer, inner.len() as u32);
        outer.extend_from_slice(&inner);

        let err = decode(&outer, 0).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }
}
