//! Adaptive arithmetic coder (CRAM 3.1 block compression method 6), and the range coder and
//! frequency model shared with fqzcomp.
//!
//! The flag byte uses the same layout as rANS Nx16, except that `0x04` (EXT) selects bzip2 for
//! the payload. The coder adapts symbol frequencies as it decodes, so no frequency tables are
//! stored.

use std::borrow::Cow;
use std::io::{self, Read, Write};

use super::rans_nx16::{Pack, decode_stripes, pack};
use crate::num::{eof, invalid_data, read_u8, read_uint7_usize, stream_size, write_uint7};

/// Flag: order-1 context model.
pub const ORDER: u8 = 0x01;
/// Flag: external bzip2 payload compression.
pub const EXT: u8 = 0x04;
/// Flag: byte-interleaved sub-streams.
pub const STRIPE: u8 = 0x08;
/// Flag: the uncompressed size is not stored and comes from the caller.
pub const NOSZ: u8 = 0x10;
/// Flag: data stored uncompressed.
pub const CAT: u8 = 0x20;
/// Flag: run-length transform coded inline with the arithmetic coder.
pub const RLE: u8 = 0x40;
/// Flag: symbol packing (2, 4, or 8 symbols per byte) before entropy coding.
pub const PACK: u8 = 0x80;

/// Frequencies are halved when their total exceeds this value.
pub(crate) const MAX_FREQ: u32 = (1 << 16) - 17;
pub(crate) const STEP: u32 = 16;
const TOP: u32 = 1 << 24;

/// Range decoder, as in htscodecs `c_range_coder.h`.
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
    pub(crate) fn get_freq(&mut self, total: u32) -> io::Result<u32> {
        if total == 0 || self.range < total {
            return Err(invalid_data("arithmetic coder range underflow"));
        }
        self.range /= total;
        Ok(self.code / self.range)
    }

    #[inline]
    pub(crate) fn decode(&mut self, low: u32, freq: u32) -> io::Result<()> {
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

/// Range encoder with carry propagation, as in htscodecs `c_range_coder.h`; the output is read
/// by [`RangeDecoder`].
#[derive(Debug)]
pub(crate) struct RangeEncoder {
    low: u64,
    range: u32,
    cache: u8,
    ff_num: usize,
    out: Vec<u8>,
}

impl RangeEncoder {
    pub(crate) fn with_capacity(capacity: usize) -> Self {
        Self {
            low: 0,
            range: u32::MAX,
            cache: 0,
            ff_num: 0,
            out: Vec::with_capacity(capacity),
        }
    }

    #[inline]
    fn shift_low(&mut self) {
        let carry = (self.low >> 32) as u8;
        if (self.low as u32) < 0xff00_0000 || carry != 0 {
            self.out.push(self.cache.wrapping_add(carry));
            let fill = if carry != 0 { 0x00 } else { 0xff };
            self.out.resize(self.out.len() + self.ff_num, fill);
            self.ff_num = 0;
            self.cache = ((self.low >> 24) & 0xff) as u8;
        } else {
            self.ff_num += 1;
        }
        self.low = u64::from((self.low as u32) << 8);
    }

    #[inline]
    pub(crate) fn encode(&mut self, low: u32, freq: u32, total: u32) {
        self.range /= total;
        self.low += u64::from(low) * u64::from(self.range);
        self.range *= freq;
        while self.range < TOP {
            self.range <<= 8;
            self.shift_low();
        }
    }

    pub(crate) fn finish(mut self) -> Vec<u8> {
        for _ in 0..5 {
            self.shift_low();
        }
        self.out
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

    #[inline]
    pub(crate) fn encode(&mut self, rc: &mut RangeEncoder, sym: u8) {
        let mut acc = 0u32;
        let mut x = 0;
        while self.syms[x] != sym {
            acc += self.freqs[x];
            x += 1;
        }
        rc.encode(acc, self.freqs[x], self.total);
        self.freqs[x] += STEP;
        self.total += STEP;
        if self.total > MAX_FREQ {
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

/// Encodes `src` as an adaptive arithmetic coder stream with the given format flags
/// ([`ORDER`], [`EXT`], [`STRIPE`], [`NOSZ`], [`CAT`], [`RLE`], and [`PACK`]).
///
/// Transforms that do not apply are dropped (`PACK` requires at most 16 distinct symbols,
/// `STRIPE` requires more than 20 bytes, `ORDER` requires at least 4 bytes after packing).
/// When entropy coding does not shrink the payload, it falls back to `CAT`.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if `src` is longer than `u32::MAX` bytes.
pub(crate) fn encode(src: &[u8], flags: u8) -> io::Result<Vec<u8>> {
    let len = u32::try_from(src.len()).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "arithmetic coder input too large",
        )
    })?;
    let mut flags = flags & (ORDER | EXT | STRIPE | NOSZ | CAT | RLE | PACK);
    let mut dst = Vec::with_capacity(src.len() / 2 + 64);

    if src.is_empty() {
        dst.push(CAT | (flags & NOSZ));
        if flags & NOSZ == 0 {
            write_uint7(&mut dst, 0);
        }
        return Ok(dst);
    }

    if src.len() <= 20 {
        flags &= !STRIPE;
    }

    if flags & STRIPE != 0 {
        const N: usize = 4;
        dst.push(flags & !NOSZ);
        write_uint7(&mut dst, len);
        dst.push(N as u8);
        let sub_flags = (flags & (ORDER | EXT | RLE | PACK)) | NOSZ;
        let mut parts = Vec::with_capacity(N);
        for j in 0..N {
            let stripe: Vec<u8> = src.iter().skip(j).step_by(N).copied().collect();
            parts.push(encode(&stripe, sub_flags)?);
        }
        for p in &parts {
            write_uint7(&mut dst, p.len() as u32);
        }
        for p in &parts {
            dst.extend_from_slice(p);
        }
        return Ok(dst);
    }

    if flags & CAT != 0 {
        dst.push(CAT | (flags & NOSZ));
        if flags & NOSZ == 0 {
            write_uint7(&mut dst, len);
        }
        dst.extend_from_slice(src);
        return Ok(dst);
    }

    dst.push(flags);
    if flags & NOSZ == 0 {
        write_uint7(&mut dst, len);
    }

    let mut data: Cow<'_, [u8]> = Cow::Borrowed(src);
    if flags & PACK != 0 {
        match pack(&data) {
            Some((map, packed)) => {
                dst.push(map.len() as u8);
                dst.extend_from_slice(&map);
                write_uint7(&mut dst, packed.len() as u32);
                data = Cow::Owned(packed);
            },
            None => flags &= !PACK,
        }
    }

    if data.is_empty() {
        // Single-symbol packed buffer carries no payload bytes; set CAT to end the sub-stream.
        flags = (flags & !(ORDER | RLE | EXT)) | CAT;
        dst[0] = flags;
        return Ok(dst);
    }

    if flags & EXT != 0 {
        let mut enc = bzip2::write::BzEncoder::new(
            Vec::with_capacity(data.len() / 2 + 64),
            bzip2::Compression::default(),
        );
        enc.write_all(&data)?;
        let bz = enc.finish()?;
        if bz.len() < data.len() {
            flags &= !(ORDER | RLE | CAT);
            dst.extend_from_slice(&bz);
        } else {
            flags = (flags & !(ORDER | RLE | EXT)) | CAT;
            dst.extend_from_slice(&data);
        }
        dst[0] = flags;
        return Ok(dst);
    }

    if data.len() < 4 {
        flags &= !ORDER;
    }

    let max_sym = data.iter().copied().max().unwrap_or(0);
    let n = usize::from(max_sym) + 1;
    let mut rc = RangeEncoder::with_capacity(data.len() / 2 + 16);
    match (flags & ORDER != 0, flags & RLE != 0) {
        (false, false) => encode_order0(&mut rc, n, &data),
        (true, false) => encode_order1(&mut rc, n, &data),
        (false, true) => encode_rle(&mut rc, n, &data, false),
        (true, true) => encode_rle(&mut rc, n, &data, true),
    }
    let coded = rc.finish();

    if 1 + coded.len() >= data.len() {
        flags = (flags & !(ORDER | RLE)) | CAT;
        dst.extend_from_slice(&data);
    } else {
        dst.push((n & 0xff) as u8);
        dst.extend_from_slice(&coded);
    }
    dst[0] = flags;
    Ok(dst)
}

fn encode_order0(rc: &mut RangeEncoder, n: usize, src: &[u8]) {
    let mut model = Model::new(n);
    for &b in src {
        model.encode(rc, b);
    }
}

fn encode_order1(rc: &mut RangeEncoder, n: usize, src: &[u8]) {
    let mut models = vec![Model::new(n); n];
    let mut last = 0usize;
    for &b in src {
        models[last].encode(rc, b);
        last = usize::from(b);
    }
}

fn encode_rle(rc: &mut RangeEncoder, n: usize, src: &[u8], order1: bool) {
    let mut models = vec![Model::new(n); if order1 { n } else { 1 }];
    let mut runs = vec![Model::new(4); 258];
    let mut last = 0usize;
    let len = src.len();
    let mut i = 0;
    while i < len {
        let sym = src[i];
        let ctx = if order1 { last } else { 0 };
        models[ctx].encode(rc, sym);
        i += 1;

        let mut run = 0usize;
        while i + run < len && src[i + run] == sym {
            run += 1;
        }
        let mut rem = run;
        let mut emitted = 0usize;
        let mut rctx = usize::from(sym);
        loop {
            let r = rem.min(3);
            runs[rctx].encode(rc, r as u8);
            rctx = if rctx == usize::from(sym) {
                256
            } else {
                (rctx + 1).min(257)
            };
            rem -= r;
            emitted += r;
            if r != 3 || emitted >= len {
                break;
            }
        }
        i += run;
        last = usize::from(sym);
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

    #[test]
    fn encode_round_trips_all_modes_and_distributions() {
        let flag_sets = [
            0,
            ORDER,
            RLE,
            ORDER | RLE,
            PACK,
            PACK | ORDER,
            PACK | RLE,
            PACK | ORDER | RLE,
            CAT,
            NOSZ,
            ORDER | NOSZ,
            STRIPE,
            STRIPE | ORDER,
        ];
        for data in crate::codecs::test_data::inputs() {
            for flags in flag_sets {
                let encoded = encode(&data, flags).unwrap();
                let size = if flags & NOSZ != 0 { data.len() } else { 0 };
                let decoded = decode(&encoded, size).unwrap_or_else(|e| {
                    panic!("flags={flags:#04x}, len={}: {e}", data.len());
                });
                assert_eq!(decoded, data, "flags={flags:#04x}, len={}", data.len());
            }
        }
    }

    #[test]
    fn encode_compresses_structured_and_repetitive_buffers() {
        // Order-1 structured transitions: A->B, C->D repeated.
        let mut o1 = Vec::with_capacity(4000);
        for i in 0..1000 {
            if i % 2 == 0 {
                o1.extend_from_slice(b"ABCD");
            } else {
                o1.extend_from_slice(b"ABEF");
            }
        }
        let packed_o1 = encode(&o1, ORDER).unwrap();
        assert!(packed_o1.len() < o1.len() / 4);
        assert_eq!(decode(&packed_o1, 0).unwrap(), o1);

        // Highly repetitive runs compress heavily with RLE.
        let mut runs = Vec::new();
        for b in *b"ACGT" {
            runs.resize(runs.len() + 500, b);
        }
        let packed_rle = encode(&runs, RLE).unwrap();
        assert!(packed_rle.len() < 100);
        assert_eq!(decode(&packed_rle, 0).unwrap(), runs);

        // Constant buffer with PACK collapses to a tiny header marked CAT.
        let constant = vec![b'F'; 5000];
        let packed_const = encode(&constant, PACK).unwrap();
        assert!(packed_const.len() < 16);
        assert_ne!(packed_const[0] & CAT, 0);
        assert_eq!(decode(&packed_const, 0).unwrap(), constant);

        // Constant buffer with STRIPE | PACK produces single-symbol CAT sub-streams.
        let striped_const = encode(&constant, STRIPE | PACK).unwrap();
        assert_eq!(decode(&striped_const, 0).unwrap(), constant);
    }
}
