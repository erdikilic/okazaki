//! Chunk decoding: reads compressed input on demand, decodes a range of the stream across gzip
//! member boundaries while recording each member trailer, and runs the speculative decode of one
//! planned chunk from its sync point.

use std::cell::RefCell;
use std::fs::File;
use std::io;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};

use super::bits::BitReader;
use super::inflate::{
    BlockKind, BodyError, DecodeTables, Symbol, decode_dynamic_body, decode_dynamic_body_exact,
    decode_fixed_body, decode_stored_block, read_block_header_into, with_decode_tables,
};
use super::palette::{PALETTE_TILE_SYMS, PaletteBytes, with_encoder_scratch};
use super::stats::{self, ParallelGzStats};
use super::sync::SyncCell;
use super::{WINDOW_SIZE, parse_gzip_header};

/// Compressed bytes made available past a block header before it is read: enough for the
/// longest Dynamic-Huffman header and for a whole stored block.
const HEADER_MARGIN: u64 = 128 << 10;

/// Compressed bytes made available past the decoding position inside a block body. Decoding
/// pauses shortly before the end of the available bytes and resumes after reading further, so
/// that blocks of any size decode with bounded read-ahead.
const BLOCK_MARGIN: u64 = 1 << 20;

/// Expected CRC-32 and ISIZE read from one gzip member trailer.
#[derive(Clone, Copy)]
pub(super) struct MemberTrailer {
    pub(super) crc: u32,
    pub(super) isize: u32,
}

/// Reads exactly `buf.len()` bytes at `offset` without moving a shared file cursor.
pub(super) fn read_at(file: &File, buf: &mut [u8], offset: u64) -> io::Result<()> {
    #[cfg(unix)]
    {
        std::os::unix::fs::FileExt::read_exact_at(file, buf, offset)
    }
    #[cfg(windows)]
    {
        let mut done = 0;
        while done < buf.len() {
            let n = std::os::windows::fs::FileExt::seek_read(
                file,
                &mut buf[done..],
                offset + done as u64,
            )?;
            if n == 0 {
                return Err(io::ErrorKind::UnexpectedEof.into());
            }
            done += n;
        }
        Ok(())
    }
    #[cfg(not(any(unix, windows)))]
    {
        use std::io::{Read, Seek, SeekFrom};
        let mut f = file.try_clone()?;
        f.seek(SeekFrom::Start(offset))?;
        f.read_exact(buf)
    }
}

/// Compressed input of one chunk: the file bytes from `base`, read on demand.
pub(super) struct ChunkInput<'f> {
    file: &'f File,
    file_len: u64,
    base: u64,
    buf: Vec<u8>,
    /// Offset that reads ahead stop at until the buffered input reaches it: the end of a range
    /// whose end is known, plus slack. Past it, input is read ahead as usual, so that decoding
    /// always progresses.
    read_limit: Option<u64>,
}

impl<'f> ChunkInput<'f> {
    pub(super) fn new(file: &'f File, file_len: u64, base: u64) -> Self {
        Self {
            file,
            file_len,
            base,
            buf: Vec::new(),
            read_limit: None,
        }
    }

    fn end(&self) -> u64 {
        self.base + self.buf.len() as u64
    }

    fn at_eof(&self) -> bool {
        self.end() >= self.file_len
    }

    /// Makes the bytes up to `upto` (clamped to the file length) available.
    fn ensure(&mut self, upto: u64) -> io::Result<()> {
        let have = self.end();
        let upto = match self.read_limit {
            Some(limit) if have < limit => upto.min(limit),
            _ => upto,
        }
        .min(self.file_len);
        if upto <= have {
            return Ok(());
        }
        let old = self.buf.len();
        self.buf.resize((upto - self.base) as usize, 0);
        read_at(self.file, &mut self.buf[old..], have)
    }

    /// The available bytes from absolute offset `at`.
    fn from(&self, at: u64) -> &[u8] {
        &self.buf[(at - self.base) as usize..]
    }

    /// Discards buffered compressed bytes strictly before `abs_byte`, keeping bytes from
    /// `abs_byte` onwards so the input buffer stays bounded.
    fn discard_before(&mut self, abs_byte: u64) {
        if abs_byte <= self.base {
            return;
        }
        let drop_len = usize::try_from(abs_byte - self.base)
            .unwrap_or(self.buf.len())
            .min(self.buf.len());
        if drop_len == 0 {
            return;
        }
        if drop_len == self.buf.len() {
            self.buf.clear();
            self.base = abs_byte;
        } else {
            self.buf.copy_within(drop_len.., 0);
            self.buf.truncate(self.buf.len() - drop_len);
            self.base += drop_len as u64;
        }
    }

    #[cfg(test)]
    pub(super) fn buffered_len(&self) -> usize {
        self.buf.len()
    }
}

/// A position in the DEFLATE stream at which decoding can start or resume.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Pos {
    /// At the header of a block.
    Block(u64),
    /// Inside the body of a fixed-Huffman block, at a symbol boundary. Fixed-Huffman codes need
    /// no per-block state, so decoding can resume there; zlib-ng and zlib-rs write level-1
    /// streams as a few huge fixed-Huffman blocks.
    InFixed(u64),
    /// Inside the body of the Dynamic-Huffman block whose header starts at bit `header`, at the
    /// symbol boundary at bit `bit`. Decoding resumes there after reading the header again. A
    /// decoder stops at such a position only within an unusually large block, at its symbol cap
    /// or at the end of its read-ahead, never at a sync point.
    InDynamic { header: u64, bit: u64 },
}

impl Pos {
    pub(super) fn bit(self) -> u64 {
        match self {
            Pos::Block(b) | Pos::InFixed(b) | Pos::InDynamic { bit: b, .. } => b,
        }
    }
}

/// Upper bound on the bytes of a Dynamic-Huffman block header (at most 2,286 bits).
const MAX_DYNAMIC_HEADER_BYTES: u64 = 1 << 10;

/// Longest gzip member header read after the first member (optional fields included).
const MAX_MEMBER_HEADER_BYTES: u64 = 16 << 20;

/// Reads the header of the Dynamic-Huffman block starting at bit `header` on its own, rebuilding
/// `tables` in-place so resuming inside a large block neither reads earlier bytes nor allocates.
/// Returns the block's `BFINAL` bit.
fn read_dynamic_header_into(
    file: &File,
    file_len: u64,
    header: u64,
    tables: &mut DecodeTables,
) -> io::Result<bool> {
    let at = header >> 3;
    let n = MAX_DYNAMIC_HEADER_BYTES.min(file_len.saturating_sub(at)) as usize;
    let mut buf = [0u8; MAX_DYNAMIC_HEADER_BYTES as usize];
    read_at(file, &mut buf[..n], at)?;
    let mut br = BitReader::from_bit_offset(&buf[..n], (header & 7) as usize);
    match read_block_header_into(&mut br, tables) {
        Some((last, BlockKind::Dynamic)) => Ok(last),
        _ => Err(invalid("invalid DEFLATE data in gzip stream")),
    }
}

/// Whether every byte from `from` to the end of the file is zero. Reads in bounded pieces, so
/// that long padding does not need memory proportional to its length.
fn zeros_to_end(file: &File, file_len: u64, from: u64) -> io::Result<bool> {
    let mut buf = vec![0u8; (1 << 20).min(file_len.saturating_sub(from)) as usize];
    let mut at = from;
    while at < file_len {
        let n = buf.len().min((file_len - at) as usize);
        read_at(file, &mut buf[..n], at)?;
        if buf[..n].iter().any(|&b| b != 0) {
            return Ok(false);
        }
        at += n as u64;
    }
    Ok(true)
}

/// Where a chunk's decoder stops. Bounds are checked at block boundaries, inside fixed-Huffman
/// blocks at every symbol boundary, and inside Dynamic-Huffman blocks only where decoding
/// pauses (see [`Pos::InDynamic`]).
#[derive(Clone, Copy)]
pub(super) enum Stop<'a> {
    /// At the first position at or after this bit.
    AtOrAfter(u64),
    /// Exactly at this bit; past it, at the next position.
    Exact(u64),
    /// From bit `from` on: at the successor's sync point as for [`Stop::Exact`], or at the
    /// first position if the successor has none.
    Successor { from: u64, sync: &'a SyncCell },
    /// At this position, which an earlier decode of the same range ended at. Inside a
    /// Dynamic-Huffman block, decoding stops there exactly, not only where it pauses.
    At(Pos),
}

/// How a decoded range ended.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum End {
    /// At this position. For [`Pos::InFixed`], `bfinal` is the `BFINAL` bit of the enclosing
    /// block when the decoder read its header or was given it.
    At { pos: Pos, bfinal: Option<bool> },
    /// After the last member, followed by the end of the file or zero padding only.
    FileEnd,
}

/// Output payload of one decoded chunk.
pub(super) enum DecodedData {
    /// Concrete decompressed bytes starting at `bytes[start..]` (Chunk 0 from member origin,
    /// sequential gap-fills, and tails). Never re-decoded.
    Direct { bytes: Vec<u8>, start: usize },
    /// Speculative L2-tiled palette-encoded marker stream (1 byte/symbol for ASCII + <=127
    /// markers, `0xFF` escape, per-tile `RawU16` fallback).
    Palette(PaletteBytes),
    /// Sliding tail-only 16-bit marker symbols for `Redecode` mode: holds at least the last
    /// 32 Ki symbols (or all of them), with `dropped` symbols discarded before `tail[0]`.
    Sliding { tail: Vec<u16>, dropped: usize },
}

/// Output of one chunk before its 32 KiB history is applied.
pub(super) struct Decoded {
    pub(super) start: Pos,
    pub(super) data: DecodedData,
    /// Output positions at which a gzip member ended, with that member's trailer.
    pub(super) member_ends: Vec<(usize, MemberTrailer)>,
    /// Whether the chunk starts at the beginning of a member, where no history applies.
    pub(super) at_member_start: bool,
    /// For a chunk that started inside a fixed-Huffman block without knowing its `BFINAL` bit:
    /// the value assumed when that block ended inside the chunk.
    pub(super) assumed_bfinal: Option<bool>,
    pub(super) end: End,
}

impl Decoded {
    /// Symbols of the chunk: its output length.
    pub(super) fn len(&self) -> usize {
        match &self.data {
            DecodedData::Direct { bytes, start } => bytes.len() - start,
            DecodedData::Palette(pb) => pb.total_syms,
            DecodedData::Sliding { tail, dropped } => dropped + tail.len(),
        }
    }

    /// Whether this chunk produced output or crossed a member boundary.
    pub(super) fn is_empty(&self) -> bool {
        self.len() == 0 && self.member_ends.is_empty()
    }

    /// Whether delivery decodes the chunk again from `start` instead of resolving stored symbols.
    pub(super) fn is_reinflate(&self) -> bool {
        matches!(self.data, DecodedData::Sliding { .. })
    }

    /// Returns any pooled backing buffer to `bufs` or `byte_bufs`.
    pub(super) fn recycle(self, bufs: &BufPool, byte_bufs: &ByteBufPool) {
        match self.data {
            DecodedData::Direct { bytes, .. } => {
                byte_bufs.lock().map(|mut b| b.push(bytes)).ok();
            },
            DecodedData::Palette(pb) => {
                byte_bufs.lock().map(|mut b| b.push(pb.data)).ok();
            },
            DecodedData::Sliding { tail, .. } => {
                bufs.lock().map(|mut b| b.push(tail)).ok();
            },
        }
    }
}

/// Recycled 16-bit symbol buffers, so that steady-state chunks reuse already-mapped memory.
pub(super) type BufPool = Mutex<Vec<Vec<u16>>>;

/// Recycled byte buffers for direct-`u8` chunks and compact symbol streams.
pub(super) type ByteBufPool = Mutex<Vec<Vec<u8>>>;

/// An empty buffer with room for at least `reserve` elements (or at least 75% of `reserve`
/// for non-sliding chunks when a recycled buffer is close in size), and whether it was allocated
/// by this call.
///
/// Takes the smallest recycled buffer with capacity in `reserve..=limit`, falling back for
/// non-sliding chunks to the largest recycled buffer of at least `reserve * 3 / 4` so minor
/// chunk-size variations reuse pooled memory without evicting it. A `sliding` buffer (see
/// [`SymBuf`]) takes only a buffer of at most four times its size and is allocated otherwise,
/// so that chunks keeping only their last symbols leave the large buffers to chunks that keep
/// all of theirs. If no buffer fits a non-sliding chunk, the largest recycled buffer is evicted
/// and dropped outside the pool lock before allocating a fresh one.
pub(super) fn take_buf<T>(
    bufs: &Mutex<Vec<Vec<T>>>,
    reserve: usize,
    sliding: bool,
) -> (Vec<T>, bool) {
    let limit = if sliding {
        reserve.saturating_mul(4)
    } else {
        usize::MAX
    };
    let mut evicted: Option<Vec<T>> = None;
    let recycled = bufs.lock().ok().and_then(|mut pool| {
        let fit = pool
            .iter()
            .enumerate()
            .filter(|(_, b)| (reserve..=limit).contains(&b.capacity()))
            .min_by_key(|(_, b)| b.capacity())
            .map(|(i, _)| i)
            .or_else(|| {
                if sliding || reserve == 0 {
                    return None;
                }
                let min_cap = reserve - reserve / 4;
                pool.iter()
                    .enumerate()
                    .filter(|(_, b)| b.capacity() >= min_cap && b.capacity() > 0)
                    .max_by_key(|(_, b)| b.capacity())
                    .map(|(i, _)| i)
            });
        match fit {
            Some(i) => Some(pool.swap_remove(i)),
            None if sliding => None,
            None => {
                let largest = pool
                    .iter()
                    .enumerate()
                    .max_by_key(|(_, b)| b.capacity())
                    .map(|(i, _)| i);
                if let Some(i) = largest {
                    evicted = Some(pool.swap_remove(i));
                }
                None
            },
        }
    });
    drop(evicted);
    match recycled {
        Some(mut b) => {
            b.clear();
            (b, false)
        },
        None => (Vec::with_capacity(reserve), true),
    }
}

pub(super) fn invalid(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.to_string())
}

/// Reads the trailer of the member whose last block ended at bit `after_bit`, and the header of
/// the next member. Returns the trailer and the start of the next member's first block, or
/// `None` at the end of the stream.
fn next_member(
    input: &mut ChunkInput<'_>,
    after_bit: u64,
) -> io::Result<(MemberTrailer, Option<u64>)> {
    let (file, file_len) = (input.file, input.file_len);
    let trailer_at = after_bit.div_ceil(8);
    input.ensure(trailer_at + 8)?;
    let t = input.from(trailer_at);
    if t.len() < 8 {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "truncated gzip member trailer",
        ));
    }
    let trailer = MemberTrailer {
        crc: u32::from_le_bytes([t[0], t[1], t[2], t[3]]),
        isize: u32::from_le_bytes([t[4], t[5], t[6], t[7]]),
    };
    let next = trailer_at + 8;
    if next >= file_len {
        return Ok((trailer, None));
    }
    let mut ahead = 64 << 10;
    input.ensure(next + ahead)?;
    if input.from(next)[0] == 0 {
        // Zero padding after the last member must extend to the end of the file.
        if zeros_to_end(file, file_len, next)? {
            return Ok((trailer, None));
        }
        return Err(invalid("trailing garbage after gzip stream"));
    }
    // Optional header fields have no length limit in the format: read further until the header
    // fits, the file ends or the header exceeds `MAX_MEMBER_HEADER_BYTES`.
    let header = loop {
        match parse_gzip_header(input.from(next)) {
            Err(e)
                if e.kind() == io::ErrorKind::UnexpectedEof
                    && !input.at_eof()
                    && ahead < MAX_MEMBER_HEADER_BYTES =>
            {
                ahead = (ahead * 4).min(MAX_MEMBER_HEADER_BYTES);
                input.ensure(next + ahead)?;
            },
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof && !input.at_eof() => {
                return Err(invalid("gzip member header longer than 16 MiB"));
            },
            Err(e) if e.kind() == io::ErrorKind::InvalidData => {
                return Err(invalid(&format!("invalid gzip member header: {e}")));
            },
            r => break r?,
        }
    };
    Ok((trailer, Some((next + header as u64) << 3)))
}

/// Guesses the `BFINAL` bit of a fixed-Huffman block whose header was not seen, from what
/// follows its end at bit `eob_bit`: a member trailer followed by the end of the file, zero
/// padding, or another gzip header. The guess is checked when the chunk is confirmed.
fn guess_bfinal(input: &mut ChunkInput<'_>, eob_bit: u64) -> io::Result<bool> {
    let next = eob_bit.div_ceil(8) + 8;
    if next >= input.file_len {
        return Ok(next == input.file_len);
    }
    input.ensure(next + 3)?;
    let b = input.from(next);
    if b.starts_with(&[0x1f, 0x8b, 0x08]) {
        return Ok(true);
    }
    Ok(b[0] == 0 && zeros_to_end(input.file, input.file_len, next)?)
}

/// Symbols at which a speculative chunk's sliding symbol buffer discards all but its last
/// 32 Ki symbols (see [`SymBuf`]). The buffer stays below about 420 KiB, so that it stays in
/// the cache of the decoding core.
const SPEC_SLIDE_AT: usize = 4 * WINDOW_SIZE;

/// Symbols at which the L2-resident inflate scratch for [`PaletteBytes`] drains two 64 Ki tiles
/// and slides back to the trailing 32 KiB LZ77 history (160 Ki `u16`s = 320 KiB).
const PALETTE_SLIDE_AT: usize = WINDOW_SIZE + 2 * PALETTE_TILE_SYMS;

thread_local! {
    /// Reusable L2-resident 16-bit inflate scratch for palette-encoded speculative chunks.
    static SPEC_U16_SCRATCH: RefCell<Vec<u16>> = const { RefCell::new(Vec::new()) };
}

/// Compressed bytes read past the known end of a range that is decoded again: more than the
/// decoder reads past a stopping point.
const READ_LIMIT_SLACK: u64 = 4 << 10;

/// Bytes at which the output buffer of a re-inflated chunk passes on the bytes it holds and
/// discards all but its last 32 KiB (see [`SymBuf`]).
const REINFLATE_SLIDE_AT: usize = WINDOW_SIZE + (256 << 10);

/// Symbols a body decode may write past its symbol bound: a 64 Ki-symbol batch plus slack.
const BODY_OVERSHOOT: usize = 80 << 10;

/// Output buffer of one decode.
///
/// `buf` may start with `lead` symbols of known history (the 32 KiB window before the decoded
/// range); back-references reach into it like into decoded output. With a `slide_at` bound,
/// whenever `buf` holds that many symbols at a pause of the decoder, the symbols not yet drained
/// are passed to the drain callback, and all but the last 32 Ki are discarded. Every
/// back-reference reaches at most 32 KiB back, so decoding continues unchanged, and the last
/// 32 Ki symbols of the range stay available at its end.
struct SymBuf<T> {
    buf: Vec<T>,
    lead: usize,
    /// Symbols discarded from the front of `buf` so far, lead included.
    dropped: usize,
    slide_at: usize,
    /// Symbols of `buf` already passed to the drain callback (lead included).
    drained: usize,
}

impl<T: Copy> SymBuf<T> {
    /// `buf` holds the lead; `slide_at` is `usize::MAX` for a buffer that keeps every symbol, or
    /// more than `WINDOW_SIZE`.
    fn new(buf: Vec<T>, slide_at: usize) -> Self {
        debug_assert!(slide_at > WINDOW_SIZE);
        let lead = buf.len();
        Self {
            buf,
            lead,
            dropped: 0,
            slide_at,
            drained: lead,
        }
    }

    /// Symbols decoded so far, discarded ones included.
    fn total(&self) -> usize {
        self.dropped + self.buf.len() - self.lead
    }

    /// Length of `buf` at which `total` reaches `n`.
    fn len_at_total(&self, n: usize) -> usize {
        n.saturating_add(self.lead).saturating_sub(self.dropped)
    }

    /// Discards all but the last `WINDOW_SIZE` symbols; returns how many were discarded.
    fn slide(&mut self) -> usize {
        let k = self.buf.len() - WINDOW_SIZE;
        self.buf.copy_within(k.., 0);
        self.buf.truncate(WINDOW_SIZE);
        self.dropped += k;
        self.drained = self.drained.saturating_sub(k);
        k
    }
}

/// Error for a back-reference into the window before a chunk that reaches bytes of an earlier
/// gzip member.
pub(super) fn too_far_back() -> io::Error {
    invalid("invalid DEFLATE distance: too far back for the gzip member")
}

/// Decodes from `start` until `stop`, the end of the gzip stream, or the symbol cap into `out`,
/// and records every member trailer in `member_ends` at its output position.
///
/// The cap is checked at block boundaries, at every symbol boundary inside fixed-Huffman
/// blocks, and about every 64 Ki symbols inside Dynamic-Huffman blocks, so a range holds fewer
/// than `cap` + 64 Ki symbols.
///
/// Back-references may reach down to `out.buf[floor]`, or with `window_ok` into the unknown
/// window before `out.buf[0]` (see [`decode_dynamic_body`]); both apply until the first member
/// boundary. With `u8` symbols, a reference below `floor` before that boundary reaches bytes of
/// an earlier member and yields [`too_far_back`].
///
/// `start_bfinal` is the `BFINAL` bit of the enclosing block when `start` is inside a
/// fixed-Huffman block, if known. Crosses gzip member boundaries: verifies nothing itself, but
/// records every trailer, so the caller can check CRC-32 and ISIZE in stream order.
#[allow(clippy::too_many_arguments)]
fn decode_into<T: Symbol>(
    input: &mut ChunkInput<'_>,
    start: Pos,
    start_bfinal: Option<bool>,
    mut floor: usize,
    mut window_ok: bool,
    stop: Stop<'_>,
    cap: usize,
    abort: &AtomicBool,
    out: &mut SymBuf<T>,
    member_ends: &mut Vec<(usize, MemberTrailer)>,
    assumed_bfinal: &mut Option<bool>,
    drain: &mut dyn FnMut(&[T]) -> io::Result<()>,
) -> io::Result<End> {
    let (file, file_len) = (input.file, input.file_len);
    let mut cur = start;
    let mut bfinal = start_bfinal;
    *assumed_bfinal = None;
    let mut progressed = false;
    // Header bit of the Dynamic-Huffman block currently loaded into `tables`.
    let mut tables_header: Option<u64> = None;
    let corrupt = || invalid("invalid DEFLATE data in gzip stream");
    with_decode_tables(|tables| {
        let end = loop {
            if abort.load(Ordering::Relaxed) {
                return Err(io::Error::other("parallel gzip decode aborted"));
            }
            let bit = cur.bit();
            if (bit >> 3).saturating_sub(input.base) >= 2 * BLOCK_MARGIN {
                input.discard_before(bit >> 3);
            }
            // First bit at which a stop applies, and whether it applies already.
            let stop_bit = match stop {
                Stop::AtOrAfter(t) | Stop::Exact(t) => t,
                Stop::At(p) => p.bit(),
                Stop::Successor { from, sync } if bit >= from => sync
                    .get(file, file_len, abort)
                    .map_or(from, Pos::bit)
                    .max(from),
                Stop::Successor { from, .. } => from,
            };
            if bit >= stop_bit || (progressed && out.total() >= cap) {
                break End::At { pos: cur, bfinal };
            }
            if out.buf.len() >= out.slide_at {
                drain(&out.buf[out.drained..])?;
                out.drained = out.buf.len();
                floor = floor.saturating_sub(out.slide());
                window_ok = false;
            }
            let mark = out.buf.len();
            // Body decodes pause where the cap is reached or the buffer has to slide.
            let bound = out.len_at_total(cap).min(out.slide_at);
            let body_err = |e: BodyError| match e {
                BodyError::BelowFloor if !T::MARKERS && member_ends.is_empty() => too_far_back(),
                _ => corrupt(),
            };
            let block_end = match cur {
                Pos::Block(bit) => {
                    input.ensure((bit >> 3) + HEADER_MARGIN)?;
                    let local = (bit - (input.base << 3)) as usize;
                    let mut br = BitReader::from_bit_offset(&input.buf, local);
                    let (last, kind) =
                        read_block_header_into(&mut br, tables).ok_or_else(corrupt)?;
                    bfinal = Some(last);
                    match kind {
                        // Huffman-coded bodies are decoded below, in pieces if necessary.
                        BlockKind::Fixed => {
                            cur = Pos::InFixed(bit + 3);
                            continue;
                        },
                        BlockKind::Dynamic => {
                            cur = Pos::InDynamic {
                                header: bit,
                                bit: (input.base << 3) + br.bit_pos() as u64,
                            };
                            tables_header = Some(bit);
                            continue;
                        },
                        BlockKind::Stored => {
                            let mut br = BitReader::from_bit_offset(&input.buf, local);
                            decode_stored_block(&mut br, &mut out.buf).ok_or_else(corrupt)?;
                            progressed = true;
                            (input.base << 3) + br.bit_pos() as u64
                        },
                    }
                },
                Pos::InFixed(bit) | Pos::InDynamic { bit, .. } => {
                    // At least one symbol per call, so that a zero cap still makes progress.
                    let body_cap = if progressed {
                        bound
                    } else {
                        bound.max(mark + 1)
                    };
                    let local = (bit - (input.base << 3)) as usize;
                    input.ensure((bit >> 3) + BLOCK_MARGIN)?;
                    // Stop before the end of the buffered input (a symbol takes at most 48 bits,
                    // and the Dynamic-Huffman decoder reads at most 64 bits past this limit); the
                    // next iteration reads further.
                    let limit = if input.at_eof() {
                        usize::MAX
                    } else {
                        (input.buf.len() << 3).saturating_sub(128)
                    };
                    let local_stop = usize::try_from(stop_bit.saturating_sub(input.base << 3))
                        .unwrap_or(usize::MAX)
                        .min(limit);
                    let res = if let Pos::InDynamic { header, .. } = cur {
                        if tables_header != Some(header) {
                            let last = read_dynamic_header_into(
                                input.file,
                                input.file_len,
                                header,
                                tables,
                            )?;
                            bfinal = Some(last);
                            tables_header = Some(header);
                        }
                        // A range that ends inside this block ends at an exact symbol boundary.
                        let ends_here = matches!(
                            stop,
                            Stop::At(Pos::InDynamic { header: h, .. }) if h == header
                        );
                        if ends_here {
                            decode_dynamic_body_exact(
                                &input.buf,
                                local,
                                tables,
                                &mut out.buf,
                                floor,
                                window_ok,
                                local_stop,
                                body_cap,
                            )
                        } else {
                            decode_dynamic_body(
                                &input.buf,
                                local,
                                tables,
                                &mut out.buf,
                                floor,
                                window_ok,
                                limit,
                                body_cap,
                            )
                        }
                    } else {
                        decode_fixed_body(
                            &input.buf,
                            local,
                            &mut out.buf,
                            floor,
                            window_ok,
                            local_stop,
                            body_cap,
                        )
                    };
                    progressed = true;
                    let (eob, after) = res.map_err(body_err)?;
                    let bit_after = (input.base << 3) + after as u64;
                    if !eob {
                        cur = match cur {
                            Pos::InDynamic { header, .. } => Pos::InDynamic {
                                header,
                                bit: bit_after,
                            },
                            _ => Pos::InFixed(bit_after),
                        };
                        continue;
                    }
                    bit_after
                },
            };
            // The block ended at `block_end`.
            let last = match bfinal {
                Some(f) => f,
                None => {
                    let f = guess_bfinal(input, block_end)?;
                    *assumed_bfinal = Some(f);
                    f
                },
            };
            bfinal = None;
            if !last {
                cur = Pos::Block(block_end);
                continue;
            }
            let (trailer, next) = next_member(input, block_end)?;
            member_ends.push((out.total(), trailer));
            let Some(first_block) = next else {
                break End::FileEnd;
            };
            cur = Pos::Block(first_block);
            floor = out.buf.len();
            window_ok = false;
        };
        Ok(end)
    })
}

/// Decodes from `start` until `stop`, the end of the gzip stream, or the symbol cap into
/// marker-decoder symbols (see [`decode_into`]).
///
/// With `sliding`, only the last symbols are kept (see [`SymBuf`]), and the range is to be
/// re-inflated with [`reinflate`] once its window is known. Without `sliding`, symbols are
/// streamed in L2-resident 64 Ki tiles into [`PaletteBytes`] backed by `byte_bufs`.
#[allow(clippy::too_many_arguments)]
pub(super) fn decode_range(
    input: &mut ChunkInput<'_>,
    start: Pos,
    start_bfinal: Option<bool>,
    at_member_start: bool,
    stop: Stop<'_>,
    cap: usize,
    reserve: usize,
    sliding: bool,
    abort: &AtomicBool,
    bufs: &BufPool,
    byte_bufs: &ByteBufPool,
    assumed_bfinal: &mut Option<bool>,
    stats: Option<&ParallelGzStats>,
) -> io::Result<Decoded> {
    if sliding {
        let slide_reserve = SPEC_SLIDE_AT + BODY_OVERSHOOT;
        let (syms, fresh) = take_buf(bufs, slide_reserve, true);
        let initial_capacity = if fresh { 0 } else { syms.capacity() };
        let mut out = SymBuf::new(syms, SPEC_SLIDE_AT);
        let mut member_ends = Vec::new();
        let end = decode_into(
            input,
            start,
            start_bfinal,
            0,
            !at_member_start,
            stop,
            cap,
            abort,
            &mut out,
            &mut member_ends,
            assumed_bfinal,
            &mut |_| Ok(()),
        )?;
        if let Some(s) = stats {
            stats::add(
                &s.sym_alloc_bytes,
                2 * out.buf.capacity().saturating_sub(initial_capacity) as u64,
            );
            s.max_chunk_symbols
                .fetch_max(out.total() as u64, Ordering::Relaxed);
        }
        return Ok(Decoded {
            start,
            data: DecodedData::Sliding {
                tail: out.buf,
                dropped: out.dropped,
            },
            member_ends,
            at_member_start,
            assumed_bfinal: *assumed_bfinal,
            end,
        });
    }

    let (byte_buf, fresh) = take_buf(byte_bufs, reserve, false);
    let initial_capacity = if fresh { 0 } else { byte_buf.capacity() };
    let mut pb = PaletteBytes::new(byte_buf);
    let mut member_ends = Vec::new();

    let end = SPEC_U16_SCRATCH.with(|cell| {
        let mut owned = Vec::new();
        let mut guard = cell.try_borrow_mut().ok();
        let scratch_slot = guard.as_deref_mut().unwrap_or(&mut owned);
        let mut scratch = std::mem::take(scratch_slot);
        scratch.clear();
        scratch.reserve(PALETTE_SLIDE_AT + BODY_OVERSHOOT);
        let mut out = SymBuf::new(scratch, PALETTE_SLIDE_AT);
        let res: io::Result<End> = with_encoder_scratch(|enc| {
            let end = decode_into(
                input,
                start,
                start_bfinal,
                0,
                !at_member_start,
                stop,
                cap,
                abort,
                &mut out,
                &mut member_ends,
                assumed_bfinal,
                &mut |slice| {
                    pb.push_syms(slice, enc);
                    Ok(())
                },
            )?;
            if out.drained < out.buf.len() {
                pb.push_syms(&out.buf[out.drained..], enc);
            }
            debug_assert_eq!(pb.total_syms, out.total());
            let keep = out.buf.len().min(WINDOW_SIZE);
            pb.tail.extend_from_slice(&out.buf[out.buf.len() - keep..]);
            Ok(end)
        });
        *scratch_slot = out.buf;
        res
    })?;

    if let Some(s) = stats {
        stats::add(
            &s.sym_alloc_bytes,
            pb.data.capacity().saturating_sub(initial_capacity) as u64,
        );
        s.max_chunk_symbols
            .fetch_max(pb.total_syms as u64, Ordering::Relaxed);
    }
    Ok(Decoded {
        start,
        data: DecodedData::Palette(pb),
        member_ends,
        at_member_start,
        assumed_bfinal: *assumed_bfinal,
        end,
    })
}

/// Decodes directly into `u8` bytes from `start` with a known history (`window` + `valid`, or
/// empty history when `window` is `None` and `at_member_start` is `true`). Never emits markers
/// and never requires re-inflation.
#[allow(clippy::too_many_arguments)]
pub(super) fn decode_direct_u8(
    input: &mut ChunkInput<'_>,
    start: Pos,
    start_bfinal: Option<bool>,
    at_member_start: bool,
    window: Option<(&[u8; WINDOW_SIZE], usize)>,
    stop: Stop<'_>,
    cap: usize,
    reserve: usize,
    abort: &AtomicBool,
    byte_bufs: &ByteBufPool,
    assumed_bfinal: &mut Option<bool>,
    stats: Option<&ParallelGzStats>,
) -> io::Result<Decoded> {
    let lead = if window.is_some() { WINDOW_SIZE } else { 0 };
    let total_reserve = reserve.saturating_add(lead);
    let (mut buf, fresh) = take_buf(byte_bufs, total_reserve, false);
    let initial_capacity = if fresh { 0 } else { buf.capacity() };
    let floor = match window {
        Some((win, valid)) => {
            buf.extend_from_slice(win);
            if at_member_start {
                WINDOW_SIZE
            } else {
                WINDOW_SIZE - valid.min(WINDOW_SIZE)
            }
        },
        None => 0,
    };
    let mut out = SymBuf::new(buf, usize::MAX);
    let mut member_ends = Vec::new();
    let end = decode_into::<u8>(
        input,
        start,
        start_bfinal,
        floor,
        false,
        stop,
        cap,
        abort,
        &mut out,
        &mut member_ends,
        assumed_bfinal,
        &mut |_| Ok(()),
    )?;
    if let Some(s) = stats {
        stats::add(
            &s.sym_alloc_bytes,
            out.buf.capacity().saturating_sub(initial_capacity) as u64,
        );
        s.max_chunk_symbols
            .fetch_max(out.total() as u64, Ordering::Relaxed);
    }
    Ok(Decoded {
        start,
        data: DecodedData::Direct {
            bytes: out.buf,
            start: lead,
        },
        member_ends,
        at_member_start,
        assumed_bfinal: *assumed_bfinal,
        end,
    })
}

/// Decodes chunk `d` again from its start, after the 32 KiB `window` before it, of which the
/// last `valid` bytes belong to the current member, and passes its bytes in stream order to
/// `emit`, in pieces of at most about 320 KiB. `start_bfinal` is the `BFINAL` bit of the enclosing
/// block if `d` starts inside a fixed-Huffman block, as known from the confirmed stream.
///
/// `buf` is scratch memory, reused across calls. The decode must end where `d` ended, with the
/// same output length and member boundaries; anything else is an error.
#[allow(clippy::too_many_arguments)]
pub(super) fn reinflate(
    file: &File,
    file_len: u64,
    d: &Decoded,
    start_bfinal: Option<bool>,
    window: &[u8; WINDOW_SIZE],
    valid: usize,
    abort: &AtomicBool,
    buf: &mut Vec<u8>,
    emit: &mut dyn FnMut(&[u8]) -> io::Result<()>,
) -> io::Result<()> {
    let mut scratch = std::mem::take(buf);
    scratch.clear();
    scratch.reserve(REINFLATE_SLIDE_AT + BODY_OVERSHOOT);
    scratch.extend_from_slice(window);
    let mut out = SymBuf::new(scratch, REINFLATE_SLIDE_AT);
    // References below the floor reach bytes of an earlier member.
    let floor = if d.at_member_start {
        WINDOW_SIZE
    } else {
        WINDOW_SIZE - valid.min(WINDOW_SIZE)
    };
    let stop = match d.end {
        End::At { pos, .. } => Stop::At(pos),
        End::FileEnd => Stop::AtOrAfter(u64::MAX),
    };
    let mut input = ChunkInput::new(file, file_len, d.start.bit() >> 3);
    // The range ends where the speculative decode ended; reading far past it would cost more
    // than the decode itself for short ranges of well-compressed data.
    if let End::At { pos, .. } = d.end {
        input.read_limit = Some((pos.bit() >> 3) + READ_LIMIT_SLACK);
    }
    let mut member_ends = Vec::with_capacity(d.member_ends.len());
    // One symbol past the speculative length bounds the work if the file changed in between.
    let cap = d.len().saturating_add(1);
    let r = decode_into(
        &mut input,
        d.start,
        start_bfinal,
        floor,
        false,
        stop,
        cap,
        abort,
        &mut out,
        &mut member_ends,
        &mut None,
        emit,
    )
    .and_then(|end| {
        emit(&out.buf[out.drained..])?;
        let same_end = match (end, d.end) {
            (End::At { pos: a, .. }, End::At { pos: b, .. }) => a == b,
            (a, b) => a == b,
        };
        let same_members = member_ends
            .iter()
            .map(|e| e.0)
            .eq(d.member_ends.iter().map(|e| e.0));
        if same_end && same_members && out.total() == d.len() {
            Ok(())
        } else {
            Err(io::Error::other(
                "parallel gzip re-inflation does not match the speculative decode",
            ))
        }
    });
    *buf = out.buf;
    r
}

/// Result of decoding one planned chunk on a worker.
pub(super) enum Speculation {
    /// The finder reported no sync point for the chunk.
    NoStart,
    /// Decoding from the chunk's sync point failed. The error is genuine if that sync point is
    /// where the preceding chunk ends, and the chunk did not guess a `BFINAL` bit (see
    /// [`Decoded::assumed_bfinal`]) before it failed.
    Failed {
        start: Pos,
        error: io::Error,
        guessed: bool,
    },
    Decoded(Decoded),
}

impl Speculation {
    pub(super) fn start(&self) -> Option<Pos> {
        match self {
            Speculation::NoStart => None,
            Speculation::Failed { start, .. } => Some(*start),
            Speculation::Decoded(d) => Some(d.start),
        }
    }
}

/// Decodes one planned chunk from its sync point (or `known_start`) to the successor's.
///
/// Chunks with a known member-start offset (`known_start.is_some()`, i.e. Chunk 0) decode
/// directly into `u8` bytes and are never re-inflated. Speculative chunks decode into 16-bit
/// symbols, keeping only the sliding tail when `sliding` is set.
#[allow(clippy::too_many_arguments)]
pub(super) fn speculate(
    file: &File,
    file_len: u64,
    from_byte: u64,
    known_start: Option<u64>,
    own: &SyncCell,
    successor: Option<&SyncCell>,
    to_byte: u64,
    cap: usize,
    reserve: usize,
    sliding: bool,
    abort: &AtomicBool,
    bufs: &BufPool,
    byte_bufs: &ByteBufPool,
    stats: Option<&ParallelGzStats>,
) -> Speculation {
    let Some(start) = known_start
        .map(Pos::Block)
        .or_else(|| own.get(file, file_len, abort))
    else {
        return Speculation::NoStart;
    };
    let mut input = ChunkInput::new(file, file_len, (start.bit() >> 3).min(from_byte));
    let stop = match successor {
        Some(sync) => Stop::Successor {
            from: to_byte << 3,
            sync,
        },
        None => Stop::AtOrAfter(to_byte << 3),
    };
    let mut assumed = None;
    let res = if known_start.is_some() {
        decode_direct_u8(
            &mut input,
            start,
            None,
            true,
            None,
            stop,
            cap,
            reserve,
            abort,
            byte_bufs,
            &mut assumed,
            stats,
        )
    } else {
        decode_range(
            &mut input,
            start,
            None,
            false,
            stop,
            cap,
            reserve,
            sliding,
            abort,
            bufs,
            byte_bufs,
            &mut assumed,
            stats,
        )
    };
    match res {
        Ok(d) => Speculation::Decoded(d),
        Err(error) => Speculation::Failed {
            start,
            error,
            guessed: assumed.is_some(),
        },
    }
}
