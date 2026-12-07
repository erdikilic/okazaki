//! Delivery: resolves a confirmed chunk's L2-tiled palette symbols against the window before it,
//! or decodes the chunk again with that window, streams the bytes to the sink with per-member
//! CRC-32 values, and checks member trailers.

use std::fs::File;
use std::io;
use std::sync::atomic::{AtomicBool, Ordering};

use zlib_rs::crc32;

use super::chunk::{Decoded, DecodedData, MemberTrailer, invalid, reinflate, too_far_back};
use super::inflate::MARKER;
use super::palette::{
    PALETTE_TILE_SYMS, PaletteBytes, TileKind, fill_palette_lut, init_ascii_lut,
    resolve_palette_escaped, resolve_palette_no_escape, resolve_raw_u16_bytes,
};
use super::stats::{self, ParallelGzStats};
use super::{ParallelGzSink, WINDOW_SIZE};

/// Size of the reusable output slab each worker hands to [`ParallelGzSink::on_slab`].
/// Sized to stay L2-resident across marker resolution, CRC-32, and sink delivery.
const SLAB_BYTES: usize = 256 << 10;

/// Contiguous output of one chunk that belongs to a single gzip member.
pub(super) struct Segment {
    pub(super) crc: u32,
    pub(super) len: u64,
    /// Present when the member ends right after this segment.
    pub(super) end: Option<MemberTrailer>,
}

/// A chunk after its output reached the sink.
pub(super) struct Delivered<S> {
    pub(super) state: S,
    pub(super) segments: Vec<Segment>,
}

/// Resolves a chunk against the 32 KiB `window` preceding it, of which the last `valid` bytes
/// belong to the current member, and streams the bytes to `sink` in slabs.
pub(super) fn deliver<S: Send, K: ParallelGzSink<S>>(
    sink: &K,
    seq: usize,
    d: &Decoded,
    window: &[u8; WINDOW_SIZE],
    valid: usize,
    abort: &AtomicBool,
    stats: Option<&ParallelGzStats>,
) -> io::Result<Delivered<S>> {
    let t0 = stats::start(stats);
    let mut state = sink.init_chunk(seq, seq == 0);
    let segments = match &d.data {
        DecodedData::Direct { bytes, start } => {
            deliver_direct(sink, &mut state, d, &bytes[*start..], abort, stats)?
        },
        DecodedData::Palette(pb) => PALETTE_SCRATCH.with(|cell| {
            // The sink may run work-stealing jobs that deliver another chunk on this thread, so
            // the shared scratch is used only when it is free.
            let mut owned = None;
            let mut guard = cell.try_borrow_mut().ok();
            let (lut, slab) = match guard.as_deref_mut() {
                Some(scratch) => {
                    let (l, s) = scratch
                        .get_or_insert_with(|| (init_ascii_lut(), vec![0u8; PALETTE_TILE_SYMS]));
                    (l, s)
                },
                None => {
                    let (l, s) = owned.insert((init_ascii_lut(), vec![0u8; PALETTE_TILE_SYMS]));
                    (l, s)
                },
            };
            deliver_palette(
                sink, &mut state, d, pb, window, valid, abort, lut, slab, stats,
            )
        })?,
        DecodedData::Sliding { .. } => {
            return Err(io::Error::other(
                "parallel gzip chunk without its symbols cannot be resolved",
            ));
        },
    };
    if let Some(s) = stats {
        stats::add(&s.delivered_bytes, d.len() as u64);
    }
    stats::add_time(stats, t0, |s| &s.deliver_ns);
    Ok(Delivered { state, segments })
}

/// Streams already-concrete bytes of a direct-`u8` chunk to `sink` in slabs without marker
/// resolution.
fn deliver_direct<S: Send, K: ParallelGzSink<S>>(
    sink: &K,
    state: &mut S,
    d: &Decoded,
    bytes: &[u8],
    abort: &AtomicBool,
    stats: Option<&ParallelGzStats>,
) -> io::Result<Vec<Segment>> {
    let mut segments = Segmenter::new(d, stats);
    let mut pos = 0usize;
    while pos < bytes.len() {
        if abort.load(Ordering::Relaxed) {
            return Err(io::Error::other("parallel gzip decode aborted"));
        }
        let take = (bytes.len() - pos).min(SLAB_BYTES);
        segments.push(&bytes[pos..pos + take], |b| sink.on_slab(state, b))?;
        pos += take;
    }
    Ok(segments.finish())
}

/// Delivers chunk `d`, whose symbols were not kept, by decoding it again from its start with
/// the 32 KiB `window` preceding it (see [`reinflate`]), and streams the bytes to `sink`.
#[allow(clippy::too_many_arguments)]
pub(super) fn deliver_reinflated<S: Send, K: ParallelGzSink<S>>(
    sink: &K,
    seq: usize,
    d: &Decoded,
    start_bfinal: Option<bool>,
    window: &[u8; WINDOW_SIZE],
    valid: usize,
    file: &File,
    file_len: u64,
    abort: &AtomicBool,
    stats: Option<&ParallelGzStats>,
) -> io::Result<Delivered<S>> {
    let t0 = stats::start(stats);
    let mut state = sink.init_chunk(seq, seq == 0);
    let mut segments = Segmenter::new(d, stats);
    // Time spent passing bytes on, which is not re-inflation time.
    let mut emit_ns = 0u64;
    REINFLATE_SCRATCH.with(|cell| {
        // The sink may run work-stealing jobs that deliver another chunk on this thread, so the
        // shared scratch is used only when it is free.
        let mut owned = Vec::new();
        let mut guard = cell.try_borrow_mut().ok();
        let buf = guard.as_deref_mut().unwrap_or(&mut owned);
        reinflate(
            file,
            file_len,
            d,
            start_bfinal,
            window,
            valid,
            abort,
            buf,
            &mut |bytes| {
                let t1 = stats::start(stats);
                let r = segments.push(bytes, |b| sink.on_slab(&mut state, b));
                if let Some(t1) = t1 {
                    emit_ns += stats::ns_since(t1);
                }
                r
            },
        )
    })?;
    if let (Some(s), Some(t0)) = (stats, t0) {
        let total = stats::ns_since(t0);
        stats::add(&s.delivered_bytes, d.len() as u64);
        stats::add(&s.reinflate_chunks, 1);
        stats::add(&s.reinflated_bytes, d.len() as u64);
        stats::add(&s.reinflate_ns, total.saturating_sub(emit_ns));
        stats::add(&s.deliver_ns, total);
    }
    Ok(Delivered {
        state,
        segments: segments.finish(),
    })
}

thread_local! {
    /// Output buffer of the re-inflating thread, reused across chunks.
    static REINFLATE_SCRATCH: std::cell::RefCell<Vec<u8>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

/// Splits a chunk's output, passed on in pieces, into member segments with CRC-32 values.
struct Segmenter<'a> {
    ends: std::iter::Peekable<std::slice::Iter<'a, (usize, MemberTrailer)>>,
    pos: usize,
    seg_start: usize,
    crc: u32,
    segments: Vec<Segment>,
    stats: Option<&'a ParallelGzStats>,
}

impl<'a> Segmenter<'a> {
    fn new(d: &'a Decoded, stats: Option<&'a ParallelGzStats>) -> Self {
        Self {
            ends: d.member_ends.iter().peekable(),
            pos: 0,
            seg_start: 0,
            crc: 0,
            segments: Vec::with_capacity(d.member_ends.len() + 1),
            stats,
        }
    }

    /// Closes the segments of members that end at the current position.
    fn close_ended(&mut self) {
        while let Some(&&(at, t)) = self.ends.peek()
            && at <= self.pos
        {
            self.segments.push(Segment {
                crc: self.crc,
                len: (self.pos - self.seg_start) as u64,
                end: Some(t),
            });
            self.crc = 0;
            self.seg_start = self.pos;
            self.ends.next();
        }
    }

    /// Adds the next `bytes` of the chunk to the CRC-32 of their member and passes them to
    /// `out`, split at member boundaries.
    fn push(
        &mut self,
        mut bytes: &[u8],
        mut out: impl FnMut(&[u8]) -> io::Result<()>,
    ) -> io::Result<()> {
        loop {
            self.close_ended();
            if bytes.is_empty() {
                return Ok(());
            }
            let seg_end = self.ends.peek().map_or(usize::MAX, |e| e.0);
            let (head, rest) = bytes.split_at((seg_end - self.pos).min(bytes.len()));
            let t0 = stats::start(self.stats);
            self.crc = crc32::crc32(self.crc, head);
            stats::add_time(self.stats, t0, |s| &s.crc_ns);
            let t0 = stats::start(self.stats);
            out(head)?;
            stats::add_time(self.stats, t0, |s| &s.sink_ns);
            self.pos += head.len();
            bytes = rest;
        }
    }

    /// The segments of the chunk, once all its bytes were pushed.
    fn finish(mut self) -> Vec<Segment> {
        self.close_ended();
        if self.pos > self.seg_start {
            self.segments.push(Segment {
                crc: self.crc,
                len: (self.pos - self.seg_start) as u64,
                end: None,
            });
        }
        self.segments
    }
}

/// L1 256-byte palette lookup table and L2-sized tile output slab of one delivering thread.
type PaletteScratch = ([u8; 256], Vec<u8>);

thread_local! {
    /// Per-thread scratch for tiled palette marker resolution, reused across chunks.
    static PALETTE_SCRATCH: std::cell::RefCell<Option<PaletteScratch>> =
        const { std::cell::RefCell::new(None) };
}

/// Resolves and streams the L2-tiled [`PaletteBytes`] of `d` against `window`, returning the
/// member segments.
#[allow(clippy::too_many_arguments)]
fn deliver_palette<S: Send, K: ParallelGzSink<S>>(
    sink: &K,
    state: &mut S,
    d: &Decoded,
    pb: &PaletteBytes,
    window: &[u8; WINDOW_SIZE],
    valid: usize,
    abort: &AtomicBool,
    lut: &mut [u8; 256],
    slab: &mut [u8],
    stats: Option<&ParallelGzStats>,
) -> io::Result<Vec<Segment>> {
    let mut segments = Segmenter::new(d, stats);
    let min_valid_idx = WINDOW_SIZE.saturating_sub(valid);
    let tiles = &pb.tiles;
    let mut ti = 0usize;
    while ti < tiles.len() {
        if abort.load(Ordering::Relaxed) {
            return Err(io::Error::other("parallel gzip decode aborted"));
        }
        let tile = tiles[ti];
        // Window markers occur only before the chunk's first member boundary; they must reference
        // bytes belonging to the current member.
        if valid < WINDOW_SIZE && usize::from(tile.min_win_idx) < min_valid_idx {
            return Err(too_far_back());
        }

        if tile.kind == TileKind::AsciiLiteral {
            // Pure ASCII literal tiles require zero resolution; coalesce contiguous literal tiles
            // up to `SLAB_BYTES` and stream directly from `pb.data`.
            let start = tile.data_start;
            let mut end = tile.data_end;
            ti += 1;
            while ti < tiles.len()
                && tiles[ti].kind == TileKind::AsciiLiteral
                && tiles[ti].data_start == end
                && (tiles[ti].data_end - start) <= SLAB_BYTES
            {
                end = tiles[ti].data_end;
                ti += 1;
            }
            if let Some(s) = stats {
                stats::add(&s.resolve_blocks, ((end - start) / 64) as u64);
            }
            segments.push(&pb.data[start..end], |b| sink.on_slab(state, b))?;
            continue;
        }

        let sym_count = tile.sym_count as usize;
        let src = &pb.data[tile.data_start..tile.data_end];
        let out = &mut slab[..sym_count];
        let t0 = stats::start(stats);
        match tile.kind {
            TileKind::AsciiLiteral => unreachable!(),
            TileKind::PaletteNoEscape => {
                let ps = tile.pal_start as usize;
                let pal = &pb.palettes[ps..ps + usize::from(tile.pal_len)];
                fill_palette_lut(lut, pal, window);
                resolve_palette_no_escape(out, src, lut);
            },
            TileKind::PaletteEscaped => {
                let ps = tile.pal_start as usize;
                let pal = &pb.palettes[ps..ps + usize::from(tile.pal_len)];
                fill_palette_lut(lut, pal, window);
                let written = resolve_palette_escaped(out, src, lut, window);
                debug_assert_eq!(written, sym_count);
            },
            TileKind::RawU16 => {
                resolve_raw_u16_bytes(out, src, window);
            },
        }
        stats::add_time(stats, t0, |s| &s.resolve_ns);
        if let Some(s) = stats {
            let blocks = (sym_count / 64) as u64;
            stats::add(&s.resolve_blocks, blocks);
            if tile.min_win_idx != u16::MAX {
                stats::add(&s.resolve_marker_blocks, blocks.max(1));
                stats::add(&s.marker_symbols, u64::from(tile.pal_len));
            }
        }
        segments.push(out, |b| sink.on_slab(state, b))?;
        ti += 1;
    }
    Ok(segments.finish())
}

/// The 32 KiB window after chunk `d`, given the window before it, and how many of its trailing
/// bytes belong to the member that is current at the end of `d`.
pub(super) fn window_after(
    d: &Decoded,
    window: &[u8; WINDOW_SIZE],
    valid: usize,
) -> (Box<[u8; WINDOW_SIZE]>, usize) {
    let n = d.len();
    let mut w = Box::new([0u8; WINDOW_SIZE]);
    match &d.data {
        DecodedData::Direct { bytes, start } => {
            let slice = &bytes[*start..];
            if n >= WINDOW_SIZE {
                w.copy_from_slice(&slice[n - WINDOW_SIZE..]);
            } else {
                w[..WINDOW_SIZE - n].copy_from_slice(&window[n..]);
                w[WINDOW_SIZE - n..].copy_from_slice(slice);
            }
        },
        DecodedData::Palette(pb) => {
            resolve_tail_into_window(&mut w, &pb.tail, n, window);
        },
        DecodedData::Sliding { tail, .. } => {
            resolve_tail_into_window(&mut w, tail, n, window);
        },
    }
    let carried = if d.at_member_start { 0 } else { valid };
    let v = match d.member_ends.last() {
        Some(&(p, _)) => n - p,
        None => carried + n,
    };
    (w, v.min(WINDOW_SIZE))
}

fn resolve_tail_into_window(
    w: &mut [u8; WINDOW_SIZE],
    tail: &[u16],
    n: usize,
    window: &[u8; WINDOW_SIZE],
) {
    let kept = tail.len();
    let resolve = |s: u16| {
        if s & MARKER != 0 {
            window[usize::from(s & !MARKER)]
        } else {
            s as u8
        }
    };
    if n >= WINDOW_SIZE {
        for (o, &s) in w.iter_mut().zip(&tail[kept.saturating_sub(WINDOW_SIZE)..]) {
            *o = resolve(s);
        }
    } else {
        w[..WINDOW_SIZE - n].copy_from_slice(&window[n..]);
        for (o, &s) in w[WINDOW_SIZE - n..].iter_mut().zip(tail) {
            *o = resolve(s);
        }
    }
}

/// Running CRC-32 and length of the member being decoded.
#[derive(Default)]
pub(super) struct MemberCheck {
    crc: u32,
    pub(super) len: u64,
}

impl MemberCheck {
    pub(super) fn add(&mut self, crc: u32, len: u64) {
        if len == 0 {
            return;
        }
        self.crc = if self.len == 0 {
            crc
        } else {
            crc32::crc32_combine(self.crc, crc, len)
        };
        self.len += len;
    }

    pub(super) fn finish(&mut self, t: MemberTrailer) -> io::Result<()> {
        if self.crc != t.crc {
            return Err(invalid(&format!(
                "gzip CRC-32 mismatch (expected 0x{:08x}, computed 0x{:08x})",
                t.crc, self.crc
            )));
        }
        if self.len as u32 != t.isize {
            return Err(invalid(&format!(
                "gzip ISIZE mismatch (expected {}, computed {})",
                t.isize, self.len as u32
            )));
        }
        *self = Self::default();
        Ok(())
    }
}
