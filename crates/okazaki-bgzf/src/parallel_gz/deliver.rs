//! Delivery: resolves a confirmed chunk's markers against the window before it, or decodes the
//! chunk again with that window, streams the bytes to the sink with per-member CRC-32 values,
//! and checks member trailers.

use std::fs::File;
use std::io;
use std::sync::atomic::{AtomicBool, Ordering};

use zlib_rs::crc32;

use super::chunk::{Decoded, MemberTrailer, invalid, reinflate, too_far_back};
use super::inflate::MARKER;
use super::stats::{self, ParallelGzStats};
use super::{ParallelGzSink, WINDOW_SIZE};

/// Size of the reusable output slab each worker hands to [`ParallelGzSink::on_slab`].
const SLAB_BYTES: usize = 1 << 20;

/// Fills `t` so that it maps every marker-decoder symbol to its byte under one 32 KiB window.
fn fill_symbol_table(t: &mut [u8; 1 << 16], window: &[u8; WINDOW_SIZE]) {
    for (i, v) in t[..256].iter_mut().enumerate() {
        *v = i as u8;
    }
    t[usize::from(MARKER)..].copy_from_slice(window);
}

/// Resolves `src` into `dst` and returns the bitwise OR of all symbols.
#[inline]
fn resolve_into(dst: &mut [u8], src: &[u16], table: &[u8; 1 << 16]) -> u16 {
    const B: usize = 64;
    let mut any = 0u16;
    let (d_blocks, d_rest) = dst.as_chunks_mut::<B>();
    let (s_blocks, s_rest) = src.as_chunks::<B>();
    for (d, s) in d_blocks.iter_mut().zip(s_blocks) {
        let or = s.iter().fold(0u16, |a, &v| a | v);
        any |= or;
        if or < 0x100 {
            for (o, &v) in d.iter_mut().zip(s) {
                *o = v as u8;
            }
        } else {
            for (o, &v) in d.iter_mut().zip(s) {
                *o = table[usize::from(v)];
            }
        }
    }
    for (o, &v) in d_rest.iter_mut().zip(s_rest) {
        any |= v;
        *o = table[usize::from(v)];
    }
    any
}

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
    if d.dropped > 0 {
        return Err(io::Error::other(
            "parallel gzip chunk without its symbols cannot be resolved",
        ));
    }
    let t0 = stats::start(stats);
    let mut state = sink.init_chunk(seq, seq == 0);
    let segments = SCRATCH.with(|cell| {
        // The sink may run work-stealing jobs that deliver another chunk on this thread, so the
        // shared scratch is used only when it is free.
        let mut owned = None;
        let mut guard = cell.try_borrow_mut().ok();
        let (table, slab) = match guard.as_deref_mut() {
            Some(scratch) => {
                let (t, s) = scratch
                    .get_or_insert_with(|| (Box::new([0u8; 1 << 16]), vec![0u8; SLAB_BYTES]));
                (t, s)
            },
            None => {
                let (t, s) = owned.insert((Box::new([0u8; 1 << 16]), vec![0u8; SLAB_BYTES]));
                (t, s)
            },
        };
        fill_symbol_table(table, window);
        deliver_with(sink, &mut state, d, valid, abort, table, slab, stats)
    })?;
    if let Some(s) = stats {
        stats::add(&s.delivered_bytes, d.syms.len() as u64);
    }
    stats::add_time(stats, t0, |s| &s.deliver_ns);
    Ok(Delivered { state, segments })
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

/// Symbol table and output slab of one delivering thread.
type Scratch = (Box<[u8; 1 << 16]>, Vec<u8>);

thread_local! {
    /// Scratch of the delivering thread, reused across chunks.
    static SCRATCH: std::cell::RefCell<Option<Scratch>> = const { std::cell::RefCell::new(None) };
}

/// Resolves and streams the symbols of `d` with `table` and `slab`; returns the member segments.
#[allow(clippy::too_many_arguments)]
fn deliver_with<S: Send, K: ParallelGzSink<S>>(
    sink: &K,
    state: &mut S,
    d: &Decoded,
    valid: usize,
    abort: &AtomicBool,
    table: &[u8; 1 << 16],
    slab: &mut [u8],
    stats: Option<&ParallelGzStats>,
) -> io::Result<Vec<Segment>> {
    let mut segments = Segmenter::new(d, stats);
    let mut pos = 0usize;
    while pos < d.syms.len() {
        if abort.load(Ordering::Relaxed) {
            return Err(io::Error::other("parallel gzip decode aborted"));
        }
        let take = (d.syms.len() - pos).min(SLAB_BYTES);
        let src = &d.syms[pos..pos + take];
        let out = &mut slab[..take];
        let t0 = stats::start(stats);
        let any = resolve_into(out, src, table);
        // Window markers occur only before the chunk's first member boundary (the decoder
        // rejects them after one); they must reference bytes of the current member.
        if any & MARKER != 0
            && valid < WINDOW_SIZE
            && src
                .iter()
                .any(|&v| v & MARKER != 0 && usize::from(v & !MARKER) < WINDOW_SIZE - valid)
        {
            return Err(too_far_back());
        }
        stats::add_time(stats, t0, |s| &s.resolve_ns);
        if let Some(s) = stats {
            let (blocks, _) = src.as_chunks::<64>();
            let marked = blocks
                .iter()
                .filter(|b| b.iter().fold(0u16, |a, &v| a | v) >= 0x100)
                .count();
            stats::add(&s.resolve_blocks, blocks.len() as u64);
            stats::add(&s.resolve_marker_blocks, marked as u64);
            let markers = src.iter().filter(|&&v| v >= 0x100).count();
            stats::add(&s.marker_symbols, markers as u64);
        }
        segments.push(out, |b| sink.on_slab(state, b))?;
        pos += take;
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
    let kept = d.syms.len();
    let resolve = |s: u16| {
        if s & MARKER != 0 {
            window[usize::from(s & !MARKER)]
        } else {
            s as u8
        }
    };
    let mut w = Box::new([0u8; WINDOW_SIZE]);
    if n >= WINDOW_SIZE {
        // A chunk that kept only its last symbols kept at least 32 Ki of them.
        for (o, &s) in w
            .iter_mut()
            .zip(&d.syms[kept.saturating_sub(WINDOW_SIZE)..])
        {
            *o = resolve(s);
        }
    } else {
        w[..WINDOW_SIZE - n].copy_from_slice(&window[n..]);
        for (o, &s) in w[WINDOW_SIZE - n..].iter_mut().zip(&d.syms) {
            *o = resolve(s);
        }
    }
    let carried = if d.at_member_start { 0 } else { valid };
    let v = match d.member_ends.last() {
        Some(&(p, _)) => n - p,
        None => carried + n,
    };
    (w, v.min(WINDOW_SIZE))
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
