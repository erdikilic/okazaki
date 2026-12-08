//! Sequential decoding of gzip streams (RFC 1952) from any reader (feature `gz`).
//!
//! [`Reader`] decodes a stream of concatenated gzip members, plain gzip and BGZF alike, as
//! `gzip -d` does: every member's CRC-32 and ISIZE are verified, zero padding after the last
//! member is accepted, and any other trailing bytes are an error. It works on any
//! [`BufRead`], including pipes and `stdin`. [`ThreadedReader`] runs the same decoder on a
//! dedicated thread, so that inflating overlaps with the work of the consumer. Seekable files
//! can also be inflated on several threads with `parallel_gz::Reader` (feature `parallel-gz`).
//!
//! # Example
//!
//! ```
//! use std::io::{Read, Write};
//!
//! use okazaki_bgzf::gz;
//!
//! // A BGZF block and the BGZF end-of-file marker: two gzip members.
//! let mut writer = okazaki_bgzf::Writer::new(Vec::new());
//! writer.write_all(b"ACGT\n")?;
//! let mut data = writer.finish()?;
//! data.extend_from_slice(&[0; 16]); // zero padding after the last member
//!
//! let mut text = String::new();
//! gz::Reader::new(&data[..]).read_to_string(&mut text)?;
//! assert_eq!(text, "ACGT\n");
//! # Ok::<(), std::io::Error>(())
//! ```

use std::io::{self, BufRead, Read};
use std::ops::Range;
use std::sync::mpsc::{self, Receiver, Sender};
use std::{fmt, thread};

use sirocco::Format;
use sirocco::inflate::Decoder;

/// Size of the buffer a [`Reader`] inflates into. It holds the 32 KiB of history a DEFLATE
/// stream refers back to, and the decoded bytes not yet read.
const OUTPUT_BYTES: usize = 256 * 1024;

/// Decoder over a stream of concatenated gzip members. See the [module documentation](self).
///
/// Members are inflated by the pure-Rust `sirocco` decoder, which checks the gzip header
/// (including its optional header CRC), and each member's CRC-32 and ISIZE.
///
/// Empty input reads as an empty stream; input that ends inside a member fails with
/// [`io::ErrorKind::UnexpectedEof`]. Corrupt data, a CRC-32 or ISIZE mismatch, and trailing bytes
/// other than zero padding fail with [`io::ErrorKind::InvalidData`]. Errors of the underlying
/// reader are returned with their own kind. After an error, every later read returns the same
/// error.
pub struct Reader<R> {
    inner: R,
    decoder: Box<Decoder>,
    /// Output buffer: the history of the current member, then its decoded bytes. Allocated when
    /// the first member starts.
    buf: Vec<u8>,
    /// Decoded bytes in `buf` not yet returned.
    pending: Range<usize>,
    /// Whether `buf` is full, so that room must be made before the next decode.
    full: bool,
    /// Whether a member is being decoded (`false` at a member boundary).
    in_member: bool,
    /// Whether at least one gzip member has been decoded.
    saw_member: bool,
    /// Whether trailing zero padding has started after the last member.
    padded: bool,
    /// Whether the input has ended after the last member.
    done: bool,
    failed: Option<(io::ErrorKind, String)>,
}

impl<R> fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader")
            .field("in_member", &self.in_member)
            .field("done", &self.done)
            .field("failed", &self.failed)
            .finish_non_exhaustive()
    }
}

impl<R: BufRead> Reader<R> {
    /// Creates a decoder over `inner`.
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            decoder: Box::new(Decoder::new(Format::Gzip)),
            buf: Vec::new(),
            pending: 0..0,
            full: false,
            in_member: false,
            saw_member: false,
            padded: false,
            done: false,
            failed: None,
        }
    }

    /// Returns a shared reference to the underlying reader.
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying reader. Reading from it while a member is
    /// being decoded corrupts the decoded stream.
    pub fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }

    /// Returns the underlying reader, positioned after the input consumed so far. Bytes decoded
    /// but not yet read are lost.
    pub fn into_inner(self) -> R {
        self.inner
    }

    /// Decodes the buffered input of the current member into `buf`, which may yield no output
    /// when the input holds only header bytes.
    fn inflate(&mut self) -> io::Result<()> {
        if self.buf.is_empty() {
            self.buf = vec![0; OUTPUT_BYTES];
        }
        if self.full {
            self.decoder.make_room(&mut self.buf);
            self.full = false;
        }
        let base = self.buf.as_ptr().addr();
        let (consumed, output, done, full) = loop {
            match self.inner.fill_buf() {
                Ok(input) => {
                    let p = self
                        .decoder
                        .decompress(input, &mut self.buf, input.is_empty())
                        .map_err(|e| {
                            io::Error::new(io::Error::from(e).kind(), format!("gzip member: {e}"))
                        })?;
                    let start = p.output.as_ptr().addr() - base;
                    break (p.consumed, start..start + p.output.len(), p.done, p.full);
                },
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
                Err(e) => return Err(e),
            }
        };
        self.pending = output;
        self.inner.consume(consumed);
        if done {
            // The member's trailer has been verified.
            self.in_member = false;
            self.saw_member = true;
        } else {
            self.full = full;
        }
        Ok(())
    }

    /// Skips zero padding after the last member. Returns `false` at the end of the input and
    /// `true` where the next member starts.
    fn next_member(&mut self) -> io::Result<bool> {
        // Once a zero byte has been seen after a member, only zeros may follow, however the
        // input is split into reads.
        loop {
            let (len, first_zero, zeros) = loop {
                match self.inner.fill_buf() {
                    Ok(avail) => {
                        let zeros = avail.iter().take_while(|&&b| b == 0).count();
                        break (avail.len(), avail.first() == Some(&0), zeros);
                    },
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
                    Err(e) => return Err(e),
                }
            };
            if len == 0 {
                return Ok(false);
            }
            if !self.saw_member {
                if first_zero {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid gzip header",
                    ));
                }
                return Ok(true);
            }
            if zeros < len && (self.padded || zeros > 0) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "trailing bytes after the last gzip member",
                ));
            }
            if zeros == 0 {
                return Ok(true);
            }
            self.padded = true;
            self.inner.consume(zeros);
        }
    }

    /// Decodes until `pending` holds bytes or the input has ended.
    fn fill_pending(&mut self) -> io::Result<()> {
        while self.pending.is_empty() && !self.done {
            if self.in_member {
                self.inflate()?;
            } else if self.next_member()? {
                self.in_member = true;
            } else {
                self.done = true;
            }
        }
        Ok(())
    }

    /// Runs [`fill_pending`](Self::fill_pending), keeping the first error for later calls.
    fn fill_checked(&mut self) -> io::Result<()> {
        if let Some((kind, msg)) = &self.failed {
            return Err(io::Error::new(*kind, msg.clone()));
        }
        self.fill_pending().inspect_err(|e| {
            if e.kind() != io::ErrorKind::Interrupted {
                self.failed = Some((e.kind(), e.to_string()));
            }
        })
    }
}

impl<R: BufRead> Read for Reader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return match &self.failed {
                Some((kind, msg)) => Err(io::Error::new(*kind, msg.clone())),
                None => Ok(0),
            };
        }
        self.fill_checked()?;
        let n = self.pending.len().min(buf.len());
        buf[..n].copy_from_slice(&self.buf[self.pending.start..self.pending.start + n]);
        self.pending.start += n;
        Ok(n)
    }
}

/// Lends the decoded bytes held in the decoder's own buffer, so wrapping a [`Reader`] in a
/// [`BufReader`](std::io::BufReader) is not needed.
impl<R: BufRead> BufRead for Reader<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        self.fill_checked()?;
        Ok(&self.buf[self.pending.clone()])
    }

    fn consume(&mut self, amt: usize) {
        self.pending.start += amt.min(self.pending.len());
    }
}

/// Size of one decoded chunk handed from the decoding thread of a [`ThreadedReader`].
const CHUNK_BYTES: usize = 1 << 20;

/// Decoded chunks queued between the decoding thread and the reader. With the chunk being filled
/// and the chunk being read, at most six chunks are allocated.
const CHUNKS_AHEAD: usize = 4;

/// Gzip decoder that inflates on a dedicated thread ahead of the reader.
///
/// Decodes the same input as [`Reader`], with the same errors. The thread fills 1 MiB chunks
/// and sends them through a bounded queue, so it stays at most a few chunks ahead of the
/// consumer. A decoding error is returned after the bytes decoded before it. Dropping the reader
/// stops the thread after its current chunk; the thread is not joined.
pub struct ThreadedReader {
    /// Decoded chunks, then an empty chunk marking the end of the stream.
    chunks: Receiver<io::Result<Vec<u8>>>,
    /// Consumed chunks returned to the decoding thread.
    recycle: Sender<Vec<u8>>,
    current: Vec<u8>,
    pos: usize,
    ended: bool,
    failed: Option<(io::ErrorKind, String)>,
}

impl fmt::Debug for ThreadedReader {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ThreadedReader")
            .field("buffered", &(self.current.len() - self.pos))
            .field("ended", &self.ended)
            .field("failed", &self.failed)
            .finish_non_exhaustive()
    }
}

impl ThreadedReader {
    /// Starts decoding `inner` on a dedicated thread.
    ///
    /// # Errors
    ///
    /// Returns an error if the thread cannot be spawned.
    pub fn new<R: BufRead + Send + 'static>(inner: R) -> io::Result<Self> {
        Self::spawn(Reader::new(inner))
    }

    fn spawn<D: Read + Send + 'static>(mut decoder: D) -> io::Result<Self> {
        let (tx, chunks) = mpsc::sync_channel::<io::Result<Vec<u8>>>(CHUNKS_AHEAD);
        let (recycle, reuse) = mpsc::channel::<Vec<u8>>();
        thread::Builder::new()
            .name("okazaki-gz-dec".into())
            .spawn(move || {
                loop {
                    let mut chunk = reuse
                        .try_recv()
                        .unwrap_or_else(|_| Vec::with_capacity(CHUNK_BYTES));
                    chunk.resize(CHUNK_BYTES, 0);
                    let mut filled = 0;
                    let mut failure = None;
                    while filled < chunk.len() {
                        match decoder.read(&mut chunk[filled..]) {
                            Ok(0) => break,
                            Ok(n) => filled += n,
                            Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
                            Err(e) => {
                                failure = Some(e);
                                break;
                            },
                        }
                    }
                    chunk.truncate(filled);
                    let end = filled == 0;
                    if (filled > 0 || failure.is_none()) && tx.send(Ok(chunk)).is_err() {
                        return;
                    }
                    if let Some(e) = failure {
                        let _ = tx.send(Err(e));
                        return;
                    }
                    if end {
                        return;
                    }
                }
            })?;
        Ok(Self {
            chunks,
            recycle,
            current: Vec::new(),
            pos: 0,
            ended: false,
            failed: None,
        })
    }
}

impl BufRead for ThreadedReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        while self.pos == self.current.len() {
            if let Some((kind, msg)) = &self.failed {
                return Err(io::Error::new(*kind, msg.clone()));
            }
            if self.ended {
                return Ok(&[]);
            }
            let used = std::mem::take(&mut self.current);
            if used.capacity() > 0 {
                // The thread has exited once the stream has ended; the chunk is then dropped.
                let _ = self.recycle.send(used);
            }
            self.pos = 0;
            match self.chunks.recv() {
                Ok(Ok(chunk)) if chunk.is_empty() => self.ended = true,
                Ok(Ok(chunk)) => self.current = chunk,
                Ok(Err(e)) => {
                    self.failed = Some((e.kind(), e.to_string()));
                    return Err(e);
                },
                Err(_) => {
                    let e = io::Error::other(
                        "the gzip decoding thread stopped before the end of the stream",
                    );
                    self.failed = Some((e.kind(), e.to_string()));
                    return Err(e);
                },
            }
        }
        Ok(&self.current[self.pos..])
    }

    fn consume(&mut self, amt: usize) {
        self.pos = (self.pos + amt).min(self.current.len());
    }
}

impl Read for ThreadedReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let src = self.fill_buf()?;
        let n = buf.len().min(src.len());
        buf[..n].copy_from_slice(&src[..n]);
        self.consume(n);
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use std::io::Write;

    use flate2::write::GzEncoder;

    use super::*;

    fn gzip(data: &[u8]) -> Vec<u8> {
        let mut e = GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }

    fn decode(data: &[u8]) -> io::Result<Vec<u8>> {
        let mut out = Vec::new();
        Reader::new(data).read_to_end(&mut out)?;
        Ok(out)
    }

    /// Yields its input one byte per `fill_buf`.
    struct Trickle<'a>(&'a [u8]);

    impl Read for Trickle<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = self.fill_buf()?.len().min(buf.len());
            buf[..n].copy_from_slice(&self.0[..n]);
            self.consume(n);
            Ok(n)
        }
    }

    impl BufRead for Trickle<'_> {
        fn fill_buf(&mut self) -> io::Result<&[u8]> {
            Ok(&self.0[..self.0.len().min(1)])
        }

        fn consume(&mut self, amt: usize) {
            self.0 = &self.0[amt..];
        }
    }

    /// Corrupt data, a CRC-32 mismatch and trailing bytes are `InvalidData`, as documented; an
    /// `InvalidInput` error of the underlying reader is returned unchanged.
    #[test]
    fn corrupt_input_is_invalid_data() {
        let member = gzip(b"ACGTACGTACGTACGT");
        let mut bad_crc = member.clone();
        let at = bad_crc.len() - 8;
        bad_crc[at] ^= 1;
        let mut bad_deflate = member.clone();
        bad_deflate[10] = 0xff;
        let garbage = [member.as_slice(), b"not a gzip member"].concat();
        for (name, data) in [
            ("crc", bad_crc),
            ("deflate", bad_deflate),
            ("garbage", garbage),
            ("header", b"not a gzip member".to_vec()),
        ] {
            let err = decode(&data).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{name}: {err}");
        }

        struct Failing;
        impl Read for Failing {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                Err(io::Error::new(io::ErrorKind::InvalidInput, "inner"))
            }
        }
        let mut out = Vec::new();
        // The underlying reader fails inside the member.
        let err = Reader::new(io::BufReader::new(member[..12].chain(Failing)))
            .read_to_end(&mut out)
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{err}");
    }

    /// The CRC-32, the ISIZE and an optional header CRC are each checked; input cut anywhere
    /// inside a member, its header and trailer included, is `UnexpectedEof`.
    #[test]
    fn trailer_header_crc_and_truncation_are_checked() {
        let member = gzip(b"ACGTACGTACGTACGT\n");
        let n = member.len();
        let mut bad_isize = member.clone();
        bad_isize[n - 4] ^= 1;
        assert_eq!(
            decode(&bad_isize).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );

        // FHCRC: the low half of the CRC-32 of the 10-byte header follows it.
        let mut with_hcrc = member[..10].to_vec();
        with_hcrc[3] |= 0x02;
        let hcrc = (crc32(&with_hcrc) as u16).to_le_bytes();
        with_hcrc.extend_from_slice(&hcrc);
        with_hcrc.extend_from_slice(&member[10..]);
        assert_eq!(decode(&with_hcrc).unwrap(), b"ACGTACGTACGTACGT\n");
        with_hcrc[10] ^= 1;
        assert_eq!(
            decode(&with_hcrc).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );

        let two = [member.as_slice(), member.as_slice()].concat();
        for cut in (1..n).chain(n + 1..2 * n) {
            let err = decode(&two[..cut]).unwrap_err();
            assert_eq!(
                err.kind(),
                io::ErrorKind::UnexpectedEof,
                "cut at {cut}: {err}"
            );
        }
    }

    /// CRC-32 (IEEE) of `data`, bit by bit.
    fn crc32(data: &[u8]) -> u32 {
        let mut crc = !0u32;
        for &b in data {
            crc ^= u32::from(b);
            for _ in 0..8 {
                crc = if crc & 1 == 1 {
                    (crc >> 1) ^ 0xedb8_8320
                } else {
                    crc >> 1
                };
            }
        }
        !crc
    }

    /// Members longer than the output buffer, read through one-byte input and small and large
    /// output reads, decode exactly.
    #[test]
    fn members_longer_than_the_output_buffer_decode() {
        let mut state = 0x9e37_79b9_u32;
        let text: Vec<u8> = (0..3 * OUTPUT_BYTES + 777)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 5;
                b"ACGT\n"[(state % 5) as usize]
            })
            .collect();
        let split = OUTPUT_BYTES + 5;
        let data = [gzip(&text[..split]), gzip(&text[split..])].concat();
        assert_eq!(decode(&data).unwrap(), text);

        let mut out = Vec::new();
        Reader::new(Trickle(&data)).read_to_end(&mut out).unwrap();
        assert_eq!(out, text);

        let mut reader = Reader::new(&data[..]);
        let mut out = Vec::new();
        let mut small = [0u8; 7];
        loop {
            let k = reader.read(&mut small).unwrap();
            if k == 0 {
                break;
            }
            out.extend_from_slice(&small[..k]);
        }
        assert_eq!(out, text);
    }

    /// `BufRead` lends the decoded bytes across members longer than the output buffer, and
    /// repeats the first error.
    #[test]
    fn buf_read_matches_read() {
        let text: Vec<u8> = (0..60_000u32)
            .flat_map(|i| format!("@r{i}\nACGT\n+\nIIII\n").into_bytes())
            .collect();
        let data = [gzip(&text[..400_000]), gzip(&text[400_000..])].concat();
        let mut reader = Reader::new(Trickle(&data));
        let mut lines = Vec::new();
        let mut line = Vec::new();
        while reader.read_until(b'\n', &mut line).unwrap() > 0 {
            lines.extend_from_slice(&line);
            line.clear();
        }
        assert_eq!(lines, text);
        assert!(reader.fill_buf().unwrap().is_empty());

        let mut reader = Reader::new(&data[..data.len() - 3]);
        let mut out = Vec::new();
        let err = reader.read_to_end(&mut out).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
        assert_eq!(reader.fill_buf().unwrap_err().kind(), err.kind());
    }

    #[test]
    fn members_and_zero_padding_decode() {
        let mut data = gzip(b"AC");
        data.extend_from_slice(&gzip(b""));
        data.extend_from_slice(&gzip(b"GT"));
        data.extend_from_slice(&[0; 5]);
        assert_eq!(decode(&data).unwrap(), b"ACGT");
        assert_eq!(decode(&[]).unwrap(), b"");
    }

    #[test]
    fn member_after_zero_padding_is_rejected_whatever_the_read_sizes() {
        let mut data = gzip(b"AC");
        data.push(0);
        data.extend_from_slice(&gzip(b"GT"));
        assert_eq!(
            decode(&data).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        let mut out = Vec::new();
        let err = Reader::new(Trickle(&data))
            .read_to_end(&mut out)
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn errors_repeat_and_truncation_is_unexpected_eof() {
        let data = gzip(b"ACGTACGT");
        let mut reader = Reader::new(&data[..data.len() - 3]);
        let mut out = Vec::new();
        let kind = reader.read_to_end(&mut out).unwrap_err().kind();
        assert_eq!(kind, io::ErrorKind::UnexpectedEof);
        assert_eq!(reader.read(&mut [0; 4]).unwrap_err().kind(), kind);
    }

    #[test]
    fn threaded_reader_matches_reader() {
        let text: Vec<u8> = (0..3_000_000u32)
            .map(|i| b"ACGT\n"[i as usize % 5])
            .collect();
        let mut data = gzip(&text[..1_000_000]);
        data.extend_from_slice(&gzip(&text[1_000_000..]));
        let mut out = Vec::new();
        ThreadedReader::new(io::Cursor::new(data.clone()))
            .unwrap()
            .read_to_end(&mut out)
            .unwrap();
        assert_eq!(out, text);

        let mut reader =
            ThreadedReader::new(io::Cursor::new(data[..data.len() - 1].to_vec())).unwrap();
        let mut out = Vec::new();
        let kind = reader.read_to_end(&mut out).unwrap_err().kind();
        assert_eq!(kind, io::ErrorKind::UnexpectedEof);
        assert_eq!(reader.read(&mut [0; 4]).unwrap_err().kind(), kind);
    }

    /// Alternates `ErrorKind::Interrupted` with single-byte reads.
    struct InterruptingReader {
        data: Vec<u8>,
        pos: usize,
        interrupt_next: bool,
    }

    impl InterruptingReader {
        fn new(data: Vec<u8>) -> Self {
            Self {
                data,
                pos: 0,
                interrupt_next: true,
            }
        }
    }

    impl Read for InterruptingReader {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let src = self.fill_buf()?;
            let n = src.len().min(buf.len());
            buf[..n].copy_from_slice(&src[..n]);
            self.consume(n);
            Ok(n)
        }
    }

    impl BufRead for InterruptingReader {
        fn fill_buf(&mut self) -> io::Result<&[u8]> {
            if self.interrupt_next {
                self.interrupt_next = false;
                return Err(io::Error::from(io::ErrorKind::Interrupted));
            }
            self.interrupt_next = true;
            let end = (self.pos + 1).min(self.data.len());
            Ok(&self.data[self.pos..end])
        }

        fn consume(&mut self, amt: usize) {
            self.pos += amt;
        }
    }

    #[test]
    fn interrupted_reads_succeed_in_reader_and_threaded_reader() {
        let mut data = gzip(b"ACGT");
        data.extend_from_slice(&gzip(b"TGCA"));
        data.extend_from_slice(&[0; 8]);

        let mut out = Vec::new();
        Reader::new(InterruptingReader::new(data.clone()))
            .read_to_end(&mut out)
            .unwrap();
        assert_eq!(out, b"ACGTTGCA");

        let (tx, rx) = mpsc::channel();
        thread::spawn(move || {
            let mut out = Vec::new();
            let res = ThreadedReader::new(InterruptingReader::new(data))
                .and_then(|mut r| r.read_to_end(&mut out).map(|_| out));
            let _ = tx.send(res);
        });
        let threaded_out = rx
            .recv_timeout(std::time::Duration::from_secs(10))
            .expect("ThreadedReader stalled on Interrupted")
            .unwrap();
        assert_eq!(threaded_out, b"ACGTTGCA");
    }

    #[test]
    fn all_zero_input_is_rejected_as_invalid_data() {
        for len in [1usize, 8, 64] {
            let zeros = vec![0u8; len];
            assert_eq!(
                decode(&zeros).unwrap_err().kind(),
                io::ErrorKind::InvalidData,
                "slice of {len} zeros"
            );
            let mut out = Vec::new();
            let err = Reader::new(Trickle(&zeros))
                .read_to_end(&mut out)
                .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);

            let mut out = Vec::new();
            let err = ThreadedReader::new(io::Cursor::new(zeros))
                .unwrap()
                .read_to_end(&mut out)
                .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        }
    }
}
