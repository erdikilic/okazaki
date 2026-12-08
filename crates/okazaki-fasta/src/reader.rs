//! Streaming FASTA reader.

use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read};
use std::path::Path;

use okazaki_bgzf::{EofBlockStatus, Reader as BgzfReader, gz, is_bgzf};

use crate::record::Record;

/// Streaming multi-line FASTA reader over any [`BufRead`].
///
/// Accepts `\n` and `\r\n` line endings and skips blank lines. Sequence lines are concatenated
/// without their line terminators and are not otherwise validated.
pub struct Reader<R> {
    inner: R,
    pending_header: Vec<u8>,
    has_pending_header: bool,
    eof: bool,
    /// Whether BGZF input ended without the end-of-file marker block.
    eof_status: EofBlockStatus,
}

impl<R> fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader")
            .field("eof", &self.eof)
            .finish_non_exhaustive()
    }
}

impl<R: BufRead> Reader<R> {
    /// Creates a reader over `inner`.
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            pending_header: Vec::with_capacity(256),
            has_pending_header: false,
            eof: false,
            eof_status: EofBlockStatus::default(),
        }
    }

    /// Returns the inner reader. A header line already read for the following record is
    /// discarded.
    pub fn into_inner(self) -> R {
        self.inner
    }

    /// Returns `true` if the input is BGZF, has been read to its end, and ended right after a
    /// block holding data, without the BGZF end-of-file marker block.
    ///
    /// The records read are complete, but the file may have been cut short at a block boundary;
    /// htslib reads such a file with the warning "EOF marker is absent". Such input is read by
    /// default; [`ReaderBuilder::set_require_eof_block`] makes it an error instead. Always
    /// `false` for other input and for a reader created with [`new`](Self::new).
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }

    /// Reads the next FASTA record (joining wrapped sequence lines without newlines) into `dst`.
    /// Returns `Ok(true)` if a record was read, or `Ok(false)` on clean EOF.
    ///
    /// `dst` is cleared first and its buffers are reused.
    ///
    /// # Errors
    ///
    /// Returns an error of kind [`io::ErrorKind::InvalidData`] if the first non-blank line of a
    /// record does not start with `>`, and any error from the inner reader.
    pub fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        dst.clear();

        if self.has_pending_header {
            self.has_pending_header = false;
            dst.head.extend_from_slice(&self.pending_header);
            self.pending_header.clear();
        } else {
            let mut pending_cr = false;
            'find_header: loop {
                if self.eof {
                    return Ok(false);
                }
                let buf = match self.inner.fill_buf() {
                    Ok(buf) => buf,
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                    Err(e) => return Err(e),
                };
                if buf.is_empty() {
                    self.eof = true;
                    return Ok(false);
                }
                let mut pos = 0usize;
                if pending_cr {
                    pending_cr = false;
                    if buf[0] == b'\n' {
                        pos = 1;
                    } else {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "expected '>' at start of FASTA record, found 0x{:02x}",
                                b'\r'
                            ),
                        ));
                    }
                }
                while pos < buf.len() {
                    let b = buf[pos];
                    if b == b'\n' {
                        pos += 1;
                    } else if b == b'\r' {
                        if pos + 1 < buf.len() {
                            if buf[pos + 1] == b'\n' {
                                pos += 2;
                            } else {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    format!(
                                        "expected '>' at start of FASTA record, found 0x{:02x}",
                                        b'\r'
                                    ),
                                ));
                            }
                        } else {
                            pending_cr = true;
                            pos += 1;
                        }
                    } else if b == b'>' {
                        self.inner.consume(pos + 1);
                        read_header_into(&mut self.inner, &mut self.eof, &mut dst.head)?;
                        break 'find_header;
                    } else {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("expected '>' at start of FASTA record, found 0x{b:02x}"),
                        ));
                    }
                }
                self.inner.consume(pos);
            }
        }

        // Scan sequence lines directly in `fill_buf()` until EOF or a `>` at a line start.
        let mut at_line_start = true;
        let mut pending_cr = false;
        while !self.eof {
            let buf = match self.inner.fill_buf() {
                Ok(buf) => buf,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            };
            if buf.is_empty() {
                self.eof = true;
                break;
            }
            let mut start = 0usize;
            if pending_cr {
                pending_cr = false;
                if buf[0] == b'\n' {
                    start = 1;
                    at_line_start = true;
                } else {
                    dst.sequence.push(b'\r');
                    at_line_start = false;
                }
            }

            let mut search = start;
            let mut next_header = None;
            while let Some(rel) = memchr::memchr(b'>', &buf[search..]) {
                let gt = search + rel;
                if (gt == start && at_line_start) || (gt > start && buf[gt - 1] == b'\n') {
                    next_header = Some(gt);
                    break;
                }
                search = gt + 1;
            }

            let seq_end = next_header.unwrap_or(buf.len());
            let seq_slice = &buf[start..seq_end];
            if !seq_slice.is_empty() {
                dst.sequence.reserve(seq_slice.len());
                let mut p = 0usize;
                while let Some(rel) = memchr::memchr(b'\n', &seq_slice[p..]) {
                    let nl = p + rel;
                    let line = &seq_slice[p..nl];
                    let trimmed = line.strip_suffix(b"\r").unwrap_or(line);
                    if !trimmed.is_empty() {
                        dst.sequence.extend_from_slice(trimmed);
                    }
                    p = nl + 1;
                }
                if p < seq_slice.len() {
                    let rem = &seq_slice[p..];
                    if let Some(stripped) = rem.strip_suffix(b"\r") {
                        if !stripped.is_empty() {
                            dst.sequence.extend_from_slice(stripped);
                        }
                        pending_cr = true;
                    } else {
                        dst.sequence.extend_from_slice(rem);
                    }
                    at_line_start = false;
                } else {
                    at_line_start = true;
                }
            }

            if let Some(gt) = next_header {
                self.inner.consume(gt + 1);
                self.pending_header.clear();
                read_header_into(&mut self.inner, &mut self.eof, &mut self.pending_header)?;
                self.has_pending_header = true;
                break;
            }
            let len = buf.len();
            self.inner.consume(len);
        }

        Ok(true)
    }
}

/// Reads the remainder of a header line (after its leading `>`) into `dst`, stripping a trailing
/// `\r\n`, `\n`, or EOF `\r`.
fn read_header_into<R: BufRead>(
    inner: &mut R,
    eof: &mut bool,
    dst: &mut Vec<u8>,
) -> io::Result<()> {
    loop {
        let buf = match inner.fill_buf() {
            Ok(buf) => buf,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        if buf.is_empty() {
            *eof = true;
            if dst.last() == Some(&b'\r') {
                dst.pop();
            }
            return Ok(());
        }
        if let Some(nl) = memchr::memchr(b'\n', buf) {
            let line = &buf[..nl];
            if let Some(stripped) = line.strip_suffix(b"\r") {
                dst.extend_from_slice(stripped);
            } else if line.is_empty() && dst.last() == Some(&b'\r') {
                dst.pop();
            } else {
                dst.extend_from_slice(line);
            }
            inner.consume(nl + 1);
            return Ok(());
        }
        dst.extend_from_slice(buf);
        let len = buf.len();
        inner.consume(len);
    }
}

impl Reader<Box<dyn BufRead + Send>> {
    /// Opens a FASTA file, detecting from its first bytes whether it is plain, BGZF-compressed,
    /// or gzip-compressed (including concatenated gzip members and zero padding after the last
    /// member).
    ///
    /// The format of the first member applies to the whole file. BGZF input must consist of BGZF
    /// blocks throughout: a BGZF file followed by plain gzip members fails at the first plain
    /// member, as with htslib. BGZF input that ends without the BGZF end-of-file marker block is
    /// read to its end, as htslib reads it with a warning, and
    /// [`eof_block_missing`](Reader::eof_block_missing) reports it;
    /// [`ReaderBuilder::set_require_eof_block`] makes it an error.
    ///
    /// # Errors
    ///
    /// Returns any error from opening or reading the file.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        ReaderBuilder::new().build_from_path(path)
    }
}

/// Bytes read from the start of the input to detect its compression.
const MAGIC_LEN: usize = 64;

/// Buffer size of the reader over the input and over the decoder.
const BUF_BYTES: usize = 256 * 1024;

/// Builder for a [`Reader`] over plain, BGZF-compressed or gzip-compressed input, detected from
/// its first bytes; [`Reader::from_path`] uses the defaults.
///
/// ```
/// use std::io::Write;
///
/// use okazaki_fasta::ReaderBuilder;
///
/// let mut bgzf = okazaki_bgzf::Writer::new(Vec::new());
/// bgzf.write_all(b">chr1\nACGT\n")?;
/// let mut data = bgzf.finish()?;
/// // Drops the end-of-file marker block, as a writer that never finished would.
/// data.truncate(data.len() - okazaki_bgzf::EOF_BLOCK.len());
///
/// let mut reader = ReaderBuilder::new().build_from_reader(std::io::Cursor::new(data.clone()))?;
/// let records = reader.records().collect::<std::io::Result<Vec<_>>>()?;
/// assert_eq!(records[0].sequence, b"ACGT");
/// assert!(reader.eof_block_missing());
///
/// let mut strict = ReaderBuilder::new()
///     .set_require_eof_block(true)
///     .build_from_reader(std::io::Cursor::new(data))?;
/// let err = strict
///     .records()
///     .collect::<std::io::Result<Vec<_>>>()
///     .unwrap_err();
/// assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, Default)]
pub struct ReaderBuilder {
    require_eof_block: bool,
}

impl ReaderBuilder {
    /// Creates a builder with default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default `false`).
    ///
    /// By default, input that ends right after a complete block is read to that point, as
    /// htslib does with a warning, and [`Reader::eof_block_missing`] reports it. With `true` it
    /// fails with [`io::ErrorKind::UnexpectedEof`] after the records before the end. Input cut
    /// inside a block is an error either way.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.require_eof_block = require;
        self
    }

    /// Opens a FASTA file and builds a reader over it; see
    /// [`build_from_reader`](Self::build_from_reader).
    ///
    /// # Errors
    ///
    /// Returns any error from opening or reading the file.
    pub fn build_from_path(
        self,
        path: impl AsRef<Path>,
    ) -> io::Result<Reader<Box<dyn BufRead + Send>>> {
        self.build_from_reader(File::open(path)?)
    }

    /// Builds a reader over `reader`, such as a file, `stdin` or a pipe, detecting plain, BGZF
    /// and gzip input from up to the first 64 bytes as [`Reader::from_path`] does. The bytes
    /// read for detection are passed on to the decoder, so `reader` need not be seekable.
    ///
    /// # Errors
    ///
    /// Returns any error from reading the first bytes of `reader`.
    pub fn build_from_reader<R: Read + Send + 'static>(
        self,
        mut reader: R,
    ) -> io::Result<Reader<Box<dyn BufRead + Send>>> {
        let mut head = Vec::with_capacity(MAGIC_LEN);
        (&mut reader)
            .take(MAGIC_LEN as u64)
            .read_to_end(&mut head)?;
        let gzip = head.starts_with(&[0x1f, 0x8b]);
        let bgzf = is_bgzf(&head);
        let stream = BufReader::with_capacity(BUF_BYTES, Cursor::new(head).chain(reader));
        let mut eof_status = EofBlockStatus::default();
        let inner: Box<dyn BufRead + Send> = if bgzf {
            let mut bgzf = BgzfReader::new(stream);
            bgzf.set_require_eof_block(self.require_eof_block);
            eof_status = bgzf.eof_block_status();
            Box::new(bgzf)
        } else if gzip {
            Box::new(gz::Reader::new(stream))
        } else {
            Box::new(stream)
        };
        let mut reader = Reader::new(inner);
        reader.eof_status = eof_status;
        Ok(reader)
    }
}

impl<R: BufRead> Iterator for Records<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut record = Record::default();
        match self.reader.read_record(&mut record) {
            Ok(true) => Some(Ok(record)),
            Ok(false) => {
                self.done = true;
                None
            },
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }
}

/// Iterator over the records of a [`Reader`], returned by [`Reader::records`].
#[derive(Debug)]
pub struct Records<'a, R> {
    reader: &'a mut Reader<R>,
    done: bool,
}

impl<R: BufRead> Reader<R> {
    /// Returns an iterator over the remaining records as owned [`Record`]s. Reusing one
    /// [`Record`] with [`read_record`](Self::read_record) avoids an allocation per record. The
    /// iterator ends after the first error.
    pub fn records(&mut self) -> Records<'_, R> {
        Records {
            reader: self,
            done: false,
        }
    }
}

#[cfg(test)]
mod eof_block_tests {
    use std::io;

    use super::{Reader, ReaderBuilder};

    #[test]
    fn missing_eof_block_is_read_and_reported_or_rejected_when_required() {
        let text = b">a\nACGT\n>b\nGGCC\n";
        let mut blocks = Vec::new();
        okazaki_bgzf::encode_blocks(okazaki_bgzf::CompressionLevel::FAST, text, &mut blocks)
            .unwrap();
        let path =
            std::env::temp_dir().join(format!("okazaki_fasta_no_eof_{}.fa.gz", std::process::id()));
        std::fs::write(&path, &blocks).unwrap();

        let strict = ReaderBuilder::new()
            .set_require_eof_block(true)
            .build_from_path(&path)
            .unwrap()
            .records()
            .collect::<io::Result<Vec<_>>>();
        assert_eq!(strict.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);

        for mut reader in [
            Reader::from_path(&path).unwrap(),
            ReaderBuilder::default().build_from_path(&path).unwrap(),
        ] {
            let records = reader.records().collect::<io::Result<Vec<_>>>().unwrap();
            assert_eq!(records.len(), 2);
            assert!(reader.eof_block_missing());
        }

        // With the marker, and for plain and gzip input, nothing is reported.
        let mut with_eof = blocks.clone();
        with_eof.extend_from_slice(&okazaki_bgzf::EOF_BLOCK);
        let mut plain_gzip = Vec::new();
        {
            use std::io::Write;
            let mut w = flate2::write::GzEncoder::new(&mut plain_gzip, flate2::Compression::fast());
            w.write_all(text).unwrap();
            w.finish().unwrap();
        }
        for data in [with_eof, plain_gzip, text.to_vec()] {
            let mut reader = ReaderBuilder::new()
                .build_from_reader(io::Cursor::new(data))
                .unwrap();
            assert_eq!(reader.records().count(), 2);
            assert!(!reader.eof_block_missing());
        }

        // A block cut short is an error in either mode.
        for require in [false, true] {
            let err = ReaderBuilder::new()
                .set_require_eof_block(require)
                .build_from_reader(io::Cursor::new(blocks[..blocks.len() - 3].to_vec()))
                .unwrap()
                .records()
                .collect::<io::Result<Vec<_>>>()
                .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn fill_buf_scanner_handles_edge_cases_across_chunk_boundaries() {
        use std::io::{BufReader, Read};

        struct Chunked<'a> {
            data: &'a [u8],
            pos: usize,
            step: usize,
        }

        impl Read for Chunked<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let rem = self.data.len() - self.pos;
                if rem == 0 {
                    return Ok(0);
                }
                let n = rem.min(self.step).min(buf.len());
                buf[..n].copy_from_slice(&self.data[self.pos..self.pos + n]);
                self.pos += n;
                Ok(n)
            }
        }

        let input = b"\r\n\n>s1 a>b\r\nAC\r\n\r\nGT>N\r\n>empty\r\n>\nA\rG\n>tail_no_nl\nTT\r";
        let expected: Vec<(&[u8], &[u8])> = vec![
            (b"s1 a>b", b"ACGT>N"),
            (b"empty", b""),
            (b"", b"A\rG"),
            (b"tail_no_nl", b"TT"),
        ];

        for step in [1, 2, 3, 4, 7, 13, 64] {
            let buf_reader = BufReader::with_capacity(
                step,
                Chunked {
                    data: input,
                    pos: 0,
                    step,
                },
            );
            let mut reader = Reader::new(buf_reader);
            let mut rec = crate::Record::default();
            let mut got = Vec::new();
            while reader.read_record(&mut rec).unwrap() {
                got.push((rec.head.clone(), rec.sequence.clone()));
            }
            let got_refs: Vec<(&[u8], &[u8])> = got
                .iter()
                .map(|(h, s)| (h.as_slice(), s.as_slice()))
                .collect();
            assert_eq!(got_refs, expected, "step {step}");
        }

        // Trailing empty record without newline at EOF.
        let mut reader = Reader::new(&b">a\nAC\n>last"[..]);
        let recs: Vec<_> = reader
            .records()
            .map(|r| {
                let r = r.unwrap();
                (r.head, r.sequence)
            })
            .collect();
        assert_eq!(
            recs,
            vec![(b"a".to_vec(), b"AC".to_vec()), (b"last".to_vec(), vec![])]
        );

        // Lone `\r` before text at start of input is rejected as invalid record start.
        let mut reader = Reader::new(BufReader::with_capacity(
            1,
            Chunked {
                data: b"\r>a\nAC\n",
                pos: 0,
                step: 1,
            },
        ));
        let mut rec = crate::Record::default();
        assert_eq!(
            reader.read_record(&mut rec).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
    }

    #[test]
    fn reader_retries_interrupted_fill_buf() {
        use std::io::BufRead;

        struct InterruptingBufReader<'a> {
            data: &'a [u8],
            pos: usize,
            step: usize,
            interrupt_next: bool,
        }

        impl io::Read for InterruptingBufReader<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let avail = self.fill_buf()?;
                let n = avail.len().min(buf.len());
                buf[..n].copy_from_slice(&avail[..n]);
                self.consume(n);
                Ok(n)
            }
        }

        impl BufRead for InterruptingBufReader<'_> {
            fn fill_buf(&mut self) -> io::Result<&[u8]> {
                if self.interrupt_next {
                    self.interrupt_next = false;
                    return Err(io::Error::new(io::ErrorKind::Interrupted, "EINTR"));
                }
                self.interrupt_next = true;
                let end = (self.pos + self.step).min(self.data.len());
                Ok(&self.data[self.pos..end])
            }

            fn consume(&mut self, amt: usize) {
                self.pos = (self.pos + amt).min(self.data.len());
            }
        }

        let input = b"\n>chr1 desc\r\nACGT\r\nTGCA\n>chr2\nGGGG\n";
        let src = InterruptingBufReader {
            data: input,
            pos: 0,
            step: 3,
            interrupt_next: true,
        };
        let mut reader = Reader::new(src);
        let recs: Vec<_> = reader.records().collect::<io::Result<_>>().unwrap();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].head, b"chr1 desc");
        assert_eq!(recs[0].sequence, b"ACGTTGCA");
        assert_eq!(recs[1].head, b"chr2");
        assert_eq!(recs[1].sequence, b"GGGG");
    }
}
