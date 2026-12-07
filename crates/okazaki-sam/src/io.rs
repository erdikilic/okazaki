//! Streaming SAM v1 text reader ([`Reader`]) and writer ([`Writer`]).

use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use crate::header::Header;
use crate::record::{Record, RecordRef};

const IO_BUF_BYTES: usize = 1 << 20;
const BATCH_FLUSH_BYTES: usize = 64 * 1024;

#[inline]
pub(crate) fn strip_crlf(mut line: &[u8]) -> &[u8] {
    if let Some(rest) = line.strip_suffix(b"\n") {
        line = rest;
    }
    if let Some(rest) = line.strip_suffix(b"\r") {
        line = rest;
    }
    line
}

#[inline]
fn trim_line_end(buf: &mut Vec<u8>) {
    if buf.last() == Some(&b'\n') {
        buf.pop();
    }
    if buf.last() == Some(&b'\r') {
        buf.pop();
    }
}

/// Appends one line (including its `\n`, if any) to `dst`, scanning `fill_buf()` with `memchr`.
pub(crate) fn read_line_simd<R: BufRead>(reader: &mut R, dst: &mut Vec<u8>) -> io::Result<usize> {
    let mut total = 0usize;
    loop {
        let avail = match reader.fill_buf() {
            Ok(b) => b,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        if avail.is_empty() {
            return Ok(total);
        }
        if let Some(pos) = memchr::memchr(b'\n', avail) {
            let take = pos + 1;
            dst.extend_from_slice(&avail[..take]);
            reader.consume(take);
            total += take;
            return Ok(total);
        }
        let n = avail.len();
        dst.extend_from_slice(avail);
        reader.consume(n);
        total += n;
    }
}

/// Streaming SAM v1 text reader.
///
/// Call [`read_header`](Self::read_header) once, then read records as borrowed line views
/// ([`read_line_ref`](Self::read_line_ref), [`for_each_line_ref`](Self::for_each_line_ref)) or
/// decoded into a reusable owned record ([`read_record`](Self::read_record)). Lines may end in
/// `\n` or `\r\n`; empty lines are skipped.
pub struct Reader<R> {
    pub(crate) inner: R,
    pub(crate) pending_line: Option<Vec<u8>>,
    scratch: Vec<u8>,
}

impl<R> fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader").finish_non_exhaustive()
    }
}

impl Reader<BufReader<File>> {
    /// Opens a plain-text SAM file at `path` with a 1 MiB buffer.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let f = BufReader::with_capacity(IO_BUF_BYTES, File::open(path)?);
        Ok(Self::new(f))
    }
}

impl<R> Reader<R> {
    /// Creates a SAM reader over plain-text input `inner`. `Seek` is not required, so pipes
    /// and `stdin` work.
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            pending_line: None,
            scratch: Vec::with_capacity(4096),
        }
    }

    /// Returns a shared reference to the underlying reader.
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying reader.
    pub fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }
}

impl<R: BufRead> Reader<R> {
    /// Reads all leading `@` lines into a [`Header`].
    ///
    /// The header ends at the first non-empty line that does not start with `@`; that line is
    /// kept and returned by the first read call.
    ///
    /// # Errors
    ///
    /// Returns an error if reading fails or the header is invalid (see
    /// [`Header::parse_sam_text`]).
    pub fn read_header(&mut self) -> io::Result<Header> {
        let mut header_raw = Vec::new();
        let mut line = Vec::with_capacity(256);

        loop {
            line.clear();
            let n = self.inner.read_until(b'\n', &mut line)?;
            if n == 0 {
                break;
            }
            if line.starts_with(b"@") {
                header_raw.extend_from_slice(&line);
            } else {
                trim_line_end(&mut line);
                if !line.is_empty() {
                    self.pending_line = Some(line);
                    break;
                }
            }
        }

        Header::parse_sam_text(&header_raw)
    }

    /// Returns the underlying reader.
    ///
    /// If the header was followed by an alignment line that has not been read yet, that line is
    /// held by this reader and is dropped.
    pub fn into_inner(self) -> R {
        self.inner
    }

    /// Reads the next SAM alignment line into `buf` (clearing `buf` first) and returns a
    /// [`RecordRef`] borrowing `buf`, with the line terminator removed.
    ///
    /// Returns `Ok(None)` at end of input.
    ///
    /// # Errors
    ///
    /// Returns an error if reading fails or the line is not a valid SAM record (see
    /// [`RecordRef::parse_line`]).
    pub fn read_line_ref<'a>(&mut self, buf: &'a mut Vec<u8>) -> io::Result<Option<RecordRef<'a>>> {
        buf.clear();
        if let Some(first) = self.pending_line.take() {
            buf.extend_from_slice(&first);
            return Ok(Some(RecordRef::parse_line(buf)?));
        }
        loop {
            buf.clear();
            let n = read_line_simd(&mut self.inner, buf)?;
            if n == 0 {
                return Ok(None);
            }
            trim_line_end(buf);
            if buf.is_empty() {
                continue;
            }
            return Ok(Some(RecordRef::parse_line(buf)?));
        }
    }

    /// Calls `f` with a [`RecordRef`] for every remaining SAM alignment record, in input order.
    ///
    /// Lines that lie entirely within the `BufRead` buffer are borrowed from it without copying;
    /// a line that spans a buffer refill is first assembled in an internal scratch buffer.
    ///
    /// # Errors
    ///
    /// Stops at the first read error, parse error, or error returned by `f`, and returns it. Input
    /// up to and including the failing line is consumed, so a later read resumes at the next
    /// line.
    pub fn for_each_line_ref(
        &mut self,
        mut f: impl FnMut(RecordRef<'_>) -> io::Result<()>,
    ) -> io::Result<()> {
        if let Some(first) = self.pending_line.take() {
            let rref = RecordRef::parse_line(&first)?;
            f(rref)?;
        }
        loop {
            let avail = match self.inner.fill_buf() {
                Ok(b) => b,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            };
            if avail.is_empty() {
                return Ok(());
            }
            // Process every complete line resident in `avail` without copying it.
            // On error, everything up to and including the failing line is consumed before
            // returning, so a later read resumes at the next unseen line (as `read_record` does).
            let mut offset = 0usize;
            let mut result = Ok(());
            while let Some(rel) = memchr::memchr(b'\n', &avail[offset..]) {
                let raw = strip_crlf(&avail[offset..offset + rel]);
                offset += rel + 1;
                if !raw.is_empty() {
                    result = RecordRef::parse_line(raw).and_then(&mut f);
                    if result.is_err() {
                        break;
                    }
                }
            }
            if offset > 0 {
                self.inner.consume(offset);
                result?;
                continue;
            }
            // Boundary path: line straddles the BufRead buffer; assemble into `self.scratch`.
            self.scratch.clear();
            let n = read_line_simd(&mut self.inner, &mut self.scratch)?;
            if n == 0 {
                return Ok(());
            }
            trim_line_end(&mut self.scratch);
            if !self.scratch.is_empty() {
                let rref = RecordRef::parse_line(&self.scratch)?;
                f(rref)?;
            }
        }
    }

    /// Returns an iterator over the remaining records as owned [`Record`]s.
    ///
    /// Each item allocates a record; [`read_record`](Self::read_record) with a reused
    /// [`Record`] avoids that. The iterator ends after the first error.
    pub fn records(&mut self) -> Records<'_, R> {
        Records {
            reader: self,
            done: false,
        }
    }

    /// Reads and decodes the next SAM alignment record into `dst`, reusing its allocations.
    ///
    /// A line that lies entirely within the `BufRead` buffer is parsed in place; a line that
    /// spans a buffer refill is first assembled in an internal scratch buffer. Returns `Ok(true)`
    /// if a record was read, or `Ok(false)` at end of input.
    ///
    /// # Errors
    ///
    /// Returns an error if reading fails or the line is not a valid SAM record (see
    /// [`RecordRef::parse_line`] and [`RecordRef::decode_into`]). The failing line is
    /// consumed; the contents of `dst` are unspecified after an error.
    pub fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        if let Some(first) = self.pending_line.take() {
            let rref = RecordRef::parse_line(&first)?;
            rref.decode_into(dst)?;
            return Ok(true);
        }
        loop {
            let avail = match self.inner.fill_buf() {
                Ok(b) => b,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            };
            if avail.is_empty() {
                return Ok(false);
            }
            if let Some(pos) = memchr::memchr(b'\n', avail) {
                let raw = strip_crlf(&avail[..pos]);
                let consume_n = pos + 1;
                if raw.is_empty() {
                    self.inner.consume(consume_n);
                    continue;
                }
                let res = RecordRef::parse_line(raw).and_then(|rref| rref.decode_into(dst));
                self.inner.consume(consume_n);
                res?;
                return Ok(true);
            }
            // Line straddles BufRead buffer: assemble into `self.scratch`.
            self.scratch.clear();
            let n = read_line_simd(&mut self.inner, &mut self.scratch)?;
            if n == 0 {
                return Ok(false);
            }
            trim_line_end(&mut self.scratch);
            if self.scratch.is_empty() {
                continue;
            }
            let rref = RecordRef::parse_line(&self.scratch)?;
            rref.decode_into(dst)?;
            return Ok(true);
        }
    }
}

/// Iterator over the records of a [`Reader`], returned by [`Reader::records`].
#[derive(Debug)]
pub struct Records<'a, R> {
    reader: &'a mut Reader<R>,
    done: bool,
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

/// An alignment record that can be formatted as one SAM text line.
///
/// Implemented by [`Record`], and by the BAM and CRAM record types of `okazaki-bam` and
/// `okazaki-cram`, so that [`Writer::write_alignment_record`] writes any of them.
pub trait FormatSam {
    /// Appends the record to `out` as a SAM line terminated by `\n`, resolving reference
    /// indices to names with `header`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the record is malformed or names a reference
    /// index that `header` lacks. `out` may hold a partial line after an error.
    fn format_sam_into(&self, header: &Header, out: &mut Vec<u8>) -> io::Result<()>;
}

impl FormatSam for Record {
    /// Formats the record with [`Record::format_into`]; `header` is not used, since the record
    /// holds reference names.
    fn format_sam_into(&self, _header: &Header, out: &mut Vec<u8>) -> io::Result<()> {
        self.format_into(out);
        Ok(())
    }
}

/// Streaming SAM v1 text writer.
///
/// Records are written as given; the writer does not check them against the header. Formatted
/// records are batched in an internal 64 KiB buffer before being passed to the inner writer.
/// [`get_ref`](Self::get_ref), [`get_mut`](Self::get_mut), [`into_inner`](Self::into_inner),
/// [`flush`](Self::flush) and [`finish`](Self::finish) first pass the buffered records to the
/// inner writer and return any error from doing so; a failed write keeps the records that were
/// not written, so a later call retries them.
///
/// Dropping the writer passes buffered records to the inner writer but ignores errors; call
/// [`finish`](Self::finish) (or [`flush`](Self::flush)) to observe them. Because the writer
/// implements [`Drop`], a writer over a borrowed buffer (`Writer::new(&mut out)`) keeps the
/// borrow until it is dropped; read `out` after [`finish`](Self::finish) or
/// [`into_inner`](Self::into_inner), or through [`get_ref`](Self::get_ref).
pub struct Writer<W: Write> {
    inner: Option<W>,
    scratch: Vec<u8>,
}

impl<W: Write> Drop for Writer<W> {
    fn drop(&mut self) {
        if self.inner.is_some() {
            let _ = self.flush_scratch();
        }
    }
}

impl<W: Write> fmt::Debug for Writer<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Writer").finish_non_exhaustive()
    }
}

impl Writer<BufWriter<File>> {
    /// Creates (or truncates) a plain-text SAM file at `path`, buffered with 1 MiB.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be created.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let f = BufWriter::with_capacity(IO_BUF_BYTES, File::create(path)?);
        Ok(Self::new(f))
    }
}

impl<W: Write> Writer<W> {
    /// Wraps `inner`. No header is written until [`write_header`](Self::write_header) is called.
    pub fn new(inner: W) -> Self {
        Self {
            inner: Some(inner),
            scratch: Vec::with_capacity(BATCH_FLUSH_BYTES),
        }
    }

    #[inline]
    fn inner_ref(&self) -> &W {
        self.inner.as_ref().expect("writer inner already taken")
    }

    #[inline]
    fn inner_mut(&mut self) -> &mut W {
        self.inner.as_mut().expect("writer inner already taken")
    }

    /// Writes any buffered records in `self.scratch` to the underlying writer. On error, the
    /// bytes that were not written stay in `self.scratch`.
    #[inline]
    fn flush_scratch(&mut self) -> io::Result<()> {
        if self.scratch.is_empty() {
            return Ok(());
        }
        let inner = self.inner.as_mut().expect("writer inner already taken");
        let mut written = 0;
        let mut res = Ok(());
        while written < self.scratch.len() {
            match inner.write(&self.scratch[written..]) {
                Ok(0) => {
                    res = Err(io::Error::new(
                        io::ErrorKind::WriteZero,
                        "failed to write buffered SAM records",
                    ));
                    break;
                },
                Ok(n) => written += n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
                Err(e) => {
                    res = Err(e);
                    break;
                },
            }
        }
        self.scratch.drain(..written);
        res
    }

    /// Writes the header records as SAM text (see [`Header::to_sam_text`]).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a reference length is outside
    /// `1..=2147483647` (SAMv1 `@SQ LN`), and any error from the underlying writer.
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        if let Some(r) = header
            .references()
            .iter()
            .find(|r| r.length == 0 || r.length > i32::MAX as u32)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "reference {} length {} is outside 1..=2147483647",
                    String::from_utf8_lossy(&r.name),
                    r.length
                ),
            ));
        }
        self.flush_scratch()?;
        let text = header.to_sam_text();
        self.inner_mut().write_all(&text)
    }

    /// Formats one owned [`Record`] as a SAM line terminated by `\n` and writes it.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying writer.
    pub fn write_record(&mut self, rec: &Record) -> io::Result<()> {
        rec.format_into(&mut self.scratch);
        if self.scratch.len() >= BATCH_FLUSH_BYTES {
            self.flush_scratch()?;
        }
        Ok(())
    }

    /// Formats any [`FormatSam`] record, such as a BAM or CRAM record, as a SAM line and writes
    /// it, resolving reference indices to names with `header`.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`FormatSam::format_sam_into`], in which case nothing is written,
    /// and any error from the underlying writer.
    pub fn write_alignment_record<T: FormatSam + ?Sized>(
        &mut self,
        header: &Header,
        record: &T,
    ) -> io::Result<()> {
        let start = self.scratch.len();
        if let Err(e) = record.format_sam_into(header, &mut self.scratch) {
            self.scratch.truncate(start);
            return Err(e);
        }
        if self.scratch.len() >= BATCH_FLUSH_BYTES {
            self.flush_scratch()?;
        }
        Ok(())
    }

    /// Writes the original line of a [`RecordRef`] unchanged, followed by `\n`.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying writer.
    pub fn write_record_ref(&mut self, rec: RecordRef<'_>) -> io::Result<()> {
        let raw = rec.raw_line();
        if raw.len() + 1 >= BATCH_FLUSH_BYTES {
            self.flush_scratch()?;
            let inner = self.inner_mut();
            inner.write_all(raw)?;
            return inner.write_all(b"\n");
        }
        self.scratch.extend_from_slice(raw);
        self.scratch.push(b'\n');
        if self.scratch.len() >= BATCH_FLUSH_BYTES {
            self.flush_scratch()?;
        }
        Ok(())
    }

    /// Flushes any buffered records to the inner writer and flushes it.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying writer.
    pub fn flush(&mut self) -> io::Result<()> {
        self.flush_scratch()?;
        self.inner_mut().flush()
    }

    /// Writes any buffered records to the underlying writer and returns it without flushing it.
    ///
    /// # Errors
    ///
    /// Returns any error from writing the buffered records. The writer is then dropped, which
    /// retries the records that were not written once and ignores the result.
    pub fn into_inner(mut self) -> io::Result<W> {
        self.flush_scratch()?;
        Ok(self.inner.take().expect("writer inner already taken"))
    }

    /// Writes any buffered records to the inner writer and returns a shared reference to it, so
    /// every record written so far is visible through it. The inner writer is not flushed.
    ///
    /// # Errors
    ///
    /// Returns any error from writing the buffered records.
    pub fn get_ref(&mut self) -> io::Result<&W> {
        self.flush_scratch()?;
        Ok(self.inner_ref())
    }

    /// Writes any buffered records to the inner writer and returns a mutable reference to it.
    /// The inner writer is not flushed.
    ///
    /// # Errors
    ///
    /// Returns any error from writing the buffered records.
    pub fn get_mut(&mut self) -> io::Result<&mut W> {
        self.flush_scratch()?;
        Ok(self.inner_mut())
    }

    /// Flushes any buffered records and the inner writer, then returns the inner writer.
    ///
    /// When the inner writer is an `okazaki_bgzf::Writer`, call its `finish` as well to write the
    /// BGZF end-of-file marker.
    ///
    /// # Errors
    ///
    /// Returns any error from writing buffered records or flushing the inner writer.
    pub fn finish(mut self) -> io::Result<W> {
        self.flush_scratch()?;
        let mut inner = self.inner.take().expect("writer inner already taken");
        inner.flush()?;
        Ok(inner)
    }
}
