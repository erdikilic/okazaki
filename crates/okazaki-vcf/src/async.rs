//! Asynchronous VCF, BCF, and tabix-indexed VCF reading and VCF writing on Tokio (feature
//! `async`).
//!
//! - [`Reader`]: reads VCF headers and records from any Tokio [`AsyncBufRead`] with the same
//!   parsing as the blocking [`crate::Reader`]; [`Reader::from_path`] and
//!   [`Reader::from_compressed`] detect BGZF, other gzip, and plain text from the first bytes.
//! - [`Writer`]: writes VCF headers and records to any [`AsyncWrite`], for example an
//!   `okazaki_bgzf::r#async::Writer` for `.vcf.gz`.
//! - [`BcfReader`]: reads BCF 2.2 headers and records asynchronously, supporting both owned
//!   [`Record`] decoding ([`BcfReader::read_record`]) and zero-copy binary inspection
//!   ([`BcfReader::read_record_ref`]).
//! - [`TabixIndexedReader`]: answers single-region ([`TabixIndexedReader::query`]) and deduplicated
//!   multi-region union ([`TabixIndexedReader::query_regions`]) queries on BGZF-compressed VCF
//!   files using a `.tbi` index and asynchronous BGZF virtual-offset seeking.
//!
//! Decompression and parsing run on the polling task.
//!
//! # Example
//!
//! ```
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_vcf::Record;
//! use okazaki_vcf::r#async::{Reader, Writer};
//!
//! let text = b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
//!              chr1\t5\t.\tA\tG\t.\tPASS\t.\n";
//! let mut reader = Reader::new(&text[..]);
//! let header = reader.read_header().await?;
//! let mut record = Record::default();
//! assert!(reader.read_record(&mut record).await?);
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_header(&header).await?;
//! writer.write_record(&record).await?;
//! assert_eq!(writer.finish().await?, text);
//! # Ok(())
//! # }
//! ```

use std::collections::HashMap;
use std::io::{self, Cursor};
use std::path::{Path, PathBuf};
use std::pin::Pin;

use async_compression::tokio::bufread::GzipDecoder;
use okazaki_bgzf::r#async::Reader as BgzfReader;
use okazaki_bgzf::{VirtualPosition, is_bgzf};
use okazaki_core::Region;
use okazaki_csi::{Chunk, merge_chunks};
use tokio::io::{
    AsyncBufRead, AsyncBufReadExt, AsyncRead, AsyncReadExt, AsyncSeek, AsyncWrite, AsyncWriteExt,
    BufReader,
};

use crate::bcf::{self, BcfDicts, DecodedField, MAX_PREALLOC_BYTES, RecordRef as BcfRecordRef};
use crate::header::Header;
use crate::indexing::{FORMAT_VCF, interval_overlaps, merge_intervals};
use crate::record::Record;
use crate::tabix::{self, vcf_record_interval};

/// Decoded input of [`Reader::from_path`], [`Reader::from_compressed`], [`BcfReader::from_path`],
/// and [`BcfReader::from_compressed`].
pub type Decompressed = BufReader<Pin<Box<dyn AsyncRead + Send>>>;

/// Bytes read ahead to detect the compression format (a BGZF header with optional subfields).
const MAGIC_LEN: usize = 64;

/// Detects BGZF, gzip, or uncompressed input from its leading bytes and wraps it in a buffered
/// async decoder.
async fn open_decompressed<R>(mut inner: R) -> io::Result<Decompressed>
where
    R: AsyncRead + Send + Unpin + 'static,
{
    let mut magic = Vec::with_capacity(MAGIC_LEN);
    while magic.len() < MAGIC_LEN {
        let mut chunk = [0u8; MAGIC_LEN];
        let n = inner.read(&mut chunk[..MAGIC_LEN - magic.len()]).await?;
        if n == 0 {
            break;
        }
        magic.extend_from_slice(&chunk[..n]);
    }
    let (bgzf, gzip) = (is_bgzf(&magic), magic.starts_with(&[0x1f, 0x8b]));
    let stream = Cursor::new(magic).chain(inner);
    let decoded: Pin<Box<dyn AsyncRead + Send>> = if bgzf {
        Box::pin(BgzfReader::new(stream))
    } else if gzip {
        let mut decoder = GzipDecoder::new(BufReader::new(stream));
        decoder.multiple_members(true);
        Box::pin(decoder)
    } else {
        Box::pin(stream)
    };
    Ok(BufReader::with_capacity(1 << 16, decoded))
}

/// An asynchronous VCF reader. Call [`Reader::read_header`] once, then
/// [`Reader::read_record`] until it returns `Ok(false)`.
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
}

impl<R> Reader<R> {
    /// Returns a shared reference to the underlying stream.
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying stream.
    pub fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }

    /// Returns the inner reader.
    pub fn into_inner(self) -> R {
        self.inner
    }
}

impl<R: AsyncBufRead + Unpin> Reader<R> {
    /// Creates a reader over uncompressed VCF text.
    pub fn new(inner: R) -> Self {
        Self { inner }
    }

    /// Reads the header: the `##` meta lines and the `#CHROM` line.
    ///
    /// # Errors
    ///
    /// As for the blocking [`crate::Reader::read_header`].
    pub async fn read_header(&mut self) -> io::Result<Header> {
        let mut text = Vec::new();
        loop {
            let start = text.len();
            if self.inner.read_until(b'\n', &mut text).await? == 0 {
                break;
            }
            let line = &text[start..];
            if start == 0 && !line.starts_with(b"##fileformat=") {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "VCF header does not start with ##fileformat",
                ));
            }
            if line.starts_with(b"#") && !line.starts_with(b"##") {
                break;
            }
            if !line.starts_with(b"#") {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "VCF header has no #CHROM line",
                ));
            }
        }
        Header::parse(&text)
    }

    /// Reads the next data line into `record`, skipping empty lines. Returns `Ok(false)` at the
    /// end of the input.
    ///
    /// # Errors
    ///
    /// As for the blocking [`crate::Reader::read_record`].
    pub async fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        loop {
            let buf = record.buf_mut();
            if self.inner.read_line(buf).await? == 0 {
                return Ok(false);
            }
            let len = buf.trim_end_matches(['\n', '\r']).len();
            buf.truncate(len);
            if !buf.is_empty() {
                record.index()?;
                return Ok(true);
            }
        }
    }
}

impl Reader<Decompressed> {
    /// Opens a VCF file, detecting BGZF, other gzip, and plain text from its first bytes.
    ///
    /// # Errors
    ///
    /// Returns any error from opening or reading the file.
    pub async fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::from_compressed(tokio::fs::File::open(path).await?).await
    }

    /// Wraps `inner` in a decoder chosen from its first bytes: BGZF, gzip (accepting
    /// concatenated members), or none for plain text.
    ///
    /// # Errors
    ///
    /// Returns any error from reading the first bytes.
    pub async fn from_compressed<R>(inner: R) -> io::Result<Self>
    where
        R: AsyncRead + Send + Unpin + 'static,
    {
        Ok(Self::new(open_decompressed(inner).await?))
    }
}

/// An asynchronous VCF writer over a Tokio [`AsyncWrite`]; formats the header and records like
/// the blocking [`crate::Writer`].
#[derive(Debug)]
pub struct Writer<W> {
    inner: W,
}

impl<W: AsyncWrite + Unpin> Writer<W> {
    /// Creates a writer over `inner`.
    pub fn new(inner: W) -> Self {
        Self { inner }
    }

    /// Writes the header text (see [`Header::to_text`]).
    ///
    /// # Errors
    ///
    /// Returns any error from the inner writer.
    pub async fn write_header(&mut self, header: &Header) -> io::Result<()> {
        self.inner.write_all(header.to_text().as_bytes()).await
    }

    /// Writes one data line followed by a newline.
    ///
    /// # Errors
    ///
    /// Returns any error from the inner writer.
    pub async fn write_record(&mut self, record: &Record) -> io::Result<()> {
        self.inner.write_all(record.as_str().as_bytes()).await?;
        self.inner.write_all(b"\n").await
    }

    /// Flushes and returns the inner writer. A BGZF inner writer still needs its own `finish`
    /// to write the end-of-file marker.
    ///
    /// # Errors
    ///
    /// Returns any error from the inner writer.
    pub async fn finish(mut self) -> io::Result<W> {
        self.inner.flush().await?;
        Ok(self.inner)
    }

    /// Returns a reference to the inner writer.
    pub fn get_ref(&self) -> &W {
        &self.inner
    }

    /// Returns a mutable reference to the inner writer.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.inner
    }

    /// Returns the inner writer without flushing it.
    pub fn into_inner(self) -> W {
        self.inner
    }
}

/// An asynchronous BCF 2.2 reader on Tokio.
///
/// Call [`read_header`](Self::read_header) once, then [`read_record`](Self::read_record) or
/// [`read_record_ref`](Self::read_record_ref) until the end of the stream.
#[derive(Debug)]
pub struct BcfReader<R> {
    inner: R,
    dicts: BcfDicts,
    shared: Vec<u8>,
    indiv: Vec<u8>,
    fields: Vec<DecodedField>,
}

impl<R: AsyncRead + Unpin> BcfReader<BgzfReader<R>> {
    /// Creates an asynchronous BCF reader over BGZF-compressed input `inner`.
    pub fn new(inner: R) -> Self {
        Self::from_decompressed(BgzfReader::new(inner))
    }
}

impl BcfReader<Decompressed> {
    /// Opens a BCF file, detecting BGZF, gzip, or uncompressed BCF from its first bytes.
    ///
    /// # Errors
    ///
    /// Returns any error from opening or reading the file.
    pub async fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::from_compressed(tokio::fs::File::open(path).await?).await
    }

    /// Wraps `inner` in a decoder chosen from its first bytes: BGZF, gzip, or uncompressed BCF.
    ///
    /// # Errors
    ///
    /// Returns any error from reading the first bytes.
    pub async fn from_compressed<R>(inner: R) -> io::Result<Self>
    where
        R: AsyncRead + Send + Unpin + 'static,
    {
        Ok(Self::from_decompressed(open_decompressed(inner).await?))
    }
}

impl<R> BcfReader<R> {
    /// Creates an asynchronous BCF reader over uncompressed BCF bytes.
    pub fn from_decompressed(inner: R) -> Self {
        Self {
            inner,
            dicts: BcfDicts::default(),
            shared: Vec::new(),
            indiv: Vec::new(),
            fields: Vec::new(),
        }
    }

    /// Returns the BCF header dictionaries populated by [`read_header`](Self::read_header).
    pub fn dicts(&self) -> &BcfDicts {
        &self.dicts
    }

    /// Returns a shared reference to the underlying stream.
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying stream.
    pub fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }

    /// Consumes the reader and returns the underlying stream.
    pub fn into_inner(self) -> R {
        self.inner
    }
}

impl<R: AsyncRead + Unpin> BcfReader<R> {
    /// Reads the BCF magic number and header text, and builds the dictionaries used to decode
    /// records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the magic number is not `BCF\2\1` or `BCF\2\2`,
    /// [`io::ErrorKind::UnexpectedEof`] if the stream ends inside the header, and the errors
    /// listed for [`Header::parse`].
    pub async fn read_header(&mut self) -> io::Result<Header> {
        let mut magic = [0u8; 9];
        self.inner.read_exact(&mut magic).await?;
        if &magic[..4] != b"BCF\x02" || !matches!(magic[4], 1 | 2) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BCF magic number (expected BCF\\2\\2)",
            ));
        }
        let l_text = u32::from_le_bytes([magic[5], magic[6], magic[7], magic[8]]) as usize;
        let mut text = Vec::new();
        read_exact_into_async(&mut self.inner, &mut text, l_text).await?;
        let end = memchr::memchr(0, &text).unwrap_or(text.len());
        let header = Header::parse(&text[..end])?;
        self.dicts = BcfDicts::new(&header)?;
        Ok(header)
    }

    /// Reads the next binary BCF record into the reader's internal buffers and returns a
    /// zero-copy [`bcf::RecordRef`] borrowing them, or `Ok(None)` at end of input.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::UnexpectedEof`] if the stream ends inside a record, and
    /// [`io::ErrorKind::InvalidData`] if the record payload is malformed.
    pub async fn read_record_ref(&mut self) -> io::Result<Option<BcfRecordRef<'_>>> {
        if !self.read_raw().await? {
            return Ok(None);
        }
        let rec = BcfRecordRef::parse(&self.shared, &self.indiv)?;
        if rec.n_fmt() > 0 && rec.n_sample() != self.dicts.samples() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BCF record has {} samples, the header declares {}",
                    rec.n_sample(),
                    self.dicts.samples()
                ),
            ));
        }
        Ok(Some(rec))
    }

    /// Reads the next record and stores it in `record` as a VCF data line. Returns `Ok(false)` at
    /// end of input.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::UnexpectedEof`] if the stream ends inside a record, and
    /// [`io::ErrorKind::InvalidData`] if the record is malformed or refers to a contig, filter,
    /// INFO or FORMAT key missing from the header dictionaries.
    pub async fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        if !self.read_raw().await? {
            return Ok(false);
        }
        let (line, ends, col_count) = record.parts_mut();
        if let Err(e) = bcf::decode(
            &self.dicts,
            &self.shared,
            &self.indiv,
            &mut self.fields,
            line,
            ends,
            col_count,
        ) {
            line.clear();
            *col_count = 0;
            return Err(e);
        }
        Ok(true)
    }

    async fn read_raw(&mut self) -> io::Result<bool> {
        let mut lengths = [0u8; 8];
        let mut n = 0;
        while n < lengths.len() {
            match self.inner.read(&mut lengths[n..]).await {
                Ok(0) if n == 0 => return Ok(false),
                Ok(0) => {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BCF record lengths",
                    ));
                },
                Ok(k) => n += k,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
                Err(e) => return Err(e),
            }
        }
        let l_shared = u32::from_le_bytes([lengths[0], lengths[1], lengths[2], lengths[3]]);
        let l_indiv = u32::from_le_bytes([lengths[4], lengths[5], lengths[6], lengths[7]]);
        self.shared.clear();
        read_exact_into_async(&mut self.inner, &mut self.shared, l_shared as usize).await?;
        self.indiv.clear();
        read_exact_into_async(&mut self.inner, &mut self.indiv, l_indiv as usize).await?;
        Ok(true)
    }
}

async fn read_exact_into_async<R: AsyncRead + Unpin>(
    reader: &mut R,
    dst: &mut Vec<u8>,
    len: usize,
) -> io::Result<()> {
    dst.reserve(len.min(MAX_PREALLOC_BYTES));
    let read = reader.take(len as u64).read_to_end(dst).await?;
    if read < len {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "unexpected EOF inside BCF data",
        ));
    }
    Ok(())
}

/// Asynchronous tabix-indexed VCF reader on Tokio.
///
/// Answers single-region ([`query`](Self::query)) and deduplicated multi-region union
/// ([`query_regions`](Self::query_regions)) queries by seeking the underlying BGZF stream
/// asynchronously through the `.tbi` index.
#[derive(Debug)]
pub struct TabixIndexedReader<R> {
    reader: Reader<BgzfReader<R>>,
    index: tabix::Index,
}

impl TabixIndexedReader<tokio::fs::File> {
    /// Opens a BGZF-compressed VCF file and its tabix index at `<path>.tbi`.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`TabixIndexedReader::from_paths`].
    pub async fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let mut tbi = PathBuf::from(path).into_os_string();
        tbi.push(".tbi");
        Self::from_paths(path, tbi).await
    }

    /// Opens a BGZF-compressed VCF file and the tabix index at `tbi_path`.
    ///
    /// # Errors
    ///
    /// Returns an error if either file cannot be opened, or if the index is invalid or not for
    /// VCF.
    pub async fn from_paths(
        path: impl AsRef<Path>,
        tbi_path: impl AsRef<Path>,
    ) -> io::Result<Self> {
        let index_bytes = tokio::fs::read(tbi_path).await?;
        let index = tabix::Index::read(index_bytes.as_slice())?;
        let file = tokio::fs::File::open(path).await?;
        Self::new(file, index)
    }
}

impl<R> TabixIndexedReader<R> {
    /// Creates an asynchronous tabix-indexed reader over BGZF-compressed VCF input `inner` and
    /// its parsed `.tbi` index.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] if the tabix index is not for VCF.
    pub fn new(inner: R, index: tabix::Index) -> io::Result<Self> {
        if index.format & 0xffff != FORMAT_VCF {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("tabix index format {} is not VCF", index.format),
            ));
        }
        Ok(Self {
            reader: Reader {
                inner: BgzfReader::new(inner),
            },
            index,
        })
    }

    /// Returns the tabix index.
    pub fn index(&self) -> &tabix::Index {
        &self.index
    }

    /// Returns a shared reference to the underlying VCF reader.
    pub fn get_ref(&self) -> &Reader<BgzfReader<R>> {
        &self.reader
    }

    /// Returns a mutable reference to the underlying VCF reader.
    pub fn get_mut(&mut self) -> &mut Reader<BgzfReader<R>> {
        &mut self.reader
    }

    /// Consumes the indexed reader and returns the underlying VCF reader.
    pub fn into_inner(self) -> Reader<BgzfReader<R>> {
        self.reader
    }
}

impl<R: AsyncRead + AsyncSeek + Unpin> TabixIndexedReader<R> {
    /// Seeks to the start of the BGZF stream and reads the VCF header.
    ///
    /// # Errors
    ///
    /// Returns an error if seeking fails or the VCF header is malformed.
    pub async fn read_header(&mut self) -> io::Result<Header> {
        self.reader
            .get_mut()
            .seek_to_virtual_position(VirtualPosition::MIN)
            .await?;
        self.reader.read_header().await
    }

    /// Returns an asynchronous query cursor yielding VCF records overlapping `region`, in file
    /// order.
    ///
    /// A contig absent from the index yields no records.
    ///
    /// # Errors
    ///
    /// Query setup itself does not fail; reading records yields errors if seeking, reading, or
    /// parsing fails.
    pub fn query(&mut self, region: &Region) -> io::Result<TabixQuery<'_, R>> {
        let (start, end) = region.to_zero_based();
        let chunks = match self.index.reference_id(region.name()) {
            Some(id) => self.index.query_chunks(id, start, end),
            None => Vec::new(),
        };
        Ok(TabixQuery {
            reader: &mut self.reader,
            chromosome: region.name().to_owned(),
            meta: self.index.meta,
            start,
            end,
            chunks,
            next_chunk: 0,
            chunk_end: None,
            done: false,
        })
    }

    /// Returns an asynchronous query cursor yielding VCF records overlapping any region in
    /// `regions`, in file order and without duplicates.
    ///
    /// Candidate BGZF chunks from all regions are merged into monotonically ordered disjoint
    /// chunks so each record is read at most once even when a long variant spans multiple
    /// queried regions or regions overlap.
    ///
    /// # Errors
    ///
    /// Query setup itself does not fail; reading records yields errors if seeking, reading, or
    /// parsing fails.
    pub fn query_regions(&mut self, regions: &[Region]) -> io::Result<TabixMultiQuery<'_, R>> {
        let mut ref_ids: HashMap<String, usize> = HashMap::new();
        let mut raw_intervals = Vec::with_capacity(regions.len());
        let mut raw_chunks = Vec::new();
        for region in regions {
            let Some(id) = self.index.reference_id(region.name()) else {
                continue;
            };
            ref_ids.entry(region.name().to_owned()).or_insert(id);
            let (start, end) = region.to_zero_based();
            raw_intervals.push((id, start, end));
            raw_chunks.extend(self.index.query_chunks(id, start, end));
        }
        let intervals = merge_intervals(raw_intervals);
        let chunks = merge_chunks(raw_chunks);
        Ok(TabixMultiQuery {
            reader: &mut self.reader,
            ref_ids,
            meta: self.index.meta,
            intervals,
            chunks,
            next_chunk: 0,
            chunk_end: None,
            done: false,
        })
    }
}

/// Asynchronous cursor over VCF records overlapping a single region, returned by
/// [`TabixIndexedReader::query`].
#[derive(Debug)]
pub struct TabixQuery<'a, R> {
    reader: &'a mut Reader<BgzfReader<R>>,
    chromosome: String,
    meta: u8,
    start: u64,
    end: u64,
    chunks: Vec<Chunk>,
    next_chunk: usize,
    chunk_end: Option<VirtualPosition>,
    done: bool,
}

impl<R: AsyncRead + AsyncSeek + Unpin> TabixQuery<'_, R> {
    async fn next_line(&mut self, record: &mut Record) -> io::Result<bool> {
        loop {
            let end = match self.chunk_end {
                Some(end) => end,
                None => {
                    let Some(chunk) = self.chunks.get(self.next_chunk).copied() else {
                        return Ok(false);
                    };
                    self.next_chunk += 1;
                    if chunk.start >= chunk.end {
                        continue;
                    }
                    self.reader
                        .get_mut()
                        .seek_to_virtual_position(chunk.start)
                        .await?;
                    self.chunk_end = Some(chunk.end);
                    chunk.end
                },
            };
            if self.reader.get_ref().virtual_position() >= end {
                self.chunk_end = None;
                continue;
            }
            let buf = record.buf_mut();
            if self.reader.get_mut().read_line(buf).await? == 0 {
                self.chunk_end = None;
                continue;
            }
            let len = buf.trim_end_matches(['\n', '\r']).len();
            buf.truncate(len);
            if buf.is_empty() || (self.meta != 0 && buf.as_bytes()[0] == self.meta) {
                continue;
            }
            record.index()?;
            return Ok(true);
        }
    }

    /// Reads the next matching record into `record`, reusing its buffer. Returns `Ok(false)`
    /// when the query is exhausted.
    ///
    /// # Errors
    ///
    /// Returns any error from seeking, reading, or parsing a record.
    pub async fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        if self.done {
            return Ok(false);
        }
        while self.next_line(record).await? {
            if record.chromosome() != self.chromosome {
                continue;
            }
            let (beg, end) = vcf_record_interval(record)?;
            if beg >= self.end {
                self.done = true;
                return Ok(false);
            }
            if end > self.start {
                return Ok(true);
            }
        }
        self.done = true;
        Ok(false)
    }

    /// Reads and returns the next matching record, `None` when the query is exhausted, or an
    /// error after which subsequent calls return `None`.
    pub async fn next(&mut self) -> Option<io::Result<Record>> {
        if self.done {
            return None;
        }
        let mut record = Record::default();
        match self.read_record(&mut record).await {
            Ok(true) => Some(Ok(record)),
            Ok(false) => None,
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }
}

/// Asynchronous cursor over the deduplicated union of VCF records overlapping multiple regions,
/// returned by [`TabixIndexedReader::query_regions`].
#[derive(Debug)]
pub struct TabixMultiQuery<'a, R> {
    reader: &'a mut Reader<BgzfReader<R>>,
    ref_ids: HashMap<String, usize>,
    meta: u8,
    intervals: Vec<(usize, u64, u64)>,
    chunks: Vec<Chunk>,
    next_chunk: usize,
    chunk_end: Option<VirtualPosition>,
    done: bool,
}

impl<R: AsyncRead + AsyncSeek + Unpin> TabixMultiQuery<'_, R> {
    async fn next_line(&mut self, record: &mut Record) -> io::Result<bool> {
        loop {
            let end = match self.chunk_end {
                Some(end) => end,
                None => {
                    let Some(chunk) = self.chunks.get(self.next_chunk).copied() else {
                        return Ok(false);
                    };
                    self.next_chunk += 1;
                    if chunk.start >= chunk.end {
                        continue;
                    }
                    self.reader
                        .get_mut()
                        .seek_to_virtual_position(chunk.start)
                        .await?;
                    self.chunk_end = Some(chunk.end);
                    chunk.end
                },
            };
            if self.reader.get_ref().virtual_position() >= end {
                self.chunk_end = None;
                continue;
            }
            let buf = record.buf_mut();
            if self.reader.get_mut().read_line(buf).await? == 0 {
                self.chunk_end = None;
                continue;
            }
            let len = buf.trim_end_matches(['\n', '\r']).len();
            buf.truncate(len);
            if buf.is_empty() || (self.meta != 0 && buf.as_bytes()[0] == self.meta) {
                continue;
            }
            record.index()?;
            return Ok(true);
        }
    }

    /// Reads the next matching record into `record`, reusing its buffer. Returns `Ok(false)`
    /// when the query is exhausted.
    ///
    /// # Errors
    ///
    /// Returns any error from seeking, reading, or parsing a record.
    pub async fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        if self.done || self.intervals.is_empty() {
            self.done = true;
            return Ok(false);
        }
        while self.next_line(record).await? {
            let Some(&ref_id) = self.ref_ids.get(record.chromosome()) else {
                continue;
            };
            let (beg, end) = vcf_record_interval(record)?;
            if interval_overlaps(&self.intervals, ref_id, beg, end) {
                return Ok(true);
            }
        }
        self.done = true;
        Ok(false)
    }

    /// Reads and returns the next matching record, `None` when the query is exhausted, or an
    /// error after which subsequent calls return `None`.
    pub async fn next(&mut self) -> Option<io::Result<Record>> {
        if self.done {
            return None;
        }
        let mut record = Record::default();
        match self.read_record(&mut record).await {
            Ok(true) => Some(Ok(record)),
            Ok(false) => None,
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }
}
