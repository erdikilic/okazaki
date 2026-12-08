//! Asynchronous BAM reading and writing on Tokio (feature `async`).
//!
//! [`IndexedReader`] answers region queries through a BAI or CSI index, seeking the BGZF
//! stream asynchronously.
//!
//! [`Writer`] writes the BAM header and records to a Tokio [`AsyncWrite`], normally an
//! [`okazaki_bgzf::r#async::Writer`](BgzfWriter) created by [`Writer::new`] or a
//! [`WriterBuilder`], with the same encoding as the blocking [`crate::Writer`].
//!
//! [`Reader`] reads the BAM header and then records one at a time from a Tokio
//! [`AsyncBufRead`] carrying uncompressed BAM data, normally a
//! [`okazaki_bgzf::r#async::Reader`](BgzfReader) created by [`Reader::new`]. Records are validated exactly
//! like those of the blocking [`crate::Reader`] and decoded through the same [`Record`]
//! type.
//!
//! # Example
//!
//! ```
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_bam::r#async::Reader;
//! use okazaki_bam::{Record, RecordBuilder, Writer};
//! use okazaki_sam::{Flags, Header};
//!
//! let mut header = Header::new();
//! header.add_reference("chr1", 1_000)?;
//! let record = RecordBuilder::new()
//!     .set_name("read1")
//!     .set_flags(Flags::UNMAPPED)
//!     .set_sequence("ACGT")
//!     .build()?;
//! let mut writer = Writer::new(Vec::new());
//! writer.write_header(&header)?;
//! writer.write_record(record.as_ref())?;
//! let bam = writer.finish()?;
//!
//! let mut reader = Reader::new(bam.as_slice());
//! let header = reader.read_header().await?;
//! assert_eq!(header.references()[0].name, b"chr1");
//!
//! let mut rec = Record::default();
//! while reader.read_record(&mut rec).await? {
//!     assert_eq!(rec.as_ref().name(), Some(&b"read1"[..]));
//! }
//! # Ok(())
//! # }
//! ```

use std::io;
use std::path::Path;

use okazaki_bgzf::r#async::{Reader as BgzfReader, Writer as BgzfWriter};
use okazaki_bgzf::{CompressionLevel, EofBlockStatus, VirtualPosition};
use okazaki_core::Region;
use okazaki_csi::{BinningIndex, Chunk};
use okazaki_sam::Header;
use tokio::io::{
    AsyncBufRead, AsyncBufReadExt, AsyncRead, AsyncReadExt, AsyncSeek, AsyncWrite, AsyncWriteExt,
};

use crate::eof::EofBlockCheck;
use crate::index::{ReferenceIds, record_overlaps, resolve_region};
use crate::indexed_reader::with_appended_extension;
use crate::reader::{MAX_PREALLOC_BYTES, read_header};
use crate::record::{Record, RecordRef, validate_record_bytes};

/// An asynchronous BAM reader.
///
/// Call [`Reader::read_header`] once, then [`Reader::read_record`] until it returns `Ok(false)`.
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
}

impl<R: AsyncRead + Unpin> Reader<BgzfReader<R>> {
    /// Creates a BAM reader over BGZF-compressed input `inner`.
    pub fn new(inner: R) -> Self {
        Self::from_decompressed(BgzfReader::new(inner))
    }
}

impl<R> Reader<BgzfReader<R>> {
    /// Returns `true` if reading has reached the end of the input and the input ended right after
    /// a block holding data, without the BGZF end-of-file marker block.
    ///
    /// The records read are complete, but the stream may have been cut short at a block boundary;
    /// samtools warns "EOF marker is absent" for such a file. Call
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block) to make it an
    /// [`io::ErrorKind::UnexpectedEof`] error instead.
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        self.inner.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after this reader is moved or consumed.
    #[must_use]
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.inner.eof_block_status()
    }

    /// Sets whether the input must end with the BGZF end-of-file marker block (default `false`).
    ///
    /// With `true`, input that ends right after a block holding data fails with
    /// [`io::ErrorKind::UnexpectedEof`] after the records before the end.
    pub fn set_require_eof_block(&mut self, require: bool) {
        self.inner.set_require_eof_block(require);
    }
}

impl<R> Reader<R> {
    /// Creates a BAM reader over an already decompressed BAM byte stream.
    pub fn from_decompressed(inner: R) -> Self {
        Self { inner }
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

impl<R: AsyncBufRead + Unpin> Reader<R> {
    /// Reads the BAM header (magic number, SAM header text and reference dictionary).
    ///
    /// The reference dictionary from the binary section replaces any `@SQ` references parsed
    /// from the header text, and the `@SQ` lines are rewritten to match it, as
    /// [`crate::read_header`] does. Afterwards the reader is positioned at the first record.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`crate::read_header`].
    pub async fn read_header(&mut self) -> io::Result<Header> {
        let mut raw = Vec::new();
        append_exact(&mut self.inner, &mut raw, 8).await?;
        if raw[..4] != *b"BAM\x01" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BAM magic number (expected BAM\\x01)",
            ));
        }
        let l_text = u32_at(&raw, 4);
        append_exact(&mut self.inner, &mut raw, l_text).await?;
        let n_ref_at = raw.len();
        append_exact(&mut self.inner, &mut raw, 4).await?;
        for _ in 0..u32_at(&raw, n_ref_at) {
            let l_name_at = raw.len();
            append_exact(&mut self.inner, &mut raw, 4).await?;
            let l_name = u32_at(&raw, l_name_at);
            append_exact(&mut self.inner, &mut raw, l_name.saturating_add(4)).await?;
        }
        read_header(&mut raw.as_slice())
    }

    /// Reads the next BAM record into `dst`, reusing its buffer.
    ///
    /// Returns `Ok(true)` if a record was read, or `Ok(false)` at end of stream.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`crate::Reader::read_record`]. On error `dst` is reset
    /// to [`Record::default`].
    pub async fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        let block_size = match self.read_block_size().await {
            Ok(Some(n)) => n,
            Ok(None) => return Ok(false),
            Err(e) => {
                dst.reset();
                return Err(e);
            },
        };
        dst.0.clear();
        let res = append_exact(&mut self.inner, &mut dst.0, block_size)
            .await
            .and_then(|()| validate_record_bytes(&dst.0));
        if let Err(e) = res {
            dst.reset();
            return Err(e);
        }
        Ok(true)
    }

    /// Reads a 4-byte little-endian `block_size`, returning `Ok(None)` at a clean end of
    /// stream.
    async fn read_block_size(&mut self) -> io::Result<Option<usize>> {
        let mut buf = [0u8; 4];
        let mut n = 0;
        while n < 4 {
            let avail = self.inner.fill_buf().await?;
            if avail.is_empty() {
                if n == 0 {
                    return Ok(None);
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BAM record block_size",
                ));
            }
            let take = avail.len().min(4 - n);
            buf[n..n + take].copy_from_slice(&avail[..take]);
            self.inner.consume(take);
            n += take;
        }
        Ok(Some(u32::from_le_bytes(buf) as usize))
    }
}

/// Reads the little-endian `u32` at `raw[at..at + 4]` as a length.
fn u32_at(raw: &[u8], at: usize) -> usize {
    u32::from_le_bytes([raw[at], raw[at + 1], raw[at + 2], raw[at + 3]]) as usize
}

/// Appends exactly `len` bytes from `reader` to `dst`.
///
/// Reservation is capped at [`MAX_PREALLOC_BYTES`], so a corrupt length field cannot force an
/// oversized allocation; a short stream fails with [`io::ErrorKind::UnexpectedEof`].
async fn append_exact<R: AsyncRead + Unpin>(
    reader: &mut R,
    dst: &mut Vec<u8>,
    len: usize,
) -> io::Result<()> {
    dst.reserve(len.min(MAX_PREALLOC_BYTES));
    let read = reader.take(len as u64).read_to_end(dst).await?;
    if read < len {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "unexpected EOF inside BAM data",
        ));
    }
    Ok(())
}

/// An asynchronous BAM writer.
///
/// Call [`Writer::write_header`] once, then write records, and finish with [`Writer::finish`]
/// (or [`shutdown`](AsyncWriteExt::shutdown) on the inner writer), which writes the BGZF
/// end-of-file marker.
///
/// # Example
///
/// ```
/// # #[tokio::main(flavor = "current_thread")]
/// # async fn main() -> std::io::Result<()> {
/// use okazaki_bam::r#async::{Reader, Writer};
/// use okazaki_bam::{Record, RecordBuilder};
/// use okazaki_sam::{Flags, Header};
///
/// let mut header = Header::new();
/// header.add_reference("chr1", 1_000)?;
/// let record = RecordBuilder::new()
///     .set_name("read1")
///     .set_flags(Flags::UNMAPPED)
///     .set_sequence("ACGT")
///     .build()?;
///
/// let mut writer = Writer::new(Vec::new());
/// writer.write_header(&header).await?;
/// writer.write_record(record.as_ref()).await?;
/// let bam = writer.finish().await?;
///
/// let mut reader = Reader::new(bam.as_slice());
/// reader.read_header().await?;
/// let mut rec = Record::default();
/// assert!(reader.read_record(&mut rec).await?);
/// assert_eq!(rec.as_ref().name(), Some(&b"read1"[..]));
/// # Ok(())
/// # }
/// ```
#[derive(Debug)]
pub struct Writer<W> {
    inner: W,
}

/// Builder for an asynchronous BAM [`Writer`] with a compression level.
///
/// ```
/// # #[tokio::main(flavor = "current_thread")]
/// # async fn main() -> std::io::Result<()> {
/// use okazaki_bam::r#async::WriterBuilder;
/// use okazaki_bgzf::CompressionLevel;
/// use okazaki_sam::Header;
///
/// let mut writer = WriterBuilder::new()
///     .set_compression_level(CompressionLevel::FAST)
///     .build_from_writer(Vec::new());
/// writer.write_header(&Header::new()).await?;
/// let bam = writer.finish().await?;
/// assert!(okazaki_bgzf::is_bgzf(&bam));
/// # Ok(())
/// # }
/// ```
#[derive(Clone, Debug, Default)]
pub struct WriterBuilder {
    compression_level: CompressionLevel,
}

impl WriterBuilder {
    /// Creates a builder with the default compression level (6).
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the BGZF compression level (default [`CompressionLevel::DEFAULT`]).
    #[must_use]
    pub fn set_compression_level(mut self, level: CompressionLevel) -> Self {
        self.compression_level = level;
        self
    }

    /// Builds a writer that writes BGZF-compressed BAM to `writer`.
    #[must_use]
    pub fn build_from_writer<W: AsyncWrite + Unpin>(self, writer: W) -> Writer<BgzfWriter<W>> {
        Writer::from_uncompressed(BgzfWriter::with_level(writer, self.compression_level))
    }
}

impl<W: AsyncWrite + Unpin> Writer<BgzfWriter<W>> {
    /// Creates a writer that compresses BGZF at the default level (6) into `inner`; see
    /// [`WriterBuilder`] for another level.
    pub fn new(inner: W) -> Self {
        Self::from_uncompressed(BgzfWriter::new(inner))
    }

    /// Writes the BGZF end-of-file marker, flushes, and returns the inner writer.
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or from the inner writer.
    pub async fn finish(self) -> io::Result<W> {
        self.inner.finish().await
    }
}

impl<W: AsyncWrite + Unpin> Writer<W> {
    /// Creates a writer that writes uncompressed BAM bytes to `inner`.
    ///
    /// To compress with another BGZF writer, pass it here and finish it after
    /// [`Writer::into_inner`].
    pub fn from_uncompressed(inner: W) -> Self {
        Self { inner }
    }

    /// Writes the BAM magic, the SAM header text, and the reference dictionary.
    ///
    /// # Errors
    ///
    /// Returns the errors of the blocking [`crate::write_header`], and any error from the inner
    /// writer.
    pub async fn write_header(&mut self, header: &Header) -> io::Result<()> {
        let mut bytes = Vec::new();
        crate::writer::write_header(&mut bytes, header)?;
        self.inner.write_all(&bytes).await
    }

    /// Writes one record.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`Writer::write_raw_record`].
    pub async fn write_record(&mut self, record: RecordRef<'_>) -> io::Result<()> {
        self.write_raw_record(record.as_bytes()).await
    }

    /// Writes one raw BAM record, without its `block_size` prefix, which is added here. `raw` is
    /// not validated.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `raw` is longer than `u32::MAX` bytes, and any
    /// error from the inner writer.
    pub async fn write_raw_record(&mut self, raw: &[u8]) -> io::Result<()> {
        let block_size =
            u32::try_from(raw.len()).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        self.inner.write_all(&block_size.to_le_bytes()).await?;
        self.inner.write_all(raw).await
    }

    /// Writes already-framed records (`[block_size | record]*`), for example from
    /// [`RecordEditor::write_framed_into`](crate::RecordEditor::write_framed_into). The bytes are
    /// not validated.
    ///
    /// # Errors
    ///
    /// Returns any error from the inner writer.
    pub async fn write_framed_bytes(&mut self, framed: &[u8]) -> io::Result<()> {
        self.inner.write_all(framed).await
    }

    /// Returns a reference to the inner writer.
    pub fn get_ref(&self) -> &W {
        &self.inner
    }

    /// Returns a mutable reference to the inner writer.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.inner
    }

    /// Returns the inner writer.
    pub fn into_inner(self) -> W {
        self.inner
    }
}

/// An asynchronous BAM reader for region queries through a `.bai` index or, with
/// `I = `[`crate::csi::Index`], a `.csi` index. The asynchronous counterpart of
/// [`crate::IndexedReader`].
///
/// Call [`read_header`](Self::read_header) once before querying: regions are resolved against
/// its reference names.
///
/// # Example
///
/// [`IndexedReader::from_path`] opens a file with its `.bai` index on disk; here the index built
/// while writing is used directly.
///
/// ```
/// # #[tokio::main(flavor = "current_thread")]
/// # async fn main() -> std::io::Result<()> {
/// use std::io::Cursor;
///
/// use okazaki_bam::r#async::IndexedReader;
/// use okazaki_bam::{IndexFormat, RecordBuilder, Region, WriterBuilder};
/// use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
///
/// let mut header = Header::new();
/// header.add_reference("chr1", 100_000)?;
/// let mut writer = WriterBuilder::new()
///     .set_index_format(IndexFormat::Bai)
///     .build_from_writer(Vec::new())?;
/// writer.write_header(&header)?;
/// for start in [100, 15_000, 30_000] {
///     let record = RecordBuilder::new()
///         .set_name(format!("read{start}"))
///         .set_flags(Flags::empty())
///         .set_reference_id(Some(0))
///         .set_alignment_start(Some(start))
///         .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
///         .set_sequence("ACGT")
///         .build()?;
///     writer.write_record(record.as_ref())?;
/// }
/// let (bam, index) = writer.finish_with_index()?;
///
/// let mut reader = IndexedReader::new(Cursor::new(bam), index);
/// reader.read_header().await?;
/// let region: Region = "chr1:10,001-20,000".parse()?;
/// let mut query = reader.query(&region)?;
/// let mut names = Vec::new();
/// while let Some(record) = query.next().await {
///     names.push(record?.as_ref().name().unwrap().to_vec());
/// }
/// assert_eq!(names, [b"read15000".to_vec()]);
/// # Ok(())
/// # }
/// ```
#[derive(Debug)]
pub struct IndexedReader<R, I = crate::bai::Index> {
    reader: BgzfReader<R>,
    index: I,
    reference_ids: Option<ReferenceIds>,
    eof: EofBlockCheck,
}

impl IndexedReader<tokio::fs::File> {
    /// Opens a BAM file and its `.bai` index at `<path>.bai`.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`IndexedReader::from_paths`].
    pub async fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        Self::from_paths(path, with_appended_extension(path, ".bai")).await
    }

    /// Opens a BAM file and the `.bai` index at `bai_path`, and checks the end of the BAM file
    /// for the BGZF end-of-file marker block, as [`crate::IndexedReader::from_paths`] does.
    ///
    /// # Errors
    ///
    /// Returns an error if either file cannot be opened or the index cannot be parsed.
    pub async fn from_paths(
        path: impl AsRef<Path>,
        bai_path: impl AsRef<Path>,
    ) -> io::Result<Self> {
        let index_bytes = tokio::fs::read(bai_path).await?;
        let index = crate::bai::Index::read(index_bytes.as_slice())?;
        let file = tokio::fs::File::open(path).await?;
        let mut reader = Self::new(file, index);
        reader.eof.check_async(reader.reader.get_mut()).await?;
        Ok(reader)
    }
}

impl IndexedReader<tokio::fs::File, crate::csi::Index> {
    /// Opens a BAM file and its `.csi` index at `<path>.csi`.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`IndexedReader::from_paths_csi`].
    pub async fn from_path_csi(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        Self::from_paths_csi(path, with_appended_extension(path, ".csi")).await
    }

    /// Opens a BAM file and the `.csi` index at `csi_path`, and checks the end of the BAM file
    /// for the BGZF end-of-file marker block, as [`crate::IndexedReader::from_paths_csi`] does.
    ///
    /// # Errors
    ///
    /// Returns an error if either file cannot be opened or the index cannot be parsed.
    pub async fn from_paths_csi(
        path: impl AsRef<Path>,
        csi_path: impl AsRef<Path>,
    ) -> io::Result<Self> {
        let index_bytes = tokio::fs::read(csi_path).await?;
        let index = crate::csi::Index::read(index_bytes.as_slice())?;
        let file = tokio::fs::File::open(path).await?;
        let mut reader = Self::new(file, index);
        reader.eof.check_async(reader.reader.get_mut()).await?;
        Ok(reader)
    }
}

impl<R, I> IndexedReader<R, I> {
    /// Creates an indexed reader over BGZF-compressed BAM input `inner` and a parsed index.
    ///
    /// The index is not checked against the file. The end of the file is checked for the BGZF
    /// end-of-file marker block when the header is read.
    pub fn new(inner: R, index: I) -> Self {
        Self {
            reader: BgzfReader::new(inner),
            index,
            reference_ids: None,
            eof: EofBlockCheck::default(),
        }
    }

    /// Returns `true` if the end of the file has been checked and the file does not end with the
    /// BGZF end-of-file marker block, as [`crate::IndexedReader::eof_block_missing`] does.
    pub fn eof_block_missing(&self) -> bool {
        self.eof.missing()
    }

    /// Sets whether the file must end with the BGZF end-of-file marker block (default `false`).
    ///
    /// With `true`, [`read_header`](Self::read_header) and the queries return
    /// [`io::ErrorKind::UnexpectedEof`] for a file without the marker, and so does sequential
    /// reading at the end of such a file.
    pub fn set_require_eof_block(&mut self, require: bool) {
        self.eof.set_require(require);
        self.reader.set_require_eof_block(require);
    }

    /// Returns a shared reference to the underlying BGZF reader.
    pub fn get_ref(&self) -> &BgzfReader<R> {
        &self.reader
    }

    /// Returns a mutable reference to the underlying BGZF reader.
    pub fn get_mut(&mut self) -> &mut BgzfReader<R> {
        &mut self.reader
    }

    /// Consumes the indexed reader and returns the underlying BGZF reader.
    pub fn into_inner(self) -> BgzfReader<R> {
        self.reader
    }

    /// Returns the index used for queries.
    pub fn index(&self) -> &I {
        &self.index
    }
}

impl<R, I> IndexedReader<R, I>
where
    R: AsyncRead + AsyncSeek + Unpin,
    I: BinningIndex,
{
    /// Seeks to the start of the file, reads the BAM header, and keeps its reference names for
    /// [`query`](Self::query). The reader is then positioned at the first record.
    ///
    /// # Errors
    ///
    /// Returns an error if seeking fails, [`io::ErrorKind::UnexpectedEof`] for a file without the
    /// BGZF end-of-file marker block in strict mode
    /// ([`set_require_eof_block`](Self::set_require_eof_block)), and the errors of
    /// [`Reader::read_header`].
    pub async fn read_header(&mut self) -> io::Result<Header> {
        self.eof.check_async(self.reader.get_mut()).await?;
        self.reader
            .seek_to_virtual_position(VirtualPosition::MIN)
            .await?;
        let header = Reader::from_decompressed(&mut self.reader)
            .read_header()
            .await?;
        self.reference_ids = Some(ReferenceIds::new(&header));
        Ok(header)
    }

    /// Reads the next record from the current position into `dst`; see
    /// [`Reader::read_record`].
    ///
    /// # Errors
    ///
    /// As for [`Reader::read_record`].
    pub async fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        Reader::from_decompressed(&mut self.reader)
            .read_record(dst)
            .await
    }

    /// Queries the records overlapping `region`, with the same overlap rule as
    /// [`crate::IndexedReader::query`]. Records come in file order from [`Query::next`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`read_header`](Self::read_header) has not
    /// been called or the region names a sequence missing from the header, and
    /// [`io::ErrorKind::UnexpectedEof`] as for [`read_header`](Self::read_header).
    pub fn query(&mut self, region: &Region) -> io::Result<Query<'_, R>> {
        let (reference_id, start, end) = resolve_region(self.reference_ids.as_ref(), region)?;
        self.eof.enforce()?;
        let chunks = self.index.query_chunks(reference_id, start, end);
        Ok(Query {
            reader: &mut self.reader,
            target: Some((reference_id, start, end)),
            chunks,
            chunk_idx: 0,
            need_seek: true,
        })
    }

    /// Queries the unplaced unmapped records, as [`crate::IndexedReader::query_unmapped`] does.
    ///
    /// # Errors
    ///
    /// Returns an error if reading the header to find the first record fails, and
    /// [`io::ErrorKind::UnexpectedEof`] as for [`read_header`](Self::read_header).
    pub async fn query_unmapped(&mut self) -> io::Result<Query<'_, R>> {
        self.eof.check_async(self.reader.get_mut()).await?;
        let start = match self.index.last_placed_record_end() {
            Some(position) => position,
            None => {
                self.read_header().await?;
                self.reader.virtual_position()
            },
        };
        Ok(Query {
            reader: &mut self.reader,
            target: None,
            chunks: vec![Chunk::new(start, VirtualPosition::MAX)],
            chunk_idx: 0,
            need_seek: true,
        })
    }
}

/// Records of one query; returned by [`IndexedReader::query`] and
/// [`IndexedReader::query_unmapped`].
#[derive(Debug)]
pub struct Query<'a, R> {
    reader: &'a mut BgzfReader<R>,
    /// Reference ID and 0-based half-open bounds of a region query; `None` for the unplaced
    /// unmapped records.
    target: Option<(usize, u64, u64)>,
    chunks: Vec<Chunk>,
    chunk_idx: usize,
    need_seek: bool,
}

impl<R: AsyncRead + AsyncSeek + Unpin> Query<'_, R> {
    /// Returns the next record of the query, `None` when the query is exhausted, or an error,
    /// after which the query ends.
    pub async fn next(&mut self) -> Option<io::Result<Record>> {
        match self.advance().await {
            Ok(Some(rec)) => Some(Ok(rec)),
            Ok(None) => {
                self.chunk_idx = self.chunks.len();
                None
            },
            Err(e) => {
                self.chunk_idx = self.chunks.len();
                Some(Err(e))
            },
        }
    }

    async fn advance(&mut self) -> io::Result<Option<Record>> {
        loop {
            let Some(&chunk) = self.chunks.get(self.chunk_idx) else {
                return Ok(None);
            };
            if self.need_seek {
                self.reader.seek_to_virtual_position(chunk.start).await?;
                self.need_seek = false;
            }
            if self.reader.virtual_position() >= chunk.end {
                self.chunk_idx += 1;
                self.need_seek = true;
                continue;
            }
            if self.target.is_none() && self.reader.fill_buf().await?.is_empty() {
                return Ok(None);
            }
            let mut len_buf = [0u8; 4];
            if let Err(e) = self.reader.read_exact(&mut len_buf).await {
                if e.kind() == io::ErrorKind::UnexpectedEof {
                    // The position lies before `chunk.end`, so the index promises a record.
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "BAM stream ended inside an indexed chunk",
                    ));
                }
                return Err(e);
            }
            let block_size = u32::from_le_bytes(len_buf) as usize;
            let mut buf = Vec::new();
            append_exact(&mut self.reader, &mut buf, block_size).await?;
            let rec = Record::from_bytes(buf)?;
            let r = rec.as_ref();
            let Some((reference_id, start, end)) = self.target else {
                if r.reference_id().is_none() {
                    return Ok(Some(rec));
                }
                continue;
            };
            if r.reference_id() != Some(reference_id)
                || r.zero_based_start().is_some_and(|p| u64::from(p) >= end)
            {
                // Sorted input: this chunk holds nothing more of the region.
                self.chunk_idx += 1;
                self.need_seek = true;
                continue;
            }
            if record_overlaps(r, reference_id, start, end)? {
                return Ok(Some(rec));
            }
        }
    }
}
