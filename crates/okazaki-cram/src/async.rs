//! Asynchronous CRAM 3.0 and 3.1 reading on Tokio (feature `async`).
//!
//! [`Reader`] reads the CRAM file definition and SAM header asynchronously, then reads data
//! containers asynchronously and decodes their slices into [`Record`]s with the same reference
//! reconstruction, mate linking, and `MD`/`NM` generation as the blocking [`crate::Reader`].
//!
//! # Blocking work
//!
//! Only reading container bytes is asynchronous. Decoding a container, and fetching its
//! reference bases from the reference source, run synchronously inside
//! [`Reader::read_record`] on the task that awaits it. Decoding is CPU-bound work over every
//! record of the container, and a reference source that reads from disk (such as an indexed
//! FASTA or a `REF_CACHE` directory) blocks on file I/O; a `REF_CACHE` source reads a whole
//! contig on first use. Run the reader on a blocking thread (`tokio::task::spawn_blocking` or a
//! dedicated runtime) when other tasks on the same worker thread must stay responsive.
//!
//! # Example
//!
//! ```
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_cram::r#async::Reader;
//! use okazaki_cram::{Record, Writer};
//! use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
//!
//! let mut header = Header::new();
//! header.add_reference("chr1", 1_000)?;
//! let record = Record {
//!     name: b"r1".to_vec(),
//!     flags: Flags::empty(),
//!     reference_id: Some(0),
//!     alignment_start: Some(10),
//!     mapping_quality: Some(60),
//!     cigar: vec![CigarOp::new(CigarKind::Match, 4)],
//!     sequence: b"ACGT".to_vec(),
//!     quality_scores: vec![30; 4],
//!     ..Record::default()
//! };
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_header(&header)?;
//! writer.write_record(&record)?;
//! let cram = writer.finish()?;
//!
//! let mut reader = Reader::new(cram.as_slice());
//! let read_header = reader.read_header().await?;
//! assert_eq!(read_header.references()[0].name, b"chr1");
//!
//! let mut decoded = Record::default();
//! assert!(reader.read_record(&mut decoded).await?);
//! assert_eq!(decoded, record);
//! assert!(!reader.read_record(&mut decoded).await?);
//! # Ok(())
//! # }
//! ```

use std::collections::VecDeque;
use std::path::Path;
use std::sync::Arc;
use std::{fmt, io};

use okazaki_sam::Header;
use tokio::fs::File;
use tokio::io::{AsyncRead, AsyncReadExt, BufReader};

use crate::container::{ContainerHeader, FileDefinition, read_header_text};
use crate::num::{MAX_PREALLOC_BYTES, crc32, eof, invalid_data, read_itf8, read_ltf8};
use crate::reader::{Container, header_not_read};
use crate::record::Record;
use crate::reference::{ReferenceSource, SyncReferenceSource};
use crate::slice::{ReferenceAccess, SliceContext};

const IO_BUF_BYTES: usize = 1 << 20;

/// Asynchronous CRAM 3.0 and 3.1 reader.
///
/// Call [`read_header`](Self::read_header) once before reading records. Containers are read
/// asynchronously from `R`, decoded using the configured reference source (if any), and yielded
/// record by record through [`read_record`](Self::read_record) or [`records`](Self::records).
/// Decoding and reference fetches block the calling task; see the
/// [module documentation](self#blocking-work).
pub struct Reader<R> {
    inner: R,
    file_definition: Option<FileDefinition>,
    header: Option<Header>,
    reference: Option<Box<dyn ReferenceSource>>,
    name_prefix: Vec<u8>,
    generate_md_nm: bool,
    pending: VecDeque<Record>,
    done: bool,
}

impl<R> fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader")
            .field("file_definition", &self.file_definition)
            .field("has_reference", &self.reference.is_some())
            .field("generate_md_nm", &self.generate_md_nm)
            .field("buffered_records", &self.pending.len())
            .finish_non_exhaustive()
    }
}

impl Reader<BufReader<File>> {
    /// Opens a CRAM file at `path` without a reference source, buffered with a 1 MiB Tokio
    /// [`BufReader`].
    ///
    /// Records stored without a read name are prefixed with the file name; see
    /// [`set_name_prefix`](Self::set_name_prefix).
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file.
    pub async fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let file = BufReader::with_capacity(IO_BUF_BYTES, File::open(path).await?);
        let mut reader = Self::new(file);
        if let Some(name) = path.file_name() {
            reader.set_name_prefix(name.to_string_lossy().as_bytes().to_vec());
        }
        Ok(reader)
    }

    /// Opens a CRAM file at `path` with the given reference source, buffered with a 1 MiB Tokio
    /// [`BufReader`].
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file.
    pub async fn from_path_with_reference(
        path: impl AsRef<Path>,
        reference: impl ReferenceSource + 'static,
    ) -> io::Result<Self> {
        let mut reader = Self::from_path(path).await?;
        reader.set_reference(reference);
        Ok(reader)
    }
}

impl<R> Reader<R> {
    /// Creates an asynchronous CRAM reader over `inner` without a reference source.
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            file_definition: None,
            header: None,
            reference: None,
            name_prefix: b"cram".to_vec(),
            generate_md_nm: true,
            pending: VecDeque::new(),
            done: false,
        }
    }

    /// Creates an asynchronous CRAM reader over `inner` with the given reference source.
    pub fn with_reference(inner: R, reference: impl ReferenceSource + 'static) -> Self {
        let mut reader = Self::new(inner);
        reader.set_reference(reference);
        reader
    }

    /// Returns the file definition, or `None` before [`read_header`](Self::read_header).
    pub fn file_definition(&self) -> Option<FileDefinition> {
        self.file_definition
    }

    /// Returns the SAM header, or `None` before [`read_header`](Self::read_header).
    pub fn header(&self) -> Option<&Header> {
        self.header.as_ref()
    }

    /// Sets the source of reference bases; see [`crate::Reader::set_reference`].
    pub fn set_reference(&mut self, source: impl ReferenceSource + 'static) {
        self.reference = Some(Box::new(source));
    }

    /// Sets a thread-safe shared reference source; see [`crate::Reader::set_shared_reference`].
    pub fn set_shared_reference(&mut self, source: Arc<dyn SyncReferenceSource>) {
        self.reference = Some(Box::new(source));
    }

    /// Sets the prefix of generated read names; see [`crate::Reader::set_name_prefix`].
    pub fn set_name_prefix(&mut self, prefix: impl Into<Vec<u8>>) {
        self.name_prefix = prefix.into();
    }

    /// Sets whether `MD` and `NM` fields are computed for mapped reads that do not store them
    /// (default `true`); see [`crate::Reader::set_generate_md_nm`].
    pub fn set_generate_md_nm(&mut self, generate: bool) {
        self.generate_md_nm = generate;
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

impl<R: AsyncRead + Unpin> Reader<R> {
    /// Reads the CRAM file definition and the SAM header from the header container.
    ///
    /// Call this once before reading records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for a missing magic number, malformed header
    /// container or SAM header, [`io::ErrorKind::Unsupported`] for CRAM versions other than 3.x,
    /// [`io::ErrorKind::UnexpectedEof`] for truncated input, and any read error.
    pub async fn read_header(&mut self) -> io::Result<Header> {
        let mut def_buf = [0u8; 26];
        self.inner.read_exact(&mut def_buf).await?;
        let file_definition = FileDefinition::from_bytes(def_buf)?;
        let container_header = read_container_header_async(&mut self.inner)
            .await?
            .ok_or_else(|| eof("the CRAM header container"))?;
        let payload = read_payload_async(&mut self.inner, container_header.length).await?;
        let text = read_header_text(&payload)?;
        let header = Header::parse_sam_text(&text)?;
        self.file_definition = Some(file_definition);
        self.header = Some(header.clone());
        Ok(header)
    }

    /// Reads the next CRAM record into `record`. Returns `Ok(false)` at the end of the stream.
    ///
    /// Empty containers and the end-of-file container are skipped automatically.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`read_header`](Self::read_header) has not been
    /// called, [`io::ErrorKind::InvalidData`] for corrupt data or a reference MD5 mismatch,
    /// [`io::ErrorKind::NotFound`] if a needed reference sequence is unavailable,
    /// [`io::ErrorKind::Unsupported`] for unsupported codecs or encodings, and any read error.
    pub async fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        if self.header.is_none() {
            return Err(header_not_read());
        }
        while self.pending.is_empty() {
            if self.done {
                return Ok(false);
            }
            let Some(container) = read_container_async(&mut self.inner).await? else {
                self.done = true;
                return Ok(false);
            };
            let mut records = Vec::with_capacity(container.header.record_count.min(1 << 16));
            self.decode_container(&container, &mut records)?;
            self.pending.extend(records);
        }
        *record = self
            .pending
            .pop_front()
            .expect("pending records are not empty");
        Ok(true)
    }

    /// Returns an asynchronous cursor over the remaining CRAM records.
    pub fn records(&mut self) -> Records<'_, R> {
        Records { reader: self }
    }

    fn decode_container(&mut self, container: &Container, out: &mut Vec<Record>) -> io::Result<()> {
        let compression = container.compression_header()?;
        let header = self.header.as_ref().ok_or_else(header_not_read)?;
        let mut ctx = SliceContext {
            header,
            compression: &compression,
            reference: self.reference.as_deref_mut().map(ReferenceAccess::Mutable),
            name_prefix: &self.name_prefix,
            generate_md_nm: self.generate_md_nm,
        };
        for slice in container.slices()? {
            slice.decode(&mut ctx, out)?;
        }
        Ok(())
    }
}

/// Asynchronous cursor over the records of a [`Reader`], returned by [`Reader::records`].
#[derive(Debug)]
pub struct Records<'a, R> {
    reader: &'a mut Reader<R>,
}

impl<R: AsyncRead + Unpin> Records<'_, R> {
    /// Reads and returns the next CRAM record, `None` at end of stream, or an error after which
    /// subsequent calls return `None`.
    pub async fn next(&mut self) -> Option<io::Result<Record>> {
        let mut record = Record::default();
        match self.reader.read_record(&mut record).await {
            Ok(true) => Some(Ok(record)),
            Ok(false) => None,
            Err(e) => {
                self.reader.done = true;
                self.reader.pending.clear();
                Some(Err(e))
            },
        }
    }
}

struct AsyncCrcBuf<'a, R> {
    inner: &'a mut R,
    raw: Vec<u8>,
}

impl<'a, R: AsyncRead + Unpin> AsyncCrcBuf<'a, R> {
    fn new(inner: &'a mut R, prefix: &[u8]) -> Self {
        let mut raw = Vec::with_capacity(64);
        raw.extend_from_slice(prefix);
        Self { inner, raw }
    }

    async fn read_u8(&mut self) -> io::Result<u8> {
        let mut b = [0u8; 1];
        self.inner.read_exact(&mut b).await?;
        self.raw.push(b[0]);
        Ok(b[0])
    }

    async fn read_itf8(&mut self) -> io::Result<i32> {
        let b0 = self.read_u8().await?;
        let extra = (b0.leading_ones() as usize).min(4);
        let mut buf = [0u8; 5];
        buf[0] = b0;
        if extra > 0 {
            self.inner.read_exact(&mut buf[1..=extra]).await?;
            self.raw.extend_from_slice(&buf[1..=extra]);
        }
        read_itf8(&mut &buf[..=extra])
    }

    async fn read_ltf8(&mut self) -> io::Result<i64> {
        let b0 = self.read_u8().await?;
        let extra = b0.leading_ones() as usize;
        let mut buf = [0u8; 9];
        buf[0] = b0;
        if extra > 0 {
            self.inner.read_exact(&mut buf[1..=extra]).await?;
            self.raw.extend_from_slice(&buf[1..=extra]);
        }
        read_ltf8(&mut &buf[..=extra])
    }

    fn sum(&self) -> u32 {
        crc32(&self.raw)
    }
}

fn non_negative(n: i32, what: &str) -> io::Result<usize> {
    usize::try_from(n).map_err(|_| invalid_data(format!("negative container {what}: {n}")))
}

async fn read_container_header_async<R: AsyncRead + Unpin>(
    reader: &mut R,
) -> io::Result<Option<ContainerHeader>> {
    let mut first = [0u8; 4];
    let mut filled = 0;
    while filled < 4 {
        match reader.read(&mut first[filled..]).await {
            Ok(0) if filled == 0 => return Ok(None),
            Ok(0) => return Err(eof("a container header")),
            Ok(n) => filled += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }

    let length = i32::from_le_bytes(first);
    let length = usize::try_from(length)
        .map_err(|_| invalid_data(format!("negative container length {length}")))?;

    let mut r = AsyncCrcBuf::new(reader, &first);
    let reference_id = r.read_itf8().await?;
    let alignment_start = r.read_itf8().await?;
    let alignment_span = r.read_itf8().await?;
    let record_count = non_negative(r.read_itf8().await?, "record count")?;
    let record_counter = r.read_ltf8().await?;
    let base_count = r.read_ltf8().await?;
    let block_count = non_negative(r.read_itf8().await?, "block count")?;
    let landmark_count = non_negative(r.read_itf8().await?, "landmark count")?;
    let mut landmarks = Vec::with_capacity(landmark_count.min(1024));
    for _ in 0..landmark_count {
        landmarks.push(non_negative(r.read_itf8().await?, "landmark")?);
    }
    let actual = r.sum();

    let mut stored = [0u8; 4];
    reader.read_exact(&mut stored).await?;
    let expected = u32::from_le_bytes(stored);
    if actual != expected {
        return Err(invalid_data(format!(
            "container header CRC32 mismatch: stored {expected:08x}, computed {actual:08x}"
        )));
    }

    Ok(Some(ContainerHeader {
        length,
        reference_id,
        alignment_start,
        alignment_span,
        record_count,
        record_counter,
        base_count,
        block_count,
        landmarks,
    }))
}

async fn read_payload_async<R: AsyncRead + Unpin>(
    reader: &mut R,
    len: usize,
) -> io::Result<Vec<u8>> {
    let mut payload = Vec::with_capacity(len.min(MAX_PREALLOC_BYTES));
    let n = reader.take(len as u64).read_to_end(&mut payload).await?;
    if n != len {
        return Err(eof("a container payload"));
    }
    Ok(payload)
}

async fn read_container_async<R: AsyncRead + Unpin>(
    reader: &mut R,
) -> io::Result<Option<Container>> {
    while let Some(header) = read_container_header_async(reader).await? {
        let payload = read_payload_async(reader, header.length).await?;
        let container = Container::from_parts(header, payload);
        if container.has_records() {
            return Ok(Some(container));
        }
    }
    Ok(None)
}
