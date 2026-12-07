//! CRAM reader.

use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::Arc;

use okazaki_sam::Header;

use crate::compression_header::CompressionHeader;
use crate::container::{Block, ContainerHeader, ContentType, FileDefinition, read_header_text};
use crate::crai;
use crate::num::{eof, invalid_data};
use crate::record::Record;
use crate::reference::{ReferenceSource, SyncReferenceSource};
use crate::slice::{ReferenceAccess, Slice, SliceContext};

mod builder;

pub use builder::ReaderBuilder;

/// A container read from the stream, with its payload still encoded.
#[derive(Debug, Clone)]
pub(crate) struct Container {
    /// Container header.
    pub(crate) header: ContainerHeader,
    payload: Vec<u8>,
}

impl Container {
    /// Creates a container from a parsed header and its raw payload bytes.
    #[cfg(feature = "async")]
    pub(crate) fn from_parts(header: ContainerHeader, payload: Vec<u8>) -> Self {
        Self { header, payload }
    }

    /// Returns `true` unless this is the end-of-file container or another container without
    /// records.
    pub(crate) fn has_records(&self) -> bool {
        !self.header.is_eof() && self.header.record_count > 0 && !self.header.landmarks.is_empty()
    }

    /// Returns the size in bytes of the payload.
    pub(crate) fn payload_len(&self) -> usize {
        self.payload.len()
    }

    /// Parses the compression header, the first block of the payload.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the first block is not a valid compression
    /// header.
    pub(crate) fn compression_header(&self) -> io::Result<CompressionHeader> {
        let mut src = self.payload.as_slice();
        let block = Block::parse(&mut src)?;
        if block.content_type != ContentType::CompressionHeader {
            return Err(invalid_data(format!(
                "expected a compression header block, found content type {:?}",
                block.content_type
            )));
        }
        CompressionHeader::parse(&block.decode()?)
    }

    /// Parses the slice starting `offset` bytes into the payload.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for an offset outside the payload or a malformed
    /// slice.
    pub(crate) fn slice_at(&self, offset: usize) -> io::Result<Slice<'_>> {
        let mut src = self
            .payload
            .get(offset..)
            .ok_or_else(|| invalid_data("slice offset lies outside the container"))?;
        Slice::parse(&mut src)
    }

    /// Parses all slices, located by the container header's landmarks.
    ///
    /// # Errors
    ///
    /// As for [`Container::slice_at`].
    pub(crate) fn slices(&self) -> io::Result<Vec<Slice<'_>>> {
        self.header
            .landmarks
            .iter()
            .map(|&o| self.slice_at(o))
            .collect()
    }
}

/// Reads records from a CRAM 3.0 or 3.1 stream.
///
/// Call [`read_header`](Reader::read_header) once before reading records. Records are decoded
/// one container at a time; a reference source is needed for slices whose bases are stored
/// relative to an external reference (the usual case), see [`Reader::set_reference`].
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

impl<R> std::fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Reader")
            .field("file_definition", &self.file_definition)
            .field("has_reference", &self.reference.is_some())
            .field("generate_md_nm", &self.generate_md_nm)
            .field("buffered_records", &self.pending.len())
            .finish_non_exhaustive()
    }
}

impl Reader<BufReader<File>> {
    /// Opens a CRAM file without a reference source; see [`ReaderBuilder`] for the settings.
    ///
    /// Records stored without a read name are named after the file; see
    /// [`Reader::set_name_prefix`].
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        ReaderBuilder::new().build_from_path(path)
    }
}

impl<R> Reader<R> {
    /// Creates a CRAM reader over `inner` without a reference source; see [`ReaderBuilder`] for
    /// the settings.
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

    /// Returns the file definition, or `None` before [`read_header`](Reader::read_header).
    pub fn file_definition(&self) -> Option<FileDefinition> {
        self.file_definition
    }

    /// Returns the SAM header, or `None` before [`read_header`](Reader::read_header).
    pub fn header(&self) -> Option<&Header> {
        self.header.as_ref()
    }

    /// Sets the source of reference bases, for example an
    /// [`IndexedReader`](okazaki_fasta::IndexedReader).
    pub fn set_reference(&mut self, source: impl ReferenceSource + 'static) {
        self.reference = Some(Box::new(source));
    }

    /// Sets a thread-safe shared reference source, such as
    /// [`SharedReference`](okazaki_fasta::SharedReference),
    /// [`RefCacheReference`](crate::RefCacheReference) or
    /// [`MemoryReference`](crate::MemoryReference).
    pub fn set_shared_reference(&mut self, source: Arc<dyn SyncReferenceSource>) {
        self.reference = Some(Box::new(source));
    }

    /// Sets the prefix of generated read names.
    ///
    /// Files written without read names (preservation map `RN` false) get names of the form
    /// `<prefix>:<n>`, where `n` is the 1-based number of the record in the file, as in htslib;
    /// mates in the same slice share a name. The prefix is the file name for
    /// [`Reader::from_path`] and `cram` otherwise.
    pub fn set_name_prefix(&mut self, prefix: impl Into<Vec<u8>>) {
        self.name_prefix = prefix.into();
    }

    /// Sets whether `MD` and `NM` fields are computed for mapped reads that do not store them
    /// (default `true`).
    ///
    /// htslib does not store MD and NM in CRAM when they can be recomputed from the reference,
    /// and computes them when decoding; so does this reader. The fields are added to mapped
    /// reads with a sequence in slices with reference bases (an external reference or an
    /// embedded one), unless the read stores them or htslib's `cF` tag marks them as absent.
    /// They follow the stored auxiliary fields and precede an `RG` restored from the read group
    /// data series, and NM takes the smallest unsigned integer type that holds it. As with
    /// htslib, reads that had neither field when the file was written gain both. Pass `false`
    /// to keep the stored fields only, like htslib's `decode_md=0` option.
    pub fn set_generate_md_nm(&mut self, generate: bool) {
        self.generate_md_nm = generate;
    }

    /// Returns the underlying reader.
    pub fn get_ref(&self) -> &R {
        &self.inner
    }
}

impl<R: Read> Reader<R> {
    /// Reads the file definition and the SAM header from the header container.
    ///
    /// Call this once before reading records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for a missing magic number, a malformed header
    /// container or SAM header, [`io::ErrorKind::Unsupported`] for CRAM versions other than 3.x,
    /// and any read error.
    pub fn read_header(&mut self) -> io::Result<Header> {
        let (file_definition, header) = read_file_header(&mut self.inner)?;
        self.file_definition = Some(file_definition);
        self.header = Some(header.clone());
        Ok(header)
    }

    /// Reads the next container that holds records. Containers without records, including the
    /// end-of-file container, are skipped. Returns `None` at the end of the stream.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for a malformed container header and any read
    /// error.
    pub(crate) fn read_container(&mut self) -> io::Result<Option<Container>> {
        read_container_from(&mut self.inner)
    }

    /// Reads the next container, including containers without records.
    pub(crate) fn read_any_container(&mut self) -> io::Result<Option<Container>> {
        read_any_container_from(&mut self.inner)
    }

    /// Decodes the records of one slice of a container and appends them to `out`.
    pub(crate) fn decode_slice(
        &mut self,
        compression: &CompressionHeader,
        slice: &Slice<'_>,
        out: &mut Vec<Record>,
    ) -> io::Result<()> {
        let header = self.header.as_ref().ok_or_else(header_not_read)?;
        let mut ctx = SliceContext {
            header,
            compression,
            reference: self.reference.as_deref_mut().map(ReferenceAccess::Mutable),
            name_prefix: &self.name_prefix,
            generate_md_nm: self.generate_md_nm,
        };
        slice.decode(&mut ctx, out)
    }

    /// Decodes all records of a container and appends them to `out`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for corrupt data or a reference MD5 mismatch,
    /// [`io::ErrorKind::NotFound`] if a needed reference sequence is unavailable, and
    /// [`io::ErrorKind::Unsupported`] for unsupported codecs or encodings.
    pub(crate) fn decode_container(
        &mut self,
        container: &Container,
        out: &mut Vec<Record>,
    ) -> io::Result<()> {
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

    /// Reads the next record into `record`. Returns `false` at the end of the stream.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for a malformed container or corrupt data, or a
    /// reference MD5 mismatch, [`io::ErrorKind::NotFound`] if a needed reference sequence is
    /// unavailable, [`io::ErrorKind::Unsupported`] for unsupported codecs or encodings, and any
    /// read error.
    pub fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        while self.pending.is_empty() {
            if self.done {
                return Ok(false);
            }
            let Some(container) = self.read_container()? else {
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

    /// Returns an iterator over the remaining records.
    pub fn records(&mut self) -> Records<'_, R> {
        Records { reader: self }
    }
}

impl<R: Read + Seek> Reader<R> {
    /// Seeks to the start of the stream and discards buffered records, so that
    /// [`Reader::read_header`] can be called again.
    pub(crate) fn rewind(&mut self) -> io::Result<()> {
        self.inner.seek(SeekFrom::Start(0))?;
        self.pending.clear();
        self.done = false;
        Ok(())
    }

    /// Seeks to the slice an index line points at and appends its decoded records to `out`.
    ///
    /// Buffered records of sequential reading are discarded; sequential reading resumes after
    /// the container read here.
    pub(crate) fn decode_indexed_slice(
        &mut self,
        entry: &crai::Record,
        out: &mut Vec<Record>,
    ) -> io::Result<()> {
        self.pending.clear();
        self.done = false;
        self.inner.seek(SeekFrom::Start(entry.container_offset))?;
        let header =
            ContainerHeader::read(&mut self.inner)?.ok_or_else(|| eof("an indexed container"))?;
        let payload = read_payload(&mut self.inner, header.length)?;
        let container = Container { header, payload };
        let compression = container.compression_header()?;
        let slice = container.slice_at(
            usize::try_from(entry.slice_offset)
                .map_err(|_| invalid_data("slice offset too large"))?,
        )?;
        self.decode_slice(&compression, &slice, out)
    }
}

impl<R> Reader<R> {
    /// Returns the SAM header read by [`Reader::read_header`].
    pub(crate) fn require_header(&self) -> io::Result<&Header> {
        self.header.as_ref().ok_or_else(header_not_read)
    }
}

pub(crate) fn read_file_header<R: Read>(reader: &mut R) -> io::Result<(FileDefinition, Header)> {
    let file_definition = FileDefinition::read(reader)?;
    let container =
        ContainerHeader::read(reader)?.ok_or_else(|| eof("the CRAM header container"))?;
    let payload = read_payload(reader, container.length)?;
    let text = read_header_text(&payload)?;
    let header = Header::parse_sam_text(&text)?;
    Ok((file_definition, header))
}

pub(crate) fn read_any_container_from<R: Read>(reader: &mut R) -> io::Result<Option<Container>> {
    let Some(header) = ContainerHeader::read(reader)? else {
        return Ok(None);
    };
    let payload = read_payload(reader, header.length)?;
    Ok(Some(Container { header, payload }))
}

pub(crate) fn read_container_from<R: Read>(reader: &mut R) -> io::Result<Option<Container>> {
    while let Some(container) = read_any_container_from(reader)? {
        if container.has_records() {
            return Ok(Some(container));
        }
    }
    Ok(None)
}

pub(crate) fn header_not_read() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        "the CRAM header has not been read (call Reader::read_header first)",
    )
}

fn read_payload<R: Read>(reader: &mut R, len: usize) -> io::Result<Vec<u8>> {
    let mut payload = Vec::new();
    let n = reader.take(len as u64).read_to_end(&mut payload)?;
    if n != len {
        return Err(eof("a container payload"));
    }
    Ok(payload)
}

/// Iterator over the records of a [`Reader`].
#[derive(Debug)]
pub struct Records<'a, R> {
    reader: &'a mut Reader<R>,
}

impl<R: Read> Iterator for Records<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        let mut record = Record::default();
        match self.reader.read_record(&mut record) {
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
