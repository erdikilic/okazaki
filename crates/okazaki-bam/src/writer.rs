//! BAM v1 writers over uncompressed byte sinks, with constructors for BGZF-compressed output
//! and a [`WriterBuilder`] for the compression level, worker threads and index building.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use okazaki_bgzf::{
    AnyWriter, MultithreadedWriter as BgzfMtWriter, VirtualPosition, Writer as BgzfWriter,
};
use okazaki_csi::{BinningIndex, Chunk, Indexer};
use okazaki_sam::Header;

use crate::index::RecordPlacer;
use crate::record::RecordRef;
use crate::{bai, csi};

mod builder;

pub use builder::WriterBuilder;

const BAM_MAGIC: &[u8; 4] = b"BAM\x01";
const FILE_BUF_CAPACITY: usize = 1 << 20;

/// Writes a BAM v1 binary header (`BAM\x01`, SAM header text, and reference dictionary).
///
/// The text section is [`Header::to_sam_text`]; the binary reference dictionary lists
/// [`Header::references`] in order.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if the header text, the reference count, or a
/// reference name length does not fit in `u32`, or if a reference length is outside
/// `1..=2147483647` (SAMv1 `@SQ LN`), and any error reported by `writer`.
pub fn write_header<W: Write>(writer: &mut W, header: &Header) -> io::Result<()> {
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
    writer.write_all(BAM_MAGIC)?;

    let text = header.to_sam_text();
    let l_text =
        u32::try_from(text.len()).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    writer.write_all(&l_text.to_le_bytes())?;
    writer.write_all(&text)?;

    let refs = header.references();
    let n_ref =
        u32::try_from(refs.len()).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    writer.write_all(&n_ref.to_le_bytes())?;
    for r in refs {
        let l_name = u32::try_from(r.name.len() + 1)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        writer.write_all(&l_name.to_le_bytes())?;
        writer.write_all(&r.name)?;
        writer.write_all(&[0])?;
        writer.write_all(&r.length.to_le_bytes())?;
    }
    Ok(())
}

/// Format of the index a [`Writer`] builds while writing; see
/// [`WriterBuilder::set_index_format`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum IndexFormat {
    /// A BAI index; references longer than `2^29` bases need CSI.
    Bai,
    /// A CSI index with `min_shift` 14 and the depth htslib chooses for the header (see
    /// [`csi::build_from_bgzf`]).
    Csi,
}

/// A BAI or CSI index, as built by [`Writer::finish_with_index`].
///
/// Implements [`BinningIndex`], so an [`IndexedReader`](crate::IndexedReader) can use either
/// format through it.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Index {
    /// A BAI index.
    Bai(bai::Index),
    /// A CSI index.
    Csi(csi::Index),
}

impl Index {
    /// Writes the index in its format: `.bai` (see [`bai::Index::write`]) or `.csi` (see
    /// [`csi::Index::write`]).
    ///
    /// # Errors
    ///
    /// As for the `write` method of the index.
    pub fn write<W: Write>(&self, writer: W) -> io::Result<()> {
        match self {
            Self::Bai(index) => index.write(writer),
            Self::Csi(index) => index.write(writer),
        }
    }

    /// Writes the index to a file at `path`; see [`Index::write`].
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be created, and the errors of [`Index::write`].
    pub fn write_to_path(&self, path: impl AsRef<Path>) -> io::Result<()> {
        match self {
            Self::Bai(index) => index.write_to_path(path),
            Self::Csi(index) => index.write_to_path(path),
        }
    }
}

impl BinningIndex for Index {
    fn query_chunks(&self, reference_id: usize, start: u64, end: u64) -> Vec<Chunk> {
        match self {
            Self::Bai(index) => index.query_chunks(reference_id, start, end),
            Self::Csi(index) => index.query_chunks(reference_id, start, end),
        }
    }

    fn last_placed_record_end(&self) -> Option<VirtualPosition> {
        match self {
            Self::Bai(index) => index.last_placed_record_end(),
            Self::Csi(index) => index.last_placed_record_end(),
        }
    }

    fn unplaced_unmapped_count(&self) -> Option<u64> {
        match self {
            Self::Bai(index) => index.unplaced_unmapped_count,
            Self::Csi(index) => index.unplaced_unmapped_count,
        }
    }
}

/// The index being built while records are written.
#[derive(Debug)]
enum IndexBuilder {
    Bai(bai::Builder),
    Csi(Indexer),
}

/// Index state of a [`Writer`] built with [`WriterBuilder::set_index_format`].
#[derive(Debug)]
struct Indexing<W> {
    format: IndexFormat,
    /// Returns the virtual position of the next byte written to the BGZF writer.
    position: fn(&W) -> VirtualPosition,
    /// Created by [`Writer::write_header`], which knows the references.
    state: Option<(RecordPlacer, IndexBuilder)>,
    /// Set when a record was written without being indexed; the index is then unusable.
    incomplete: bool,
}

impl<W> Indexing<W> {
    fn start(&mut self, header: &Header) -> io::Result<()> {
        let n_ref = header.references().len();
        let builder = match self.format {
            IndexFormat::Bai => IndexBuilder::Bai(bai::Builder::new(n_ref)),
            IndexFormat::Csi => IndexBuilder::Csi(Indexer::new(
                csi::DEFAULT_MIN_SHIFT,
                csi::default_depth(header),
            )?),
        };
        let kind = match self.format {
            IndexFormat::Bai => "BAI",
            IndexFormat::Csi => "CSI",
        };
        self.state = Some((RecordPlacer::new(n_ref, kind), builder));
        Ok(())
    }

    /// Indexes the record `raw` stored at `start..end`.
    fn add(&mut self, raw: &[u8], start: VirtualPosition, end: VirtualPosition) -> io::Result<()> {
        let Some((placer, builder)) = self.state.as_mut() else {
            self.incomplete = true;
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "a record was written before the BAM header",
            ));
        };
        let result = RecordRef::from_bytes(raw)
            .and_then(|rref| placer.place(rref, start, end))
            .and_then(|placed| match (placed, builder) {
                (None, _) => Ok(()),
                (Some(rec), IndexBuilder::Bai(b)) => b.add(&rec),
                (Some(rec), IndexBuilder::Csi(indexer)) => csi::add_record(indexer, &rec),
            });
        if result.is_err() {
            self.incomplete = true;
        }
        result
    }
}

/// A BAM v1 writer over a byte sink `W` that receives uncompressed BAM bytes (typically a
/// [`okazaki_bgzf::Writer`] or [`okazaki_bgzf::MultithreadedWriter`]).
///
/// The writer performs no buffering, validation or ordering of its own: header and records are
/// written to `W` in the order of the calls. Call `finish` on BGZF-backed writers to write the
/// BGZF end-of-file marker. A writer built with [`WriterBuilder::set_index_format`] builds a BAI
/// or CSI index of a coordinate-sorted file as it writes.
#[derive(Debug)]
pub struct Writer<W> {
    inner: W,
    indexing: Option<Box<Indexing<W>>>,
    /// Whether a record has been written.
    wrote_records: bool,
}

impl<W: Write> Writer<BgzfWriter<W>> {
    /// Creates a writer that compresses BGZF at the default level (6) into `inner`, on the
    /// calling thread; see [`WriterBuilder`] for other settings.
    pub fn new(inner: W) -> Self {
        Self::from_uncompressed(BgzfWriter::new(inner))
    }

    /// Finishes the BGZF stream (final block and EOF marker), flushes the inner writer and
    /// returns it.
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or writing the remaining data.
    pub fn finish(self) -> io::Result<W> {
        self.inner.finish()
    }
}

impl<W: Write> Writer<AnyWriter<W>> {
    /// Finishes the BGZF stream (final block and EOF marker), flushes the inner writer and
    /// returns it; see [`AnyWriter::finish`].
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or writing the remaining data.
    ///
    /// # Panics
    ///
    /// Panics if the writer thread of a multithreaded BGZF writer panicked.
    pub fn finish(self) -> io::Result<W> {
        self.inner.finish()
    }

    /// Finishes the BGZF stream as [`finish`](Self::finish) does and returns the inner writer
    /// with the index built while writing (see [`WriterBuilder::set_index_format`]).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the writer was built without an index format
    /// or the header was not written; [`io::ErrorKind::InvalidData`] if a record could not be
    /// indexed (unsorted records, a malformed record, or a BAI coordinate beyond `2^29`); and
    /// the errors of [`finish`](Self::finish).
    pub fn finish_with_index(self) -> io::Result<(W, Index)> {
        let invalid = |kind, msg: &str| io::Error::new(kind, msg.to_owned());
        let (Some(indexing), AnyWriter::Single(mut bgzf)) = (self.indexing, self.inner) else {
            return Err(invalid(
                io::ErrorKind::InvalidInput,
                "indexing was not enabled (see WriterBuilder::set_index_format)",
            ));
        };
        if indexing.incomplete {
            return Err(invalid(
                io::ErrorKind::InvalidData,
                "some records were written without being indexed",
            ));
        }
        let Some((placer, mut builder)) = indexing.state else {
            return Err(invalid(
                io::ErrorKind::InvalidInput,
                "the BAM header was not written",
            ));
        };
        // Once the last data block is flushed, the end of the last record is the start of the
        // following block. An index built from the finished file records that virtual position,
        // so chunk ends recorded as `tail` are replaced with `flushed`.
        let tail = bgzf.virtual_position();
        bgzf.flush()?;
        let flushed = bgzf.virtual_position();
        match &mut builder {
            IndexBuilder::Bai(b) => b.replace_end(tail, flushed),
            IndexBuilder::Csi(indexer) => indexer.replace_end(tail, flushed),
        }
        let inner = bgzf.finish()?;
        let unplaced = placer.unplaced_unmapped();
        let index = match builder {
            IndexBuilder::Bai(b) => Index::Bai(b.finish(unplaced)),
            IndexBuilder::Csi(indexer) => {
                let n_ref = placer.reference_count();
                let mut index = indexer.build(n_ref);
                index.unplaced_unmapped_count = Some(unplaced);
                Index::Csi(index)
            },
        };
        Ok((inner, index))
    }
}

impl<W: Write> Writer<W> {
    /// Creates a writer that writes uncompressed BAM bytes to `inner`.
    ///
    /// `inner` is typically a BGZF writer built elsewhere; finish it after
    /// [`Writer::into_inner`]. [`WriterBuilder`] builds writers with a compression level, worker
    /// threads or an index. Call [`write_header`](Self::write_header) before writing records.
    pub fn from_uncompressed(inner: W) -> Self {
        Self {
            inner,
            indexing: None,
            wrote_records: false,
        }
    }

    /// Writes the BAM binary header.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`write_header`](fn@write_header).
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        write_header(&mut self.inner, header)?;
        if let Some(indexing) = self.indexing.as_deref_mut() {
            indexing.start(header)?;
        }
        Ok(())
    }

    /// Writes a [`RecordRef`] as its 4-byte `block_size` followed by its raw bytes, without
    /// re-encoding.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`Writer::write_raw_record`].
    #[inline]
    pub fn write_record(&mut self, record: RecordRef<'_>) -> io::Result<()> {
        self.write_raw_record(record.as_bytes())
    }

    /// Writes one raw BAM record given without its `block_size`, adding the 4-byte prefix.
    ///
    /// `raw` is not validated, unless the writer builds an index
    /// ([`WriterBuilder::set_index_format`]).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `raw` is longer than `u32::MAX` bytes, and any
    /// error reported by the inner writer. When building an index, returns
    /// [`io::ErrorKind::InvalidData`] for a malformed record, a record out of coordinate order or
    /// beyond the coordinate limit of the index, after the record has been written; the index
    /// is then unusable.
    #[inline]
    pub fn write_raw_record(&mut self, raw: &[u8]) -> io::Result<()> {
        let block_size =
            u32::try_from(raw.len()).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        self.wrote_records = true;
        let Some(indexing) = self.indexing.as_deref_mut() else {
            self.inner.write_all(&block_size.to_le_bytes())?;
            return self.inner.write_all(raw);
        };
        let start = (indexing.position)(&self.inner);
        let written = self
            .inner
            .write_all(&block_size.to_le_bytes())
            .and_then(|()| self.inner.write_all(raw));
        if written.is_err() {
            indexing.incomplete = true;
        }
        written?;
        let end = (indexing.position)(&self.inner);
        indexing.add(raw, start, end)
    }

    /// Writes already-framed BAM bytes (`[block_size_le32 | record_body]*`), e.g. produced by
    /// worker threads using [`write_framed_into`].
    ///
    /// The bytes are passed to the inner writer unchanged and are not validated, unless the
    /// writer builds an index ([`WriterBuilder::set_index_format`]); records are then written
    /// and indexed one at a time.
    ///
    /// # Errors
    ///
    /// Returns any error reported by the inner writer. When building an index, returns
    /// [`io::ErrorKind::InvalidInput`] if the bytes end inside a record, and the errors of
    /// [`Writer::write_raw_record`].
    ///
    /// [`write_framed_into`]: crate::RecordEditor::write_framed_into
    #[inline]
    pub fn write_framed_bytes(&mut self, framed: &[u8]) -> io::Result<()> {
        if self.indexing.is_none() {
            if !framed.is_empty() {
                self.wrote_records = true;
            }
            return self.inner.write_all(framed);
        }
        let mut rest = framed;
        while !rest.is_empty() {
            let len = rest
                .get(..4)
                .map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize);
            let Some(record) = len
                .and_then(|len| 4usize.checked_add(len))
                .and_then(|end| rest.get(4..end))
            else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "framed BAM bytes end inside a record",
                ));
            };
            self.write_raw_record(record)?;
            rest = &rest[4 + record.len()..];
        }
        Ok(())
    }

    /// Returns a shared reference to the inner writer.
    pub fn get_ref(&self) -> &W {
        &self.inner
    }

    /// Returns a mutable reference to the inner writer.
    ///
    /// Writing to it directly interleaves with the BAM data written through `self`.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.inner
    }

    /// Consumes the writer and returns the inner writer without finishing it.
    pub fn into_inner(self) -> W {
        self.inner
    }
}

impl Writer<BgzfWriter<BufWriter<File>>> {
    /// Creates (or truncates) a BAM file at `path`, compressed by a single-threaded BGZF writer
    /// at the default level (6) over a 1 MiB [`BufWriter`]; see [`WriterBuilder`] for other
    /// settings.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be created.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let f = BufWriter::with_capacity(FILE_BUF_CAPACITY, File::create(path)?);
        Ok(Self::new(f))
    }
}

impl<W: Write + Send + 'static> Writer<BgzfMtWriter<W>> {
    /// Finishes the multithreaded BGZF stream: waits for pending blocks, writes the EOF marker,
    /// flushes the inner writer and returns it.
    ///
    /// # Errors
    ///
    /// Returns any error from a compression worker or from writing the remaining data.
    ///
    /// # Panics
    ///
    /// Panics if the BGZF writer thread panicked.
    pub fn finish(self) -> io::Result<W> {
        self.inner.finish()
    }
}
