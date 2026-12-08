//! VCF text writer, optionally building a tabix (`.tbi`) index while writing BGZF output.

use std::io::{self, Write};

use okazaki_bgzf::{AnyWriter, VirtualPosition};

use crate::header::Header;
use crate::indexing::{ReferenceBuilder, SequenceNames, SortCheck, column, index_interval};
use crate::record::Record;
use crate::tabix::{self, Config};

mod builder;

pub use builder::WriterBuilder;

/// Tabix index state of a [`Writer`] built with [`WriterBuilder::set_index`].
#[derive(Debug)]
struct TabixIndexing<W> {
    /// Returns the virtual position of the next byte written to the BGZF writer.
    position: fn(&W) -> VirtualPosition,
    names: SequenceNames,
    refs: Vec<ReferenceBuilder>,
    sort: SortCheck,
    /// Set when a record fails to write or index, making the built index unusable.
    incomplete: bool,
}

impl<W> TabixIndexing<W> {
    fn new(position: fn(&W) -> VirtualPosition) -> Self {
        Self {
            position,
            names: SequenceNames::default(),
            refs: Vec::new(),
            sort: SortCheck::default(),
            incomplete: false,
        }
    }

    fn add(
        &mut self,
        line: &[u8],
        start: VirtualPosition,
        stop: VirtualPosition,
    ) -> io::Result<()> {
        let result = self.try_add(line, start, stop);
        if result.is_err() {
            self.incomplete = true;
        }
        result
    }

    fn try_add(
        &mut self,
        line: &[u8],
        start: VirtualPosition,
        stop: VirtualPosition,
    ) -> io::Result<()> {
        let name_bytes = column(line, Config::VCF.col_seq).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "VCF record missing CHROM column",
            )
        })?;
        if name_bytes.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "VCF record has empty CHROM name",
            ));
        }
        let name = std::str::from_utf8(name_bytes)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "CHROM is not UTF-8"))?;
        let (beg, end) = index_interval(line, &Config::VCF)
            .map_err(|msg| io::Error::new(io::ErrorKind::InvalidData, msg))?;
        if end > tabix::MAX_POSITION {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "interval ending at {end} exceeds the tabix limit of 2^29; use a CSI index"
                ),
            ));
        }
        let tid = self.names.id(name);
        self.sort.check(tid, beg, |last| match last {
            Some(last) => format!(
                "VCF record at {name}:{} follows {name}:{}",
                beg + 1,
                last + 1
            ),
            None => format!("VCF record at {name}:{}", beg + 1),
        })?;
        if tid == self.refs.len() {
            self.refs.push(ReferenceBuilder::default());
        }
        self.refs[tid].push(beg, end, start, stop, tabix::LINEAR_SHIFT, tabix::DEPTH);
        Ok(())
    }

    fn replace_end(&mut self, from: VirtualPosition, to: VirtualPosition) {
        for r in &mut self.refs {
            r.replace_end(from, to);
        }
    }
}

/// Writes a VCF header and data lines to a [`Write`] sink.
///
/// For BGZF-compressed output, build the writer with a [`WriterBuilder`] and call
/// [`Writer::finish`] (or [`Writer::finish_with_index`] when [`WriterBuilder::set_index`] is
/// enabled), or write into a BGZF writer such as [`okazaki_bgzf::Writer`] and call its `finish`
/// method on [`Writer::into_inner`].
///
/// ```
/// use okazaki_vcf::{Header, Record, Writer};
///
/// let header =
///     Header::parse(b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")?;
/// let mut writer = Writer::new(okazaki_bgzf::Writer::new(Vec::new()));
/// writer.write_header(&header)?;
/// writer.write_record(&Record::parse("chr1\t10\t.\tA\tC\t.\t.\t.")?)?;
/// let compressed = writer.into_inner().finish()?;
/// assert!(okazaki_bgzf::is_bgzf(&compressed));
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug)]
pub struct Writer<W> {
    inner: W,
    indexing: Option<Box<TabixIndexing<W>>>,
}

impl<W: Write> Writer<W> {
    /// Creates a writer over `inner`.
    pub fn new(inner: W) -> Self {
        Self {
            inner,
            indexing: None,
        }
    }

    /// Creates a writer over `inner` and immediately writes `header`.
    ///
    /// # Errors
    ///
    /// As for [`Writer::write_header`].
    pub fn from_template(inner: W, header: &Header) -> io::Result<Self> {
        let mut writer = Self::new(inner);
        writer.write_header(header)?;
        Ok(writer)
    }

    /// Writes the header text (see [`Header::to_text`]).
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink.
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        self.inner.write_all(header.to_text().as_bytes())
    }

    /// Writes one data line followed by a newline.
    ///
    /// When tabix indexing is enabled ([`WriterBuilder::set_index`]), the record must be sorted by
    /// coordinate (records of each chromosome contiguous and ordered by `POS`) and end within the
    /// tabix 2^29 coordinate limit.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink, or [`io::ErrorKind::InvalidData`] when building
    /// an index for unsorted or out-of-range records.
    pub fn write_record(&mut self, record: &Record) -> io::Result<()> {
        let Some(indexing) = self.indexing.as_deref_mut() else {
            self.inner.write_all(record.as_str().as_bytes())?;
            return self.inner.write_all(b"\n");
        };
        let start = (indexing.position)(&self.inner);
        let written = self
            .inner
            .write_all(record.as_str().as_bytes())
            .and_then(|()| self.inner.write_all(b"\n"));
        if written.is_err() {
            indexing.incomplete = true;
        }
        written?;
        let stop = (indexing.position)(&self.inner);
        indexing.add(record.as_str().as_bytes(), start, stop)
    }

    /// Flushes the underlying sink, keeping any in-progress tabix index synchronized across BGZF
    /// block boundaries.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink.
    pub fn flush(&mut self) -> io::Result<()> {
        let Some(indexing) = self.indexing.as_deref_mut() else {
            return self.inner.flush();
        };
        let tail = (indexing.position)(&self.inner);
        self.inner.flush()?;
        let next = (indexing.position)(&self.inner);
        if next != tail {
            indexing.replace_end(tail, next);
        }
        Ok(())
    }

    /// Returns a shared reference to the underlying sink.
    pub fn get_ref(&self) -> &W {
        &self.inner
    }

    /// Returns a mutable reference to the underlying sink.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.inner
    }

    /// Consumes the writer and returns the underlying sink, without flushing it.
    pub fn into_inner(self) -> W {
        self.inner
    }
}

impl<W: Write> Writer<AnyWriter<W>> {
    /// Finishes the output, writing the BGZF end-of-file marker block for BGZF output, and
    /// returns the inner writer, flushed; see [`AnyWriter::finish`].
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or writing the remaining data, or from flushing.
    ///
    /// # Panics
    ///
    /// Panics if the writer thread of a multithreaded BGZF writer panicked.
    pub fn finish(self) -> io::Result<W> {
        self.inner.finish()
    }

    /// Writes the remaining BGZF data and end-of-file marker, returning the inner writer together
    /// with the tabix (`.tbi`) [`tabix::Index`] built while writing (see
    /// [`WriterBuilder::set_index`]).
    ///
    /// The returned index matches [`tabix::Index::build`] run on the finished file. If indexing was
    /// not enabled or [`write_record`](Self::write_record) failed to index a record, call
    /// [`finish`](Self::finish) instead to keep the output.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if tabix indexing was not enabled;
    /// [`io::ErrorKind::InvalidData`] if an earlier record failed to index; and any error from
    /// flushing or finishing BGZF output. The output is dropped with the error.
    pub fn finish_with_index(self) -> io::Result<(W, tabix::Index)> {
        let (Some(mut indexing), AnyWriter::Single(mut bgzf)) = (self.indexing, self.inner) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "tabix indexing was not enabled on single-threaded BGZF output (see \
                 WriterBuilder::set_index)",
            ));
        };
        if indexing.incomplete {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "some records were written without being indexed",
            ));
        }
        let tail = bgzf.virtual_position();
        bgzf.flush()?;
        let next = bgzf.virtual_position();
        if next != tail {
            indexing.replace_end(tail, next);
        }
        let inner = bgzf.finish()?;
        let index =
            tabix::Index::from_builders(&Config::VCF, indexing.names.into_names(), indexing.refs);
        Ok((inner, index))
    }
}
