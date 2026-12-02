//! [`ReaderBuilder`]: reference source, read name prefix and `MD`/`NM` generation of a CRAM
//! [`Reader`].

use std::fmt;
use std::fs::File;
use std::io::{self, BufReader};
use std::path::Path;

use super::Reader;
use crate::reference::ReferenceSource;

/// Builder for a CRAM [`Reader`].
///
/// Defaults: no reference source, generated read names prefixed with the file name
/// ([`build_from_path`](Self::build_from_path)) or `cram`
/// ([`build_from_reader`](Self::build_from_reader)), and `MD` and `NM` computed for mapped
/// reads that do not store them. The settings can be changed on the reader with
/// [`Reader::set_reference`], [`Reader::set_name_prefix`] and [`Reader::set_generate_md_nm`].
///
/// ```
/// use std::io::Cursor;
///
/// use okazaki_cram::{ReaderBuilder, Writer};
/// use okazaki_fasta::{IndexedReader, fai};
/// use okazaki_sam::Header;
///
/// let fasta = b">chr1\nACGTACGTAAACCCGGGTTTACGTACGT\n".to_vec();
/// let index = fai::Index::build(fasta.as_slice())?;
/// let reference = IndexedReader::new(Cursor::new(fasta), index);
///
/// let mut writer = Writer::new(Vec::new());
/// writer.write_header(&Header::new())?;
/// let cram = writer.finish()?;
///
/// let mut reader = ReaderBuilder::new()
///     .set_reference(reference)
///     .set_generate_md_nm(false)
///     .build_from_reader(cram.as_slice());
/// reader.read_header()?;
/// # Ok::<(), std::io::Error>(())
/// ```
pub struct ReaderBuilder {
    reference: Option<Box<dyn ReferenceSource>>,
    name_prefix: Option<Vec<u8>>,
    generate_md_nm: bool,
}

impl fmt::Debug for ReaderBuilder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ReaderBuilder")
            .field("has_reference", &self.reference.is_some())
            .field("name_prefix", &self.name_prefix)
            .field("generate_md_nm", &self.generate_md_nm)
            .finish()
    }
}

impl Default for ReaderBuilder {
    fn default() -> Self {
        Self {
            reference: None,
            name_prefix: None,
            generate_md_nm: true,
        }
    }
}

impl ReaderBuilder {
    /// Creates a builder with default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the source of reference bases; see [`Reader::set_reference`].
    #[must_use]
    pub fn set_reference(mut self, source: impl ReferenceSource + 'static) -> Self {
        self.reference = Some(Box::new(source));
        self
    }

    /// Sets the prefix of generated read names; see [`Reader::set_name_prefix`].
    #[must_use]
    pub fn set_name_prefix(mut self, prefix: impl Into<Vec<u8>>) -> Self {
        self.name_prefix = Some(prefix.into());
        self
    }

    /// Sets whether `MD` and `NM` fields are computed for mapped reads that do not store them
    /// (default `true`); see [`Reader::set_generate_md_nm`].
    #[must_use]
    pub fn set_generate_md_nm(mut self, generate: bool) -> Self {
        self.generate_md_nm = generate;
        self
    }

    /// Opens the CRAM file at `path`, buffered with a 1 MiB [`BufReader`], and builds a reader
    /// over it. Generated read names are prefixed with the file name unless a prefix is set.
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file.
    pub fn build_from_path(
        mut self,
        path: impl AsRef<Path>,
    ) -> io::Result<Reader<BufReader<File>>> {
        let path = path.as_ref();
        let file = BufReader::with_capacity(1 << 20, File::open(path)?);
        if self.name_prefix.is_none()
            && let Some(name) = path.file_name()
        {
            self.name_prefix = Some(name.to_string_lossy().as_bytes().to_vec());
        }
        Ok(self.build_from_reader(file))
    }

    /// Builds a reader over CRAM input `reader`. Call [`Reader::read_header`] before reading
    /// records.
    #[must_use]
    pub fn build_from_reader<R>(self, reader: R) -> Reader<R> {
        let mut cram = Reader::new(reader);
        cram.reference = self.reference;
        if let Some(prefix) = self.name_prefix {
            cram.name_prefix = prefix;
        }
        cram.generate_md_nm = self.generate_md_nm;
        cram
    }
}
