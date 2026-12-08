//! Unaligned BAM (uBAM) workflows: BAM to FASTQ ([`BamToFastq`], as `samtools fastq`), FASTQ to
//! uBAM ([`FastqToUbam`], as `samtools import`), copying tags from a uBAM onto aligned records
//! ([`CopyTags`], as Picard `MergeBamAlignment` does for tags), and splitting a file by read group
//! or tag value ([`SplitBy`], as `samtools split`).
//!
//! Each workflow has a one-line function with the default settings ([`bam_to_fastq`],
//! [`bam_to_fastq_paired`], [`fastq_to_ubam`], [`copy_tags`], [`split_by_tag`],
//! [`split_by_read_group`]) and a builder for the settings, threads, compression level and the
//! `@PG` line. The functions call the builders with their defaults.
//!
//! BGZF input without the end-of-file marker block is read, as samtools reads it with the
//! warning "EOF marker is absent", and the `eof_block_missing` field of the returned counts or
//! summary reports it; `set_require_eof_block(true)` on a builder makes it an error. Output paths
//! of `-` write to standard output, except for [`SplitBy`], which writes files only.
//!
//! ```
//! # #[cfg(feature = "fastq")]
//! # fn main() -> std::io::Result<()> {
//! use okazaki_bam::ubam::{BamToFastq, FastqToUbam};
//!
//! let dir = std::env::temp_dir();
//! let fastq = dir.join(format!("okazaki-ubam-doc-{}.fq", std::process::id()));
//! let ubam = dir.join(format!("okazaki-ubam-doc-{}.bam", std::process::id()));
//! let back = dir.join(format!("okazaki-ubam-doc-{}-back.fq", std::process::id()));
//! std::fs::write(&fastq, "@m1/1/ccs\trq:f:0.999\tnp:i:12\nACGT\n+\nIIII\n")?;
//!
//! // FASTQ header tags become BAM tags, as with `samtools import -T '*'`.
//! let counts = FastqToUbam::new()
//!     .read_group("movie1", [(*b"PL", b"PACBIO".to_vec())])
//!     .run(&fastq, &ubam)?;
//! assert_eq!(counts.records, 1);
//! assert!(!counts.eof_block_missing);
//!
//! // And back, keeping the tags in the FASTQ header, as with `samtools fastq -T '*'`.
//! let counts = BamToFastq::new().all_tags().run(&ubam, &back)?;
//! assert_eq!(counts.written, 1);
//! assert_eq!(
//!     std::fs::read_to_string(&back)?,
//!     "@m1/1/ccs\trq:f:0.999\tnp:i:12\tRG:Z:movie1\nACGT\n+\nIIII\n"
//! );
//! # for p in [&fastq, &ubam, &back] { std::fs::remove_file(p)?; }
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "fastq"))]
//! # fn main() {}
//! ```

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::Path;

use okazaki_bgzf::{AnyWriter, CompressionLevel};
use okazaki_sam::{AsTag, Header, Tag};

use crate::{ReaderBuilder, Writer, WriterBuilder};

mod copy_tags;
mod fastq_out;
#[cfg(feature = "fastq")]
mod import;
mod split;
mod to_fastq;

pub use copy_tags::{CopyTags, CopyTagsCounts, copy_tags};
#[cfg(feature = "fastq")]
pub use import::{FastqToUbam, ImportCounts, fastq_to_ubam};
pub use split::{
    SplitBy, SplitFileNames, SplitOutput, SplitSummary, split_by_read_group, split_by_tag,
};
pub use to_fastq::{BamToFastq, FastqCounts, ReadNameSuffix, bam_to_fastq, bam_to_fastq_paired};

/// Buffer of each output file.
const FILE_BUF: usize = 1 << 20;

/// Which auxiliary tags a workflow copies.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub(crate) enum TagSelection {
    /// No tags.
    None,
    /// Every tag.
    #[default]
    All,
    /// The listed tags only.
    Only(Vec<Tag>),
}

impl TagSelection {
    /// Selects the tags in `keys`; keys that are not 2 bytes long are reported by the workflow.
    pub(crate) fn only<K: AsTag>(keys: impl IntoIterator<Item = K>) -> Option<Self> {
        keys.into_iter()
            .map(AsTag::to_tag)
            .collect::<Option<Vec<_>>>()
            .map(Self::Only)
    }

    /// Returns `true` if `tag` is selected.
    #[inline]
    pub(crate) fn contains(&self, tag: Tag) -> bool {
        match self {
            Self::None => false,
            Self::All => true,
            Self::Only(tags) => tags.contains(&tag),
        }
    }

    /// Returns `true` if no tag is selected.
    #[inline]
    pub(crate) fn is_none(&self) -> bool {
        match self {
            Self::None => true,
            Self::All => false,
            Self::Only(tags) => tags.is_empty(),
        }
    }
}

/// A BAM writer over a file or standard output.
pub(crate) type BamSink = Writer<AnyWriter<BufWriter<Box<dyn Write + Send>>>>;

/// Returns the builder of a BAM input reader with `worker_count` inflate threads (one per
/// available CPU when `None`) that requires the BGZF end-of-file marker block when
/// `require_eof_block` is set.
pub(crate) fn bam_input(
    worker_count: Option<NonZeroUsize>,
    require_eof_block: bool,
) -> ReaderBuilder {
    let mut builder = ReaderBuilder::new().set_require_eof_block(require_eof_block);
    if let Some(n) = worker_count {
        builder = builder.set_worker_count(n);
    }
    builder
}

/// Settings shared by the workflows that write BAM: compression, threads, a `@PG` line, and
/// whether BGZF input must end with the end-of-file marker block.
#[derive(Debug, Clone)]
pub(crate) struct BamOutput {
    pub(crate) compression_level: CompressionLevel,
    pub(crate) worker_count: Option<NonZeroUsize>,
    pub(crate) program: Option<Program>,
    pub(crate) require_eof_block: bool,
}

impl Default for BamOutput {
    fn default() -> Self {
        Self {
            compression_level: CompressionLevel::DEFAULT,
            worker_count: None,
            program: None,
            require_eof_block: false,
        }
    }
}

/// A `@PG` line added to the output header.
#[derive(Debug, Clone)]
pub(crate) struct Program {
    pub(crate) name: Vec<u8>,
    pub(crate) version: Vec<u8>,
    pub(crate) command_line: Vec<u8>,
}

impl BamOutput {
    /// Adds the `@PG` line, if any, to `header`, as `samtools` does for its own runs.
    pub(crate) fn add_program(&self, header: &mut Header) -> io::Result<()> {
        if let Some(p) = &self.program {
            header.push_program(
                &p.name,
                Some(&p.name),
                Some(&p.version),
                Some(&p.command_line),
            )?;
        }
        Ok(())
    }

    /// Returns the builder of a BAM input reader with these settings.
    pub(crate) fn input(&self) -> ReaderBuilder {
        bam_input(self.worker_count, self.require_eof_block)
    }

    /// Creates a BAM writer at `path` (`-` for standard output) with these settings and writes
    /// `header`.
    pub(crate) fn create_output(&self, path: &Path, header: &Header) -> io::Result<BamSink> {
        let out: Box<dyn Write + Send> = if path == Path::new("-") {
            Box::new(io::stdout())
        } else {
            Box::new(File::create(path)?)
        };
        self.create_on(BufWriter::with_capacity(FILE_BUF, out), header)
    }

    /// Creates a BAM writer at `path` with these settings and writes `header`.
    pub(crate) fn create(
        &self,
        path: &Path,
        header: &Header,
        buffer: usize,
    ) -> io::Result<Writer<AnyWriter<BufWriter<File>>>> {
        let file = BufWriter::with_capacity(buffer, File::create(path)?);
        self.create_on(file, header)
    }

    /// Creates a BAM writer over `out` with these settings and writes `header`.
    pub(crate) fn create_on<W: Write + Send + 'static>(
        &self,
        out: W,
        header: &Header,
    ) -> io::Result<Writer<AnyWriter<W>>> {
        let mut builder = WriterBuilder::new().set_compression_level(self.compression_level);
        if let Some(n) = self.worker_count {
            builder = builder.set_worker_count(n);
        }
        let mut writer = builder.build_from_writer(out)?;
        writer.write_header(header)?;
        Ok(writer)
    }
}

/// Defines the builder methods for [`BamOutput`] settings on a workflow builder with a
/// `bam_output` field; `$workers` documents `worker_count`.
macro_rules! bam_output_methods {
    ($workers:literal) => {
        /// Sets the BGZF compression level of the BAM output (default
        /// [`CompressionLevel::DEFAULT`](okazaki_bgzf::CompressionLevel::DEFAULT)).
        #[must_use]
        pub fn compression_level(mut self, level: okazaki_bgzf::CompressionLevel) -> Self {
            self.bam_output.compression_level = level;
            self
        }

        #[doc = $workers]
        #[must_use]
        pub fn worker_count(mut self, worker_count: std::num::NonZeroUsize) -> Self {
            self.bam_output.worker_count = Some(worker_count);
            self
        }

        /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default
        /// `false`).
        ///
        /// By default, as samtools does with the warning "EOF marker is absent", input that ends
        /// right after a complete block is read, and the `eof_block_missing` field of the result
        /// reports it; with `true` such input is an [`std::io::ErrorKind::UnexpectedEof`] error.
        #[must_use]
        pub fn set_require_eof_block(mut self, require: bool) -> Self {
            self.bam_output.require_eof_block = require;
            self
        }

        /// Adds a `@PG` line for the calling program to the output header, with `ID` and `PN`
        /// set to `name`, `VN` to `version` and `CL` to `command_line`, linked to the existing
        /// `@PG` lines as `samtools` does (see `okazaki_sam::Header::push_program`).
        #[must_use]
        pub fn program(
            mut self,
            name: impl Into<Vec<u8>>,
            version: impl Into<Vec<u8>>,
            command_line: impl Into<Vec<u8>>,
        ) -> Self {
            self.bam_output.program = Some($crate::ubam::Program {
                name: name.into(),
                version: version.into(),
                command_line: command_line.into(),
            });
            self
        }
    };
}

pub(crate) use bam_output_methods;

/// Returns the [`io::ErrorKind::InvalidInput`] error for a tag key that is not 2 bytes long.
pub(crate) fn bad_tag_key() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        "aux tag key must be exactly 2 bytes",
    )
}
