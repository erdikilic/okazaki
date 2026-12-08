//! BAM to FASTQ conversion ([`BamToFastq`]) with the record selection, output routing and
//! formatting of `samtools fastq` 1.24.

use std::collections::HashMap;
use std::io::{self, Read, Write};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};

use okazaki_bgzf::CompressionLevel;
use okazaki_sam::{AsTag, Flags, format_aux_text};

use super::{TagSelection, bad_tag_key, bam_input, fastq_out};
use crate::open::{AnyReader, open_path, open_stream};
use crate::{Record, RecordRef};

/// Bases by 4-bit BAM code.
const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// Complemented bases by 4-bit BAM code, as htslib writes reverse-strand reads (`=` becomes `!`).
const FLIPPED: &[u8; 16] = b"!TGKCYSBAWRDMHVN";

/// When the read name gets a `/1` or `/2` suffix (`samtools fastq -n` and `-N`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum ReadNameSuffix {
    /// Append the suffix when all reads go to one output ([`BamToFastq::run`]), not when R1 and
    /// R2 go to separate files ([`BamToFastq::run_paired`]), as `samtools fastq` does.
    #[default]
    Auto,
    /// Never append a suffix (`samtools fastq -n`).
    Never,
    /// Always append a suffix (`samtools fastq -N`).
    Always,
}

/// Counts reported by [`BamToFastq`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct FastqCounts {
    /// Records that passed the flag filters.
    pub records: u64,
    /// FASTQ records written, over all outputs.
    pub written: u64,
    /// Pairs whose READ1 and READ2 records were both found.
    pub pairs: u64,
    /// READ1 or READ2 records whose mate was not found.
    pub singletons: u64,
    /// Records with neither or both of READ1 and READ2 set (`READ_OTHER` in `samtools fastq`);
    /// dropped by [`BamToFastq::run_paired`] unless [`BamToFastq::other_path`] is set, where
    /// `samtools fastq -1 -2` without `-0` writes them to standard output.
    pub other: u64,
    /// Further copies of a read part already seen in the same name group, which are not
    /// written. A copy with base qualities replaces an earlier one without, as in
    /// `samtools fastq`.
    pub duplicates: u64,
    /// Whether the BGZF input ended without the BGZF end-of-file marker block, so that it may
    /// have been cut short at a block boundary; see [`BamToFastq::set_require_eof_block`].
    pub eof_block_missing: bool,
}

/// Converts BAM or uBAM records to FASTQ as `samtools fastq` 1.24 does.
///
/// - Records with any of the excluded flags (by default secondary and supplementary, `-F 0x900`) or
///   without all required flags (`-f`) are skipped.
/// - Records are grouped by consecutive read name, so the input must be grouped by name (collated,
///   name-sorted, or as written by `samtools import` or an aligner) for mates to be paired. Within
///   a group, the first READ1 (flag `0x40` without `0x80`), READ2 (`0x80` without `0x40`) and other
///   record is kept, or a later copy with base qualities if the kept copy has none.
/// - [`run`](Self::run) writes every read to one output: a pair as READ1 then READ2, then the other
///   record of the group. [`run_paired`](Self::run_paired) writes complete pairs to the R1 and R2
///   outputs, unpaired READ1 or READ2 records to the singleton output
///   ([`singletons_path`](Self::singletons_path)) or, when there is none, to the R1 or R2 output
///   (which then fall out of step), and other records to [`other_path`](Self::other_path). Without
///   an other path they are dropped (counted in [`FastqCounts::other`]); `samtools fastq -1 -2`
///   without `-0` writes them to standard output, which `other_path("-")` does.
///   [`collate_in_memory`](Self::collate_in_memory) pairs mates of input in any order instead.
/// - The read name gets `/1` or `/2` as set by [`read_name_suffix`](Self::read_name_suffix), for
///   records with flag `0x1` and exactly one of READ1 and READ2.
/// - The selected tags ([`tags`](Self::tags), [`all_tags`](Self::all_tags)) follow the name, each
///   after a tab, in record order. Floats use the shortest form that reads back to the same value,
///   where samtools uses `%g` (6 significant digits).
/// - A record with flag `0x10` is written reverse-complemented with reversed qualities, mapped or
///   not; `=` complements to `!`, as in htslib. Absent qualities are written as `B` (Phred 33), and
///   qualities above 93 as `~`.
/// - Output files ending in `.gz`, `.bgz` or `.bgzf` are BGZF-compressed, at level 1 by default
///   (`samtools fastq -c 1`). The path `-` writes to standard output.
///
/// ```
/// use okazaki_bam::RecordBuilder;
/// use okazaki_bam::ubam::BamToFastq;
/// use okazaki_sam::{Flags, Header};
///
/// let mut bam = okazaki_bam::Writer::new(Vec::new());
/// bam.write_header(&Header::new())?;
/// for (flags, seq) in [(77, "ACGT"), (141, "GGCC")] {
///     let record = RecordBuilder::new()
///         .set_name("p1")
///         .set_flags(Flags::from_bits(flags))
///         .set_sequence(seq)
///         .set_quality_scores([40; 4])
///         .set_tag("BC", "AAA")
///         .build()?;
///     bam.write_record(record.as_ref())?;
/// }
/// let bam = bam.finish()?;
///
/// let mut fastq = Vec::new();
/// let counts = BamToFastq::new()
///     .tags(["BC"])
///     .write(std::io::Cursor::new(bam), &mut fastq)?;
/// assert_eq!(counts.pairs, 1);
/// assert_eq!(
///     String::from_utf8(fastq).unwrap(),
///     "@p1/1\tBC:Z:AAA\nACGT\n+\nIIII\n@p1/2\tBC:Z:AAA\nGGCC\n+\nIIII\n"
/// );
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct BamToFastq {
    tags: TagSelection,
    bad_tag_key: bool,
    read_name_suffix: ReadNameSuffix,
    required_flags: Flags,
    excluded_flags: Flags,
    reverse_complement: bool,
    collate_in_memory: bool,
    singletons: Option<PathBuf>,
    other: Option<PathBuf>,
    compression_level: CompressionLevel,
    worker_count: Option<NonZeroUsize>,
    require_eof_block: bool,
}

impl Default for BamToFastq {
    fn default() -> Self {
        Self {
            tags: TagSelection::None,
            bad_tag_key: false,
            read_name_suffix: ReadNameSuffix::Auto,
            required_flags: Flags::empty(),
            excluded_flags: Flags::SECONDARY | Flags::SUPPLEMENTARY,
            reverse_complement: true,
            collate_in_memory: false,
            singletons: None,
            other: None,
            compression_level: CompressionLevel::FAST,
            worker_count: None,
            require_eof_block: false,
        }
    }
}

/// Converts a BAM or uBAM file to one FASTQ file with the default settings of [`BamToFastq`];
/// see [`BamToFastq::run`].
///
/// # Errors
///
/// As for [`BamToFastq::run`].
pub fn bam_to_fastq(
    bam_path: impl AsRef<Path>,
    fastq_path: impl AsRef<Path>,
) -> io::Result<FastqCounts> {
    BamToFastq::new().run(bam_path, fastq_path)
}

/// Converts a name-grouped paired BAM or uBAM file to R1 and R2 FASTQ files with the default
/// settings of [`BamToFastq`]; see [`BamToFastq::run_paired`].
///
/// # Errors
///
/// As for [`BamToFastq::run_paired`].
pub fn bam_to_fastq_paired(
    bam_path: impl AsRef<Path>,
    r1_path: impl AsRef<Path>,
    r2_path: impl AsRef<Path>,
) -> io::Result<FastqCounts> {
    BamToFastq::new().run_paired(bam_path, r1_path, r2_path)
}

impl BamToFastq {
    /// Creates a converter with the defaults of `samtools fastq`: no tags, secondary and
    /// supplementary records skipped, `/1` and `/2` appended for a single output.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Copies the tags in `keys` to the FASTQ header (`samtools fastq -T TAGLIST`). A key that
    /// is not 2 bytes long makes the conversion fail with [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn tags<K: AsTag>(mut self, keys: impl IntoIterator<Item = K>) -> Self {
        match TagSelection::only(keys) {
            Some(tags) => self.tags = tags,
            None => self.bad_tag_key = true,
        }
        self
    }

    /// Copies every tag to the FASTQ header (`samtools fastq -T '*'`).
    #[must_use]
    pub fn all_tags(mut self) -> Self {
        self.tags = TagSelection::All;
        self
    }

    /// Sets when `/1` and `/2` are appended to read names (default [`ReadNameSuffix::Auto`]).
    #[must_use]
    pub fn read_name_suffix(mut self, suffix: ReadNameSuffix) -> Self {
        self.read_name_suffix = suffix;
        self
    }

    /// Skips records without all of `flags` (`samtools fastq -f`; default none).
    #[must_use]
    pub fn require_flags(mut self, flags: Flags) -> Self {
        self.required_flags = flags;
        self
    }

    /// Skips records with any of `flags` (`samtools fastq -F`; default secondary and
    /// supplementary, `0x900`). The default is replaced, not extended.
    #[must_use]
    pub fn exclude_flags(mut self, flags: Flags) -> Self {
        self.excluded_flags = flags;
        self
    }

    /// Sets whether records with flag `0x10` are reverse-complemented to the orientation of the
    /// sequenced read (default `true`, as `samtools fastq` always does).
    #[must_use]
    pub fn reverse_complement(mut self, enabled: bool) -> Self {
        self.reverse_complement = enabled;
        self
    }

    /// Pairs mates in input of any order for [`run_paired`](Self::run_paired) (default
    /// `false`).
    ///
    /// Each READ1 or READ2 record waits in memory, as formatted FASTQ, until its mate arrives,
    /// and is then written with it; READ1 and READ2 records left at the end are written as
    /// singletons in input order. For a coordinate-sorted file the memory use grows with the
    /// number of mates far apart, up to the size of the file. Other records are written as they
    /// arrive. Without this setting the input must be grouped by name, as `samtools fastq`
    /// requires.
    #[must_use]
    pub fn collate_in_memory(mut self, enabled: bool) -> Self {
        self.collate_in_memory = enabled;
        self
    }

    /// Writes READ1 or READ2 records whose mate is missing to `path` (`samtools fastq -s`),
    /// instead of to the R1 or R2 output.
    #[must_use]
    pub fn singletons_path(mut self, path: impl Into<PathBuf>) -> Self {
        self.singletons = Some(path.into());
        self
    }

    /// Writes records with neither or both of READ1 and READ2 to `path` (`samtools fastq -0`).
    /// [`run_paired`](Self::run_paired) drops them without this setting; [`run`](Self::run)
    /// writes them to its output.
    #[must_use]
    pub fn other_path(mut self, path: impl Into<PathBuf>) -> Self {
        self.other = Some(path.into());
        self
    }

    /// Sets the BGZF compression level of compressed FASTQ outputs (default 1, as
    /// `samtools fastq -c 1`).
    #[must_use]
    pub fn compression_level(mut self, level: CompressionLevel) -> Self {
        self.compression_level = level;
        self
    }

    /// Inflates the BAM input and compresses each compressed FASTQ output on `worker_count`
    /// threads. By default the input is inflated on one thread per available CPU and outputs
    /// are compressed on the calling thread.
    #[must_use]
    pub fn worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = Some(worker_count);
        self
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default
    /// `false`).
    ///
    /// By default, as `samtools fastq` does with the warning "EOF marker is absent", input that
    /// ends right after a complete block is read, and [`FastqCounts::eof_block_missing`] reports
    /// it; with `true` such input is an [`io::ErrorKind::UnexpectedEof`] error.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.require_eof_block = require;
        self
    }

    fn input(&self) -> crate::ReaderBuilder {
        bam_input(self.worker_count, self.require_eof_block)
    }

    fn check(&self) -> io::Result<()> {
        if self.bad_tag_key {
            Err(bad_tag_key())
        } else {
            Ok(())
        }
    }

    fn create(&self, path: &Path) -> io::Result<Output> {
        if path == Path::new("-") {
            Ok(Output::Stdout(io::stdout()))
        } else {
            fastq_out::create(path, self.compression_level, self.worker_count)
                .map(|out| Output::File(Box::new(out)))
        }
    }

    /// Converts the BAM file at `bam_path` (`-` for standard input) to one FASTQ output at
    /// `fastq_path`, plus the singleton and other outputs when set.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] for a tag key that is not 2 bytes long, and any
    /// error from reading the BAM input or creating or writing an output, including
    /// [`io::ErrorKind::UnexpectedEof`] for BGZF input without the end-of-file marker block when
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block) is set.
    pub fn run(
        &self,
        bam_path: impl AsRef<Path>,
        fastq_path: impl AsRef<Path>,
    ) -> io::Result<FastqCounts> {
        self.check()?;
        let (mut reader, _) = open_path(bam_path.as_ref(), self.input())?;
        let mut main = self.create(fastq_path.as_ref())?;
        let mut singletons = self
            .singletons
            .as_deref()
            .map(|p| self.create(p))
            .transpose()?;
        let mut other = self.other.as_deref().map(|p| self.create(p)).transpose()?;
        let counts = self.convert(
            &mut reader,
            Sinks {
                main: &mut main,
                r2: None,
                singletons: singletons.as_mut().map(|o| o as &mut dyn Write),
                other: other.as_mut().map(|o| o as &mut dyn Write),
            },
        )?;
        for out in [Some(main), singletons, other].into_iter().flatten() {
            out.finish()?;
        }
        Ok(counts)
    }

    /// Converts the BAM file at `bam_path` (`-` for standard input) to R1 and R2 FASTQ files,
    /// plus the singleton and other outputs when set.
    ///
    /// # Errors
    ///
    /// As for [`run`](Self::run).
    pub fn run_paired(
        &self,
        bam_path: impl AsRef<Path>,
        r1_path: impl AsRef<Path>,
        r2_path: impl AsRef<Path>,
    ) -> io::Result<FastqCounts> {
        self.check()?;
        let (mut reader, _) = open_path(bam_path.as_ref(), self.input())?;
        let mut r1 = self.create(r1_path.as_ref())?;
        let mut r2 = self.create(r2_path.as_ref())?;
        let mut singletons = self
            .singletons
            .as_deref()
            .map(|p| self.create(p))
            .transpose()?;
        let mut other = self.other.as_deref().map(|p| self.create(p)).transpose()?;
        let counts = self.convert(
            &mut reader,
            Sinks {
                main: &mut r1,
                r2: Some(&mut r2),
                singletons: singletons.as_mut().map(|o| o as &mut dyn Write),
                other: other.as_mut().map(|o| o as &mut dyn Write),
            },
        )?;
        for out in [Some(r1), Some(r2), singletons, other]
            .into_iter()
            .flatten()
        {
            out.finish()?;
        }
        Ok(counts)
    }

    /// Converts BGZF-compressed or uncompressed BAM read from `input` to FASTQ text written to
    /// `output`, as [`run`](Self::run) does. The singleton and other paths are not used:
    /// singletons and other records go to `output`.
    ///
    /// # Errors
    ///
    /// As for [`run`](Self::run).
    pub fn write<R: Read + Send + 'static>(
        &self,
        input: R,
        output: &mut dyn Write,
    ) -> io::Result<FastqCounts> {
        self.check()?;
        let (mut reader, _) = open_stream(Box::new(input), self.input())?;
        self.convert(
            &mut reader,
            Sinks {
                main: output,
                r2: None,
                singletons: None,
                other: None,
            },
        )
    }

    /// Converts BGZF-compressed or uncompressed BAM read from `input` to FASTQ text, as
    /// [`run_paired`](Self::run_paired) does, written to `r1`, `r2`, and the optional singleton
    /// and other writers (the paths set on the builder are not used).
    ///
    /// # Errors
    ///
    /// As for [`run`](Self::run).
    pub fn write_paired<'w, R: Read + Send + 'static>(
        &self,
        input: R,
        r1: &'w mut dyn Write,
        r2: &'w mut dyn Write,
        singletons: Option<&'w mut dyn Write>,
        other: Option<&'w mut dyn Write>,
    ) -> io::Result<FastqCounts> {
        self.check()?;
        let (mut reader, _) = open_stream(Box::new(input), self.input())?;
        self.convert(
            &mut reader,
            Sinks {
                main: r1,
                r2: Some(r2),
                singletons,
                other,
            },
        )
    }

    fn convert(&self, reader: &mut AnyReader, mut sinks: Sinks<'_>) -> io::Result<FastqCounts> {
        let suffix = match self.read_name_suffix {
            ReadNameSuffix::Auto => sinks.r2.is_none(),
            ReadNameSuffix::Never => false,
            ReadNameSuffix::Always => true,
        };
        let format = Format {
            suffix,
            tags: &self.tags,
            reverse_complement: self.reverse_complement,
        };
        let mut counts = FastqCounts::default();
        let mut record = Record::default();
        if self.collate_in_memory && sinks.r2.is_some() {
            let mut collator = Collator::default();
            while reader.read_record(&mut record)? {
                let rec = record.as_ref();
                if self.keep(rec) {
                    counts.records += 1;
                    collator.push(rec, &format, &mut sinks, &mut counts)?;
                }
            }
            collator.finish(&mut sinks, &mut counts)?;
        } else {
            let mut group = Group::default();
            while reader.read_record(&mut record)? {
                let rec = record.as_ref();
                if !self.keep(rec) {
                    continue;
                }
                counts.records += 1;
                if !group.has_name(rec.raw_name()) {
                    group.flush(&mut sinks, &mut counts)?;
                    group.start(rec.raw_name());
                }
                group.push(rec, &format, &mut counts)?;
            }
            group.flush(&mut sinks, &mut counts)?;
        }
        counts.eof_block_missing = reader.eof_block_missing();
        Ok(counts)
    }

    fn keep(&self, rec: RecordRef<'_>) -> bool {
        let flags = rec.flags();
        flags.contains(self.required_flags) && !flags.intersects(self.excluded_flags)
    }
}

/// A FASTQ output file, or standard output for the path `-`.
enum Output {
    File(Box<okazaki_bgzf::AnyWriter<io::BufWriter<std::fs::File>>>),
    Stdout(io::Stdout),
}

impl Output {
    fn finish(self) -> io::Result<()> {
        match self {
            Self::File(out) => fastq_out::finish(*out),
            Self::Stdout(mut out) => out.flush(),
        }
    }
}

impl Write for Output {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::File(out) => out.write(buf),
            Self::Stdout(out) => out.write(buf),
        }
    }

    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        match self {
            Self::File(out) => out.write_all(buf),
            Self::Stdout(out) => out.write_all(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::File(out) => out.flush(),
            Self::Stdout(out) => out.flush(),
        }
    }
}

/// The outputs of one conversion. Without `r2`, every record goes to `main`.
struct Sinks<'w> {
    main: &'w mut dyn Write,
    r2: Option<&'w mut dyn Write>,
    singletons: Option<&'w mut dyn Write>,
    other: Option<&'w mut dyn Write>,
}

impl Sinks<'_> {
    /// Writes a pair, counting it.
    fn pair(&mut self, r1: &[u8], r2: &[u8], counts: &mut FastqCounts) -> io::Result<()> {
        self.main.write_all(r1)?;
        match self.r2.as_deref_mut() {
            Some(out) => out.write_all(r2)?,
            None => self.main.write_all(r2)?,
        }
        counts.pairs += 1;
        counts.written += 2;
        Ok(())
    }

    /// Writes a READ1 (`second == false`) or READ2 record whose mate is missing, counting it.
    fn singleton(
        &mut self,
        bytes: &[u8],
        second: bool,
        counts: &mut FastqCounts,
    ) -> io::Result<()> {
        if let Some(out) = self.singletons.as_deref_mut() {
            out.write_all(bytes)?;
        } else if second && let Some(out) = self.r2.as_deref_mut() {
            out.write_all(bytes)?;
        } else {
            self.main.write_all(bytes)?;
        }
        counts.singletons += 1;
        counts.written += 1;
        Ok(())
    }

    /// Writes a record with neither or both of READ1 and READ2, counting it.
    fn other(&mut self, bytes: &[u8], counts: &mut FastqCounts) -> io::Result<()> {
        counts.other += 1;
        match (self.other.as_deref_mut(), self.r2.is_some()) {
            (Some(out), _) => out.write_all(bytes)?,
            (None, false) => self.main.write_all(bytes)?,
            (None, true) => return Ok(()),
        }
        counts.written += 1;
        Ok(())
    }
}

/// How records are formatted as FASTQ.
struct Format<'a> {
    suffix: bool,
    tags: &'a TagSelection,
    reverse_complement: bool,
}

impl Format<'_> {
    /// Replaces `out` with the FASTQ text of `rec`.
    fn write(&self, rec: RecordRef<'_>, out: &mut Vec<u8>) -> io::Result<()> {
        let flags = rec.flags();
        out.clear();
        out.push(b'@');
        out.extend_from_slice(rec.raw_name());
        if self.suffix && flags.is_segmented() {
            let mates = flags.bits() & (Flags::FIRST_SEGMENT | Flags::LAST_SEGMENT).bits();
            if mates == Flags::FIRST_SEGMENT.bits() {
                out.extend_from_slice(b"/1");
            } else if mates == Flags::LAST_SEGMENT.bits() {
                out.extend_from_slice(b"/2");
            }
        }
        if !self.tags.is_none() {
            for field in rec.aux_iter() {
                let field = field?;
                if self.tags.contains(field.tag) {
                    out.push(b'\t');
                    format_aux_text(out, field.tag, field.value);
                }
            }
        }
        out.push(b'\n');

        let len = rec.sequence_len();
        let packed = rec.raw_sequence();
        let code = |i: usize| usize::from((packed[i / 2] >> (4 * (1 - i % 2))) & 0x0f);
        let reverse = self.reverse_complement && flags.is_reverse_complemented();
        if reverse {
            out.extend((0..len).rev().map(|i| FLIPPED[code(i)]));
        } else {
            out.extend((0..len).map(|i| BASES[code(i)]));
        }
        out.extend_from_slice(b"\n+\n");
        let qual = rec.quality_scores();
        if qual.first() == Some(&0xff) {
            out.resize(out.len() + len, b'B');
        } else if reverse {
            out.extend(qual.iter().rev().map(|&q| q.min(93) + 33));
        } else {
            out.extend(qual.iter().map(|&q| q.min(93) + 33));
        }
        out.push(b'\n');
        Ok(())
    }
}

/// Index of a record's read part: 0 for other, 1 for READ1, 2 for READ2.
fn read_part(flags: Flags) -> usize {
    match (flags.is_first_segment(), flags.is_last_segment()) {
        (true, false) => 1,
        (false, true) => 2,
        _ => 0,
    }
}

/// Score of a record copy: 2 with base qualities, 1 without.
fn score(rec: RecordRef<'_>) -> u8 {
    if rec.quality_scores().first().is_some_and(|&q| q != 0xff) {
        2
    } else {
        1
    }
}

/// The best copy of one read part: its score (0 when none) and FASTQ text.
#[derive(Default)]
struct Slot {
    score: u8,
    fastq: Vec<u8>,
}

impl Slot {
    /// Keeps `rec` if it scores higher than the kept copy, counting the copy not kept.
    fn offer(
        &mut self,
        rec: RecordRef<'_>,
        format: &Format<'_>,
        counts: &mut FastqCounts,
    ) -> io::Result<()> {
        let s = score(rec);
        if self.score > 0 {
            counts.duplicates += 1;
        }
        if self.score < s {
            format.write(rec, &mut self.fastq)?;
            self.score = s;
        }
        Ok(())
    }
}

/// Records with one read name, as consecutive in name-grouped input.
#[derive(Default)]
struct Group {
    name: Vec<u8>,
    started: bool,
    parts: [Slot; 3],
}

impl Group {
    fn has_name(&self, name: &[u8]) -> bool {
        self.started && self.name == name
    }

    fn start(&mut self, name: &[u8]) {
        self.name.clear();
        self.name.extend_from_slice(name);
        self.started = true;
    }

    fn push(
        &mut self,
        rec: RecordRef<'_>,
        format: &Format<'_>,
        counts: &mut FastqCounts,
    ) -> io::Result<()> {
        self.parts[read_part(rec.flags())].offer(rec, format, counts)
    }

    /// Writes the kept copies as `samtools fastq` does and empties the group.
    fn flush(&mut self, sinks: &mut Sinks<'_>, counts: &mut FastqCounts) -> io::Result<()> {
        let [other, r1, r2] = &mut self.parts;
        match (r1.score > 0, r2.score > 0) {
            (true, true) => sinks.pair(&r1.fastq, &r2.fastq, counts)?,
            (true, false) => sinks.singleton(&r1.fastq, false, counts)?,
            (false, true) => sinks.singleton(&r2.fastq, true, counts)?,
            (false, false) => {},
        }
        if other.score > 0 {
            sinks.other(&other.fastq, counts)?;
        }
        for part in &mut self.parts {
            part.score = 0;
        }
        Ok(())
    }
}

/// Pairs READ1 and READ2 records of input in any order.
#[derive(Default)]
struct Collator {
    /// Read name to (arrival number, READ1 and READ2 copies).
    pending: HashMap<Vec<u8>, (u64, [Slot; 2])>,
    arrivals: u64,
    scratch: Vec<u8>,
}

impl Collator {
    fn push(
        &mut self,
        rec: RecordRef<'_>,
        format: &Format<'_>,
        sinks: &mut Sinks<'_>,
        counts: &mut FastqCounts,
    ) -> io::Result<()> {
        let part = read_part(rec.flags());
        if part == 0 {
            format.write(rec, &mut self.scratch)?;
            return sinks.other(&self.scratch, counts);
        }
        let name = rec.raw_name();
        let complete = {
            let arrivals = &mut self.arrivals;
            let entry = self.pending.entry(name.to_vec()).or_insert_with(|| {
                *arrivals += 1;
                (*arrivals, [Slot::default(), Slot::default()])
            });
            entry.1[part - 1].offer(rec, format, counts)?;
            entry.1[0].score > 0 && entry.1[1].score > 0
        };
        if complete && let Some((_, [r1, r2])) = self.pending.remove(name) {
            sinks.pair(&r1.fastq, &r2.fastq, counts)?;
        }
        Ok(())
    }

    /// Writes the READ1 and READ2 records left without a mate as singletons, in input order.
    fn finish(self, sinks: &mut Sinks<'_>, counts: &mut FastqCounts) -> io::Result<()> {
        let mut left: Vec<(u64, [Slot; 2])> = self.pending.into_values().collect();
        left.sort_unstable_by_key(|(arrival, _)| *arrival);
        for (_, [r1, r2]) in left {
            if r1.score > 0 {
                sinks.singleton(&r1.fastq, false, counts)?;
            }
            if r2.score > 0 {
                sinks.singleton(&r2.fastq, true, counts)?;
            }
        }
        Ok(())
    }
}
