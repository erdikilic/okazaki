//! Copying tags from an unaligned BAM onto aligned records ([`CopyTags`]).

use std::collections::HashMap;
use std::io::{self, Read, Write};
use std::path::Path;

use okazaki_core::seq::reverse_complement_in_place;
use okazaki_sam::{AsTag, AuxArrayBuf, AuxValueBuf, Flags, Header, Tag};

use super::{BamOutput, TagSelection, bad_tag_key, bam_output_methods};
use crate::open::{AnyReader, open_path, open_stream};
use crate::{Record, RecordEditor, RecordRef, Writer};

/// Counts reported by [`CopyTags`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct CopyTagsCounts {
    /// Aligned records written.
    pub records: u64,
    /// Aligned records that received at least one tag.
    pub tagged: u64,
    /// Aligned records with no uBAM record of the same name and mate flags.
    pub unmatched: u64,
    /// Whether a BGZF input (the uBAM or the aligned BAM) ended without the BGZF end-of-file
    /// marker block, so that it may have been cut short at a block boundary; see
    /// [`CopyTags::set_require_eof_block`]. With [`CopyTags::same_order`], the uBAM is checked
    /// only if it was read to its end.
    pub eof_block_missing: bool,
}

/// Copies auxiliary tags from an unaligned BAM (uBAM) onto the aligned records of the same
/// reads, as Picard `MergeBamAlignment` does for tags.
///
/// - A uBAM record matches an aligned record with the same name and the same READ1 and READ2 flags
///   (`0x40`, `0x80`), so the two mates of a pair keep their own tags; every alignment of a read
///   (primary, secondary, supplementary) gets the tags. Two uBAM records with the same name and
///   mate flags are an error.
/// - The selected tags ([`tags`](Self::tags); all by default) are copied unless the aligned record
///   already has the tag, unless [`overwrite`](Self::overwrite) is set.
/// - Per-base tags are in the orientation of the sequenced read in a uBAM. On records with flag
///   `0x10`, the [`reverse_tags`](Self::reverse_tags) (default `OQ` and `U2`, as in Picard) are
///   reversed (a `Z` string or `B` array) and the
///   [`reverse_complement_tags`](Self::reverse_complement_tags) (default `E2` and `SQ`) are
///   reverse-complemented (a `Z` string). Such a tag whose length differs from the aligned SEQ, as
///   on a hard-clipped record or one without SEQ, is not copied.
/// - `MM` and `ML` describe the sequenced read whatever the alignment strand (SAMtags) and are
///   copied unchanged, together with `MN:i` set to the uBAM read length when the uBAM has no `MN`,
///   so readers can tell when a hard-clipped record no longer matches them. Every other tag, such
///   as `mv`, `qs` or `RG`, is copied unchanged.
/// - The output header is the aligned header plus the uBAM `@RG` lines whose `ID` it lacks, and the
///   `@PG` line when set.
/// - The output path `-` writes to standard output.
/// - By default the selected uBAM tags are held in memory, keyed by read name, so the inputs may be
///   in any order; for uBAM files with large per-base tags (`mv`, `MM`, `ML`) this can take
///   gigabytes. With [`same_order`](Self::same_order), both inputs are read in step and only the
///   uBAM records of one read name are held.
#[derive(Debug, Clone)]
pub struct CopyTags {
    tags: TagSelection,
    bad_tag_key: bool,
    overwrite: bool,
    reverse_tags: Vec<Tag>,
    reverse_complement_tags: Vec<Tag>,
    same_order: bool,
    bam_output: BamOutput,
}

impl Default for CopyTags {
    fn default() -> Self {
        Self {
            tags: TagSelection::All,
            bad_tag_key: false,
            overwrite: false,
            reverse_tags: vec![Tag::ORIGINAL_QUALITY, Tag::new(b'U', b'2')],
            reverse_complement_tags: vec![Tag::new(b'E', b'2'), Tag::new(b'S', b'Q')],
            same_order: false,
            bam_output: BamOutput::default(),
        }
    }
}

/// Copies every tag of an unaligned BAM onto the matching aligned records with the default
/// settings of [`CopyTags`]; see [`CopyTags::run`].
///
/// # Errors
///
/// As for [`CopyTags::run`].
pub fn copy_tags(
    ubam_path: impl AsRef<Path>,
    aligned_path: impl AsRef<Path>,
    out_path: impl AsRef<Path>,
) -> io::Result<CopyTagsCounts> {
    CopyTags::new().run(ubam_path, aligned_path, out_path)
}

/// The tags of one uBAM record.
#[derive(Debug)]
struct Source {
    sequence_len: usize,
    has_mn: bool,
    tags: Vec<(Tag, AuxValueBuf)>,
}

/// READ1 and READ2 bits of `flags`.
fn mate_bits(flags: Flags) -> u16 {
    flags.bits() & (Flags::FIRST_SEGMENT | Flags::LAST_SEGMENT).bits()
}

fn duplicate(name: &[u8]) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "the uBAM has two records named {} with the same READ1 and READ2 flags",
            String::from_utf8_lossy(name)
        ),
    )
}

impl CopyTags {
    bam_output_methods!(
        "Inflates each BAM input and compresses the BAM output on `worker_count` threads each. By \
         default the inputs are inflated on one thread per available CPU each and the output is \
         compressed on the calling thread."
    );

    /// Creates a copier of every tag, without overwriting, holding the uBAM tags in memory.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Copies only the tags in `keys`. A key that is not 2 bytes long makes the run fail with
    /// [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn tags<K: AsTag>(mut self, keys: impl IntoIterator<Item = K>) -> Self {
        match TagSelection::only(keys) {
            Some(tags) => self.tags = tags,
            None => self.bad_tag_key = true,
        }
        self
    }

    /// Replaces tags that the aligned record already has (default `false`).
    #[must_use]
    pub fn overwrite(mut self, enabled: bool) -> Self {
        self.overwrite = enabled;
        self
    }

    /// Sets the per-base tags reversed on records with flag `0x10` (default `OQ`, `U2`). A key
    /// that is not 2 bytes long makes the run fail with [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn reverse_tags<K: AsTag>(mut self, keys: impl IntoIterator<Item = K>) -> Self {
        match keys.into_iter().map(AsTag::to_tag).collect() {
            Some(tags) => self.reverse_tags = tags,
            None => self.bad_tag_key = true,
        }
        self
    }

    /// Sets the per-base tags reverse-complemented on records with flag `0x10` (default `E2`,
    /// `SQ`). A key that is not 2 bytes long makes the run fail with
    /// [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn reverse_complement_tags<K: AsTag>(mut self, keys: impl IntoIterator<Item = K>) -> Self {
        match keys.into_iter().map(AsTag::to_tag).collect() {
            Some(tags) => self.reverse_complement_tags = tags,
            None => self.bad_tag_key = true,
        }
        self
    }

    /// Reads both inputs in step, holding only the uBAM records of one read name (default
    /// `false`).
    ///
    /// Both inputs must be grouped by read name, with the read names in the same order, as for
    /// a uBAM from `samtools import` and the unsorted output of an aligner run on it, or two
    /// files sorted by `samtools sort -n`. uBAM reads without an aligned record are skipped. An
    /// aligned record whose read name is not found at or after the current uBAM position fails
    /// the run with [`io::ErrorKind::InvalidData`].
    #[must_use]
    pub fn same_order(mut self, enabled: bool) -> Self {
        self.same_order = enabled;
        self
    }

    /// Copies tags from the uBAM at `ubam_path` onto the aligned BAM at `aligned_path` (either
    /// may be `-` for standard input) and writes the result to `out_path` (`-` for standard
    /// output).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] for a tag key that is not 2 bytes long,
    /// [`io::ErrorKind::InvalidData`] for two uBAM records with the same name and mate flags or,
    /// with [`same_order`](Self::same_order), inputs in different orders, and any error from
    /// reading the inputs or writing the output, including [`io::ErrorKind::UnexpectedEof`] for
    /// BGZF input without the end-of-file marker block when
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block) is set.
    pub fn run(
        &self,
        ubam_path: impl AsRef<Path>,
        aligned_path: impl AsRef<Path>,
        out_path: impl AsRef<Path>,
    ) -> io::Result<CopyTagsCounts> {
        self.check()?;
        let ubam = open_path(ubam_path.as_ref(), self.bam_output.input())?;
        let (mut aligned, aligned_header) =
            open_path(aligned_path.as_ref(), self.bam_output.input())?;
        let header = self.output_header(&ubam.1, aligned_header)?;
        let mut out = self.bam_output.create_output(out_path.as_ref(), &header)?;
        let counts = self.copy(ubam.0, &mut aligned, &mut out)?;
        out.finish()?.flush()?;
        Ok(counts)
    }

    /// Copies tags from the uBAM read from `ubam` onto the aligned BAM read from `aligned`
    /// (each BGZF-compressed or uncompressed) and writes BAM to `output`, returning the counts
    /// and `output`.
    ///
    /// `output` is taken by value, unlike the borrowed outputs of
    /// [`BamToFastq::write`](super::BamToFastq::write): the BAM writer may compress on background
    /// threads, which need a `'static` writer.
    ///
    /// # Errors
    ///
    /// As for [`run`](Self::run).
    pub fn write<U, A, W>(&self, ubam: U, aligned: A, output: W) -> io::Result<(CopyTagsCounts, W)>
    where
        U: Read + Send + 'static,
        A: Read + Send + 'static,
        W: Write + Send + 'static,
    {
        self.check()?;
        let ubam = open_stream(Box::new(ubam), self.bam_output.input())?;
        let (mut aligned, aligned_header) =
            open_stream(Box::new(aligned), self.bam_output.input())?;
        let header = self.output_header(&ubam.1, aligned_header)?;
        let mut out = self.bam_output.create_on(output, &header)?;
        let counts = self.copy(ubam.0, &mut aligned, &mut out)?;
        Ok((counts, out.finish()?))
    }

    fn check(&self) -> io::Result<()> {
        if self.bad_tag_key {
            Err(bad_tag_key())
        } else {
            Ok(())
        }
    }

    fn output_header(&self, ubam: &Header, mut header: Header) -> io::Result<Header> {
        for rg in ubam.read_groups() {
            if let Some(id) = rg.get(b"ID")
                && header.read_group(id).is_none()
            {
                header.push_record(rg.clone())?;
            }
        }
        self.bam_output.add_program(&mut header)?;
        Ok(header)
    }

    fn source(&self, rec: RecordRef<'_>) -> io::Result<Source> {
        let mut tags = Vec::new();
        let mut has_mn = false;
        for field in rec.aux_iter() {
            let field = field?;
            has_mn |= field.tag == Tag::BASE_MODIFICATION_SEQUENCE_LENGTH;
            if self.tags.contains(field.tag) {
                tags.push((field.tag, field.value.to_owned_buf()));
            }
        }
        Ok(Source {
            sequence_len: rec.sequence_len(),
            has_mn,
            tags,
        })
    }

    fn copy<W: Write>(
        &self,
        ubam: AnyReader,
        aligned: &mut AnyReader,
        out: &mut Writer<W>,
    ) -> io::Result<CopyTagsCounts> {
        let ubam_eof = ubam.eof_block_status();
        let mut sources: Box<dyn Sources> = if self.same_order {
            Box::new(Stream::new(ubam))
        } else {
            Box::new(self.load_all(ubam)?)
        };
        let mut counts = CopyTagsCounts::default();
        let mut rec = Record::default();
        let mut buf = Vec::new();
        while aligned.read_record(&mut rec)? {
            let rr = rec.as_ref();
            counts.records += 1;
            let source = sources.find(self, rr.raw_name(), mate_bits(rr.flags()))?;
            let Some(source) = source else {
                counts.unmatched += 1;
                out.write_record(rr)?;
                continue;
            };
            match self.edit(rr, source)? {
                Some(editor) => {
                    buf.clear();
                    editor.encode_body_into(&mut buf)?;
                    out.write_record(RecordRef::from_bytes(&buf)?)?;
                    counts.tagged += 1;
                },
                None => out.write_record(rr)?,
            }
        }
        counts.eof_block_missing = aligned.eof_block_missing() || ubam_eof.eof_block_missing();
        Ok(counts)
    }

    fn load_all(&self, mut ubam: AnyReader) -> io::Result<Loaded> {
        let mut map: HashMap<Vec<u8>, Vec<(u16, Source)>> = HashMap::new();
        let mut rec = Record::default();
        while ubam.read_record(&mut rec)? {
            let rr = rec.as_ref();
            let mates = mate_bits(rr.flags());
            let source = self.source(rr)?;
            let group = map.entry(rr.raw_name().to_vec()).or_default();
            if group.iter().any(|(m, _)| *m == mates) {
                return Err(duplicate(rr.raw_name()));
            }
            group.push((mates, source));
        }
        Ok(Loaded(map))
    }

    /// Returns the edits for `rec`, or `None` if no tag is copied.
    fn edit<'r>(
        &self,
        rec: RecordRef<'r>,
        source: &Source,
    ) -> io::Result<Option<RecordEditor<'r>>> {
        let reverse = rec.flags().is_reverse_complemented();
        let seq_len = rec.sequence_len();
        let mut editor = RecordEditor::new(rec);
        let mut edited = false;
        let mut copied_mm = false;
        for (tag, value) in &source.tags {
            let tag = *tag;
            if !self.overwrite && rec.aux_get(tag)?.is_some() {
                continue;
            }
            let rev = self.reverse_tags.contains(&tag);
            let revcomp = self.reverse_complement_tags.contains(&tag);
            let value = if rev || revcomp {
                if per_base_len(value) != Some(seq_len) {
                    continue;
                }
                match (reverse, value) {
                    (false, _) => value.clone(),
                    (true, AuxValueBuf::String(s)) if revcomp => {
                        let mut s = s.clone();
                        reverse_complement_in_place(&mut s);
                        AuxValueBuf::String(s)
                    },
                    (true, v) => reversed(v),
                }
            } else {
                value.clone()
            };
            copied_mm |= tag == Tag::BASE_MODIFICATIONS;
            editor = editor.set_aux(tag, value);
            edited = true;
        }
        let mn = Tag::BASE_MODIFICATION_SEQUENCE_LENGTH;
        if copied_mm && !source.has_mn && (self.overwrite || rec.aux_get(mn)?.is_none()) {
            editor = editor.set_tag(mn, source.sequence_len);
        }
        Ok(edited.then_some(editor))
    }
}

/// Number of bases a per-base tag value describes: the length of a `Z` string or `B` array.
fn per_base_len(value: &AuxValueBuf) -> Option<usize> {
    match value {
        AuxValueBuf::String(s) => Some(s.len()),
        AuxValueBuf::Array(a) => Some(a.len()),
        _ => None,
    }
}

/// Reverses a `Z` string or `B` array; other values are returned unchanged.
fn reversed(value: &AuxValueBuf) -> AuxValueBuf {
    fn rev<T: Clone>(v: &[T]) -> Vec<T> {
        v.iter().rev().cloned().collect()
    }
    match value {
        AuxValueBuf::String(s) => AuxValueBuf::String(rev(s)),
        AuxValueBuf::Array(a) => AuxValueBuf::Array(match a {
            AuxArrayBuf::Int8(v) => AuxArrayBuf::Int8(rev(v)),
            AuxArrayBuf::UInt8(v) => AuxArrayBuf::UInt8(rev(v)),
            AuxArrayBuf::Int16(v) => AuxArrayBuf::Int16(rev(v)),
            AuxArrayBuf::UInt16(v) => AuxArrayBuf::UInt16(rev(v)),
            AuxArrayBuf::Int32(v) => AuxArrayBuf::Int32(rev(v)),
            AuxArrayBuf::UInt32(v) => AuxArrayBuf::UInt32(rev(v)),
            AuxArrayBuf::Float(v) => AuxArrayBuf::Float(rev(v)),
        }),
        other => other.clone(),
    }
}

/// Lookup of the uBAM record for an aligned record.
trait Sources {
    fn find(&mut self, copier: &CopyTags, name: &[u8], mates: u16) -> io::Result<Option<&Source>>;
}

/// Every uBAM record, by read name, with its mate flags.
struct Loaded(HashMap<Vec<u8>, Vec<(u16, Source)>>);

impl Sources for Loaded {
    fn find(&mut self, _: &CopyTags, name: &[u8], mates: u16) -> io::Result<Option<&Source>> {
        Ok(self
            .0
            .get(name)
            .and_then(|group| group.iter().find(|(m, _)| *m == mates))
            .map(|(_, s)| s))
    }
}

/// The uBAM read in step with the aligned input, one read name at a time.
struct Stream {
    reader: AnyReader,
    lookahead: Option<Record>,
    name: Vec<u8>,
    group: Vec<(u16, Source)>,
    started: bool,
}

impl Stream {
    fn new(reader: AnyReader) -> Self {
        Self {
            reader,
            lookahead: None,
            name: Vec::new(),
            group: Vec::new(),
            started: false,
        }
    }

    /// Reads the records of the next read name; returns `false` at the end of the uBAM.
    fn next_group(&mut self, copier: &CopyTags) -> io::Result<bool> {
        let first = match self.lookahead.take() {
            Some(rec) => rec,
            None => {
                let mut rec = Record::default();
                if !self.reader.read_record(&mut rec)? {
                    return Ok(false);
                }
                rec
            },
        };
        self.name.clear();
        self.name.extend_from_slice(first.as_ref().raw_name());
        self.group.clear();
        self.group.push((
            mate_bits(first.as_ref().flags()),
            copier.source(first.as_ref())?,
        ));
        self.started = true;
        let mut rec = first;
        while self.reader.read_record(&mut rec)? {
            let rr = rec.as_ref();
            if rr.raw_name() != self.name.as_slice() {
                self.lookahead = Some(rec);
                return Ok(true);
            }
            let mates = mate_bits(rr.flags());
            if self.group.iter().any(|(m, _)| *m == mates) {
                return Err(duplicate(rr.raw_name()));
            }
            self.group.push((mates, copier.source(rr)?));
        }
        Ok(true)
    }
}

impl Sources for Stream {
    fn find(&mut self, copier: &CopyTags, name: &[u8], mates: u16) -> io::Result<Option<&Source>> {
        while !(self.started && self.name == name) {
            if !self.next_group(copier)? {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "aligned record {} has no uBAM record at or after the current uBAM \
                         position; with same_order both inputs must list reads in the same order",
                        String::from_utf8_lossy(name)
                    ),
                ));
            }
        }
        Ok(self.group.iter().find(|(m, _)| *m == mates).map(|(_, s)| s))
    }
}
