//! Splitting a BAM file by read group or tag value ([`SplitBy`]) as `samtools split` 1.24 does.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufWriter};
use std::path::{Path, PathBuf};

use okazaki_bgzf::AnyWriter;
use okazaki_sam::{AsTag, AuxValue, Header, HeaderRecord, Tag};

use super::{BamOutput, bad_tag_key, bam_output_methods};
use crate::open::open_path;
use crate::{Record, RecordRef, Writer};

/// Buffer of each split output file, kept small because up to
/// [`max_outputs`](SplitBy::max_outputs) files are open at once.
const SPLIT_BUF: usize = 64 * 1024;

/// How [`SplitBy`] names its output files.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SplitFileNames {
    /// `<prefix>_<index>.bam`, where the index is the position of the `@RG` line in the header
    /// or the number of values seen before (`samtools split -f '%*_%#.%.'`, the default when
    /// splitting by read group).
    Index,
    /// `<prefix>_<value>.bam` (`samtools split -f '%*_%!.%.'`, the default when splitting by a
    /// tag), with bytes of the value other than ASCII letters, digits, `-`, `_` and `.` replaced
    /// by `_`, which samtools does not do. A name already taken, compared without regard to
    /// case, gets `_2`, `_3`, ... before `.bam`, so distinct values never share a file.
    Value,
}

/// One output file of [`SplitBy`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct SplitOutput {
    /// Path of the file.
    pub path: PathBuf,
    /// Records written to it.
    pub records: u64,
    /// Index of the file in creation order (the `%#` of `samtools split`).
    pub index: usize,
}

/// The files written by [`SplitBy`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct SplitSummary {
    /// Output for each read group ID or tag value, ordered by value.
    pub outputs: BTreeMap<Vec<u8>, SplitOutput>,
    /// Output for records without a value that has a file, if any record went there.
    pub unaccounted: Option<SplitOutput>,
    /// Whether the BGZF input ended without the BGZF end-of-file marker block, so that it may
    /// have been cut short at a block boundary; see [`SplitBy::set_require_eof_block`].
    pub eof_block_missing: bool,
}

/// What [`SplitBy`] splits on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Key {
    /// The `RG` tag, with one file per `@RG` line of the header.
    ReadGroup,
    /// Any tag; `RG` here also opens files for values without an `@RG` line.
    Tag(Tag),
}

/// Splits a BAM file into one file per read group or tag value, as `samtools split` 1.24 does.
///
/// - [`SplitBy::read_group`] opens one file per `@RG` line, before reading records, even for read
///   groups without records; records whose `RG` has no `@RG` line are unaccounted (`samtools
///   split`).
/// - [`SplitBy::tag`] opens a file for each new value of the tag (`samtools split -d TAG`). A `Z`
///   or `H` value is used as is, an integer as its decimal digits; records with another type or
///   without the tag are unaccounted. Splitting by `RG` this way also opens the files of the `@RG`
///   lines first, and gives new values a file too.
/// - At most [`max_outputs`](Self::max_outputs) files are opened (100 by default, as `samtools
///   split -M`; at least the number of `@RG` lines when splitting by read group); records of
///   further values are unaccounted.
/// - Unaccounted records go to `<prefix>_unaccounted.bam`, created when the first one is written
///   ([`unaccounted`](Self::unaccounted); with `false` they are an error, as without `samtools
///   split -u`).
/// - Headers: a file for a read group in the header keeps only that `@RG` line; a file for an `RG`
///   value without an `@RG` line has no `@RG` lines; a file for another tag and the unaccounted
///   file keep the whole header. Each gets the `@PG` line when set.
/// - The input is inflated on [`worker_count`](Self::worker_count) threads; outputs are compressed
///   on the calling thread.
///
/// ```
/// use okazaki_bam::RecordBuilder;
/// use okazaki_bam::ubam::{SplitBy, SplitFileNames};
/// use okazaki_sam::Header;
///
/// let dir = std::env::temp_dir().join(format!("okazaki-split-doc-{}", std::process::id()));
/// let input = dir.join("cells.bam");
/// std::fs::create_dir_all(&dir)?;
/// let mut writer = okazaki_bam::Writer::from_path(&input)?;
/// writer.write_header(&Header::new())?;
/// for (name, cb) in [("r1", Some("AAAC-1")), ("r2", Some("aaac-1")), ("r3", None)] {
///     let mut record = RecordBuilder::new().set_name(name).set_sequence("ACGT");
///     if let Some(cb) = cb {
///         record = record.set_tag("CB", cb);
///     }
///     writer.write_record(record.build()?.as_ref())?;
/// }
/// writer.finish()?;
///
/// let summary = SplitBy::tag("CB").run(&input, &dir)?;
/// assert_eq!(
///     summary.outputs[&b"AAAC-1"[..]].path,
///     dir.join("cells_AAAC-1.bam")
/// );
/// assert_eq!(
///     summary.outputs[&b"aaac-1"[..]].path,
///     dir.join("cells_aaac-1_2.bam")
/// );
/// assert_eq!(summary.unaccounted.unwrap().records, 1);
///
/// let summary = SplitBy::tag("CB")
///     .file_names(SplitFileNames::Index)
///     .unaccounted(false)
///     .run(&input, &dir);
/// assert!(summary.is_err());
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct SplitBy {
    key: Key,
    bad_tag_key: bool,
    file_names: Option<SplitFileNames>,
    prefix: Option<String>,
    max_outputs: usize,
    unaccounted: bool,
    bam_output: BamOutput,
}

/// Splits a BAM file by the value of `tag` with the default settings of [`SplitBy`]; see
/// [`SplitBy::tag`].
///
/// # Errors
///
/// As for [`SplitBy::run`].
pub fn split_by_tag(
    bam_path: impl AsRef<Path>,
    out_dir: impl AsRef<Path>,
    tag: impl AsTag,
) -> io::Result<SplitSummary> {
    SplitBy::tag(tag).run(bam_path, out_dir)
}

/// Splits a BAM file by read group with the default settings of [`SplitBy`]; see
/// [`SplitBy::read_group`].
///
/// # Errors
///
/// As for [`SplitBy::run`].
pub fn split_by_read_group(
    bam_path: impl AsRef<Path>,
    out_dir: impl AsRef<Path>,
) -> io::Result<SplitSummary> {
    SplitBy::read_group().run(bam_path, out_dir)
}

/// One open output file.
struct Output {
    value: Vec<u8>,
    path: PathBuf,
    writer: Writer<AnyWriter<BufWriter<File>>>,
    records: u64,
}

impl SplitBy {
    bam_output_methods!(
        "Inflates the BAM input on `worker_count` threads (one per available CPU by default). \
         The outputs, one per value, are compressed on the calling thread."
    );

    fn with_key(key: Key) -> Self {
        Self {
            key,
            bad_tag_key: false,
            file_names: None,
            prefix: None,
            max_outputs: 100,
            unaccounted: true,
            bam_output: BamOutput::default(),
        }
    }

    /// Splits by read group (`samtools split`).
    #[must_use]
    pub fn read_group() -> Self {
        Self::with_key(Key::ReadGroup)
    }

    /// Splits by the value of `tag` (`samtools split -d TAG`). A key that is not 2 bytes long
    /// makes the run fail with [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn tag(tag: impl AsTag) -> Self {
        match tag.to_tag() {
            Some(tag) => Self::with_key(Key::Tag(tag)),
            None => Self {
                bad_tag_key: true,
                ..Self::with_key(Key::ReadGroup)
            },
        }
    }

    /// Sets how output files are named (default [`SplitFileNames::Index`] when splitting by
    /// read group, [`SplitFileNames::Value`] when splitting by a tag, as in `samtools split`).
    #[must_use]
    pub fn file_names(mut self, names: SplitFileNames) -> Self {
        self.file_names = Some(names);
        self
    }

    /// Sets the prefix of the output file names (default: the input file name without its last
    /// extension, `stdin` for `-`).
    #[must_use]
    pub fn prefix(mut self, prefix: impl Into<String>) -> Self {
        self.prefix = Some(prefix.into());
        self
    }

    /// Sets the most output files opened, apart from the unaccounted file (default 100).
    #[must_use]
    pub fn max_outputs(mut self, max: usize) -> Self {
        self.max_outputs = max;
        self
    }

    /// Sets whether unaccounted records go to `<prefix>_unaccounted.bam` (default `true`) or
    /// are an error.
    #[must_use]
    pub fn unaccounted(mut self, enabled: bool) -> Self {
        self.unaccounted = enabled;
        self
    }

    /// Splits the BAM file at `bam_path` (`-` for standard input) into files in `out_dir`,
    /// which is created if needed. Existing files of the same names are replaced.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] for a tag key that is not 2 bytes long,
    /// [`io::ErrorKind::InvalidData`] for an unaccounted record when
    /// [`unaccounted`](Self::unaccounted) is `false`, and any error from reading the input or
    /// creating or writing an output.
    pub fn run(
        &self,
        bam_path: impl AsRef<Path>,
        out_dir: impl AsRef<Path>,
    ) -> io::Result<SplitSummary> {
        if self.bad_tag_key {
            return Err(bad_tag_key());
        }
        let bam_path = bam_path.as_ref();
        let dir = out_dir.as_ref();
        fs::create_dir_all(dir)?;
        let (mut reader, header) = open_path(bam_path, self.bam_output.input())?;
        let prefix = self.prefix.clone().unwrap_or_else(|| {
            if bam_path == Path::new("-") {
                "stdin".to_owned()
            } else {
                bam_path
                    .file_stem()
                    .map_or_else(|| "split".to_owned(), |s| s.to_string_lossy().into_owned())
            }
        });
        let writer_settings = BamOutput {
            worker_count: None,
            ..self.bam_output.clone()
        };

        let mut names = Names::default();
        let unaccounted_path = dir.join(names.reserve(&format!("{prefix}_unaccounted")));
        let (tag, is_rg, opens_new) = match self.key {
            Key::ReadGroup => (Tag::READ_GROUP, true, false),
            Key::Tag(tag) => (tag, tag == Tag::READ_GROUP, true),
        };

        let mut outputs: Vec<Output> = Vec::new();
        let mut lookup: HashMap<Vec<u8>, usize> = HashMap::new();
        let mut max = self.max_outputs;
        if is_rg {
            let ids: Vec<Vec<u8>> = header
                .read_groups()
                .filter_map(|rg| rg.get(b"ID").map(<[u8]>::to_vec))
                .collect();
            max = max.max(ids.len());
            for id in ids {
                if lookup.contains_key(&id) {
                    continue;
                }
                let mut out_header = header.clone();
                out_header.retain_records(|r| r.kind() != *b"RG" || r.get(b"ID") == Some(&id));
                self.open(
                    &mut outputs,
                    &mut lookup,
                    &mut names,
                    dir,
                    &prefix,
                    id,
                    &out_header,
                    &writer_settings,
                )?;
            }
        }

        let mut unaccounted: Option<Output> = None;
        let mut rec = Record::default();
        let mut value = Vec::new();
        while reader.read_record(&mut rec)? {
            let rr = rec.as_ref();
            let has_value = split_value(rr, tag, &mut value)?;
            let mut idx = if has_value {
                lookup.get(&value).copied()
            } else {
                None
            };
            if idx.is_none() && has_value && opens_new && outputs.len() < max {
                let mut out_header = header.clone();
                if is_rg {
                    out_header.retain_records(|r: &HeaderRecord| r.kind() != *b"RG");
                }
                idx = Some(self.open(
                    &mut outputs,
                    &mut lookup,
                    &mut names,
                    dir,
                    &prefix,
                    value.clone(),
                    &out_header,
                    &writer_settings,
                )?);
            }
            let out = match idx {
                Some(i) => &mut outputs[i],
                None => {
                    if !self.unaccounted {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "record {} has no {tag} value with an output file",
                                String::from_utf8_lossy(rr.raw_name())
                            ),
                        ));
                    }
                    if unaccounted.is_none() {
                        let mut out_header = header.clone();
                        writer_settings.add_program(&mut out_header)?;
                        unaccounted = Some(Output {
                            value: Vec::new(),
                            writer: writer_settings.create(
                                &unaccounted_path,
                                &out_header,
                                SPLIT_BUF,
                            )?,
                            path: unaccounted_path.clone(),
                            records: 0,
                        });
                    }
                    unaccounted.as_mut().expect("created above")
                },
            };
            out.writer.write_record(rr)?;
            out.records += 1;
        }

        let mut summary = SplitSummary::default();
        for (index, out) in outputs.into_iter().enumerate() {
            out.writer.finish()?;
            summary.outputs.insert(
                out.value,
                SplitOutput {
                    path: out.path,
                    records: out.records,
                    index,
                },
            );
        }
        if let Some(out) = unaccounted {
            out.writer.finish()?;
            summary.unaccounted = Some(SplitOutput {
                path: out.path,
                records: out.records,
                index: summary.outputs.len(),
            });
        }
        summary.eof_block_missing = reader.eof_block_missing();
        Ok(summary)
    }

    /// Opens the output for `value` and returns its index.
    #[allow(clippy::too_many_arguments)]
    fn open(
        &self,
        outputs: &mut Vec<Output>,
        lookup: &mut HashMap<Vec<u8>, usize>,
        names: &mut Names,
        dir: &Path,
        prefix: &str,
        value: Vec<u8>,
        header: &Header,
        settings: &BamOutput,
    ) -> io::Result<usize> {
        let index = outputs.len();
        let names_by = self.file_names.unwrap_or(match self.key {
            Key::ReadGroup => SplitFileNames::Index,
            Key::Tag(_) => SplitFileNames::Value,
        });
        let stem = match names_by {
            SplitFileNames::Index => format!("{prefix}_{index}"),
            SplitFileNames::Value => format!("{prefix}_{}", sanitize(&value)),
        };
        let path = dir.join(names.reserve(&stem));
        let mut header = header.clone();
        settings.add_program(&mut header)?;
        let writer = settings.create(&path, &header, SPLIT_BUF)?;
        lookup.insert(value.clone(), index);
        outputs.push(Output {
            value,
            path,
            writer,
            records: 0,
        });
        Ok(index)
    }
}

/// Writes the split value of `rec` into `out` and returns `true`, or returns `false` if the tag
/// is absent or of a type that does not split (`A`, `f`, `B`).
fn split_value(rec: RecordRef<'_>, tag: Tag, out: &mut Vec<u8>) -> io::Result<bool> {
    out.clear();
    match rec.aux_get(tag)? {
        Some(AuxValue::String(s) | AuxValue::Hex(s)) => out.extend_from_slice(s),
        Some(v) => match v.as_int() {
            Some(n) => out.extend_from_slice(n.to_string().as_bytes()),
            None => return Ok(false),
        },
        None => return Ok(false),
    }
    Ok(true)
}

/// Replaces bytes other than ASCII letters, digits, `-`, `_` and `.` with `_`.
fn sanitize(value: &[u8]) -> String {
    value
        .iter()
        .map(|&b| {
            if b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.') {
                char::from(b)
            } else {
                '_'
            }
        })
        .collect()
}

/// File names taken so far, compared without regard to case.
#[derive(Default)]
struct Names(HashSet<String>);

impl Names {
    /// Returns `<stem>.bam`, or `<stem>_<n>.bam` with the smallest `n >= 2` not taken, and
    /// marks it taken.
    fn reserve(&mut self, stem: &str) -> String {
        let mut name = format!("{stem}.bam");
        let mut n = 2usize;
        while !self.0.insert(name.to_ascii_lowercase()) {
            name = format!("{stem}_{n}.bam");
            n += 1;
        }
        name
    }
}
