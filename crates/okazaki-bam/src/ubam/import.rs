//! FASTQ to unaligned BAM conversion ([`FastqToUbam`]) as `samtools import` 1.24 does it.

use std::io::{self, Read, Write};
use std::path::Path;

use okazaki_fastq as fastq;
use okazaki_sam::{AsTag, AuxValueBuf, Flags, Header, SortOrder, Tag, parse_aux_text_field};

use super::{BamOutput, BamSink, TagSelection, bad_tag_key, bam_output_methods};
use crate::{RecordBuilder, Writer};

/// Counts reported by [`FastqToUbam`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct ImportCounts {
    /// Records written.
    pub records: u64,
    /// Whether a BGZF FASTQ input ended without the BGZF end-of-file marker block, so that it
    /// may have been cut short at a block boundary; see
    /// [`FastqToUbam::set_require_eof_block`].
    pub eof_block_missing: bool,
}

/// A read group: its `ID` and its other `@RG` fields.
type ReadGroup = (Vec<u8>, Vec<([u8; 2], Vec<u8>)>);

/// Converts FASTQ to unaligned BAM (uBAM) as `samtools import` 1.24 does.
///
/// - Input may be plain, BGZF, gzip or (with the `zstd` feature) Zstandard FASTQ, with line-wrapped
///   records; `-` reads standard input. It is parsed by `okazaki-fastq`.
/// - The read name ends at the first whitespace. A name ending in `/` and a digit loses those two
///   characters and sets flags as htslib does: `/1` gives READ1, `/2` READ2, any other digit both,
///   each with `0x1` (paired), `0x8` (mate unmapped) and `0x4` (unmapped), so `r/1` becomes `r`
///   with flag 77.
/// - [`run_paired`](Self::run_paired) reads R1 and R2 files in step, as `samtools import -1 -2`
///   does: R1 records get READ1 (unless the name suffix set a mate flag) and R2 records READ2, both
///   with `0x1` and `0x8`, and the files must hold the same number of records.
/// - The comment after the name is searched for SAM tags as `samtools import -T` does
///   ([`comment_tags`](Self::comment_tags); every tag by default, as with `-T '*'`): tokens that do
///   not look like `TAG:TYPE:VALUE` are skipped, a `Z` or `H` value runs to the next tab, and any
///   other value ends at whitespace, with the rest of the field up to the next tab skipped. Unlike
///   htslib, a value that does not parse (such as `XH:i:abc`, which htslib stores as `0`) or a `Z`
///   value that is not printable ASCII is skipped, a repeated tag keeps its first value, and with
///   [`casava`](Self::casava) the tags after the CASAVA token are all read (htslib starts reading
///   inside that token and can miss the first tag).
/// - The output path `-` writes to standard output.
/// - With [`casava`](Self::casava) (`samtools import -i`), a comment starting with an Illumina
///   CASAVA 1.8 token `<read>:<Y|N>:<control>:<barcode>` sets READ1 or READ2 from `<read>`, QC fail
///   (`0x200`) for `Y`, and stores a non-numeric barcode in the barcode tag (`BC`).
/// - Records have MAPQ 0, as htslib writes them. The header is `@HD VN:1.6 SO:unsorted GO:query`,
///   plus the read group and `@PG` lines when set. With a read group, every record gets an `RG:Z`
///   tag, replacing one from the comment.
/// - Base qualities must be Phred+33 (`!` to `~`); other bytes are an error.
#[derive(Debug, Clone)]
pub struct FastqToUbam {
    comment_tags: TagSelection,
    bad_tag_key: bool,
    casava: bool,
    barcode_tag: Tag,
    read_group: Option<ReadGroup>,
    bam_output: BamOutput,
}

impl Default for FastqToUbam {
    fn default() -> Self {
        Self {
            comment_tags: TagSelection::All,
            bad_tag_key: false,
            casava: false,
            barcode_tag: Tag::new(b'B', b'C'),
            read_group: None,
            bam_output: BamOutput::default(),
        }
    }
}

/// Converts a FASTQ file to an unaligned BAM file with the default settings of [`FastqToUbam`];
/// see [`FastqToUbam::run`].
///
/// # Errors
///
/// As for [`FastqToUbam::run`].
pub fn fastq_to_ubam(
    fastq_path: impl AsRef<Path>,
    bam_path: impl AsRef<Path>,
) -> io::Result<ImportCounts> {
    FastqToUbam::new().run(fastq_path, bam_path)
}

/// Which input a record comes from.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Role {
    Single,
    First,
    Second,
}

impl FastqToUbam {
    bam_output_methods!(
        "Decodes compressed FASTQ input on other threads (BGZF on `worker_count` threads, gzip on \
         one) and compresses the BAM output on `worker_count` threads. By default the input is \
         decoded and the output compressed on the calling thread."
    );

    /// Creates a converter that parses every SAM tag in the FASTQ comments, without CASAVA
    /// parsing or a read group.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Parses only the tags in `keys` from the FASTQ comments (`samtools import -T TAGLIST`). A
    /// key that is not 2 bytes long makes the conversion fail with
    /// [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn comment_tags<K: AsTag>(mut self, keys: impl IntoIterator<Item = K>) -> Self {
        match TagSelection::only(keys) {
            Some(tags) => self.comment_tags = tags,
            None => self.bad_tag_key = true,
        }
        self
    }

    /// Parses every tag in the FASTQ comments (the default; `samtools import -T '*'`).
    #[must_use]
    pub fn all_comment_tags(mut self) -> Self {
        self.comment_tags = TagSelection::All;
        self
    }

    /// Ignores the FASTQ comments (`samtools import` without `-T`).
    #[must_use]
    pub fn no_comment_tags(mut self) -> Self {
        self.comment_tags = TagSelection::None;
        self
    }

    /// Parses an Illumina CASAVA 1.8 token at the start of the comment (`samtools import -i`;
    /// default `false`).
    #[must_use]
    pub fn casava(mut self, enabled: bool) -> Self {
        self.casava = enabled;
        self
    }

    /// Sets the tag that stores CASAVA barcodes (default `BC`; `samtools import --barcode-tag`).
    /// A key that is not 2 bytes long makes the conversion fail with
    /// [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn barcode_tag(mut self, tag: impl AsTag) -> Self {
        match tag.to_tag() {
            Some(tag) => self.barcode_tag = tag,
            None => self.bad_tag_key = true,
        }
        self
    }

    /// Adds an `@RG` line with `ID:id` and `fields` to the header and an `RG:Z:id` tag to every
    /// record (`samtools import -r` / `-R`).
    #[must_use]
    pub fn read_group(
        mut self,
        id: impl Into<Vec<u8>>,
        fields: impl IntoIterator<Item = ([u8; 2], Vec<u8>)>,
    ) -> Self {
        self.read_group = Some((id.into(), fields.into_iter().collect()));
        self
    }

    /// Converts the FASTQ file at `fastq_path` (`-` for standard input) to an unaligned BAM file
    /// at `bam_path` (`-` for standard output), and returns the number of records written.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] for a tag key that is not 2 bytes long or a read
    /// group that the header rejects, [`io::ErrorKind::InvalidData`] for malformed FASTQ, a
    /// quality byte outside `!` to `~`, or a read name longer than 254 bytes, and any error from
    /// reading the input or writing the output, including [`io::ErrorKind::UnexpectedEof`] for
    /// BGZF input without the end-of-file marker block when
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block) is set.
    pub fn run(
        &self,
        fastq_path: impl AsRef<Path>,
        bam_path: impl AsRef<Path>,
    ) -> io::Result<ImportCounts> {
        let mut input = self.fastq_reader(fastq_path.as_ref())?;
        let mut out = self.create(bam_path.as_ref())?;
        let records = self.convert_single(&mut input, &mut out)?;
        out.finish()?.flush()?;
        Ok(ImportCounts {
            records,
            eof_block_missing: input.eof_block_missing(),
        })
    }

    /// Converts R1 and R2 FASTQ files read in step to one unaligned BAM file at `bam_path`, R1
    /// then R2 for each pair, and returns the number of records written. A missing BGZF
    /// end-of-file marker block in either input is reported.
    ///
    /// # Errors
    ///
    /// As for [`run`](Self::run), and [`io::ErrorKind::InvalidData`] if the files hold different
    /// numbers of records.
    pub fn run_paired(
        &self,
        r1_path: impl AsRef<Path>,
        r2_path: impl AsRef<Path>,
        bam_path: impl AsRef<Path>,
    ) -> io::Result<ImportCounts> {
        let mut r1 = self.fastq_reader(r1_path.as_ref())?;
        let mut r2 = self.fastq_reader(r2_path.as_ref())?;
        let mut out = self.create(bam_path.as_ref())?;
        let mut n = 0u64;
        let (mut a, mut b) = (fastq::Record::default(), fastq::Record::default());
        let mut scratch = Scratch::default();
        loop {
            match (r1.read_record(&mut a)?, r2.read_record(&mut b)?) {
                (true, true) => {
                    self.write_record(a.as_ref(), Role::First, &mut scratch, &mut out)?;
                    self.write_record(b.as_ref(), Role::Second, &mut scratch, &mut out)?;
                    n += 2;
                },
                (false, false) => break,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "input files with differing number of records",
                    ));
                },
            }
        }
        out.finish()?.flush()?;
        Ok(ImportCounts {
            records: n,
            eof_block_missing: r1.eof_block_missing() || r2.eof_block_missing(),
        })
    }

    /// Converts FASTQ read from `input` (plain or compressed) to unaligned BAM written to
    /// `output`, and returns the counts and `output`.
    ///
    /// `output` is taken by value, unlike the borrowed outputs of
    /// [`BamToFastq::write`](super::BamToFastq::write): the BAM writer may compress on background
    /// threads, which need a `'static` writer.
    ///
    /// # Errors
    ///
    /// As for [`run`](Self::run).
    pub fn write<R, W>(&self, input: R, output: W) -> io::Result<(ImportCounts, W)>
    where
        R: Read + Send + 'static,
        W: Write + Send + 'static,
    {
        let mut reader = self.fastq_builder()?.build_from_reader(input)?;
        let mut out = self.bam_output.create_on(output, &self.header()?)?;
        let records = self.convert_single(&mut reader, &mut out)?;
        let counts = ImportCounts {
            records,
            eof_block_missing: reader.eof_block_missing(),
        };
        Ok((counts, out.finish()?))
    }

    fn fastq_builder(&self) -> io::Result<fastq::ReaderBuilder> {
        if self.bad_tag_key {
            return Err(bad_tag_key());
        }
        let mut builder = fastq::ReaderBuilder::new()
            .set_multiline(true)
            .set_require_eof_block(self.bam_output.require_eof_block);
        if let Some(n) = self.bam_output.worker_count {
            builder = builder.set_worker_count(n);
        }
        Ok(builder)
    }

    fn fastq_reader(&self, path: &Path) -> io::Result<fastq::Reader<Box<dyn Read + Send>>> {
        let builder = self.fastq_builder()?;
        if path == Path::new("-") {
            builder.build_from_reader(io::stdin())
        } else {
            builder.build_from_path(path)
        }
    }

    fn header(&self) -> io::Result<Header> {
        let mut header = Header::new();
        header.set_sort_order(SortOrder::Unsorted);
        if let Some(hd) = header.hd_mut() {
            hd.set(*b"GO", b"query".to_vec());
        }
        if let Some((id, fields)) = &self.read_group {
            header.add_read_group(id.clone(), fields.iter().cloned())?;
        }
        self.bam_output.add_program(&mut header)?;
        Ok(header)
    }

    fn create(&self, path: &Path) -> io::Result<BamSink> {
        self.bam_output.create_output(path, &self.header()?)
    }

    fn convert_single<R: Read, W: Write>(
        &self,
        input: &mut fastq::Reader<R>,
        out: &mut Writer<W>,
    ) -> io::Result<u64> {
        let mut rec = fastq::Record::default();
        let mut scratch = Scratch::default();
        let mut n = 0u64;
        while input.read_record(&mut rec)? {
            self.write_record(rec.as_ref(), Role::Single, &mut scratch, out)?;
            n += 1;
        }
        Ok(n)
    }

    fn write_record<W: Write>(
        &self,
        rec: fastq::RecordRef<'_>,
        role: Role,
        scratch: &mut Scratch,
        out: &mut Writer<W>,
    ) -> io::Result<()> {
        let head = rec.head();
        let name_end = head.iter().position(|&b| is_space(b)).unwrap_or(head.len());
        let mut name = &head[..name_end];
        let comment_start = head[name_end..]
            .iter()
            .position(|&b| !is_space(b))
            .map_or(head.len(), |i| name_end + i);
        let mut comment = &head[comment_start..];

        let paired = Flags::SEGMENTED | Flags::MATE_UNMAPPED;
        let mut flags = Flags::UNMAPPED;
        if name.len() > 2 && name[name.len() - 2] == b'/' && name[name.len() - 1].is_ascii_digit() {
            flags |= paired | mate_flags(name[name.len() - 1]);
            name = &name[..name.len() - 2];
        }

        scratch.tags.clear();
        if self.casava
            && let Some(token) = parse_casava(comment)
        {
            flags |= paired | mate_flags(token.read);
            if token.qc_fail {
                flags |= Flags::QC_FAIL;
            }
            if let Some(barcode) = token.barcode {
                let value = AuxValueBuf::String(barcode.to_vec());
                if value.validate().is_ok() {
                    scratch.tags.push((self.barcode_tag, value));
                }
            }
            comment = &comment[token.len..];
        }
        if !self.comment_tags.is_none() {
            parse_comment_tags(comment, &self.comment_tags, &mut scratch.tags);
        }

        match role {
            Role::Single => {},
            Role::First => {
                if !flags.intersects(Flags::FIRST_SEGMENT | Flags::LAST_SEGMENT) {
                    flags |= Flags::FIRST_SEGMENT;
                }
                flags |= paired;
            },
            Role::Second => flags |= paired | Flags::LAST_SEGMENT,
        }

        rec.decode_quality_scores_into(&mut scratch.qual)
            .map_err(|pos| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "FASTQ record {}: quality byte {} at position {pos} is not Phred+33",
                        String::from_utf8_lossy(name),
                        rec.quality_scores()[pos]
                    ),
                )
            })?;

        let mut builder = RecordBuilder::new()
            .set_name(name)
            .set_flags(flags)
            .set_mapping_quality(Some(0))
            .set_sequence(rec.sequence())
            .set_quality_scores(&scratch.qual);
        for (tag, value) in scratch.tags.drain(..) {
            builder = builder.push_aux(tag, value);
        }
        if let Some((id, _)) = &self.read_group {
            builder = builder.set_aux(Tag::READ_GROUP, AuxValueBuf::String(id.clone()));
        }
        scratch.record.clear();
        builder.encode_into(&mut scratch.record).map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("FASTQ record {}: {e}", String::from_utf8_lossy(name)),
            )
        })?;
        out.write_record(crate::RecordRef::from_bytes(&scratch.record)?)
    }
}

/// Buffers reused across records.
#[derive(Default)]
struct Scratch {
    tags: Vec<(Tag, AuxValueBuf)>,
    qual: Vec<u8>,
    record: Vec<u8>,
}

/// C `isspace`: space, tab, newline, vertical tab, form feed and carriage return.
fn is_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// READ1 for `1`, READ2 for `2`, and both for any other read number, as htslib sets them.
fn mate_flags(read: u8) -> Flags {
    match read {
        b'1' => Flags::FIRST_SEGMENT,
        b'2' => Flags::LAST_SEGMENT,
        _ => Flags::FIRST_SEGMENT | Flags::LAST_SEGMENT,
    }
}

/// An Illumina CASAVA 1.8 comment token `<read>:<Y|N>:<control>:<barcode>`.
struct Casava<'a> {
    read: u8,
    qc_fail: bool,
    barcode: Option<&'a [u8]>,
    /// Length of the token in the comment.
    len: usize,
}

/// Parses a CASAVA token at the start of `comment` with htslib's test: more than 6 bytes, a
/// digit, `:`, any byte, `:`, decimal digits, `:`. A barcode starting with a digit is not kept.
fn parse_casava(comment: &[u8]) -> Option<Casava<'_>> {
    if comment.len() <= 6
        || !comment[0].is_ascii_digit()
        || comment[1] != b':'
        || comment[3] != b':'
    {
        return None;
    }
    let digits = comment[4..]
        .iter()
        .take_while(|b| b.is_ascii_digit())
        .count();
    let colon = 4 + digits;
    if digits == 0 || comment.get(colon) != Some(&b':') {
        return None;
    }
    let rest = &comment[colon + 1..];
    let token_end = rest.iter().position(|&b| is_space(b)).unwrap_or(rest.len());
    let barcode = (!rest.first().is_some_and(u8::is_ascii_digit)).then_some(&rest[..token_end]);
    Some(Casava {
        read: comment[0],
        qc_fail: comment[2] == b'Y',
        barcode: barcode.filter(|b| !b.is_empty()),
        len: colon + 1 + token_end,
    })
}

/// Appends the SAM tags found in a FASTQ comment to `out`, as `samtools import -T` finds them;
/// see [`FastqToUbam`] for the rules.
pub(crate) fn parse_comment_tags(
    comment: &[u8],
    selection: &TagSelection,
    out: &mut Vec<(Tag, AuxValueBuf)>,
) {
    let c = comment;
    let n = c.len();
    let skip_token = |q: &mut usize| {
        while *q < n && !is_space(c[*q]) {
            *q += 1;
        }
        while *q < n && is_space(c[*q]) {
            *q += 1;
        }
    };
    let after_tab = |from: usize| {
        c[from..]
            .iter()
            .position(|&b| b == b'\t')
            .map_or(n, |i| from + i + 1)
    };
    let mut field = Vec::new();
    let mut q = 0usize;
    while q < n {
        if n - q < 5 {
            break;
        }
        if c[q] < b'!' || c[q + 1] < b'!' || c[q + 2] != b':' || c[q + 4] != b':' {
            skip_token(&mut q);
            continue;
        }
        let tag = Tag::new(c[q], c[q + 1]);
        if !selection.contains(tag) {
            q = after_tab(q);
            continue;
        }
        let v = q + 5;
        let (ty, value_end, next) = match c[q + 3] {
            ty @ (b'Z' | b'H') => {
                let end = c[v..].iter().position(|&b| b == b'\t').map_or(n, |i| v + i);
                (ty, end, (end + 1).min(n))
            },
            ty => {
                if v >= n || c[v] <= b'\t' {
                    skip_token(&mut q);
                    continue;
                }
                let ty = match ty {
                    b'a' | b'c' | b'C' => b'A',
                    b'I' => b'i',
                    t => t,
                };
                let end = if ty == b'A' {
                    v + 1
                } else {
                    c[v..]
                        .iter()
                        .position(|&b| is_space(b))
                        .map_or(n, |i| v + i)
                };
                (ty, end, after_tab(end))
            },
        };
        field.clear();
        field.extend_from_slice(&c[q..q + 2]);
        field.push(b':');
        field.push(ty);
        field.push(b':');
        field.extend_from_slice(&c[v..value_end]);
        match parse_aux_text_field(&field) {
            Ok((tag, value)) => {
                if !out.iter().any(|(t, _)| *t == tag) {
                    out.push((tag, value));
                }
                q = next;
            },
            Err(_) => skip_token(&mut q),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tags(comment: &str, selection: &TagSelection) -> String {
        let mut out = Vec::new();
        parse_comment_tags(comment.as_bytes(), selection, &mut out);
        let mut text = Vec::new();
        for (tag, value) in &out {
            if !text.is_empty() {
                text.push(b' ');
            }
            okazaki_sam::format_aux_buf_text(&mut text, *tag, value);
        }
        String::from_utf8(text).unwrap()
    }

    #[test]
    fn comment_tags_follow_samtools_import() {
        // Expected values from `samtools import -T '*'` 1.24 on the same comments.
        let all = TagSelection::All;
        assert_eq!(tags("RG:Z:rgA\trq:f:0.995", &all), "RG:Z:rgA rq:f:0.995");
        assert_eq!(tags("1:N:0:ATCACG", &all), "");
        assert_eq!(tags("1:N:0:ATCACG\tXA:i:1", &all), "XA:i:1");
        assert_eq!(tags("BC:Z:AAA\tXa:i:300", &all), "BC:Z:AAA Xa:i:300");
        assert_eq!(
            tags("2:Y:0:ATCACG XB:i:2 junk XC:Z:x y\tXD:i:4", &all),
            "XB:i:2 XD:i:4"
        );
        assert_eq!(tags("XF:f:1.5 1:N", &all), "XF:f:1.5");
        assert_eq!(
            tags(
                "XG:i:300 foo\tXI:B:c,1,2\tXJ:Z:\tXK:H:0A\tXL:A:q\tXM:i:-5\tXA:i:1",
                &all
            ),
            "XG:i:300 XI:B:c,1,2 XJ:Z: XK:H:0A XL:A:q XM:i:-5 XA:i:1"
        );
        let only = TagSelection::Only(vec![Tag::new(b'X', b'A'), Tag::new(b'X', b'G')]);
        assert_eq!(tags("1:N:0:ATCACG\tXA:i:1", &only), "XA:i:1");
        assert_eq!(tags("2:Y:0:ATCACG XB:i:2 junk XC:Z:x y\tXD:i:4", &only), "");
        assert_eq!(
            tags("XG:i:300 foo\tXH:i:1\tXA:i:1", &only),
            "XG:i:300 XA:i:1"
        );
    }

    #[test]
    fn invalid_and_repeated_tags_are_skipped() {
        let all = TagSelection::All;
        assert_eq!(tags("XH:i:abc\tXA:i:1\tXA:i:2", &all), "XA:i:1");
    }

    #[test]
    fn casava_tokens() {
        let t = parse_casava(b"2:Y:0:ATCACG XB:i:2").unwrap();
        assert_eq!(
            (t.read, t.qc_fail, t.barcode),
            (b'2', true, Some(&b"ATCACG"[..]))
        );
        assert_eq!(t.len, 12);
        let t = parse_casava(b"1:N:0:1 XE:i:5").unwrap();
        assert_eq!(t.barcode, None);
        assert!(parse_casava(b"XA:i:1").is_none());
        assert!(parse_casava(b"1:N:0").is_none());
    }
}
