//! Record walking and sort checks shared by the tabix and CSI builders, and the tabix
//! reference builder.
//!
//! Coordinates are 0-based and intervals half-open. Bin arithmetic comes from
//! `okazaki_csi::binning`; tabix uses `min_shift = 14` and `depth = 5`.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{self, BufRead, Read};

use okazaki_bgzf::VirtualPosition;
use okazaki_csi::Chunk;
use okazaki_csi::binning::reg2bin;

use crate::tabix::Config;

/// Bit of the tabix `format` field marking 0-based, half-open coordinates (as in BED).
pub(crate) const ZERO_BASED: i32 = 0x10000;

/// Tabix `format` value for VCF.
pub(crate) const FORMAT_VCF: i32 = 2;

/// Tabix `format` value for SAM.
pub(crate) const FORMAT_SAM: i32 = 1;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Accumulates the bins and linear windows of one reference sequence from records in file
/// order.
#[derive(Debug, Default)]
pub(crate) struct ReferenceBuilder {
    /// Chunks by bin; consecutive records of a bin share one chunk.
    pub(crate) bins: BTreeMap<u32, Vec<Chunk>>,
    /// Virtual position of the first record overlapping each `2^min_shift`-base window.
    windows: Vec<Option<VirtualPosition>>,
    /// Virtual position of the first record.
    pub(crate) start: VirtualPosition,
    /// Virtual position just past the last record.
    pub(crate) end: VirtualPosition,
    /// Number of records.
    pub(crate) count: u64,
}

impl ReferenceBuilder {
    /// Adds a record covering `[beg, end)` (with `end > beg`) stored at virtual positions
    /// `start..stop`.
    pub(crate) fn push(
        &mut self,
        beg: u64,
        end: u64,
        start: VirtualPosition,
        stop: VirtualPosition,
        min_shift: u8,
        depth: u8,
    ) {
        if self.count == 0 {
            self.start = start;
        }
        self.end = stop;
        self.count += 1;
        let chunks = self
            .bins
            .entry(reg2bin(beg, end, min_shift, depth))
            .or_default();
        match chunks.last_mut() {
            Some(last) if last.end == start => last.end = stop,
            _ => chunks.push(Chunk::new(start, stop)),
        }
        // Window indices are below the coordinate limit of the scheme shifted by `min_shift`,
        // which the callers keep within the address space.
        let first = (beg >> min_shift) as usize;
        let last = ((end - 1) >> min_shift) as usize;
        if self.windows.len() <= last {
            self.windows.resize(last + 1, None);
        }
        for w in &mut self.windows[first..=last] {
            w.get_or_insert(start);
        }
    }

    /// Replaces the virtual position `from` with `to` where it ends a chunk or the reference's
    /// record span (matching the virtual position seen after flushing a BGZF block).
    pub(crate) fn replace_end(&mut self, from: VirtualPosition, to: VirtualPosition) {
        if self.count > 0 && self.end == from {
            self.end = to;
        }
        for chunks in self.bins.values_mut() {
            for chunk in chunks {
                if chunk.end == from {
                    chunk.end = to;
                }
            }
        }
    }

    /// The linear index: for each window, the virtual position of the first record overlapping
    /// it, or of the nearest earlier window when no record overlaps it. Windows before the first
    /// record take the position of the first record.
    pub(crate) fn linear_index(&self) -> Vec<VirtualPosition> {
        let mut prev = self.start;
        self.windows
            .iter()
            .map(|w| {
                prev = w.unwrap_or(prev);
                prev
            })
            .collect()
    }
}

/// Tracks reference order and position order of records, reporting unsorted input.
#[derive(Debug, Default)]
pub(crate) struct SortCheck {
    /// Reference IDs already seen.
    seen: HashSet<usize>,
    last: Option<(usize, u64)>,
}

impl SortCheck {
    /// Checks a record of reference `tid` starting at 0-based `beg`. `describe` names the record
    /// for the error message, given the reference ID and the previous start.
    pub(crate) fn check(
        &mut self,
        tid: usize,
        beg: u64,
        describe: impl FnOnce(Option<u64>) -> String,
    ) -> io::Result<()> {
        match self.last {
            Some((last_tid, last_beg)) if last_tid == tid => {
                if beg < last_beg {
                    return Err(invalid(format!(
                        "unsorted input: {} (sort by position before indexing)",
                        describe(Some(last_beg))
                    )));
                }
            },
            _ => {
                if !self.seen.insert(tid) {
                    return Err(invalid(format!(
                        "unsorted input: {} starts a second block of its sequence (records of a \
                         sequence must be contiguous)",
                        describe(None)
                    )));
                }
            },
        }
        self.last = Some((tid, beg));
        Ok(())
    }
}

/// Sequence names in order of first appearance, with a map from name to reference ID.
#[derive(Debug, Default)]
pub(crate) struct SequenceNames {
    names: Vec<String>,
    ids: HashMap<String, usize>,
}

impl SequenceNames {
    /// Returns the reference ID of `name`, adding it as the next ID when it is new.
    pub(crate) fn id(&mut self, name: &str) -> usize {
        match self.names.last() {
            Some(last) if last == name => self.names.len() - 1,
            _ => match self.ids.get(name) {
                Some(&id) => id,
                None => {
                    let id = self.names.len();
                    self.names.push(name.to_owned());
                    self.ids.insert(name.to_owned(), id);
                    id
                },
            },
        }
    }

    /// Returns the names, indexed by reference ID.
    pub(crate) fn into_names(self) -> Vec<String> {
        self.names
    }
}

/// One indexed line of a tab-delimited file.
#[derive(Debug, Clone, Copy)]
pub(crate) struct LineRecord {
    /// Reference ID: the order of first appearance of the sequence name.
    pub(crate) tid: usize,
    /// 0-based start.
    pub(crate) beg: u64,
    /// 0-based exclusive end, greater than `beg`.
    pub(crate) end: u64,
    /// Virtual position of the line.
    pub(crate) start: VirtualPosition,
    /// Virtual position just past the line.
    pub(crate) stop: VirtualPosition,
}

/// Returns column `col` (1-based) of a tab-separated line.
pub(crate) fn column(line: &[u8], col: i32) -> Option<&[u8]> {
    let i = usize::try_from(col).ok()?.checked_sub(1)?;
    line.split(|&b| b == b'\t').nth(i)
}

fn parse_i64(field: &[u8]) -> Option<i64> {
    std::str::from_utf8(field).ok()?.parse().ok()
}

/// Parses the leading integer of `s` as C `strtoll` does: optional leading whitespace, an optional
/// sign, then digits. With `auto_base` the base follows the prefix (`0x` hexadecimal, `0` octal,
/// otherwise decimal), as with base 0; without it the base is 10. Returns 0 when there are no
/// digits and saturates on overflow.
fn c_strtoll(s: &[u8], auto_base: bool) -> i64 {
    let mut i = s
        .iter()
        .position(|&b| !matches!(b, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c))
        .unwrap_or(s.len());
    let negative = match s.get(i) {
        Some(b'-') => {
            i += 1;
            true
        },
        Some(b'+') => {
            i += 1;
            false
        },
        _ => false,
    };
    let mut base = 10;
    if auto_base && s.get(i) == Some(&b'0') {
        if matches!(s.get(i + 1), Some(b'x' | b'X'))
            && s.get(i + 2).is_some_and(u8::is_ascii_hexdigit)
        {
            base = 16;
            i += 2;
        } else {
            base = 8;
        }
    }
    let mut value: i64 = 0;
    for &b in &s[i..] {
        let Some(digit) = char::from(b).to_digit(base) else {
            break;
        };
        let digit = i64::from(digit);
        value = value
            .saturating_mul(i64::from(base))
            .saturating_add(if negative { -digit } else { digit });
    }
    value
}

/// Returns the value of the INFO key `key` (given with its trailing `=`) through the end of the
/// INFO column, as htslib's tabix finds it: the key must start the column or follow a `;`.
fn info_value_from<'a>(info: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    if let Some(rest) = info.strip_prefix(key) {
        return Some(rest);
    }
    info.windows(key.len() + 1)
        .position(|w| w[0] == b';' && &w[1..] == key)
        .map(|i| &info[i + 1 + key.len()..])
}

/// Returns whether `SVLEN` gives the reference length of a VCF ALT allele: a symbolic `<CNV>`,
/// `<DEL>`, `<DUP>` or `<INV>` allele, or a subtype such as `<DEL:ME>`.
pub(crate) fn svlen_on_ref(alt: &[u8]) -> bool {
    alt.len() >= 5
        && matches!(&alt[..4], b"<CNV" | b"<DEL" | b"<DUP" | b"<INV")
        && matches!(alt[4], b'>' | b':')
        && alt[alt.len() - 1] == b'>'
}

/// Returns whether a VCF ALT allele is the gVCF reference-block allele `<*>` or `<NON_REF>`.
pub(crate) fn is_reference_block(alt: &[u8]) -> bool {
    alt == b"<*>" || alt == b"<NON_REF>"
}

/// Returns the reference length `rlen` as htslib 1.24 computes it (`vcf.c` `get_rlen`) from the
/// 0-based position `pos0`, the length of REF, INFO `END` (`0` when absent), the largest
/// `|SVLEN|` over the ALT alleles for which SVLEN gives the reference length (`0` when none),
/// and the largest FORMAT `LEN` of a `<*>` or `<NON_REF>` record (`0` when none).
///
/// The record ends at the largest of `END`, `pos0 + |SVLEN| + 1` (or `END` without SVLEN) and
/// `pos0 + LEN` (or `END` without LEN); `rlen` is that end minus `pos0`, but at least the
/// length of REF.
pub(crate) fn reference_length(pos0: i64, len_ref: i64, end: i64, svlen: i64, fmt_len: i64) -> i64 {
    let mut len = svlen;
    if len == 0 && end != 0 {
        len = if end > pos0 { end - pos0 - 1 } else { 0 };
    }
    let end_svlen = pos0 + len + 1;
    let mut len = fmt_len;
    if len == 0 && end != 0 {
        len = if end > pos0 { end - pos0 } else { 0 };
    }
    let end_fmtlen = pos0 + len;
    (end.max(end_svlen).max(end_fmtlen) - pos0).max(len_ref)
}

/// Largest number of ALT alleles htslib reads from one VCF line.
const MAX_ALT_ALLELES: usize = 65_535;

/// Returns the 0-based exclusive end of a VCF data line whose 0-based start is `beg`, as htslib
/// 1.24 tabix computes it (`tbx_parse1`), or `None` if the line has no REF column.
///
/// The end is the larger of:
/// - INFO `END` (read with C `strtoll` in base 0) when it is greater than `beg`, and otherwise `beg
///   + len(REF)`;
/// - `beg + max(len(REF), SVLEN, LEN)`, where SVLEN is the largest `|SVLEN|` of the ALT alleles for
///   which [`svlen_on_ref`] holds (other ALT alleles count as 1), and LEN is the largest FORMAT
///   `LEN` of the samples when an ALT allele is `<*>` or `<NON_REF>`.
///
/// As in htslib, the SVLEN values are taken one per ALT allele from the text after `SVLEN=`,
/// split at commas up to the end of the INFO column. The result is at least `beg`; it equals
/// `beg` only for an empty REF.
pub(crate) fn vcf_end(line: &[u8], beg: i64) -> Option<i64> {
    let mut columns = line.split(|&b| b == b'\t');
    let reference = columns.nth(3)?;
    let alts = columns.next();
    let info = columns.nth(2);
    let format = columns.next();
    let alleles = || {
        alts.into_iter()
            .flat_map(|a| a.split(|&b| b == b','))
            .take(MAX_ALT_ALLELES)
    };
    let reflen = reference.len() as i64;
    let mut end = if reflen > 0 {
        beg.saturating_add(reflen)
    } else {
        1
    };
    let mut svlen = 0i64;
    if let Some(info) = info {
        if let Some(value) = info_value_from(info, b"END=")
            && value.first() != Some(&b'.')
        {
            let info_end = c_strtoll(value, true);
            if info_end > beg {
                end = info_end;
            }
        }
        if let Some(mut value) = info_value_from(info, b"SVLEN=") {
            for alt in alleles() {
                let len = if svlen_on_ref(alt) {
                    c_strtoll(value, false).saturating_abs()
                } else {
                    1
                };
                svlen = svlen.max(len);
                match value.iter().position(|&b| b == b',') {
                    Some(comma) => value = &value[comma + 1..],
                    None => break,
                }
            }
        }
    }
    let mut fmtlen = 0i64;
    if alleles().any(is_reference_block)
        && let Some(format) = format
        && let Some(lenpos) = format.split(|&b| b == b':').position(|k| k == b"LEN")
    {
        for sample in columns {
            let len = sample
                .split(|&b| b == b':')
                .nth(lenpos)
                .map_or(0, |v| c_strtoll(v, false));
            fmtlen = fmtlen.max(len);
        }
    }
    Some(end.max(beg.saturating_add(reflen.max(svlen).max(fmtlen))))
}

/// Computes the 0-based half-open interval of a line as htslib's tabix does.
///
/// The start column is 1-based unless `config.format` has [`ZERO_BASED`]. For VCF the end is
/// [`vcf_end`]; for other formats it is the end column (1-based inclusive or 0-based exclusive,
/// the same number either way), or the start when there is no end column. An end before the
/// start is taken as the start, so the interval is empty for a BED line whose start and end are
/// equal; such a line overlaps a region only if the region contains bases on both sides of it, as
/// in htslib. [`index_interval`] widens an empty interval to one base for index construction.
pub(crate) fn line_interval(line: &[u8], config: &Config) -> Result<(u64, u64), String> {
    let field = |col: i32, what: &str| {
        column(line, col).ok_or_else(|| format!("missing {what} column {col}"))
    };
    let pos_text = field(config.col_beg, "start")?;
    let invalid_start = || {
        format!(
            "invalid start position {:?}",
            String::from_utf8_lossy(pos_text)
        )
    };
    let pos = parse_i64(pos_text).ok_or_else(invalid_start)?;
    if pos < 0 {
        return Err(invalid_start());
    }
    let zero_based = config.format & ZERO_BASED != 0;
    let beg = if zero_based { pos } else { (pos - 1).max(0) };
    // Positions at the limit of the type have no following base.
    let one_past = beg.checked_add(1).ok_or_else(invalid_start)?;
    let mut end = if zero_based { one_past } else { pos };
    if config.format & 0xffff == FORMAT_VCF {
        end = vcf_end(line, beg).ok_or_else(|| "missing REF column 4".to_owned())?;
    } else if config.col_end > 0 {
        let end_text = field(config.col_end, "end")?;
        end = parse_i64(end_text).ok_or_else(|| {
            format!(
                "invalid end position {:?}",
                String::from_utf8_lossy(end_text)
            )
        })?;
    }
    Ok((beg as u64, end.max(beg) as u64))
}

/// Returns the [`line_interval`] of a line widened to at least one base, as the line is placed
/// in the bins and linear index.
pub(crate) fn index_interval(line: &[u8], config: &Config) -> Result<(u64, u64), String> {
    let (beg, end) = line_interval(line, config)?;
    Ok((beg, end.max(beg + 1)))
}

/// Reads every line of a BGZF-compressed tab-delimited file and passes the data lines to
/// `on_record`, in file order. Returns the sequence names in order of first appearance.
///
/// The first `config.skip` lines, lines starting with `config.meta`, and empty lines are
/// skipped.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if a line lacks the sequence or position columns, a
/// position is not an integer, a sequence name is not UTF-8, or the lines are not sorted: the
/// lines of a sequence must be contiguous and ordered by start. Errors from `on_record` and the
/// reader are passed through.
pub(crate) fn walk_lines<R: Read>(
    reader: &mut okazaki_bgzf::Reader<R>,
    config: &Config,
    mut on_record: impl FnMut(LineRecord) -> io::Result<()>,
) -> io::Result<Vec<String>> {
    let mut names = SequenceNames::default();
    let mut sort = SortCheck::default();
    let mut line = Vec::new();
    let mut line_no = 0u64;
    loop {
        let start = reader.virtual_position();
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            return Ok(names.into_names());
        }
        line_no += 1;
        let stop = reader.virtual_position();
        let text = line.strip_suffix(b"\n").unwrap_or(&line);
        let text = text.strip_suffix(b"\r").unwrap_or(text);
        if line_no <= u64::try_from(config.skip.max(0)).unwrap_or(0)
            || text.is_empty()
            || text[0] == config.meta
        {
            continue;
        }
        let at_line = |msg: String| invalid(format!("line {line_no}: {msg}"));
        let name = column(text, config.col_seq)
            .ok_or_else(|| at_line(format!("missing sequence column {}", config.col_seq)))?;
        if name.is_empty() {
            return Err(at_line("empty sequence name".to_owned()));
        }
        let name = std::str::from_utf8(name)
            .map_err(|_| at_line("sequence name is not UTF-8".to_owned()))?;
        let (beg, end) = index_interval(text, config).map_err(at_line)?;
        let tid = names.id(name);
        sort.check(tid, beg, |last| match last {
            Some(last) => format!(
                "line {line_no} at {name}:{} follows {name}:{}",
                beg + 1,
                last + 1
            ),
            None => format!("line {line_no} at {name}:{}", beg + 1),
        })?;
        on_record(LineRecord {
            tid,
            beg,
            end,
            start,
            stop,
        })?;
    }
}

/// Sorts and merges overlapping or adjacent 0-based half-open `(ref_id, start, end)` intervals
/// into a strictly increasing, disjoint list.
pub(crate) fn merge_intervals(mut intervals: Vec<(usize, u64, u64)>) -> Vec<(usize, u64, u64)> {
    intervals.sort_unstable();
    let mut merged: Vec<(usize, u64, u64)> = Vec::with_capacity(intervals.len());
    for (ref_id, start, end) in intervals {
        if start >= end {
            continue;
        }
        if let Some(last) = merged.last_mut()
            && last.0 == ref_id
            && start <= last.2
        {
            if end > last.2 {
                last.2 = end;
            }
        } else {
            merged.push((ref_id, start, end));
        }
    }
    merged
}

/// Returns `true` if `[rec_beg, rec_end)` on `ref_id` overlaps any interval in the sorted,
/// disjoint list produced by [`merge_intervals`].
#[inline]
pub(crate) fn interval_overlaps(
    intervals: &[(usize, u64, u64)],
    ref_id: usize,
    rec_beg: u64,
    rec_end: u64,
) -> bool {
    let idx = intervals.partition_point(|&(rid, _, end)| (rid, end) <= (ref_id, rec_beg));
    intervals
        .get(idx)
        .is_some_and(|&(rid, start, _)| rid == ref_id && start < rec_end)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn line_intervals_follow_htslib() {
        let vcf = Config::VCF;
        let iv = |line: &str, config: &Config| line_interval(line.as_bytes(), config);
        assert_eq!(iv("c\t10\t.\tACG\tA\t.\t.\t.", &vcf), Ok((9, 12)));
        assert_eq!(
            iv("c\t10\t.\tA\t<DEL>\t.\t.\tX=1;END=20", &vcf),
            Ok((9, 20))
        );
        assert_eq!(iv("c\t10\t.\tA\t<DEL>\t.\t.\tEND=5", &vcf), Ok((9, 10)));
        assert_eq!(iv("c\t10\t.\tA\t<DEL>\t.\t.\tXEND=50", &vcf), Ok((9, 10)));
        assert_eq!(iv("c\t0\t.\tN\t.\t.\t.\t.", &vcf), Ok((0, 1)));
        assert_eq!(
            iv("c\t1000\t.\tA\t<DEL>\t.\t.\tSVLEN=-30000", &vcf),
            Ok((999, 30999))
        );
        assert_eq!(
            iv("c\t1000\t.\tA\tG,<DUP:TANDEM>\t.\t.\tSVLEN=.,500", &vcf),
            Ok((999, 1499))
        );
        assert_eq!(iv("c\t10\t.\tACGTACGT\tA\t.\t.\tEND=11", &vcf), Ok((9, 17)));
        assert_eq!(
            iv("c\t100\t.\tA\t<*>\t.\t.\t.\tGT:LEN\t0/0:500", &vcf),
            Ok((99, 599))
        );
        // Values as tabix 1.24 reads them: END with C `strtoll` in base 0, SVLEN values one per
        // ALT allele split at commas up to the end of INFO.
        let del = |info: &str| iv(&format!("c\t100\t.\tA\t<DEL>\t.\t.\t{info}"), &vcf);
        assert_eq!(del("END=0x200"), Ok((99, 512)));
        assert_eq!(del("END=0200"), Ok((99, 128)));
        assert_eq!(del("END=300abc"), Ok((99, 300)));
        assert_eq!(del("END=1e3"), Ok((99, 100)));
        assert_eq!(del("SVLEN=-50x"), Ok((99, 149)));
        assert_eq!(del("SVLEN="), Ok((99, 100)));
        assert_eq!(
            iv("c\t100\t.\tA\tG,<DEL>\t.\t.\tSVLEN=3;X=1,800", &vcf),
            Ok((99, 899))
        );
        assert_eq!(iv("c\t5\t9", &Config::BED), Ok((5, 9)));
        assert_eq!(iv("c\t5\t5", &Config::BED), Ok((5, 5)));
        assert_eq!(iv("c\t5\t3", &Config::BED), Ok((5, 5)));
        assert_eq!(index_interval(b"c\t5\t5", &Config::BED), Ok((5, 6)));
        assert_eq!(iv("c\tx\tg\t5\t9", &Config::GFF), Ok((4, 9)));
        assert!(iv("c\tx\t9", &Config::BED).is_err());
        assert!(iv("c\t5", &Config::BED).is_err());
    }

    #[test]
    fn sort_check_reports_unsorted_input() {
        let mut sort = SortCheck::default();
        let d = |_: Option<u64>| String::new();
        sort.check(0, 5, d).unwrap();
        sort.check(0, 5, d).unwrap();
        assert!(sort.check(0, 4, d).is_err());
        sort.check(1, 0, d).unwrap();
        assert!(sort.check(0, 9, d).is_err());
    }
}
