//! Record walking and sort checks shared by the tabix and CSI builders, and the tabix
//! reference builder.
//!
//! Coordinates are 0-based and intervals half-open. Bin arithmetic comes from
//! `okazaki_csi::binning`; tabix uses `min_shift = 14` and `depth = 5`.

use std::collections::BTreeMap;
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
    /// Whether each reference has been seen, by reference ID.
    seen: Vec<bool>,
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
                if self.seen.len() <= tid {
                    self.seen.resize(tid + 1, false);
                }
                if std::mem::replace(&mut self.seen[tid], true) {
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
fn column(line: &[u8], col: i32) -> Option<&[u8]> {
    let i = usize::try_from(col).ok()?.checked_sub(1)?;
    line.split(|&b| b == b'\t').nth(i)
}

fn parse_i64(field: &[u8]) -> Option<i64> {
    std::str::from_utf8(field).ok()?.parse().ok()
}

/// Returns the value of the INFO field `END`, if present and numeric.
fn info_end(info: &[u8]) -> Option<i64> {
    info.split(|&b| b == b';')
        .find_map(|f| f.strip_prefix(b"END="))
        .and_then(parse_i64)
}

/// Computes the 0-based half-open interval of a line as htslib does when it builds a tabix
/// index.
///
/// The start column is 1-based unless `config.format` has [`ZERO_BASED`]. For VCF the end is
/// `POS + len(REF) - 1`, or INFO `END` when it is at or after POS; for other formats it is the
/// end column (1-based inclusive or 0-based exclusive, the same number either way), or the start
/// when there is no end column. An empty interval is widened to one base.
fn line_interval(line: &[u8], config: &Config) -> Result<(u64, u64), String> {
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
    let zero_based = config.format & ZERO_BASED != 0;
    let beg = if zero_based {
        Some(pos)
    } else {
        pos.checked_sub(1)
    }
    .ok_or_else(invalid_start)?
    .max(0);
    // Positions at the limit of the type have no following base.
    let one_past = beg.checked_add(1).ok_or_else(invalid_start)?;
    let mut end = if zero_based { one_past } else { pos };
    if config.format & 0xffff == FORMAT_VCF {
        let reference = field(4, "REF")?;
        end = i64::try_from(reference.len().max(1))
            .ok()
            .and_then(|len| beg.checked_add(len))
            .ok_or_else(invalid_start)?;
        if let Some(info_end) = column(line, 8).and_then(info_end)
            && info_end > beg
        {
            end = info_end;
        }
    } else if config.col_end > 0 {
        let end_text = field(config.col_end, "end")?;
        end = parse_i64(end_text).ok_or_else(|| {
            format!(
                "invalid end position {:?}",
                String::from_utf8_lossy(end_text)
            )
        })?;
    }
    Ok((beg as u64, end.max(one_past) as u64))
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
    let mut names: Vec<String> = Vec::new();
    let mut sort = SortCheck::default();
    let mut line = Vec::new();
    let mut line_no = 0u64;
    loop {
        let start = reader.virtual_position();
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            return Ok(names);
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
        let name = std::str::from_utf8(name)
            .map_err(|_| at_line("sequence name is not UTF-8".to_owned()))?;
        let (beg, end) = line_interval(text, config).map_err(at_line)?;
        let tid = match names.last() {
            Some(last) if last == name => names.len() - 1,
            _ => names.iter().position(|n| n == name).unwrap_or_else(|| {
                names.push(name.to_owned());
                names.len() - 1
            }),
        };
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
        assert_eq!(iv("c\t5\t9", &Config::BED), Ok((5, 9)));
        assert_eq!(iv("c\t5\t5", &Config::BED), Ok((5, 6)));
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
