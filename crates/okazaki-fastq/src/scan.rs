//! The FASTQ record scanner shared by every reader.

use crate::error::{ParseError, ParseErrorKind};
use crate::record::FastqSpan;

#[inline]
pub(crate) fn strip_cr(buf: &[u8], end: usize) -> usize {
    if end > 0 && buf[end - 1] == b'\r' {
        end - 1
    } else {
        end
    }
}

/// Returns `true` if `b` consists only of line terminators (blank lines).
#[inline]
pub(crate) fn is_blank_tail(b: &[u8]) -> bool {
    b.iter().all(|&c| c == b'\n' || c == b'\r')
}

/// Scans all complete 4-line FASTQ records inside `buf`, pushing compact [`FastqSpan`]s into
/// `spans`.
///
/// Returns the byte offset immediately after the last complete record (so `&buf[consumed..]`
/// holds any trailing incomplete record). If `eof` is true, also accepts a final record lacking
/// a trailing newline, accepts trailing blank lines, and errors on any truncated record.
///
/// Span offsets are `u32`; only the first 4 GiB of `buf` are scanned in one call.
pub(crate) fn scan_fastq_chunk(
    buf: &[u8],
    spans: &mut Vec<FastqSpan>,
    eof: bool,
) -> Result<usize, ScanError> {
    match scan_fastq_chunk_partial(buf, spans, eof) {
        (consumed, None) => Ok(consumed),
        (_, Some(e)) => Err(e),
    }
}

/// Like [`scan_fastq_chunk`], but on invalid input keeps the records parsed before the error in
/// `spans` and returns the offset just past the last of them together with the error.
pub(crate) fn scan_fastq_chunk_partial(
    buf: &[u8],
    spans: &mut Vec<FastqSpan>,
    eof: bool,
) -> (usize, Option<ScanError>) {
    let (buf, eof) = if buf.len() > u32::MAX as usize {
        (&buf[..u32::MAX as usize], false)
    } else {
        (buf, eof)
    };
    let first = spans.len();
    let mut pos = 0usize;
    match scan_records(buf, spans, eof, &mut pos) {
        Ok(()) => (pos, None),
        Err((kind, line, name)) => (
            pos,
            Some(ScanError {
                kind,
                index: (spans.len() - first) as u64,
                line,
                name,
            }),
        ),
    }
}

/// Defect found by the scanner: what is wrong, the number of records accepted before the defect
/// in the same scan, the 1-based line within the record, and the read name if the header line
/// was complete. [`at`](Self::at) places it in the input.
#[derive(Debug, Clone)]
pub(crate) struct ScanError {
    kind: ParseErrorKind,
    index: u64,
    line: u8,
    name: Option<Vec<u8>>,
}

impl ScanError {
    /// Converts the defect into a [`ParseError`], given the number of records that precede the
    /// scanned buffer in the input; `None` if that number is unknown.
    pub(crate) fn at(self, records_before: Option<u64>) -> ParseError {
        let record = records_before.map(|n| n + self.index + 1);
        let line = record.map(|r| 4 * (r - 1) + u64::from(self.line));
        ParseError::new(self.kind, record, line, self.name)
    }
}

/// Defect reported by [`next_record`]: the kind, the line within the record, and the read name.
pub(crate) type Defect = (ParseErrorKind, u8, Option<Vec<u8>>);

impl ScanError {
    /// Places `defect` after the `index` records accepted before it in the same scan.
    pub(crate) fn new(defect: Defect, index: u64) -> Self {
        let (kind, line, name) = defect;
        Self {
            kind,
            index,
            line,
            name,
        }
    }
}

/// The read name of a header: the text up to the first space or tab.
#[cold]
fn read_name(head: &[u8]) -> Option<Vec<u8>> {
    let end = memchr::memchr2(b' ', b'\t', head).unwrap_or(head.len());
    Some(head[..end].to_vec())
}

/// Record scanner behind [`scan_fastq_chunk_partial`]; `pos_out` receives the offset just past
/// the last accepted record, also on error. Requires `buf.len() <= u32::MAX`.
#[inline]
fn scan_records(
    buf: &[u8],
    spans: &mut Vec<FastqSpan>,
    eof: bool,
    pos_out: &mut usize,
) -> Result<(), Defect> {
    let mut pos = 0usize;
    loop {
        match next_record(buf, pos, eof) {
            Ok(Some((span, next))) => {
                spans.push(span);
                pos = next;
            },
            Ok(None) => {
                // With `eof`, only blank lines remain: they end the input.
                if eof {
                    pos = buf.len();
                }
                break;
            },
            Err(defect) => {
                *pos_out = pos;
                return Err(defect);
            },
        }
    }
    *pos_out = pos;
    Ok(())
}

/// Scans the record starting at `pos`: returns its span and the offset just past it, `Ok(None)`
/// if `buf` holds no further complete record from `pos` (it ends inside the record, or only blank
/// lines remain), or the defect of the record.
///
/// With `eof`, `buf` ends the input: a final quality line may lack its newline, and a record cut
/// short is a defect, so `Ok(None)` means that only blank lines remain (or none at all).
///
/// The outcome depends only on `buf[pos..]`, so walking records from a given offset yields the
/// same records wherever the walk started. Every reader scans records with this function.
/// Requires `buf.len() <= u32::MAX`.
#[inline(always)]
pub(crate) fn next_record(
    buf: &[u8],
    pos: usize,
    eof: bool,
) -> Result<Option<(FastqSpan, usize)>, Defect> {
    let len = buf.len();
    let Some(&b0) = buf.get(pos) else {
        return Ok(None);
    };
    if b0 != b'@' {
        // Blank lines are accepted only as the final lines of the input.
        if (b0 == b'\n' || b0 == b'\r') && is_blank_tail(&buf[pos..]) {
            return Ok(None);
        }
        let kind = if b0 == b'\n' || b0 == b'\r' {
            ParseErrorKind::BlankLine
        } else {
            ParseErrorKind::InvalidRecordStart { found: b0 }
        };
        return Err((kind, 1, None));
    }

    // Line 1: @header\n
    let Some(nl1_rel) = memchr::memchr(b'\n', &buf[pos..]) else {
        if eof {
            return Err((ParseErrorKind::Truncated, 1, None));
        }
        return Ok(None);
    };
    let nl1 = pos + nl1_rel;
    let head_start = pos + 1;
    let head_end = strip_cr(buf, nl1);

    // Line 2: sequence\n
    let seq_start = nl1 + 1;
    let Some(nl2_rel) = memchr::memchr(b'\n', &buf[seq_start..]) else {
        if eof {
            return Err((
                ParseErrorKind::Truncated,
                2,
                read_name(&buf[head_start..head_end]),
            ));
        }
        return Ok(None);
    };
    let nl2 = seq_start + nl2_rel;
    let seq_end = strip_cr(buf, nl2);

    // Line 3: +[optional header]\n
    let plus_start = nl2 + 1;
    if plus_start >= len {
        if eof {
            return Err((
                ParseErrorKind::Truncated,
                3,
                read_name(&buf[head_start..head_end]),
            ));
        }
        return Ok(None);
    }
    if buf[plus_start] != b'+' {
        let found = buf[plus_start];
        return Err((
            ParseErrorKind::InvalidSeparator { found },
            3,
            read_name(&buf[head_start..head_end]),
        ));
    }
    // Fast path for the common bare `+\n` or `+\r\n` separator line.
    let nl3 = if plus_start + 1 < len && buf[plus_start + 1] == b'\n' {
        plus_start + 1
    } else if plus_start + 2 < len && buf[plus_start + 1] == b'\r' && buf[plus_start + 2] == b'\n' {
        plus_start + 2
    } else {
        let Some(nl3_rel) = memchr::memchr(b'\n', &buf[plus_start..]) else {
            if eof {
                return Err((
                    ParseErrorKind::Truncated,
                    3,
                    read_name(&buf[head_start..head_end]),
                ));
            }
            return Ok(None);
        };
        plus_start + nl3_rel
    };

    // Line 4: quality\n (or EOF without trailing newline when `eof == true`)
    let qual_start = nl3 + 1;
    let (qual_end, next_pos) = match memchr::memchr(b'\n', &buf[qual_start..]) {
        Some(nl4_rel) => {
            let nl4 = qual_start + nl4_rel;
            (strip_cr(buf, nl4), nl4 + 1)
        },
        None if eof => (strip_cr(buf, len), len),
        None => return Ok(None),
    };

    let seq_len = seq_end - seq_start;
    let qual_len = qual_end - qual_start;
    if seq_len != qual_len {
        return Err((
            ParseErrorKind::LengthMismatch {
                sequence: seq_len,
                quality: qual_len,
            },
            4,
            read_name(&buf[head_start..head_end]),
        ));
    }

    let span = FastqSpan {
        head_start: head_start as u32,
        head_end: head_end as u32,
        seq_start: seq_start as u32,
        seq_end: seq_end as u32,
        qual_start: qual_start as u32,
        qual_end: qual_end as u32,
    };
    Ok(Some((span, next_pos)))
}

/// Incremental scanner for a FASTQ record sync point (two complete consecutive FASTQ records with
/// valid Phred+33 quality bytes followed by `@`), preserving its search cursor across appended
/// slabs so rejected candidates and incomplete lines are not rescanned.
#[derive(Debug, Default)]
pub(crate) struct FastqSyncScanner {
    /// Byte offset in `buf` where the next `\n` search starts.
    search: usize,
    /// Candidate offset awaiting more bytes, together with the buffer length already scanned and
    /// whether a new `\n` is required before re-checking the candidate.
    pending: Option<(usize, usize, bool)>,
}

enum CandidateStatus {
    Match,
    Reject,
    Incomplete { need_nl: bool },
}

fn check_sync_candidate(buf: &[u8], cand: usize) -> CandidateStatus {
    // Require two complete consecutive FASTQ records followed by '@'.
    let mut p = cand;
    let mut ok_records = 0usize;
    while ok_records < 2 {
        if p >= buf.len() {
            return CandidateStatus::Incomplete { need_nl: false };
        }
        if buf[p] != b'@' {
            return CandidateStatus::Reject;
        }
        let Some(nl1) = memchr::memchr(b'\n', &buf[p..]).map(|r| p + r) else {
            return CandidateStatus::Incomplete { need_nl: true };
        };
        let seq_s = nl1 + 1;
        let Some(nl2) = memchr::memchr(b'\n', &buf[seq_s..]).map(|r| seq_s + r) else {
            return CandidateStatus::Incomplete { need_nl: true };
        };
        let seq_e = strip_cr(buf, nl2);
        let plus_s = nl2 + 1;
        if plus_s >= buf.len() {
            return CandidateStatus::Incomplete { need_nl: false };
        }
        if buf[plus_s] != b'+' {
            return CandidateStatus::Reject;
        }
        let Some(nl3) = memchr::memchr(b'\n', &buf[plus_s..]).map(|r| plus_s + r) else {
            return CandidateStatus::Incomplete { need_nl: true };
        };
        let qual_s = nl3 + 1;
        let Some(nl4) = memchr::memchr(b'\n', &buf[qual_s..]).map(|r| qual_s + r) else {
            return CandidateStatus::Incomplete { need_nl: true };
        };
        let qual_e = strip_cr(buf, nl4);
        let seq = &buf[seq_s..seq_e];
        let qual = &buf[qual_s..qual_e];
        if seq.len() != qual.len() || crate::simd::validate_phred33(qual).is_err() {
            return CandidateStatus::Reject;
        }
        p = nl4 + 1;
        ok_records += 1;
    }
    if p >= buf.len() {
        return CandidateStatus::Incomplete { need_nl: false };
    }
    if buf[p] == b'@' {
        CandidateStatus::Match
    } else {
        CandidateStatus::Reject
    }
}

impl FastqSyncScanner {
    /// Resumes scanning `buf` (which grows by appending) from the saved cursor.
    pub(crate) fn scan(&mut self, buf: &[u8]) -> Option<usize> {
        if let Some((cand, checked_len, need_nl)) = self.pending {
            if buf.len() <= checked_len {
                return None;
            }
            if need_nl && memchr::memchr(b'\n', &buf[checked_len..]).is_none() {
                self.pending = Some((cand, buf.len(), true));
                return None;
            }
            self.pending = None;
            match check_sync_candidate(buf, cand) {
                CandidateStatus::Match => return Some(cand),
                CandidateStatus::Reject => {},
                CandidateStatus::Incomplete { need_nl } => {
                    self.pending = Some((cand, buf.len(), need_nl));
                    return None;
                },
            }
        }

        while let Some(nl_rel) = memchr::memchr(b'\n', &buf[self.search..]) {
            let cand = self.search + nl_rel + 1;
            if cand >= buf.len() {
                self.search = cand - 1;
                return None;
            }
            self.search = cand;
            if buf[cand] != b'@' {
                continue;
            }
            match check_sync_candidate(buf, cand) {
                CandidateStatus::Match => return Some(cand),
                CandidateStatus::Reject => {},
                CandidateStatus::Incomplete { need_nl } => {
                    self.pending = Some((cand, buf.len(), need_nl));
                    return None;
                },
            }
        }
        self.search = buf.len();
        None
    }
}

/// Scans `buf` for the first position where two structurally complete FASTQ records start
/// (`@` header line, sequence line, `+` line, quality line of the sequence's length with valid
/// Phred+33 bytes) followed by another `@` line, returning the offset of the first `@`.
///
/// The sequence alphabet is not checked (`N`, `.`, IUPAC codes, colour-space digits, and empty
/// reads are all accepted). A wrong guess cannot go unnoticed: the bytes before the returned
/// offset are later re-parsed as part of a seam that must consist of whole records.
#[cfg(test)]
pub(crate) fn find_fastq_sync_offset(buf: &[u8]) -> Option<usize> {
    FastqSyncScanner::default().scan(buf)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sync_offset_accepts_any_sequence_alphabet() {
        let cases: [&[u8]; 3] = [
            b"IIII\n@a\nAC.N\n+\nIIII\n@b\nN..A\n+\nIIII\n@c\n",
            b"II\n@a\nT0123\n+\nIIIII\n@b\nG3210\n+a\nIIIII\n@c\n",
            b"\n@a\n\n+\n\n@b\nA\n+\nI\n@c\n",
        ];
        for (i, buf) in cases.into_iter().enumerate() {
            let off = find_fastq_sync_offset(buf).unwrap_or_else(|| panic!("case {i}"));
            assert_eq!(buf[off], b'@');
            assert_eq!(&buf[off..off + 3], b"@a\n", "case {i}");
        }
    }

    #[test]
    fn sync_offset_skips_quality_lines_starting_with_at() {
        let buf = b"x\n@III\n@a\nACGT\n+\n@III\n@b\nACGT\n+\nIIII\n@c\n";
        let off = find_fastq_sync_offset(buf).unwrap();
        assert_eq!(&buf[off..off + 3], b"@a\n");
    }

    #[test]
    fn sync_scanner_matches_full_scan_across_chunk_sizes() {
        let cases: [&[u8]; 4] = [
            b"x\n@III\n@a\nACGT\n+\n@III\n@b\nACGT\n+\nIIII\n@c\n",
            b"IIII\n@a\nAC.N\n+\nIIII\n@b\nN..A\n+\nIIII\n@c\n",
            b"\r\n@fake\r\n@a\r\nACGT\r\n+\r\nIIII\r\n@b\r\nTGCA\r\n+b\r\n!!!!\r\n@c\r\n",
            b"no_newline_prefix\n@bad_len\nACGT\n+\nII\n@a\nG\n+\nI\n@b\nC\n+\nI\n@c\n",
        ];
        for (i, full) in cases.into_iter().enumerate() {
            let expected = find_fastq_sync_offset(full);
            for step in [1, 2, 3, 7, 17] {
                let mut scanner = FastqSyncScanner::default();
                let mut acc = Vec::new();
                let mut found = None;
                for chunk in full.chunks(step) {
                    acc.extend_from_slice(chunk);
                    if let Some(off) = scanner.scan(&acc) {
                        found = Some(off);
                        break;
                    }
                }
                assert_eq!(found, expected, "case {i}, step {step}");
            }
        }
    }

    #[test]
    fn sync_scanner_advances_cursor_on_ultra_long_lines() {
        let mut full = Vec::new();
        full.extend_from_slice(b"junk\n@long\n");
        full.extend(std::iter::repeat_n(b'A', 256 * 1024));
        full.extend_from_slice(b"\n+\n");
        full.extend(std::iter::repeat_n(b'I', 256 * 1024));
        full.extend_from_slice(b"\n@r2\nACGT\n+\nIIII\n@r3\n");

        let mut scanner = FastqSyncScanner::default();
        let mut acc = Vec::new();
        let mut found = None;
        for chunk in full.chunks(4096) {
            acc.extend_from_slice(chunk);
            if let Some(off) = scanner.scan(&acc) {
                found = Some(off);
                break;
            }
        }
        assert_eq!(found, Some(5));
        assert_eq!(&full[found.unwrap()..found.unwrap() + 6], b"@long\n");
    }

    /// Needs a buffer larger than 4 GiB.
    #[test]
    #[ignore]
    fn scan_never_wraps_span_offsets_past_4_gib() {
        let rec = b"@r\nACGTACGTAC\n+\nIIIIIIIIII\n";
        let n = (u32::MAX as usize) / rec.len() + 2;
        let mut buf = Vec::with_capacity(n * rec.len());
        for _ in 0..n {
            buf.extend_from_slice(rec);
        }
        let mut spans = Vec::new();
        let consumed = scan_fastq_chunk(&buf, &mut spans, true).unwrap();
        assert!(consumed <= u32::MAX as usize);
        assert!(consumed < buf.len());
        let last = spans.last().unwrap();
        assert_eq!(last.qual_end as usize + 1, consumed);
    }
}
