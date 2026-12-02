//! A line-based FASTQ parser used as the reference in the integration tests.

/// Head, sequence and quality of one record.
pub(crate) type Rec = (Vec<u8>, Vec<u8>, Vec<u8>);

/// Records of `raw`, FASTQ text of four-line records, in input order.
///
/// A line ends at `\n` or at the end of the text, and a `\r` at its end is not part of the line.
/// Blank lines after the last record are ignored. The head excludes the leading `@`, and the
/// text after `+` is not checked.
///
/// # Panics
///
/// Panics if the text is not a sequence of complete four-line records.
pub(crate) fn reference_records(raw: &[u8]) -> Vec<Rec> {
    let mut lines: Vec<&[u8]> = Vec::new();
    let mut rest = raw;
    while !rest.is_empty() {
        let (line, next) = match rest.iter().position(|&b| b == b'\n') {
            Some(i) => (&rest[..i], &rest[i + 1..]),
            None => (rest, &[][..]),
        };
        lines.push(line.strip_suffix(b"\r").unwrap_or(line));
        rest = next;
    }
    // An empty read ends in an empty quality line, so a blank line is trailing only when it
    // is not needed to complete the last record.
    while lines.last().is_some_and(|l| l.is_empty())
        && (!lines.len().is_multiple_of(4) || lines[lines.len() - 4].is_empty())
    {
        lines.pop();
    }
    assert!(lines.len().is_multiple_of(4), "incomplete FASTQ record");
    lines
        .chunks(4)
        .map(|r| {
            assert_eq!(r[0].first(), Some(&b'@'), "header line");
            assert_eq!(r[2].first(), Some(&b'+'), "separator line");
            (r[0][1..].to_vec(), r[1].to_vec(), r[3].to_vec())
        })
        .collect()
}
