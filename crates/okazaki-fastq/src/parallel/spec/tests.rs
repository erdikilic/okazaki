//! [`scan_batch`] and [`locate`] against the plain scanner, on hand-made and random batches and
//! with synthetic marks.

use super::*;
use crate::scan::scan_fastq_chunk;

/// Record spans and tail, or the error message (with records counted from the walk's start).
type Walk = Result<(Vec<FastqSpan>, usize), String>;

/// Reference: the plain scanner over `data[start..]`, with offsets relative to `data`.
fn cold(data: &[u8], start: usize, qual: QualityLines) -> Walk {
    let mut spans = Vec::new();
    let consumed = scan_fastq_chunk(&data[start..], &mut spans, false, qual)
        .map_err(|e| e.at(Some(0)).to_string())?;
    let off = start as u32;
    for s in &mut spans {
        s.head_start += off;
        s.seq_start += off;
        s.qual_start += off;
    }
    Ok((spans, start + consumed))
}

/// Runs `locate` and expands its result into spans; also returns the number of records walked
/// before meeting the marks.
fn located(data: &[u8], marks: &[u32], start: usize, qual: QualityLines) -> (Walk, usize) {
    let mut spans = Vec::new();
    match locate(data, marks, start, &mut spans, qual) {
        Ok(loc) => {
            let walked = spans.len();
            let chained = chain_records(marks, loc.chain.clone());
            assert_eq!(chained.len(), loc.chain.len());
            spans.extend(chained.iter().map(span_at));
            (Ok((spans, loc.tail)), walked)
        },
        Err(e) => (Err(e.at(Some(0)).to_string()), 0),
    }
}

/// Asserts `locate` agrees with the plain scanner and returns the number of records it walked.
fn check(data: &[u8], marks: &[u32], start: usize) -> usize {
    check_with(data, marks, start, QualityLines::Scan)
}

/// [`check`] in quality mode `qual`.
fn check_with(data: &[u8], marks: &[u32], start: usize, qual: QualityLines) -> usize {
    let (got, walked) = located(data, marks, start, qual);
    assert_eq!(
        got,
        cold(data, start, qual),
        "start {start}, {qual:?}, data {:?}",
        String::from_utf8_lossy(data)
    );
    walked
}

fn record(name: &str, len: usize) -> Vec<u8> {
    let seq: String = (0..len)
        .map(|i| ['A', 'C', 'G', 'T'][(i * 7) % 4])
        .collect();
    let qual: String = (0..len)
        .map(|i| char::from(b'!' + (i % 41) as u8))
        .collect();
    format!("@{name} d\n{seq}\n+\n{qual}\n").into_bytes()
}

/// `n` records and the offset of each.
fn records(n: usize) -> (Vec<u8>, Vec<usize>) {
    let mut data = Vec::new();
    let mut starts = Vec::new();
    for i in 0..n {
        starts.push(data.len());
        data.extend(record(&format!("r{i}"), 5 + i % 9));
    }
    (data, starts)
}

/// Marks of a chain over the records starting at `starts` and stopping at `end`.
fn marks_from(data: &[u8], starts: &[usize], end: usize) -> Vec<u32> {
    let mut marks = vec![TAIL, end as u32];
    for &s in starts {
        let (span, _) = next_record(data, s, false, QualityLines::Scan)
            .unwrap()
            .unwrap();
        push_span(&mut marks, span);
    }
    marks
}

#[test]
fn scan_batch_marks_every_record_of_an_aligned_batch() {
    let (mut data, starts) = records(20);
    let full = data.len();
    data.extend_from_slice(&record("cut", 40)[..17]);
    let mut marks = Vec::new();
    scan_batch(&data, &mut marks, QualityLines::Scan);
    assert_eq!(marks, marks_from(&data, &starts, full));
    assert_eq!(check(&data, &marks, 0), 0);
}

#[test]
fn scan_batch_skips_the_tail_of_a_straddling_record() {
    let (records_data, starts) = records(10);
    let seam = record("seam", 60);
    // Cuts inside each line of the seam record, including just before a line.
    for cut in [1, 9, 10, 40, 70, 72, 100, seam.len() - 1] {
        let mut data = seam[cut..].to_vec();
        let off = data.len();
        data.extend_from_slice(&records_data);
        let mut marks = Vec::new();
        scan_batch(&data, &mut marks, QualityLines::Scan);
        let (spans, end) = chain(&marks);
        assert_eq!(spans[0][0] as usize, off + starts[0] + 1, "cut {cut}");
        assert_eq!(end, Some(data.len()));
        assert_eq!(check(&data, &marks, off), 0);
    }
}

#[test]
fn quality_lines_starting_with_at_or_plus_never_change_results() {
    // Quality lines starting with `@` look like headers, ones starting with `+` like separators.
    let recs: Vec<Vec<u8>> = (0..12)
        .map(|i| {
            let q = if i % 2 == 0 { "@@II@" } else { "+II@+" };
            format!("@q{i}\nACGTA\n+\n{q}\n").into_bytes()
        })
        .collect();
    let all = recs.concat();
    for cut in 0..recs[0].len() + recs[1].len() {
        let data = &all[cut..];
        let true_start = if cut == 0 {
            0
        } else if cut <= recs[0].len() {
            recs[0].len() - cut
        } else {
            recs[0].len() + recs[1].len() - cut
        };
        let mut marks = Vec::new();
        scan_batch(data, &mut marks, QualityLines::Scan);
        check(data, &marks, true_start);
        // The guess lands on a record start: no walking.
        assert_eq!(check(data, &marks, true_start), 0, "cut {cut}");
    }

    // The quality line `@II` of the seam record, then a record whose sequence line starts with
    // `+` and whose separator line is as long as its header: from `@II`, the lines form a valid
    // record that ends the batch, so the guess is false.
    let data = b"@II\n@ab\n+CG\n+xy\n";
    let mut marks = Vec::new();
    scan_batch(data, &mut marks, QualityLines::Scan);
    assert_eq!(chain(&marks), (&[[1, 4, 12, 3]][..], Some(data.len())));
    assert_eq!(check(data, &marks, 4), 0);
    let mut data = data.to_vec();
    data.extend_from_slice(b"III\n@c\nA\n+\nI\n");
    scan_batch(&data, &mut marks, QualityLines::Scan);
    assert_eq!(check(&data, &marks, 4), 0);
}

#[test]
fn crlf_records_are_marked_like_lf_records() {
    let mut data = Vec::new();
    let mut starts = Vec::new();
    for i in 0..10 {
        starts.push(data.len());
        data.extend_from_slice(format!("@c{i} x\r\nACG\r\n+c{i}\r\nIII\r\n").as_bytes());
    }
    data.extend_from_slice(b"@cut\r\nAC");
    for cut in 0..starts[2] {
        let batch = &data[cut..];
        let mut marks = Vec::new();
        scan_batch(batch, &mut marks, QualityLines::Scan);
        let true_start = starts.iter().find(|&&s| s >= cut).unwrap() - cut;
        assert_eq!(check(batch, &marks, true_start), 0, "cut {cut}");
    }
}

#[test]
fn scan_batch_reports_invalid_and_no_start() {
    let (mut data, _) = records(5);
    let bad_at = data.len();
    data.extend_from_slice(b"@bad\nACGT\n+\nIII\n");
    data.extend(records(3).0);
    let mut marks = Vec::new();
    scan_batch(&data, &mut marks, QualityLines::Scan);
    assert_eq!(marks[0], INVALID);
    assert_eq!(chain(&marks).1, Some(bad_at));
    let (got, _) = located(&data, &marks, 0, QualityLines::Scan);
    assert_eq!(got, cold(&data, 0, QualityLines::Scan));
    assert_eq!(
        got.unwrap_err(),
        "FASTQ record 6 (line 24, read bad): sequence length (4) differs from quality length (3)"
    );

    for junk in [&b"no records here\nat all\n"[..], b"", b"@only a header"] {
        scan_batch(junk, &mut marks, QualityLines::Scan);
        assert_eq!(marks, [NO_START]);
        check(junk, &marks, 0);
    }
}

#[test]
fn blank_lines_are_scanned_as_without_marks() {
    let (recs, starts) = records(6);
    // A blank tail stops the chain like an incomplete record.
    let mut data = recs.clone();
    data.extend_from_slice(b"\n\r\n\n");
    let mut marks = Vec::new();
    scan_batch(&data, &mut marks, QualityLines::Scan);
    assert_eq!(marks[0], TAIL);
    assert_eq!(chain(&marks).1, Some(recs.len()));
    assert_eq!(check(&data, &marks, 0), 0);
    // A blank line followed by more records is invalid.
    let mut data = recs.clone();
    data.push(b'\n');
    data.extend_from_slice(&recs);
    scan_batch(&data, &mut marks, QualityLines::Scan);
    assert_eq!(marks[0], INVALID);
    check(&data, &marks, 0);
    check(&data, &marks, starts[3]);
    // A batch of blank lines only.
    scan_batch(b"\n\n\r\n", &mut marks, QualityLines::Scan);
    assert_eq!(marks, [NO_START]);
    check(b"\n\n\r\n", &marks, 0);
}

#[test]
fn locate_meets_after_a_walked_prefix() {
    let (data, starts) = records(12);
    // Marks guessed at the fourth record: the walk from 0 meets them after three records.
    let marks = marks_from(&data, &starts[3..], data.len());
    assert_eq!(check(&data, &marks, 0), 3);
    // Starting between marks walks to the next one.
    assert_eq!(check(&data, &marks, starts[5]), 0);
    // Starting at the end of the chain delivers nothing from it.
    assert_eq!(check(&data, &marks, data.len()), 0);
}

#[test]
fn locate_without_a_meeting_walks_everything() {
    let (data, starts) = records(12);
    // A chain over offsets the true walk never visits.
    let mut marks = vec![TAIL, data.len() as u32 - 1];
    for s in [1u32, 3, 7] {
        marks.extend_from_slice(&[s + 1, s + 2, s + 2, 0]);
    }
    assert_eq!(check(&data, &marks, 0), starts.len());
    assert_eq!(check(&data, &[NO_START], 0), starts.len());
    assert_eq!(check(&data, &[], 0), starts.len());
    // Status NO_START hides any chain.
    let mut hidden = marks_from(&data, &starts, data.len());
    hidden[0] = NO_START;
    assert_eq!(check(&data, &hidden, 0), starts.len());
}

#[test]
fn locate_with_a_chain_cut_short_matches_the_plain_scanner() {
    let (data, starts) = records(8);
    // A chain stopping at the fourth record although it is complete and valid.
    let marks = marks_from(&data, &starts[..3], starts[3]);
    assert_eq!(check(&data, &marks, 0), starts.len());
    // A chain of no records, stopping at a valid record.
    let marks = marks_from(&data, &[], starts[2]);
    assert_eq!(check(&data, &marks, 0), starts.len());
    // Empty batches.
    check(&[], &[], 0);
    check(&[], &[NO_START], 0);
}

#[test]
fn record_larger_than_the_batch_leaves_it_unmarked() {
    let rec = record("long", 5000);
    for cut in [1, 2, 5, 100, 5010, rec.len() - 1] {
        let data = &rec[..cut];
        let mut marks = Vec::new();
        scan_batch(data, &mut marks, QualityLines::Scan);
        assert_eq!(marks, [NO_START], "cut {cut}");
        check(data, &marks, 0);
    }
    // Inside the record, no line start confirms.
    let mut marks = Vec::new();
    scan_batch(&rec[3..], &mut marks, QualityLines::Scan);
    assert_eq!(marks, [NO_START]);
}

/// In both quality modes, `scan_batch` and `locate` find the records of the plain scanner.
#[test]
fn locate_matches_the_plain_scanner_on_random_batches() {
    let mut x = 0x1234_5678_9abc_def0_u64;
    let mut rand = move |n: usize| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        (x % n as u64) as usize
    };
    let alphabet = b"@+ACGTN!I#\r\n";
    for round in 0..2000 {
        let mut data = Vec::new();
        let mut starts = Vec::new();
        for i in 0..(1 + rand(40)) {
            starts.push(data.len());
            let len = rand(60);
            let qual: Vec<u8> = (0..len).map(|_| b"@+I#"[rand(4)]).collect();
            let nl = if rand(4) == 0 { "\r\n" } else { "\n" };
            data.extend_from_slice(format!("@q{round}_{i}{nl}").as_bytes());
            data.extend((0..len).map(|_| b"ACGT"[rand(4)]));
            data.extend_from_slice(format!("{nl}+{nl}").as_bytes());
            data.extend_from_slice(&qual);
            data.extend_from_slice(nl.as_bytes());
        }
        if round % 3 == 0 {
            // A random byte anywhere.
            let at = rand(data.len());
            data[at] = alphabet[rand(alphabet.len())];
        }
        if round % 5 == 0 {
            data.extend_from_slice(&b"\n\r\n"[..1 + rand(2)]);
        }
        let a = rand(data.len() / 2 + 1);
        let b = a + rand(data.len() - a + 1);
        let batch = &data[a..b];
        let true_start = starts
            .iter()
            .find(|&&s| s >= a)
            .map_or(batch.len(), |&s| (s - a).min(batch.len()));
        let qual = if round % 2 == 0 {
            QualityLines::Scan
        } else {
            QualityLines::Skip
        };
        let mut marks = Vec::new();
        scan_batch(batch, &mut marks, qual);
        check_with(batch, &marks, true_start, qual);
        // Any line start, as after a seam record of other lengths.
        let r = rand(batch.len() + 1);
        let line_start = memchr::memchr(b'\n', &batch[r..]).map_or(batch.len(), |p| r + p + 1);
        check_with(batch, &marks, line_start, qual);
        // A chain cut short.
        if marks.len() > 2 {
            let records = (marks.len() - 2) / SPAN_WORDS;
            let keep = rand(records + 1);
            let mut cut = marks[..2 + keep * SPAN_WORDS].to_vec();
            if keep < records {
                cut[1] = marks[2 + keep * SPAN_WORDS] - 1;
            }
            check_with(batch, &cut, true_start, qual);
        }
    }
}
