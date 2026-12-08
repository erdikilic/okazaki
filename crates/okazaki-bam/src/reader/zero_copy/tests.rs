//! The batches a [`Splitter`] cuts from a real BGZF batch reader are identical with and without
//! the speculative marks, including errors.

use std::io::{self, Cursor};
use std::num::NonZeroUsize;
use std::sync::Arc;

use okazaki_bgzf::{CompressionLevel, EOF_BLOCK, ReaderBuilder, encode_blocks};
use okazaki_sam::{AuxArrayBuf, AuxValueBuf, Flags, Header, Tag};

use super::{Splitter, spec_walk};
use crate::{Reader, RecordBuilder, Writer};

/// How marks reach the batches.
#[derive(Clone, Copy, Debug)]
enum Mode {
    /// No scanner: every batch is walked on the consuming thread.
    Off,
    /// Scanner set on the builder: every batch is marked.
    Builder,
    /// Scanner set after the header is read, as `par_batches` does.
    Late,
}

/// Batches of record bytes, the final error (kind and message), and the number of records taken
/// from marks.
type Outcome = (Vec<Vec<Vec<u8>>>, Option<(io::ErrorKind, String)>, usize);

fn split_all(bgzf: &[u8], blocks_per_batch: usize, mode: Mode) -> Outcome {
    let mut builder = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .set_blocks_per_batch(blocks_per_batch);
    if matches!(mode, Mode::Builder) {
        builder = builder.set_batch_scanner(Arc::new(spec_walk));
    }
    let mut reader = Reader::from_decompressed(
        builder
            .build_from_reader(Cursor::new(bgzf.to_vec()))
            .unwrap(),
    );
    reader.read_header().unwrap();
    let (mut bgzf, rem) = reader.into_inner().into_batch_reader_with_remainder();
    let use_marks = match mode {
        Mode::Off => false,
        Mode::Builder => true,
        Mode::Late => bgzf.set_batch_scanner(Arc::new(spec_walk)).is_ok(),
    };
    let mut splitter = Splitter::new(rem, use_marks);

    let mut batches = Vec::new();
    let mut chained = 0;
    let err = |e: io::Error| Some((e.kind(), e.to_string()));
    let mut push = |b: super::ZeroCopyBatch| {
        chained += b.chain.len().saturating_sub(1);
        let recs: Vec<Vec<u8>> = b.iter().map(|r| r.as_bytes().to_vec()).collect();
        assert_eq!(recs.len(), b.len());
        let raw: usize = recs.iter().map(|r| r.len() + 4).sum();
        assert_eq!(raw, b.raw_len_hint());
        batches.push(recs);
    };
    match splitter.take_initial() {
        Ok(Some(b)) => push(b),
        Ok(None) => {},
        Err(e) => return (batches, err(e), chained),
    }
    loop {
        match bgzf.next_owned_batch() {
            Ok(Some(owned)) => match splitter.split(owned) {
                Ok(Some(b)) => push(b),
                Ok(None) => {},
                Err(e) => return (batches, err(e), chained),
            },
            Ok(None) => break,
            Err(e) => return (batches, err(e), chained),
        }
    }
    let e = splitter.finish().err().and_then(err);
    (batches, e, chained)
}

/// Asserts all modes agree at `blocks_per_batch` 1 and 2 and returns the outcome with marks set
/// on the builder at 1 block per batch.
fn check_all_modes(bgzf: &[u8]) -> Outcome {
    let mut builder_bpb1 = None;
    for bpb in [1, 2] {
        let off = split_all(bgzf, bpb, Mode::Off);
        assert_eq!(off.2, 0);
        for mode in [Mode::Builder, Mode::Late] {
            let got = split_all(bgzf, bpb, mode);
            assert_eq!(got.0, off.0, "{mode:?}, {bpb} blocks per batch");
            assert_eq!(got.1, off.1, "{mode:?}, {bpb} blocks per batch");
            if bpb == 1 && matches!(mode, Mode::Builder) {
                builder_bpb1 = Some(got);
            }
        }
    }
    builder_bpb1.unwrap()
}

fn header_bytes() -> Vec<u8> {
    let header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:unsorted\n").unwrap();
    let mut out = Vec::new();
    crate::writer::write_header(&mut out, &header).unwrap();
    out
}

fn record(name: &str, seq_len: usize, aux_array: Option<Vec<u8>>) -> Vec<u8> {
    let seq: Vec<u8> = (0..seq_len).map(|i| b"ACGT"[(i * 7 + i / 3) % 4]).collect();
    let mut b = RecordBuilder::new()
        .set_name(name)
        .set_flags(Flags::UNMAPPED)
        .set_sequence(&seq)
        .set_quality_scores((0..seq_len).map(|i| (i % 40) as u8).collect::<Vec<_>>());
    if let Some(bytes) = aux_array {
        b = b.push_aux(
            Tag::new(b'X', b'B'),
            AuxValueBuf::Array(AuxArrayBuf::UInt8(bytes)),
        );
    }
    let rec = b.build().unwrap();
    let mut out = (rec.as_bytes().len() as u32).to_le_bytes().to_vec();
    out.extend_from_slice(rec.as_bytes());
    out
}

/// Decompressed BAM stream (header and records) and the offset of every record.
fn stream(records: impl IntoIterator<Item = Vec<u8>>) -> (Vec<u8>, Vec<usize>) {
    let mut data = header_bytes();
    let mut starts = Vec::new();
    for r in records {
        starts.push(data.len());
        data.extend(r);
    }
    (data, starts)
}

/// Record lengths from short reads to records larger than a batch.
fn mixed_records(n: usize) -> Vec<Vec<u8>> {
    let mut x = 0x9e37_79b9_u32;
    (0..n)
        .map(|i| {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            let len = match i % 97 {
                13 => 90_000 + (x as usize % 50_000),
                50 => 30_000,
                _ => 20 + (x as usize % 400),
            };
            record(&format!("read{i}"), len, None)
        })
        .collect()
}

/// Compresses `data` into BGZF blocks that end at each offset in `cuts` (and wherever a segment
/// exceeds the block payload limit), followed by the end-of-file marker.
fn bgzf_with_cuts(data: &[u8], cuts: &[usize]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut prev = 0;
    for &c in cuts.iter().chain([&data.len()]) {
        if c > prev {
            encode_blocks(CompressionLevel::FAST, &data[prev..c], &mut out).unwrap();
            prev = c;
        }
    }
    out.extend_from_slice(&EOF_BLOCK);
    out
}

/// Compresses `data` into blocks that each end at a record boundary, as htslib writes them.
fn bgzf_record_aligned(data: &[u8], starts: &[usize]) -> Vec<u8> {
    let mut cuts = vec![starts[0]];
    let mut block_start = starts[0];
    for w in starts.windows(2) {
        if w[1] - block_start > 60_000 {
            cuts.push(w[0]);
            block_start = w[0];
        }
    }
    bgzf_with_cuts(data, &cuts)
}

#[test]
fn okazaki_written_file_splits_identically() {
    let header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:unsorted\n").unwrap();
    let mut out = Vec::new();
    let mut w = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
        &mut out,
        CompressionLevel::FAST,
    ));
    w.write_header(&header).unwrap();
    let recs = mixed_records(1500);
    for r in &recs {
        w.write_record(crate::RecordRef::from_bytes(&r[4..]).unwrap())
            .unwrap();
    }
    w.finish().unwrap();
    let (batches, err, chained) = check_all_modes(&out);
    assert_eq!(err, None);
    let flat: Vec<Vec<u8>> = batches.into_iter().flatten().collect();
    let expected: Vec<Vec<u8>> = recs.iter().map(|r| r[4..].to_vec()).collect();
    assert_eq!(flat, expected);
    assert!(
        chained > flat.len() / 2,
        "{chained} of {} chained",
        flat.len()
    );
}

#[test]
fn record_aligned_file_splits_identically() {
    let (data, starts) = stream(mixed_records(1500));
    let (batches, err, chained) = check_all_modes(&bgzf_record_aligned(&data, &starts));
    assert_eq!(err, None);
    let n: usize = batches.iter().map(Vec::len).sum();
    assert_eq!(n, starts.len());
    assert!(chained > n / 2, "{chained} of {n} chained");
}

#[test]
fn block_size_prefix_split_across_batches() {
    let (data, starts) = stream((0..300).map(|i| record(&format!("r{i}"), 50 + i % 30, None)));
    let cuts: Vec<usize> = starts
        .iter()
        .enumerate()
        .skip(1)
        .step_by(7)
        .map(|(i, &s)| s + 1 + i % 3)
        .collect();
    let (batches, err, _) = check_all_modes(&bgzf_with_cuts(&data, &cuts));
    assert_eq!(err, None);
    assert_eq!(batches.iter().map(Vec::len).sum::<usize>(), starts.len());
}

#[test]
fn records_larger_than_a_batch() {
    let recs = (0..12).map(|i| record(&format!("big{i}"), 150_000 + i * 1000, None));
    let (data, starts) = stream(recs);
    let (batches, err, _) = check_all_modes(&bgzf_with_cuts(&data, &[starts[0]]));
    assert_eq!(err, None);
    assert_eq!(batches.iter().map(Vec::len).sum::<usize>(), starts.len());
}

#[test]
fn serialized_records_in_aux_arrays_do_not_change_results() {
    // Hosts carry B arrays of serialized records; blocks are cut inside the arrays, so the guessed
    // starts follow false chains.
    let embedded: Vec<u8> = (0..6)
        .flat_map(|i| record(&format!("fake{i}"), 40, None))
        .collect();
    let mut junk_tail = embedded.clone();
    junk_tail.extend_from_slice(&[0x7f; 11]);
    // The last embedded record claims 24 bytes more than the array holds: the false chain
    // crosses the true boundary at the end of the host and continues inside the next record.
    let mut overshoot = embedded.clone();
    let last = overshoot.len() - record("fake5", 40, None).len();
    let bsz = u32::from_le_bytes(overshoot[last..last + 4].try_into().unwrap()) + 24;
    overshoot[last..last + 4].copy_from_slice(&bsz.to_le_bytes());
    let arrays = [embedded, junk_tail, overshoot];
    let recs = (0..400).map(|i| match i % 5 {
        0..3 => record(&format!("host{i}"), 30, Some(arrays[i % 5].clone())),
        _ => record(&format!("r{i}"), 60 + i % 50, None),
    });
    let (data, starts) = stream(recs);
    let mut cuts = Vec::new();
    for (i, w) in starts.windows(2).enumerate() {
        if i % 5 < 3 {
            // Inside the host's B array: before the embedded records, and inside the first one.
            let array_at = w[1] - arrays[i % 5].len();
            cuts.push(array_at - (i % 3));
            cuts.push(array_at + 4 + (i % 7) * 3);
        }
    }
    let (batches, err, _) = check_all_modes(&bgzf_with_cuts(&data, &cuts));
    assert_eq!(err, None);
    assert_eq!(batches.iter().map(Vec::len).sum::<usize>(), starts.len());
}

/// Stream with record `bad` corrupted (`l_read_name == 0`), cut into blocks by `cuts(starts)`.
fn corrupted(bad: usize, cuts: impl Fn(&[usize]) -> Vec<usize>) -> Vec<u8> {
    let (mut data, starts) = stream((0..200).map(|i| record(&format!("r{i}"), 80 + i % 40, None)));
    data[starts[bad] + 4 + 8] = 0;
    let mut all = cuts(&starts);
    all.sort_unstable();
    bgzf_with_cuts(&data, &all)
}

fn assert_invalid_record_error(bgzf: &[u8], before: usize) {
    let (batches, err, _) = check_all_modes(bgzf);
    let delivered: usize = batches.iter().map(Vec::len).sum();
    assert!(
        delivered <= before,
        "{delivered} records past the invalid one"
    );
    assert_eq!(
        err,
        Some((
            io::ErrorKind::InvalidData,
            "BAM record has l_read_name == 0".to_owned()
        ))
    );
}

#[test]
fn invalid_record_at_batch_start() {
    let bad = 120;
    let bgzf = corrupted(bad, |s| {
        (1..s.len())
            .step_by(20)
            .chain([bad])
            .map(|i| s[i])
            .collect()
    });
    assert_invalid_record_error(&bgzf, bad);
}

#[test]
fn invalid_record_in_batch_middle() {
    let bad = 125;
    let bgzf = corrupted(bad, |s| (1..s.len()).step_by(20).map(|i| s[i]).collect());
    assert_invalid_record_error(&bgzf, bad);
}

#[test]
fn invalid_record_across_seam() {
    let bad = 120;
    let bgzf = corrupted(bad, |s| {
        (1..s.len())
            .step_by(20)
            .map(|i| s[i])
            .chain([s[bad] + 30])
            .collect()
    });
    assert_invalid_record_error(&bgzf, bad);
    // The block boundary inside the corrupted record's `block_size`.
    let bgzf = corrupted(bad, |s| vec![s[1], s[bad] + 2, s[bad + 40]]);
    assert_invalid_record_error(&bgzf, bad);
}

#[test]
fn truncated_final_record_is_unexpected_eof() {
    let (data, starts) = stream((0..150).map(|i| record(&format!("r{i}"), 70, None)));
    let last = *starts.last().unwrap();
    for cut in [last + 2, last + 4, last + 40, data.len() - 1] {
        let bgzf = bgzf_with_cuts(&data[..cut], &[starts[1], starts[75]]);
        let (batches, err, _) = check_all_modes(&bgzf);
        assert_eq!(
            batches.iter().map(Vec::len).sum::<usize>(),
            starts.len() - 1
        );
        assert_eq!(
            err,
            Some((
                io::ErrorKind::UnexpectedEof,
                "truncated BAM record at end of stream".to_owned()
            ))
        );
    }
    // A corrupt `block_size` larger than the rest of the stream.
    let (mut data, starts) = stream((0..150).map(|i| record(&format!("r{i}"), 70, None)));
    data[starts[90] + 3] = 0x40;
    let (batches, err, _) = check_all_modes(&bgzf_with_cuts(&data, &[starts[1], starts[60]]));
    assert_eq!(batches.iter().map(Vec::len).sum::<usize>(), 90);
    assert_eq!(err.unwrap().0, io::ErrorKind::UnexpectedEof);
}

#[test]
fn corrupt_block_size_is_bounded_by_max_seam_bytes() {
    let (mut data, starts) = stream((0..150).map(|i| record(&format!("r{i}"), 70, None)));
    // Inflate record 10's `block_size` far past the remaining stream while keeping enough
    // trailing bytes across batches to trip a 2 KiB seam limit.
    data[starts[10] + 3] = 0x40;
    let bgzf = bgzf_with_cuts(&data, &[starts[1], starts[20], starts[60], starts[100]]);

    for mode in [Mode::Off, Mode::Builder, Mode::Late] {
        let mut builder = ReaderBuilder::new()
            .set_worker_count(NonZeroUsize::new(2).unwrap())
            .set_blocks_per_batch(1);
        if matches!(mode, Mode::Builder) {
            builder = builder.set_batch_scanner(Arc::new(spec_walk));
        }
        let mut reader = Reader::from_decompressed(
            builder
                .build_from_reader(Cursor::new(bgzf.clone()))
                .unwrap(),
        );
        reader.read_header().unwrap();
        let (mut bgzf_r, rem) = reader.into_inner().into_batch_reader_with_remainder();
        let use_marks = match mode {
            Mode::Off => false,
            Mode::Builder => true,
            Mode::Late => bgzf_r.set_batch_scanner(Arc::new(spec_walk)).is_ok(),
        };
        let mut splitter = Splitter::new(rem, use_marks).with_max_seam_bytes(2048);
        let mut err = splitter.take_initial().err();
        while err.is_none() {
            match bgzf_r.next_owned_batch().unwrap() {
                Some(owned) => {
                    if let Err(e) = splitter.split(owned) {
                        err = Some(e);
                    }
                },
                None => break,
            }
        }
        let err = err.expect("expected InvalidData when seam limit is exceeded");
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{mode:?}: {err}");
        assert!(
            err.to_string().contains("maximum seam size"),
            "{mode:?}: {err}"
        );
    }
}

#[test]
fn block_size_above_i32_max_is_rejected_before_buffering() {
    assert_eq!(super::MAX_SEAM_RECORD_BYTES, i32::MAX as usize);
    // A `block_size` of `u32::MAX` straddling a batch boundary, and one inside a batch, fail with
    // `InvalidData` as soon as the size is read, not with `UnexpectedEof` after buffering the
    // rest of the stream. The batch holding the corrupt record returns no records.
    for (corrupt, cuts, returned) in [(10, [1, 10], 10), (30, [1, 10], 10)] {
        let (mut data, starts) = stream((0..60).map(|i| record(&format!("r{i}"), 70, None)));
        data[starts[corrupt]..starts[corrupt] + 4].copy_from_slice(&u32::MAX.to_le_bytes());
        let cut_at = cuts.map(|c| starts[c] + 2);
        let (batches, err, _) = check_all_modes(&bgzf_with_cuts(&data, &cut_at));
        assert_eq!(batches.iter().map(Vec::len).sum::<usize>(), returned);
        let (kind, msg) = err.expect("expected an error");
        assert_eq!(kind, io::ErrorKind::InvalidData, "{msg}");
        assert!(msg.contains("maximum seam size"), "{msg}");
    }
}
