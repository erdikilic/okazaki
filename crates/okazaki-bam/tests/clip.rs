//! Soft and hard clipping of alignments with `RecordEditor`.

use std::io;

use okazaki_bam::{ClipMode, Record, RecordBuilder, RecordEditor, reg2bin};
use okazaki_sam::{AuxValueBuf, CigarKind, CigarOp, Flags, Tag};

const POS: u32 = 1_000;

fn parse_cigar(text: &str) -> Vec<CigarOp> {
    let mut ops = Vec::new();
    let mut len = 0u32;
    for b in text.bytes() {
        if b.is_ascii_digit() {
            len = len * 10 + u32::from(b - b'0');
        } else {
            ops.push(CigarOp::new(CigarKind::from_byte(b).unwrap(), len));
            len = 0;
        }
    }
    ops
}

fn cigar_string(rec: &Record) -> String {
    rec.as_ref()
        .cigar()
        .unwrap()
        .iter()
        .map(|op| op.unwrap().to_string())
        .collect()
}

fn query_len(ops: &[CigarOp]) -> usize {
    ops.iter()
        .filter(|op| op.kind().consumes_query())
        .map(|op| op.len() as usize)
        .sum()
}

fn ref_span(ops: &[CigarOp]) -> u32 {
    ops.iter()
        .filter(|op| op.kind().consumes_reference())
        .map(|op| op.len())
        .sum()
}

/// A mapped record at [`POS`] with `cigar`, a distinct base pattern and qualities `0, 1, 2, ...`.
fn record(cigar: &str) -> Record {
    let ops = parse_cigar(cigar);
    let n = query_len(&ops);
    let seq: Vec<u8> = (0..n).map(|i| b"ACGT"[(i % 4) ^ ((i / 4) % 2)]).collect();
    let qual: Vec<u8> = (0..n).map(|i| (i % 60) as u8).collect();
    RecordBuilder::new()
        .set_name("read")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(POS + 1))
        .set_mapping_quality(Some(60))
        .set_cigar(ops)
        .set_sequence(seq)
        .set_quality_scores(qual)
        .push_aux(Tag::new(b'N', b'M'), AuxValueBuf::UInt8(1))
        .build()
        .unwrap()
}

fn edit(rec: &Record, f: impl FnOnce(RecordEditor<'_>) -> RecordEditor<'_>) -> io::Result<Record> {
    let mut out = Vec::new();
    f(RecordEditor::new(rec.as_ref())).encode_body_into(&mut out)?;
    Record::from_bytes(out)
}

fn clip_start(cigar: &str, n: u32, mode: ClipMode) -> io::Result<Record> {
    edit(&record(cigar), |e| e.clip_alignment_start(n, mode))
}

fn clip_end(cigar: &str, n: u32, mode: ClipMode) -> io::Result<Record> {
    edit(&record(cigar), |e| e.clip_alignment_end(n, mode))
}

/// Checks the CIGAR, position, SEQ/QUAL slice of the source and the recomputed `bin`.
fn check(out: &Record, src: &Record, cigar: &str, pos: u32, seq: (usize, usize)) {
    let r = out.as_ref();
    assert_eq!(cigar_string(out), cigar);
    assert_eq!(r.alignment_start(), Some(pos + 1), "{cigar}");
    let src_seq = src.as_ref().sequence_to_vec();
    assert_eq!(r.sequence_to_vec(), &src_seq[seq.0..seq.1], "{cigar}");
    assert_eq!(
        r.quality_scores(),
        &src.as_ref().quality_scores()[seq.0..seq.1],
        "{cigar}"
    );
    let ops = parse_cigar(cigar);
    let end = pos + ref_span(&ops).max(1);
    assert_eq!(r.bin(), reg2bin(pos as i32, end as i32), "{cigar}");
    assert_eq!(query_len(&ops), r.sequence_len(), "{cigar}");
    // Untouched fields.
    assert_eq!(r.name(), Some(&b"read"[..]));
    assert_eq!(r.mapping_quality(), Some(60));
    assert_eq!(r.raw_aux(), src.as_ref().raw_aux());
}

#[test]
fn soft_and_hard_clip_simple_match() {
    let src = record("10M");
    check(
        &clip_start("10M", 3, ClipMode::Soft).unwrap(),
        &src,
        "3S7M",
        POS + 3,
        (0, 10),
    );
    check(
        &clip_start("10M", 3, ClipMode::Hard).unwrap(),
        &src,
        "3H7M",
        POS + 3,
        (3, 10),
    );
    check(
        &clip_end("10M", 3, ClipMode::Soft).unwrap(),
        &src,
        "7M3S",
        POS,
        (0, 10),
    );
    check(
        &clip_end("10M", 3, ClipMode::Hard).unwrap(),
        &src,
        "7M3H",
        POS,
        (0, 7),
    );
    check(
        &clip_start("10M", 9, ClipMode::Soft).unwrap(),
        &src,
        "9S1M",
        POS + 9,
        (0, 10),
    );
    check(
        &clip_start("10M", 0, ClipMode::Soft).unwrap(),
        &src,
        "10M",
        POS,
        (0, 10),
    );
}

#[test]
fn existing_clips_are_merged() {
    let src = record("2S8M");
    check(
        &clip_start("2S8M", 3, ClipMode::Soft).unwrap(),
        &src,
        "5S5M",
        POS + 3,
        (0, 10),
    );
    check(
        &clip_start("2S8M", 3, ClipMode::Hard).unwrap(),
        &src,
        "5H5M",
        POS + 3,
        (5, 10),
    );
    // Hard-clipping zero bases converts the existing soft clip.
    check(
        &clip_start("2S8M", 0, ClipMode::Hard).unwrap(),
        &src,
        "2H8M",
        POS,
        (2, 10),
    );

    let src = record("1H2S8M4S2H");
    check(
        &clip_start("1H2S8M4S2H", 3, ClipMode::Soft).unwrap(),
        &src,
        "1H5S5M4S2H",
        POS + 3,
        (0, 14),
    );
    check(
        &clip_start("1H2S8M4S2H", 3, ClipMode::Hard).unwrap(),
        &src,
        "6H5M4S2H",
        POS + 3,
        (5, 14),
    );
    check(
        &clip_end("1H2S8M4S2H", 2, ClipMode::Soft).unwrap(),
        &src,
        "1H2S6M6S2H",
        POS,
        (0, 14),
    );
    check(
        &clip_end("1H2S8M4S2H", 2, ClipMode::Hard).unwrap(),
        &src,
        "1H2S6M8H",
        POS,
        (0, 8),
    );
}

#[test]
fn deletions_and_skips_at_the_boundary_are_removed() {
    let src = record("3M2D5M");
    check(
        &clip_start("3M2D5M", 3, ClipMode::Soft).unwrap(),
        &src,
        "3S5M",
        POS + 5,
        (0, 8),
    );
    check(
        &clip_start("3M2D5M", 3, ClipMode::Hard).unwrap(),
        &src,
        "3H5M",
        POS + 5,
        (3, 8),
    );
    check(
        &clip_start("3M2D5M", 2, ClipMode::Soft).unwrap(),
        &src,
        "2S1M2D5M",
        POS + 2,
        (0, 8),
    );
    check(
        &clip_start("3M2D5M", 4, ClipMode::Soft).unwrap(),
        &src,
        "4S4M",
        POS + 6,
        (0, 8),
    );

    let src = record("5M2D3M");
    check(
        &clip_end("5M2D3M", 3, ClipMode::Soft).unwrap(),
        &src,
        "5M3S",
        POS,
        (0, 8),
    );
    check(
        &clip_end("5M2D3M", 3, ClipMode::Hard).unwrap(),
        &src,
        "5M3H",
        POS,
        (0, 5),
    );

    let src = record("3M100N5M");
    check(
        &clip_start("3M100N5M", 3, ClipMode::Soft).unwrap(),
        &src,
        "3S5M",
        POS + 103,
        (0, 8),
    );
    check(
        &clip_end("3M100N5M", 5, ClipMode::Soft).unwrap(),
        &src,
        "3M5S",
        POS,
        (0, 8),
    );

    let src = record("3M1P5M");
    check(
        &clip_start("3M1P5M", 3, ClipMode::Soft).unwrap(),
        &src,
        "3S5M",
        POS + 3,
        (0, 8),
    );
}

#[test]
fn insertions_at_or_across_the_boundary_are_clipped_whole() {
    let src = record("3M2I5M");
    check(
        &clip_start("3M2I5M", 3, ClipMode::Soft).unwrap(),
        &src,
        "5S5M",
        POS + 3,
        (0, 10),
    );
    check(
        &clip_start("3M2I5M", 4, ClipMode::Soft).unwrap(),
        &src,
        "5S5M",
        POS + 3,
        (0, 10),
    );
    check(
        &clip_start("3M2I5M", 4, ClipMode::Hard).unwrap(),
        &src,
        "5H5M",
        POS + 3,
        (5, 10),
    );
    check(
        &clip_start("3M2I5M", 6, ClipMode::Soft).unwrap(),
        &src,
        "6S4M",
        POS + 4,
        (0, 10),
    );

    let src = record("5M2I3M");
    check(
        &clip_end("5M2I3M", 3, ClipMode::Soft).unwrap(),
        &src,
        "5M5S",
        POS,
        (0, 10),
    );
    check(
        &clip_end("5M2I3M", 3, ClipMode::Hard).unwrap(),
        &src,
        "5M5H",
        POS,
        (0, 5),
    );

    // A leading insertion is folded into the soft clip even when no bases are requested.
    let src = record("2S3I5M");
    check(
        &clip_start("2S3I5M", 0, ClipMode::Soft).unwrap(),
        &src,
        "5S5M",
        POS,
        (0, 10),
    );

    // Insertion and deletion in a row after the clip point.
    let src = record("4M1I2D6M");
    check(
        &clip_start("4M1I2D6M", 4, ClipMode::Soft).unwrap(),
        &src,
        "5S6M",
        POS + 6,
        (0, 11),
    );
}

#[test]
fn sequence_match_and_mismatch_operations_are_split() {
    let src = record("4=1X5=");
    check(
        &clip_start("4=1X5=", 5, ClipMode::Soft).unwrap(),
        &src,
        "5S5=",
        POS + 5,
        (0, 10),
    );
    check(
        &clip_start("4=1X5=", 2, ClipMode::Hard).unwrap(),
        &src,
        "2H2=1X5=",
        POS + 2,
        (2, 10),
    );
    check(
        &clip_end("4=1X5=", 7, ClipMode::Soft).unwrap(),
        &src,
        "3=7S",
        POS,
        (0, 10),
    );
}

#[test]
fn both_ends_in_one_edit() {
    let src = record("2S10M3S");
    let out = edit(&src, |e| {
        e.clip_alignment_start(4, ClipMode::Soft)
            .clip_alignment_end(2, ClipMode::Hard)
    })
    .unwrap();
    check(&out, &src, "6S4M5H", POS + 4, (0, 10));

    let out = edit(&src, |e| {
        e.clip_alignment_start(1, ClipMode::Hard)
            .clip_alignment_end(1, ClipMode::Hard)
            .clip_alignment_end(3, ClipMode::Soft)
    })
    .unwrap();
    check(&out, &src, "3H6M6S", POS + 1, (3, 15));
}

#[test]
fn clipping_combines_with_other_edits() {
    let src = record("10M");
    let out = edit(&src, |e| {
        e.clip_alignment_start(2, ClipMode::Hard)
            .set_name(b"renamed")
            .set_flags(Flags::REVERSE_COMPLEMENTED)
            .remove_aux(Tag::new(b'N', b'M'))
            .set_aux(Tag::new(b'X', b'C'), AuxValueBuf::UInt8(2))
    })
    .unwrap();
    let r = out.as_ref();
    assert_eq!(cigar_string(&out), "2H8M");
    assert_eq!(r.alignment_start(), Some(POS + 3));
    assert_eq!(r.name(), Some(&b"renamed"[..]));
    assert!(r.flags().is_reverse_complemented());
    assert_eq!(r.sequence_to_vec(), &src.as_ref().sequence_to_vec()[2..]);
    assert_eq!(r.aux_get(Tag::new(b'N', b'M')).unwrap(), None);
    assert!(r.aux_get(Tag::new(b'X', b'C')).unwrap().is_some());

    // Framed output carries the same body.
    let mut framed = Vec::new();
    let body_len = RecordEditor::new(src.as_ref())
        .clip_alignment_end(3, ClipMode::Soft)
        .write_framed_into(&mut framed)
        .unwrap();
    assert_eq!(framed.len(), body_len + 4);
    let out = Record::from_bytes(framed[4..].to_vec()).unwrap();
    assert_eq!(cigar_string(&out), "7M3S");
}

#[test]
fn absent_seq_and_qual() {
    let src = RecordBuilder::new()
        .set_name("noseq")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(POS + 1))
        .set_cigar(parse_cigar("3S10M"))
        .build()
        .unwrap();
    let out = edit(&src, |e| e.clip_alignment_start(4, ClipMode::Hard)).unwrap();
    assert_eq!(cigar_string(&out), "7H6M");
    assert_eq!(out.as_ref().sequence_len(), 0);
    assert_eq!(out.as_ref().alignment_start(), Some(POS + 5));

    let src = RecordBuilder::new()
        .set_name("noqual")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(POS + 1))
        .set_cigar(parse_cigar("8M"))
        .set_sequence("ACGTACGT")
        .build()
        .unwrap();
    let out = edit(&src, |e| e.clip_alignment_end(3, ClipMode::Hard)).unwrap();
    assert_eq!(out.as_ref().sequence_to_vec(), b"ACGTA");
    assert!(out.as_ref().quality_scores_absent());
}

#[test]
fn invalid_clips_are_rejected_without_output() {
    let kind = |r: io::Result<Record>| r.unwrap_err().kind();
    assert_eq!(
        kind(clip_start("5M", 5, ClipMode::Soft)),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        kind(clip_end("2S5M", 6, ClipMode::Hard)),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        kind(clip_start("3M2I", 3, ClipMode::Soft)),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        kind(edit(&record("5M5M"), |e| {
            e.clip_alignment_start(5, ClipMode::Soft)
                .clip_alignment_end(5, ClipMode::Soft)
        })),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        kind(edit(&record("10M"), |e| {
            e.slice_sequence(0, 10)
                .clip_alignment_start(1, ClipMode::Soft)
        })),
        io::ErrorKind::InvalidInput
    );

    let unmapped = RecordBuilder::new()
        .set_name("u")
        .set_sequence("ACGT")
        .build()
        .unwrap();
    assert_eq!(
        kind(edit(&unmapped, |e| e.clip_alignment_start(1, ClipMode::Soft))),
        io::ErrorKind::InvalidInput
    );
    let no_cigar = RecordBuilder::new()
        .set_name("c")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(6))
        .set_sequence("ACGT")
        .build()
        .unwrap();
    assert_eq!(
        kind(edit(&no_cigar, |e| e.clip_alignment_end(1, ClipMode::Soft))),
        io::ErrorKind::InvalidInput
    );

    let long_cigar: Vec<CigarOp> = (0..70_000)
        .map(|i| {
            CigarOp::new(
                if i % 2 == 0 {
                    CigarKind::Match
                } else {
                    CigarKind::Deletion
                },
                1,
            )
        })
        .collect();
    let n = query_len(&long_cigar);
    let long = RecordBuilder::new()
        .set_name("long")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(6))
        .set_cigar(long_cigar)
        .set_sequence(vec![b'A'; n])
        .build()
        .unwrap();
    assert_eq!(
        kind(edit(&long, |e| e.clip_alignment_start(1, ClipMode::Soft))),
        io::ErrorKind::InvalidInput
    );

    let mut dst = b"keep".to_vec();
    let err = RecordEditor::new(record("5M").as_ref())
        .clip_alignment_start(5, ClipMode::Soft)
        .write_framed_into(&mut dst)
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    assert_eq!(dst, b"keep");
}

/// Reference position of each read base aligned with `M`, `=` or `X`, indexed by read offset
/// counted over SEQ plus hard-clipped bases.
fn aligned_positions(ops: &[CigarOp], pos: u32) -> Vec<Option<u32>> {
    let mut out = Vec::new();
    let mut r = pos;
    for op in ops {
        let len = op.len();
        match op.kind() {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                out.extend((0..len).map(|k| Some(r + k)));
                r += len;
            },
            CigarKind::Insertion | CigarKind::SoftClip | CigarKind::HardClip => {
                out.extend(std::iter::repeat_n(None, len as usize));
            },
            CigarKind::Deletion | CigarKind::Skip => r += len,
            CigarKind::Pad => {},
        }
    }
    out
}

#[test]
fn random_clips_preserve_the_alignment_of_remaining_bases() {
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let mut next = move |n: u32| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % u64::from(n)) as u32
    };
    let mut checked = 0;
    for _ in 0..3_000 {
        let mut ops = Vec::new();
        if next(3) == 0 {
            ops.push(CigarOp::new(CigarKind::HardClip, 1 + next(3)));
        }
        if next(2) == 0 {
            ops.push(CigarOp::new(CigarKind::SoftClip, 1 + next(5)));
        }
        ops.push(CigarOp::new(CigarKind::Match, 1 + next(6)));
        for _ in 0..next(5) {
            let kind = [
                CigarKind::Insertion,
                CigarKind::Deletion,
                CigarKind::Skip,
                CigarKind::SequenceMismatch,
            ][next(4) as usize];
            ops.push(CigarOp::new(kind, 1 + next(4)));
            ops.push(CigarOp::new(CigarKind::Match, 1 + next(6)));
        }
        if next(2) == 0 {
            ops.push(CigarOp::new(CigarKind::SoftClip, 1 + next(5)));
        }
        let text: String = ops.iter().map(ToString::to_string).collect();
        let src = record(&text);
        let n = next(12);
        let mode = if next(2) == 0 {
            ClipMode::Soft
        } else {
            ClipMode::Hard
        };
        let at_start = next(2) == 0;
        let out = if at_start {
            clip_start(&text, n, mode)
        } else {
            clip_end(&text, n, mode)
        };
        let Ok(out) = out else {
            continue;
        };
        checked += 1;

        let new_ops = parse_cigar(&cigar_string(&out));
        let new_pos = out.as_ref().alignment_start().unwrap() - 1;
        let before = aligned_positions(&ops, POS);
        let after = aligned_positions(&new_ops, new_pos);
        // Hard and soft clips together keep every read base in place.
        assert_eq!(before.len(), after.len(), "{text} -> {new_ops:?}");
        let mut clipped_aligned = 0u32;
        for (i, (b, a)) in before.iter().zip(&after).enumerate() {
            match (b, a) {
                (Some(b), Some(a)) => assert_eq!(a, b, "{text} base {i}"),
                (Some(_), None) => clipped_aligned += 1,
                (None, Some(_)) => panic!("{text}: base {i} became aligned"),
                (None, None) => {},
            }
        }
        // Clipped aligned bases are the first (or last) ones and number at most `n`.
        assert!(clipped_aligned <= n, "{text} n={n}");
        let aligned: Vec<usize> = before
            .iter()
            .enumerate()
            .filter_map(|(i, p)| p.map(|_| i))
            .collect();
        let gone: Vec<usize> = aligned
            .iter()
            .copied()
            .filter(|&i| after[i].is_none())
            .collect();
        let expect: Vec<usize> = if at_start {
            aligned[..gone.len()].to_vec()
        } else {
            aligned[aligned.len() - gone.len()..].to_vec()
        };
        assert_eq!(gone, expect, "{text} n={n}");

        // The remaining alignment starts and ends with an aligned operation inside the clips.
        let core: Vec<_> = new_ops
            .iter()
            .filter(|op| !matches!(op.kind(), CigarKind::SoftClip | CigarKind::HardClip))
            .collect();
        for op in [core.first().unwrap(), core.last().unwrap()] {
            assert!(
                matches!(
                    op.kind(),
                    CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch
                ),
                "{text} -> {new_ops:?}"
            );
        }
        let hard_front: usize = new_ops
            .iter()
            .take_while(|op| op.kind() == CigarKind::HardClip)
            .map(|op| op.len() as usize)
            .sum();
        let src_front: usize = ops
            .iter()
            .take_while(|op| op.kind() == CigarKind::HardClip)
            .map(|op| op.len() as usize)
            .sum();
        let start = hard_front - src_front;
        let len = out.as_ref().sequence_len();
        assert_eq!(
            out.as_ref().sequence_to_vec(),
            &src.as_ref().sequence_to_vec()[start..start + len]
        );
    }
    assert!(checked > 2_000, "{checked}");
}

#[test]
fn clipping_long_cigar_spills_past_inline_stack_capacity() {
    // 15 ops growing to 17 ops when both ends soft-clip, and 25 ops starting above capacity 16.
    let mut ops15 = Vec::new();
    for i in 0..15 {
        let kind = if i % 2 == 0 {
            CigarKind::Match
        } else {
            CigarKind::Deletion
        };
        ops15.push(CigarOp::new(kind, 4));
    }
    let text15: String = ops15.iter().map(ToString::to_string).collect();
    let src15 = record(&text15);
    let clipped15 = edit(&src15, |e| {
        e.clip_alignment_start(2, ClipMode::Soft)
            .clip_alignment_end(2, ClipMode::Soft)
    })
    .unwrap();
    let got15 = parse_cigar(&cigar_string(&clipped15));
    assert_eq!(got15.len(), 17);
    assert_eq!(
        got15.first().copied(),
        Some(CigarOp::new(CigarKind::SoftClip, 2))
    );
    assert_eq!(
        got15.last().copied(),
        Some(CigarOp::new(CigarKind::SoftClip, 2))
    );
    assert_eq!(clipped15.as_ref().alignment_start(), Some(POS + 3));

    let mut ops25 = Vec::new();
    for i in 0..25 {
        let kind = if i % 2 == 0 {
            CigarKind::Match
        } else {
            CigarKind::Insertion
        };
        ops25.push(CigarOp::new(kind, 3));
    }
    let text25: String = ops25.iter().map(ToString::to_string).collect();
    let src25 = record(&text25);
    let clipped25 = edit(&src25, |e| {
        e.clip_alignment_start(5, ClipMode::Hard)
            .clip_alignment_end(5, ClipMode::Hard)
    })
    .unwrap();
    let got25 = parse_cigar(&cigar_string(&clipped25));
    assert_eq!(
        got25.first().copied(),
        Some(CigarOp::new(CigarKind::HardClip, 6))
    );
    assert_eq!(
        got25.last().copied(),
        Some(CigarOp::new(CigarKind::HardClip, 6))
    );
    assert_eq!(
        clipped25.as_ref().sequence_len(),
        src25.as_ref().sequence_len() - 12
    );
}
