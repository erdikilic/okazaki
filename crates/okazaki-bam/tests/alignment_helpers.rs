//! Integration tests for BAM alignment traversal helpers, `MM`/`ML` decoding, and `MD`/`NM`.

use std::io;

use okazaki_bam::base_mods::{BaseModification, ModCode, ModMode, ModStrand};
use okazaki_bam::{ClipMode, RecordBuilder, RecordEditor, compute_md_nm};
use okazaki_sam::{AuxArrayBuf, AuxValueBuf, CigarKind, CigarOp, Flags, Tag};

#[test]
fn seq_base_and_alignment_bounds_and_blocks_and_pairs() -> io::Result<()> {
    // 2H 3S 4M 2I 2D 3= 1X 3N 2M 1S 4H
    // Query ops: 3S + 4M + 2I + 3= + 1X + 2M + 1S = 16 bases
    // Reference start (1-based) = 101 -> 0-based = 100
    let cigar = vec![
        CigarOp::new(CigarKind::HardClip, 2),
        CigarOp::new(CigarKind::SoftClip, 3),
        CigarOp::new(CigarKind::Match, 4),
        CigarOp::new(CigarKind::Insertion, 2),
        CigarOp::new(CigarKind::Deletion, 2),
        CigarOp::new(CigarKind::SequenceMatch, 3),
        CigarOp::new(CigarKind::SequenceMismatch, 1),
        CigarOp::new(CigarKind::Skip, 3),
        CigarOp::new(CigarKind::Match, 2),
        CigarOp::new(CigarKind::SoftClip, 1),
        CigarOp::new(CigarKind::HardClip, 4),
    ];
    let seq = b"ACGTTTTACGTACGTA";
    let rec = RecordBuilder::new()
        .set_name("read1")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(101))
        .set_cigar(cigar)
        .set_sequence(seq)
        .build()?;
    let r = rec.as_ref();

    // O(1) seq_base matches unpacked sequence.
    for (i, &b) in seq.iter().enumerate() {
        assert_eq!(r.seq_base(i), Some(b));
    }
    assert_eq!(r.seq_base(seq.len()), None);

    assert_eq!(r.query_alignment_start()?, 3);
    assert_eq!(r.query_alignment_end()?, 15);

    // Aligned blocks: (ref_pos_0based, query_pos_0based, len)
    // 4M at ref 100, q 3
    // 2I -> q 9
    // 2D -> ref 106
    // 3= at ref 106, q 9
    // 1X at ref 109, q 12
    // 3N -> ref 113
    // 2M at ref 113, q 13
    assert_eq!(
        r.aligned_blocks()?,
        vec![(100, 3, 4), (106, 9, 3), (109, 12, 1), (113, 13, 2)]
    );

    let pairs = r.aligned_pairs()?;
    // 3S + 4M + 2I + 2D + 3= + 1X + 3N + 2M + 1S = 21 pairs
    assert_eq!(pairs.len(), 21);
    assert_eq!(pairs[0], (Some(0), None));
    assert_eq!(pairs[2], (Some(2), None));
    assert_eq!(pairs[3], (Some(3), Some(100)));
    assert_eq!(pairs[6], (Some(6), Some(103)));
    assert_eq!(pairs[7], (Some(7), None)); // 2I
    assert_eq!(pairs[8], (Some(8), None));
    assert_eq!(pairs[9], (None, Some(104))); // 2D
    assert_eq!(pairs[10], (None, Some(105)));
    assert_eq!(pairs[11], (Some(9), Some(106))); // 3=
    assert_eq!(pairs[14], (Some(12), Some(109))); // 1X
    assert_eq!(pairs[15], (None, Some(110))); // 3N
    assert_eq!(pairs[17], (None, Some(112)));
    assert_eq!(pairs[18], (Some(13), Some(113))); // 2M
    assert_eq!(pairs[19], (Some(14), Some(114)));
    assert_eq!(pairs[20], (Some(15), None)); // 1S

    Ok(())
}

#[test]
fn unmapped_and_all_soft_clip_alignment_helpers() -> io::Result<()> {
    let unmapped = RecordBuilder::new()
        .set_name("u")
        .set_flags(Flags::UNMAPPED)
        .set_sequence("ACGT")
        .build()?;
    let u = unmapped.as_ref();
    assert_eq!(u.query_alignment_start()?, 0);
    assert_eq!(u.query_alignment_end()?, 0);
    assert!(u.aligned_blocks()?.is_empty());
    assert!(u.aligned_pairs()?.is_empty());

    let soft_only = RecordBuilder::new()
        .set_name("s")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(10))
        .set_cigar(vec![CigarOp::new(CigarKind::SoftClip, 4)])
        .set_sequence("ACGT")
        .build()?;
    let s = soft_only.as_ref();
    assert_eq!(s.query_alignment_start()?, 4);
    assert_eq!(s.query_alignment_end()?, 4);
    assert!(s.aligned_blocks()?.is_empty());
    assert_eq!(
        s.aligned_pairs()?,
        vec![
            (Some(0), None),
            (Some(1), None),
            (Some(2), None),
            (Some(3), None)
        ]
    );
    Ok(())
}

#[test]
fn bam_record_base_modifications_forward_reverse_and_legacy() -> io::Result<()> {
    // Forward read with multi-code C+mh? and ChEBI series.
    let fwd = RecordBuilder::new()
        .set_name("mod_fwd")
        .set_flags(Flags::empty())
        .set_sequence("ACGTCA")
        .push_aux(
            Tag::BASE_MODIFICATIONS,
            AuxValueBuf::String(b"C+mh?,0,0;A+76792.,1;".to_vec()),
        )
        .push_aux(
            Tag::BASE_MODIFICATION_PROBABILITIES,
            AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![10, 20, 30, 40, 255])),
        )
        .build()?;
    assert_eq!(
        fwd.as_ref().base_modifications()?,
        vec![
            BaseModification {
                query_pos: 1,
                canonical_base: b'C',
                strand: ModStrand::Top,
                code: ModCode::Code(b'm'),
                mode: ModMode::Explicit,
                likelihood: Some(10),
            },
            BaseModification {
                query_pos: 1,
                canonical_base: b'C',
                strand: ModStrand::Top,
                code: ModCode::Code(b'h'),
                mode: ModMode::Explicit,
                likelihood: Some(20),
            },
            BaseModification {
                query_pos: 4,
                canonical_base: b'C',
                strand: ModStrand::Top,
                code: ModCode::Code(b'm'),
                mode: ModMode::Explicit,
                likelihood: Some(30),
            },
            BaseModification {
                query_pos: 4,
                canonical_base: b'C',
                strand: ModStrand::Top,
                code: ModCode::Code(b'h'),
                mode: ModMode::Explicit,
                likelihood: Some(40),
            },
            BaseModification {
                query_pos: 5,
                canonical_base: b'A',
                strand: ModStrand::Top,
                code: ModCode::Chebi(76792),
                mode: ModMode::Implicit,
                likelihood: Some(255),
            },
        ]
    );

    // Reverse read with legacy Mm/Ml tags.
    // Stored seq: "TGACGT" -> original 5'->3' is "ACGTCA" (Cs at orig 1 -> stored 4, orig 4 ->
    // stored 1).
    let rev = RecordBuilder::new()
        .set_name("mod_rev")
        .set_flags(Flags::REVERSE_COMPLEMENTED)
        .set_sequence("TGACGT")
        .push_aux(
            Tag::new(b'M', b'm'),
            AuxValueBuf::String(b"C+m,0,0;".to_vec()),
        )
        .push_aux(
            Tag::new(b'M', b'l'),
            AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![200, 100])),
        )
        .build()?;
    let rev_mods = rev.as_ref().base_modifications()?;
    assert_eq!(rev_mods.len(), 2);
    assert_eq!(rev_mods[0].query_pos, 4);
    assert_eq!(rev_mods[0].likelihood, Some(200));
    assert_eq!(rev_mods[1].query_pos, 1);
    assert_eq!(rev_mods[1].likelihood, Some(100));

    // Record without MM/Mm returns empty.
    let plain = RecordBuilder::new()
        .set_name("plain")
        .set_flags(Flags::UNMAPPED)
        .set_sequence("ACGT")
        .build()?;
    assert!(plain.as_ref().base_modifications()?.is_empty());
    Ok(())
}

#[test]
fn md_nm_all_cigar_ops_n_ref_truncation_and_editor() -> io::Result<()> {
    // Reference starting at 0-based coordinate 100:
    // 100..118: a c g t N A C G T A A C G T G G C C (18 bases)
    let reference = b"acgtNACGTAACGTGGCC";

    // Read at 1-based 101 (0-based 100):
    // 2S (skip) + 6M (A C T T N A vs A C G T N A -> match 2, mismatch G, match 1, ref N, match 1)
    // + 2I (nm += 2) + 2D (^CG, nm += 2) + 2N (skip TA) + 4M (A C G G vs A C G T -> match 3,
    //   mismatch T)
    let rec = RecordBuilder::new()
        .set_name("calmd")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(101))
        .set_cigar(vec![
            CigarOp::new(CigarKind::HardClip, 1),
            CigarOp::new(CigarKind::SoftClip, 2),
            CigarOp::new(CigarKind::Match, 6),
            CigarOp::new(CigarKind::Insertion, 2),
            CigarOp::new(CigarKind::Deletion, 2),
            CigarOp::new(CigarKind::Skip, 2),
            CigarOp::new(CigarKind::Match, 4),
            CigarOp::new(CigarKind::SoftClip, 1),
        ])
        // 2S("NN") + 6M("ACTTNA") + 2I("GG") + 4M("ACGG") + 1S("A")
        .set_sequence("NNACTTNAGGACGGA")
        .build()?;

    let (md, nm) = rec.as_ref().compute_md_nm(reference, 100)?;
    // 6M: A=A(1), C=C(2), T!=G(2G), T=T(1), N vs N -> ref N mismatch (1N), A=A(1)
    // 2I: nm += 2 (match_run stays 1)
    // 2D: ref[6..8] = "CG" -> 1^CG, nm += 2, match_run = 0
    // 2N: ref[8..10] = "TA" skipped
    // 4M: ref[10..14] = "ACGT" vs "ACGG" -> A=A(1), C=C(2), G=G(3), G!=T(3T), match_run = 0
    // End: push 0 -> "2G1N1^CG3T0"
    // NM: 1 (G) + 1 (N) + 2 (I) + 2 (D) + 1 (T) = 7
    assert_eq!(md, b"2G1N1^CG3T0");
    assert_eq!(nm, 7);
    assert_eq!(compute_md_nm(rec.as_ref(), reference, 100)?, (md, nm));

    // Apply via RecordEditor::recompute_md_nm.
    let edited = RecordEditor::new(rec.as_ref())
        .recompute_md_nm(reference, 100)?
        .build()?;
    assert_eq!(
        edited
            .as_ref()
            .aux_get(Tag::new(b'M', b'D'))?
            .unwrap()
            .as_str_bytes(),
        Some(b"2G1N1^CG3T0".as_slice())
    );
    assert_eq!(
        edited
            .as_ref()
            .aux_get(Tag::EDIT_DISTANCE)?
            .unwrap()
            .as_int(),
        Some(7)
    );

    // Alignment extending past reference end truncates cleanly.
    let past_end = RecordBuilder::new()
        .set_name("trunc")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(115)) // 0-based 114 -> 4 bases left ("GGCC")
        .set_cigar(vec![CigarOp::new(CigarKind::Match, 6)])
        .set_sequence("GGACAA")
        .build()?;
    let (md_t, nm_t) = past_end.as_ref().compute_md_nm(reference, 100)?;
    assert_eq!(md_t, b"2C1");
    assert_eq!(nm_t, 1);

    // Deletion partially past reference end truncates cleanly.
    let del_past = RecordBuilder::new()
        .set_name("del_trunc")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(115)) // 0-based 114 -> "GGCC"
        .set_cigar(vec![
            CigarOp::new(CigarKind::Match, 2),
            CigarOp::new(CigarKind::Deletion, 5),
        ])
        .set_sequence("GG")
        .build()?;
    let (md_d, nm_d) = del_past.as_ref().compute_md_nm(reference, 100)?;
    assert_eq!(md_d, b"2^CC0");
    assert_eq!(nm_d, 2);

    // Error cases: unmapped or starts before reference_start.
    let unmapped = RecordBuilder::new()
        .set_name("u")
        .set_flags(Flags::UNMAPPED)
        .build()?;
    assert_eq!(
        compute_md_nm(unmapped.as_ref(), reference, 100)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        compute_md_nm(rec.as_ref(), reference, 105)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );

    Ok(())
}

#[test]
fn bam_base_modifications_select_mm_and_ml_independently() -> io::Result<()> {
    // htslib picks MM (else Mm) and ML (else Ml) independently: MM pairs with legacy Ml.
    let mm_with_legacy_ml = RecordBuilder::new()
        .set_name("mm_only")
        .set_flags(Flags::empty())
        .set_sequence("ACGT")
        .push_aux(
            Tag::BASE_MODIFICATIONS,
            AuxValueBuf::String(b"C+m,0;".to_vec()),
        )
        .push_aux(
            Tag::new(b'M', b'l'),
            AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![180])),
        )
        .build()?;
    let mods = mm_with_legacy_ml.as_ref().base_modifications()?;
    assert_eq!(mods.len(), 1);
    assert_eq!(mods[0].query_pos, 1);
    assert_eq!(mods[0].likelihood, Some(180));

    // Legacy Mm pairs with modern ML.
    let legacy_mm_with_ml = RecordBuilder::new()
        .set_name("legacy_mm_only")
        .set_flags(Flags::empty())
        .set_sequence("ACGT")
        .push_aux(
            Tag::new(b'M', b'm'),
            AuxValueBuf::String(b"C+m,0;".to_vec()),
        )
        .push_aux(
            Tag::BASE_MODIFICATION_PROBABILITIES,
            AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![200])),
        )
        .build()?;
    let mods = legacy_mm_with_ml.as_ref().base_modifications()?;
    assert_eq!(mods.len(), 1);
    assert_eq!(mods[0].query_pos, 1);
    assert_eq!(mods[0].likelihood, Some(200));
    Ok(())
}

#[test]
fn bam_base_modifications_reject_mn_mismatch() -> io::Result<()> {
    // htslib: "MM/MN data length is incompatible with SEQ length".
    let build = |mn: AuxValueBuf| {
        RecordBuilder::new()
            .set_name("mn")
            .set_flags(Flags::empty())
            .set_sequence("ACGTCC")
            .push_aux(
                Tag::BASE_MODIFICATIONS,
                AuxValueBuf::String(b"C+m?,0,1;".to_vec()),
            )
            .push_aux(
                Tag::BASE_MODIFICATION_PROBABILITIES,
                AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![200, 50])),
            )
            .push_aux(Tag::BASE_MODIFICATION_SEQUENCE_LENGTH, mn)
            .build()
    };
    for bad in [AuxValueBuf::Int32(10), AuxValueBuf::String(b"6".to_vec())] {
        let err = build(bad)?.as_ref().base_modifications().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }
    assert_eq!(
        build(AuxValueBuf::UInt16(6))?
            .as_ref()
            .base_modifications()?
            .len(),
        2
    );
    Ok(())
}

#[test]
fn md_nm_equals_base_over_reference_n() -> io::Result<()> {
    let reference = b"ACGTNACGT";

    // BAM `=` base over reference `N` matches (NM=0, MD=9).
    let eq_rec = RecordBuilder::new()
        .set_name("eq_over_n")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(1))
        .set_cigar(vec![CigarOp::new(CigarKind::Match, 9)])
        .set_sequence("=========")
        .build()?;
    assert_eq!(
        compute_md_nm(eq_rec.as_ref(), reference, 0)?,
        (b"9".to_vec(), 0)
    );

    // Query `N` over reference `N` counts as a mismatch (NM=1, MD=4N4).
    let n_rec = RecordBuilder::new()
        .set_name("n_over_n")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(1))
        .set_cigar(vec![CigarOp::new(CigarKind::Match, 9)])
        .set_sequence("ACGTNACGT")
        .build()?;
    assert_eq!(
        compute_md_nm(n_rec.as_ref(), reference, 0)?,
        (b"4N4".to_vec(), 1)
    );
    Ok(())
}

#[test]
fn record_editor_recompute_md_nm_rejects_alignment_edits() -> io::Result<()> {
    let reference = b"ACGTACGTACGT";
    let rec = RecordBuilder::new()
        .set_name("r1")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(1))
        .set_cigar(vec![CigarOp::new(CigarKind::Match, 8)])
        .set_sequence("ACGTACGT")
        .build()?;
    let r = rec.as_ref();

    // Alignment edit before recompute_md_nm fails at recompute_md_nm.
    assert_eq!(
        RecordEditor::new(r)
            .clip_alignment_start(2, ClipMode::Soft)
            .recompute_md_nm(reference, 0)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        RecordEditor::new(r)
            .clip_alignment_end(2, ClipMode::Hard)
            .recompute_md_nm(reference, 0)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        RecordEditor::new(r)
            .set_alignment_start(Some(2))
            .recompute_md_nm(reference, 0)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        RecordEditor::new(r)
            .set_cigar(vec![CigarOp::new(CigarKind::Match, 8)])
            .recompute_md_nm(reference, 0)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        RecordEditor::new(r)
            .set_sequence_and_quality_scores(b"TTTTTTTT".as_slice(), b"".as_slice())
            .recompute_md_nm(reference, 0)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        RecordEditor::new(r)
            .slice_sequence(0, 8)
            .recompute_md_nm(reference, 0)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );

    // Alignment edit after recompute_md_nm fails at encode/build.
    assert_eq!(
        RecordEditor::new(r)
            .recompute_md_nm(reference, 0)?
            .clip_alignment_start(2, ClipMode::Soft)
            .build()
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        RecordEditor::new(r)
            .recompute_md_nm(reference, 0)?
            .clip_alignment_end(2, ClipMode::Soft)
            .build()
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        RecordEditor::new(r)
            .recompute_md_nm(reference, 0)?
            .set_alignment_start(Some(2))
            .build()
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        RecordEditor::new(r)
            .recompute_md_nm(reference, 0)?
            .set_cigar(vec![CigarOp::new(CigarKind::Match, 8)])
            .build()
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        RecordEditor::new(r)
            .recompute_md_nm(reference, 0)?
            .set_sequence_and_quality_scores(b"TTTTTTTT".as_slice(), b"".as_slice())
            .build()
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        RecordEditor::new(r)
            .recompute_md_nm(reference, 0)?
            .slice_sequence(0, 8)
            .build()
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );

    // Non-alignment edits (e.g., flags, mapping quality, aux) remain compatible.
    let edited = RecordEditor::new(r)
        .set_mapping_quality(Some(60))
        .recompute_md_nm(reference, 0)?
        .set_aux(Tag::new(b'R', b'G'), AuxValueBuf::String(b"rg1".to_vec()))
        .build()?;
    assert_eq!(
        edited
            .as_ref()
            .aux_get(Tag::new(b'M', b'D'))?
            .unwrap()
            .as_str_bytes(),
        Some(b"8".as_slice())
    );
    assert_eq!(
        edited
            .as_ref()
            .aux_get(Tag::EDIT_DISTANCE)?
            .unwrap()
            .as_int(),
        Some(0)
    );
    Ok(())
}

#[test]
fn md_nm_matches_samtools_calmd_edge_cases() -> io::Result<()> {
    // Expected values from `samtools calmd` 1.24.
    let md_nm = |reference: &[u8], start: u32, cigar: Vec<CigarOp>, seq: &str| {
        let rec = RecordBuilder::new()
            .set_name("r")
            .set_flags(Flags::empty())
            .set_reference_id(Some(0))
            .set_alignment_start(Some(start))
            .set_cigar(cigar)
            .set_sequence(seq)
            .build()?;
        compute_md_nm(rec.as_ref(), reference, 0)
            .map(|(md, nm)| (String::from_utf8(md).unwrap(), nm))
    };
    let m = |n| CigarOp::new(CigarKind::Match, n);
    let d = |n| CigarOp::new(CigarKind::Deletion, n);

    // A reference `U` equals `T`.
    let ref_u = b"ACGUACGTAC";
    assert_eq!(md_nm(ref_u, 1, vec![m(6)], "ACGTAC")?, ("6".into(), 0));
    // A deletion at the end of the reference still writes `^`.
    assert_eq!(
        md_nm(ref_u, 5, vec![m(6), d(2), m(1)], "ACGTACA")?,
        ("6^0".into(), 0)
    );
    // A zero-length deletion writes `^` too.
    assert_eq!(
        md_nm(ref_u, 1, vec![m(3), d(0), m(3)], "ACGTAC")?,
        ("3^3".into(), 0)
    );

    // Lowercase `u` and the digits `0123` match `T` and `ACGT`; `X` never matches; IUPAC codes
    // match themselves; `N` never matches.
    let ref_mixed = b"acgu0123XRN";
    assert_eq!(
        md_nm(ref_mixed, 1, vec![m(11)], "ACGTACGTARN")?,
        ("8X1N0".into(), 2)
    );
    assert_eq!(
        md_nm(ref_mixed, 1, vec![m(11)], "ACGTACGAAAA")?,
        ("730X0R0N0".into(), 4)
    );
    Ok(())
}
