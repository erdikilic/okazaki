//! Integration tests for strict validation mode on `RecordEditor`.

use std::io;

use okazaki_bam::{Record, RecordBuilder, RecordEditor, RecordRef};
use okazaki_sam::{AuxValueBuf, CigarKind, CigarOp, Flags, Tag};

fn valid_mapped_record() -> Record {
    RecordBuilder::new()
        .set_name("read1")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(10))
        .set_mapping_quality(Some(60))
        .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
        .set_sequence("ACGT")
        .set_quality_scores([30, 31, 32, 33])
        .push_aux(Tag::EDIT_DISTANCE, AuxValueBuf::UInt8(0))
        .build()
        .unwrap()
}

#[test]
fn strict_mode_accepts_valid_records_and_absent_qual() -> io::Result<()> {
    let rec = valid_mapped_record();
    let built = RecordEditor::new(rec.as_ref())
        .set_strict(true)
        .set_aux(Tag::ALIGNMENT_SCORE, AuxValueBuf::Int32(42))
        .build()?;
    assert_eq!(
        built
            .as_ref()
            .aux_get(Tag::ALIGNMENT_SCORE)?
            .unwrap()
            .as_int(),
        Some(42)
    );

    // Absent QUAL (all 0xFF) is valid in strict mode.
    let no_qual = RecordEditor::new(rec.as_ref())
        .set_strict(true)
        .set_sequence_and_quality_scores(&b"ACGT"[..], &[][..])
        .build()?;
    assert!(no_qual.as_ref().quality_scores_absent());

    // Unmapped read with empty CIGAR and non-empty SEQ is valid in strict mode.
    let unmapped = RecordBuilder::new()
        .set_name("u")
        .set_flags(Flags::UNMAPPED)
        .set_sequence("ACGT")
        .build()?;
    let _ = RecordEditor::new(unmapped.as_ref())
        .set_strict(true)
        .build()?;
    Ok(())
}

#[test]
fn strict_mode_rejects_duplicate_aux_tags_and_rolls_back_dst() -> io::Result<()> {
    // Construct raw BAM record with duplicate NM aux tags.
    let rec = valid_mapped_record();
    let mut raw = rec.as_bytes().to_vec();
    AuxValueBuf::UInt8(1).encode_bam(Tag::EDIT_DISTANCE, &mut raw)?;
    let dup = Record::from_bytes(raw)?;

    // Non-strict mode copies verbatim.
    let mut non_strict_out = Vec::new();
    RecordEditor::new(dup.as_ref()).encode_body_into(&mut non_strict_out)?;
    assert!(!non_strict_out.is_empty());

    // Strict mode rejects untouched duplicate tags and leaves `dst` unchanged.
    let mut dst = b"prefix".to_vec();
    let err = RecordEditor::new(dup.as_ref())
        .set_strict(true)
        .encode_body_into(&mut dst)
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert_eq!(dst, b"prefix");

    // Setting the duplicate tag replaces the first copy and drops the second, so strict mode
    // accepts the output.
    let set = RecordEditor::new(dup.as_ref())
        .set_strict(true)
        .set_aux(Tag::EDIT_DISTANCE, AuxValueBuf::UInt8(2))
        .build()?;
    let nm: Vec<_> = set
        .as_ref()
        .aux_iter()
        .filter_map(|f| f.ok().filter(|f| f.tag == Tag::EDIT_DISTANCE))
        .map(|f| f.value.to_owned_buf())
        .collect();
    assert_eq!(nm, [AuxValueBuf::UInt8(2)]);

    // Removing the duplicate tag makes the output clean and accepted by strict mode.
    let cleaned = RecordEditor::new(dup.as_ref())
        .set_strict(true)
        .remove_aux(Tag::EDIT_DISTANCE)
        .build()?;
    assert!(cleaned.as_ref().aux_get(Tag::EDIT_DISTANCE)?.is_none());

    // Duplicate detected even when there are > 32 distinct aux tags before it.
    let mut raw_many = valid_mapped_record().as_bytes().to_vec();
    for i in 0u8..35 {
        let tag = Tag::new(b'X', b'A' + (i % 26));
        let tag = if i >= 26 {
            Tag::new(b'Y', b'A' + (i - 26))
        } else {
            tag
        };
        AuxValueBuf::UInt8(i).encode_bam(tag, &mut raw_many)?;
    }
    AuxValueBuf::UInt8(99).encode_bam(Tag::new(b'X', b'A'), &mut raw_many)?;
    let dup_many = Record::from_bytes(raw_many)?;
    assert_eq!(
        RecordEditor::new(dup_many.as_ref())
            .set_strict(true)
            .build()
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );
    Ok(())
}

#[test]
fn strict_mode_rejects_invalid_qual_cigar_and_negative_coords() -> io::Result<()> {
    let rec = valid_mapped_record();

    // Quality > 93 rejected.
    let err = RecordEditor::new(rec.as_ref())
        .set_strict(true)
        .set_sequence_and_quality_scores(&b"ACGT"[..], &[30, 94, 30, 30][..])
        .build()
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    // Mixed 0xFF and normal quality scores rejected.
    let err_mix = RecordEditor::new(rec.as_ref())
        .set_strict(true)
        .set_sequence_and_quality_scores(&b"ACGT"[..], &[30, 0xff, 30, 30][..])
        .build()
        .unwrap_err();
    assert_eq!(err_mix.kind(), io::ErrorKind::InvalidData);

    // Mapped read with l_seq > 0 and empty CIGAR rejected in strict mode.
    let err_cigar = RecordEditor::new(rec.as_ref())
        .set_strict(true)
        .set_cigar(&[][..])
        .build()
        .unwrap_err();
    assert_eq!(err_cigar.kind(), io::ErrorKind::InvalidData);

    // Core header fields < -1 rejected in strict mode (ref_id, pos, next_ref_id, next_pos).
    for offset in [0usize, 4, 20, 24] {
        let mut raw = rec.as_bytes().to_vec();
        raw[offset..offset + 4].copy_from_slice(&(-2i32).to_le_bytes());
        let bad = RecordRef::from_bytes(&raw)?;
        let mut framed = Vec::new();
        let err = RecordEditor::new(bad)
            .set_strict(true)
            .write_framed_into(&mut framed)
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(framed.is_empty());
    }
    Ok(())
}
