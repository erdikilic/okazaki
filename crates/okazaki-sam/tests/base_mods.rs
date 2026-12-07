//! Integration tests for SAMtags `MM`/`ML` (and legacy `Mm`/`Ml`) base modification decoding.

use std::io;

use okazaki_sam::base_mods::{
    BaseModification, ModCode, ModMode, ModStrand, decode_base_modifications,
    parse_record_base_modifications,
};
use okazaki_sam::{AuxArrayBuf, AuxValueBuf, Flags, Record, Tag};

#[test]
fn forward_single_series_requires_trailing_semicolon() -> io::Result<()> {
    // Sequence: A C G T C A C G (Cs at indices 1, 4, 6)
    let seq = b"ACGTCACG";
    let expected = vec![
        BaseModification {
            query_pos: 1,
            canonical_base: b'C',
            strand: ModStrand::Top,
            code: ModCode::Code(b'm'),
            mode: ModMode::Implicit,
            likelihood: Some(250),
        },
        BaseModification {
            query_pos: 6,
            canonical_base: b'C',
            strand: ModStrand::Top,
            code: ModCode::Code(b'm'),
            mode: ModMode::Implicit,
            likelihood: Some(128),
        },
    ];

    // Explicit '.' mode with trailing ';'
    assert_eq!(
        decode_base_modifications(b"C+m.,0,1;", Some(&[250, 128]), seq, false)?,
        expected
    );
    // Omitted mode (defaults to Implicit)
    assert_eq!(
        decode_base_modifications(b"C+m,0,1;", Some(&[250, 128]), seq, false)?,
        expected
    );
    // htslib: "Hit end of MM tag. Missing semicolon?"
    for mm in [&b"C+m,0,1"[..], b"C+m?", b"C+m,0;A+a,0"] {
        let err = decode_base_modifications(mm, None, seq, false).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }
    Ok(())
}

#[test]
fn multi_code_series_consumes_consecutive_ml_per_position() -> io::Result<()> {
    // Sequence: C A C G C (Cs at 0, 2, 4). Deltas 0, 1 -> positions 0 and 4.
    let mods = decode_base_modifications(b"C+mh?,0,1;", Some(&[10, 20, 30, 40]), b"CACGC", false)?;
    assert_eq!(
        mods,
        vec![
            BaseModification {
                query_pos: 0,
                canonical_base: b'C',
                strand: ModStrand::Top,
                code: ModCode::Code(b'm'),
                mode: ModMode::Explicit,
                likelihood: Some(10),
            },
            BaseModification {
                query_pos: 0,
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
        ]
    );
    Ok(())
}

#[test]
fn multiple_series_chebi_and_bottom_strand_and_n_base() -> io::Result<()> {
    // Sequence: A C G T A
    // Series 1: C+76792?,0 -> pos 1 (ML=200)
    // Series 2: G-a.,0 -> pos 2 (ML=150)
    // Series 3: N+n,1,2 -> skip 1 -> pos 1, skip 2 -> pos 4 (ML=10, 20)
    // Series 4: T+g? (no modified bases) -> emits nothing
    let mods = decode_base_modifications(
        b"C+76792?,0;G-a.,0;N+n,1,2;T+g?;",
        Some(&[200, 150, 10, 20]),
        b"ACGTA",
        false,
    )?;
    assert_eq!(mods.len(), 4);
    assert_eq!(mods[0].query_pos, 1);
    assert_eq!(mods[0].code, ModCode::Chebi(76792));
    assert_eq!(mods[0].mode, ModMode::Explicit);
    assert_eq!(mods[0].likelihood, Some(200));

    assert_eq!(mods[1].query_pos, 2);
    assert_eq!(mods[1].strand, ModStrand::Bottom);
    assert_eq!(mods[1].code, ModCode::Code(b'a'));
    assert_eq!(mods[1].mode, ModMode::Implicit);
    assert_eq!(mods[1].likelihood, Some(150));

    assert_eq!(mods[2].query_pos, 1);
    assert_eq!(mods[2].canonical_base, b'N');
    assert_eq!(mods[2].likelihood, Some(10));

    assert_eq!(mods[3].query_pos, 4);
    assert_eq!(mods[3].canonical_base, b'N');
    assert_eq!(mods[3].likelihood, Some(20));
    Ok(())
}

#[test]
fn reverse_complemented_read_uses_original_5prime_orientation() -> io::Result<()> {
    // Original 5'->3' read: A C G T C A (len 6), Cs at original indices 1 and 4.
    // Stored reverse-complemented SEQ: T G A C G T
    //   idx 0: T (orig 5: A)
    //   idx 1: G (orig 4: C)
    //   idx 2: A (orig 3: T)
    //   idx 3: C (orig 2: G)
    //   idx 4: G (orig 1: C)
    //   idx 5: T (orig 0: A)
    // MM: C+m,0,0; -> first original C is at stored idx 4, second is at stored idx 1.
    let mods = decode_base_modifications(b"C+m,0,0;", Some(&[240, 120]), b"TGACGT", true)?;
    assert_eq!(mods.len(), 2);
    assert_eq!(mods[0].query_pos, 4);
    assert_eq!(mods[0].likelihood, Some(240));
    assert_eq!(mods[1].query_pos, 1);
    assert_eq!(mods[1].likelihood, Some(120));

    // Original A at orig indices 0 (stored 5) and 5 (stored 0), with N matching all bases.
    let mods_a = decode_base_modifications(b"A+a,0,0;N+n,2;", None, b"TGACGT", true)?;
    assert_eq!(mods_a.len(), 3);
    assert_eq!(mods_a[0].query_pos, 5);
    assert_eq!(mods_a[1].query_pos, 0);
    assert_eq!(mods_a[2].query_pos, 3); // orig idx 2 -> stored idx 6 - 1 - 2 = 3
    assert_eq!(mods_a[0].likelihood, None);
    Ok(())
}

#[test]
fn rna_u_matches_t_in_forward_and_a_in_reverse() -> io::Result<()> {
    let fwd = decode_base_modifications(b"U+a,0,1;", Some(&[99, 101]), b"ATGTT", false)?;
    assert_eq!(fwd[0].query_pos, 1);
    assert_eq!(fwd[0].canonical_base, b'U');
    assert_eq!(fwd[1].query_pos, 4);

    // Reverse complement of "ATGTT" is "AACAT" (stored A at 3 -> orig T at 1; stored A at 0 -> orig
    // T at 4).
    let rev = decode_base_modifications(b"U+a,0,1;", Some(&[99, 101]), b"AACAT", true)?;
    assert_eq!(rev[0].query_pos, 3);
    assert_eq!(rev[1].query_pos, 0);
    Ok(())
}

#[test]
fn empty_mm_and_parse_record_legacy_tags() -> io::Result<()> {
    assert!(decode_base_modifications(b"", None, b"ACGT", false)?.is_empty());
    assert!(decode_base_modifications(b"", Some(&[]), b"ACGT", false)?.is_empty());

    // Record without MM returns empty.
    let mut rec = Record::new();
    rec.sequence = b"ACGT".to_vec();
    assert!(parse_record_base_modifications(&rec)?.is_empty());

    // Legacy Mm / Ml tags.
    rec.aux.push((
        Tag::new(b'M', b'm'),
        AuxValueBuf::String(b"C+m,0;".to_vec()),
    ));
    rec.aux.push((
        Tag::new(b'M', b'l'),
        AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![180])),
    ));
    let mods = parse_record_base_modifications(&rec)?;
    assert_eq!(mods.len(), 1);
    assert_eq!(mods[0].query_pos, 1);
    assert_eq!(mods[0].likelihood, Some(180));

    // Standard MM / ML take precedence over legacy Mm / Ml.
    rec.flags = Flags::REVERSE_COMPLEMENTED;
    rec.aux.push((
        Tag::BASE_MODIFICATIONS,
        AuxValueBuf::String(b"A+a?,0;".to_vec()),
    ));
    rec.aux.push((
        Tag::BASE_MODIFICATION_PROBABILITIES,
        AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![222])),
    ));
    // Stored seq is "ACGT" reverse-complemented -> orig is "ACGT" -> orig A at 0 is stored T at 3.
    let mods2 = parse_record_base_modifications(&rec)?;
    assert_eq!(mods2.len(), 1);
    assert_eq!(mods2[0].query_pos, 3);
    assert_eq!(mods2[0].code, ModCode::Code(b'a'));
    assert_eq!(mods2[0].likelihood, Some(222));
    Ok(())
}

#[test]
fn record_selects_mm_and_ml_independently_like_htslib() -> io::Result<()> {
    // htslib picks MM (else Mm) and ML (else Ml) independently: MM pairs with legacy Ml.
    let mut rec = Record::new();
    rec.sequence = b"ACGT".to_vec();
    rec.aux.push((
        Tag::BASE_MODIFICATIONS,
        AuxValueBuf::String(b"C+m,0;".to_vec()),
    ));
    rec.aux.push((
        Tag::new(b'M', b'l'),
        AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![180])),
    ));
    let mods = parse_record_base_modifications(&rec)?;
    assert_eq!(mods.len(), 1);
    assert_eq!(mods[0].query_pos, 1);
    assert_eq!(mods[0].likelihood, Some(180));

    // Legacy Mm pairs with modern ML.
    rec.aux.clear();
    rec.aux.push((
        Tag::new(b'M', b'm'),
        AuxValueBuf::String(b"C+m,0;".to_vec()),
    ));
    rec.aux.push((
        Tag::BASE_MODIFICATION_PROBABILITIES,
        AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![200])),
    ));
    let mods = parse_record_base_modifications(&rec)?;
    assert_eq!(mods.len(), 1);
    assert_eq!(mods[0].likelihood, Some(200));

    // ML takes precedence over Ml when both are present.
    rec.aux.push((
        Tag::new(b'M', b'l'),
        AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![7])),
    ));
    let mods = parse_record_base_modifications(&rec)?;
    assert_eq!(mods[0].likelihood, Some(200));
    Ok(())
}

#[test]
fn record_mn_must_match_sequence_length() -> io::Result<()> {
    // htslib: "MM/MN data length is incompatible with SEQ length".
    let mut rec = Record::new();
    rec.sequence = b"ACGTCC".to_vec();
    rec.aux.push((
        Tag::BASE_MODIFICATIONS,
        AuxValueBuf::String(b"C+m?,0,1;".to_vec()),
    ));
    rec.aux.push((
        Tag::BASE_MODIFICATION_PROBABILITIES,
        AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![200, 50])),
    ));
    rec.aux.push((
        Tag::BASE_MODIFICATION_SEQUENCE_LENGTH,
        AuxValueBuf::Int32(10),
    ));
    let err = parse_record_base_modifications(&rec).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    // A non-integer MN is rejected as well.
    rec.aux.pop();
    rec.aux.push((
        Tag::BASE_MODIFICATION_SEQUENCE_LENGTH,
        AuxValueBuf::String(b"6".to_vec()),
    ));
    let err = parse_record_base_modifications(&rec).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    // A matching MN (any integer width) is accepted.
    rec.aux.pop();
    rec.aux.push((
        Tag::BASE_MODIFICATION_SEQUENCE_LENGTH,
        AuxValueBuf::UInt8(6),
    ));
    assert_eq!(parse_record_base_modifications(&rec)?.len(), 2);

    // MN is not checked when SEQ is absent.
    rec.aux.pop();
    rec.aux.push((
        Tag::BASE_MODIFICATION_SEQUENCE_LENGTH,
        AuxValueBuf::Int32(10),
    ));
    rec.sequence.clear();
    rec.aux
        .retain(|(tag, _)| *tag != Tag::BASE_MODIFICATION_PROBABILITIES);
    rec.aux[0].1 = AuxValueBuf::String(b"C+m?;".to_vec());
    assert!(parse_record_base_modifications(&rec)?.is_empty());
    Ok(())
}

#[test]
fn modification_code_count_is_capped_like_htslib() -> io::Result<()> {
    // 255 codes across series are accepted; the 256th is rejected ("Too many base modification
    // types"), which bounds the output when ML is absent.
    let letters: Vec<u8> = (b'a'..=b'z').chain(b'A'..=b'Z').collect();
    let series = |n: usize| -> Vec<u8> {
        let mut mm = b"C+".to_vec();
        mm.extend(letters.iter().cycle().take(n));
        mm.extend_from_slice(b",0;");
        mm
    };
    let mut ok = series(200);
    ok.extend(series(55));
    assert_eq!(
        decode_base_modifications(&ok, None, b"CC", false)?.len(),
        255
    );

    let mut bad = series(200);
    bad.extend(series(56));
    let err = decode_base_modifications(&bad, None, b"CC", false).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    // A huge single-series header fails before any delta is expanded.
    let mut huge = b"C+".to_vec();
    huge.extend(letters.iter().cycle().take(100_000));
    huge.extend(std::iter::repeat_n(&b",0"[..], 100_000).flatten());
    huge.push(b';');
    let seq = vec![b'C'; 100_000];
    let err = decode_base_modifications(&huge, None, &seq, false).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    Ok(())
}

#[test]
fn error_cases_return_invalid_data() {
    type BadInput<'a> = (&'a [u8], Option<&'a [u8]>, &'a [u8], bool);
    let bad_inputs: &[BadInput<'_>] = &[
        (b";", None, b"ACGT", false),
        (b"C+m,0;;A+a,0;", None, b"ACGT", false),
        (b"C+", None, b"ACGT", false),
        (b"X+m,0;", None, b"ACGT", false),
        (b"C*m,0;", None, b"ACGT", false),
        (b"C+?", None, b"ACGT", false),
        (b"C+m1,0;", None, b"ACGT", false),
        (b"C+m,;", None, b"ACGT", false),
        (b"C+m,0,,1;", None, b"ACGTCC", false),
        (b"C+m,-1;", None, b"ACGT", false),
        (b"C+m,1;", None, b"ACGT", false),      // only 1 C in seq
        (b"C+m,0;", Some(&[]), b"ACGT", false), // ML too short
        (b"C+m,0;", Some(&[1, 2]), b"ACGT", false), // ML too long
        (b"C+mh,0;", Some(&[1]), b"ACGT", false), // 2 codes need 2 ML entries
        (b"", Some(&[1]), b"ACGT", false),      // empty MM with non-empty ML
        (b"C+m,0", None, b"ACGT", false),       // missing final ';'
    ];
    for &(mm, ml, seq, is_rev) in bad_inputs {
        let err = decode_base_modifications(mm, ml, seq, is_rev).expect_err(&format!(
            "expected error for MM={}",
            String::from_utf8_lossy(mm)
        ));
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    // Wrong aux types on Record.
    let mut rec = Record::new();
    rec.sequence = b"ACGT".to_vec();
    rec.aux
        .push((Tag::BASE_MODIFICATIONS, AuxValueBuf::UInt8(1)));
    assert_eq!(
        parse_record_base_modifications(&rec).unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );

    rec.aux.clear();
    rec.aux.push((
        Tag::BASE_MODIFICATIONS,
        AuxValueBuf::String(b"C+m,0;".to_vec()),
    ));
    rec.aux.push((
        Tag::BASE_MODIFICATION_PROBABILITIES,
        AuxValueBuf::Array(AuxArrayBuf::Int8(vec![1])),
    ));
    assert_eq!(
        parse_record_base_modifications(&rec).unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
}
