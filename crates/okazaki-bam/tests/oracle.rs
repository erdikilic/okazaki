//! Tests checking SIMD kernels against scalar code, BAM record round trips and edits, and BAI
//! queries against a linear scan.

use std::io::Cursor;

use okazaki_bam::{
    Reader, ReaderBuilder, Record, RecordBuilder, RecordEditor, RecordRef, Writer, simd,
};
use okazaki_bgzf::{CompressionLevel, Reader as BgzfReader};
use okazaki_sam::{
    AuxArrayBuf, AuxValueBuf, CigarKind, CigarOp, Flags, Header, Tag, format_aux_text,
    parse_aux_text_fields,
};

#[test]
fn simd_unpack_and_pack_match_scalar_at_all_lengths() {
    let mut seq = Vec::new();
    for len in 0..=260 {
        seq.clear();
        for i in 0..len {
            seq.push(simd::BAM_BASES[(i * 7 + i / 3) & 0x0f]);
        }
        let mut packed = Vec::new();
        simd::pack_seq(&seq, &mut packed);
        assert_eq!(packed.len(), len.div_ceil(2));

        let mut unpacked_simd = Vec::new();
        simd::unpack_seq(&packed, len, &mut unpacked_simd);
        assert_eq!(unpacked_simd, seq, "SIMD unpack mismatch at len={len}");

        let mut unpacked_scalar = Vec::new();
        simd::unpack_seq_scalar(&packed, &mut unpacked_scalar);
        unpacked_scalar.truncate(len);
        assert_eq!(unpacked_scalar, seq, "scalar unpack mismatch at len={len}");
    }
}

#[test]
fn simd_slice_packed_seq_matches_naive_at_even_and_odd_offsets() {
    let len = 259;
    let ascii: Vec<u8> = (0..len)
        .map(|i| simd::BAM_BASES[(i * 11 + 3) & 0x0f])
        .collect();
    let mut packed = Vec::new();
    simd::pack_seq(&ascii, &mut packed);

    for start in [
        0, 1, 2, 3, 15, 16, 17, 31, 32, 33, 63, 64, 65, 127, 250, 258,
    ] {
        for end in [
            start,
            start + 1,
            start + 2,
            start + 33,
            start + 64,
            start + 71,
            len,
        ] {
            if end > len {
                continue;
            }
            let mut sliced_packed = Vec::new();
            simd::slice_packed_seq(&packed, start, end, &mut sliced_packed);

            let mut expected_packed = Vec::new();
            simd::pack_seq(&ascii[start..end], &mut expected_packed);
            assert_eq!(
                sliced_packed, expected_packed,
                "packed slice mismatch at [{start}, {end})"
            );

            let mut unpacked = Vec::new();
            simd::unpack_seq(&sliced_packed, end - start, &mut unpacked);
            assert_eq!(unpacked, &ascii[start..end]);
        }
    }
}

#[test]
fn simd_gc_count_matches_ascii_including_odd_length_with_nonzero_padding() {
    for len in [
        0, 1, 2, 3, 31, 32, 33, 63, 64, 65, 127, 128, 129, 4097, 8195,
    ] {
        let ascii: Vec<u8> = (0..len)
            .map(|i| simd::BAM_BASES[(i * 5 + 1) & 0x0f])
            .collect();
        let expected_gc = ascii.iter().filter(|&&b| b == b'G' || b == b'C').count();
        let mut packed = Vec::new();
        simd::pack_seq(&ascii, &mut packed);
        // Set the padding nibble of odd lengths to `G` (4); it must not be counted.
        if !len.is_multiple_of(2) {
            *packed.last_mut().unwrap() |= 0x04;
        }
        assert_eq!(
            simd::count_gc_packed(&packed, len),
            expected_gc,
            "GC count mismatch at len={len}"
        );
    }
}

#[test]
fn simd_qual_checks_exact_at_every_mismatch_position() {
    for len in [0, 1, 15, 31, 32, 33, 63, 64, 65, 130] {
        let mut absent = vec![0xffu8; len];
        assert_eq!(simd::qual_is_absent(&absent), len > 0);
        if len > 0 {
            absent[len - 1] = 30;
            assert!(!simd::qual_is_absent(&absent));
            absent[len - 1] = 0xff;
            absent[0] = 0xfe;
            assert!(!simd::qual_is_absent(&absent));
        }

        let mut valid = vec![40u8; len];
        assert!(simd::qual_all_le(&valid, 93));
        if len > 0 {
            valid[len - 1] = 94;
            assert!(!simd::qual_all_le(&valid, 93));
            valid[len - 1] = 93;
            valid[0] = 255;
            assert!(!simd::qual_all_le(&valid, 93));
        }
    }
}

#[test]
fn aligned_record_and_long_cigar_roundtrip() {
    let mut header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:coordinate\n").unwrap();
    header.add_reference(b"chr1", 10_000_000).unwrap();
    header
        .push_program(
            b"okazaki",
            Some(b"okazaki"),
            Some(b"0.1.0"),
            Some(b"okazaki test"),
        )
        .unwrap();

    // An aligned record with several CIGAR operations and every aux type.
    let seq1 = b"ACGTACGTNNACGTACGT";
    let qual1 = vec![35u8; seq1.len()];
    let rec1 = RecordBuilder::new()
        .set_name(b"aligned_read_1")
        .set_flags(Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED)
        .set_reference_id(Some(0))
        .set_alignment_start(Some(1001))
        .set_mapping_quality(Some(60))
        .set_mate_reference_id(Some(0))
        .set_mate_alignment_start(Some(1201))
        .set_template_length(250)
        .set_cigar(vec![
            CigarOp::new(CigarKind::SoftClip, 2),
            CigarOp::new(CigarKind::Match, 10),
            CigarOp::new(CigarKind::Insertion, 2),
            CigarOp::new(CigarKind::Deletion, 3),
            CigarOp::new(CigarKind::Match, 4),
        ])
        .set_sequence(seq1)
        .set_quality_scores(&qual1)
        .push_aux(Tag::READ_GROUP, AuxValueBuf::String(b"rg1".to_vec()))
        .push_aux(Tag::EDIT_DISTANCE, AuxValueBuf::UInt8(2))
        .push_aux(Tag::new(b'q', b's'), AuxValueBuf::Float(24.5))
        .push_aux(
            Tag::BASE_MODIFICATION_PROBABILITIES,
            AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![10, 200, 255])),
        )
        .push_aux(
            Tag::new(b'm', b'v'),
            AuxValueBuf::Array(AuxArrayBuf::Int8(vec![5, 1, 0, 1, 0])),
        )
        .build()
        .unwrap();

    // A CIGAR of more than 65,535 operations, stored in `CG:B:I` (SAMv1 §4.2.2).
    let long_ops: Vec<CigarOp> = (0..70_000)
        .map(|i| {
            if i % 2 == 0 {
                CigarOp::new(CigarKind::Match, 1)
            } else {
                CigarOp::new(CigarKind::Deletion, 1)
            }
        })
        .collect();
    let seq2 = vec![b'A'; 35_000];
    let qual2 = vec![30u8; 35_000];
    let rec2 = RecordBuilder::new()
        .set_name(b"long_cigar_read")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(5001))
        .set_mapping_quality(Some(55))
        .set_cigar(long_ops.clone())
        .set_sequence(&seq2)
        .set_quality_scores(&qual2)
        .build()
        .unwrap();

    let mut bam_bytes = Vec::new();
    {
        let mut w = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
            &mut bam_bytes,
            CompressionLevel::FAST,
        ));
        w.write_header(&header).unwrap();
        w.write_record(rec1.as_ref()).unwrap();
        w.write_record(rec2.as_ref()).unwrap();
        w.into_inner().finish().unwrap();
    }

    // Read back, resolving the 70,000-operation CIGAR from `CG`.
    {
        let mut r = Reader::new(Cursor::new(&bam_bytes));
        let header = r.read_header().unwrap();
        assert_eq!(header.references().len(), 1);
        assert_eq!(header.references()[0].name, b"chr1");
        assert_eq!(header.references()[0].length, 10_000_000);

        let mut b = Record::default();
        assert!(r.read_record(&mut b).unwrap());
        assert_eq!(b.as_ref().name(), Some(b"aligned_read_1".as_slice()));
        assert_eq!(b.as_ref().alignment_start(), Some(1001));
        assert_eq!(b.as_ref().sequence_to_vec(), seq1);
        assert_eq!(b.as_ref().quality_scores(), qual1.as_slice());

        assert!(r.read_record(&mut b).unwrap());
        assert_eq!(b.as_ref().name(), Some(b"long_cigar_read".as_slice()));
        let resolved = b.as_ref().cigar().unwrap();
        assert_eq!(resolved.len(), 70_000);
        let decoded: Vec<CigarOp> = resolved.iter().map(|x| x.unwrap()).collect();
        assert_eq!(decoded, long_ops);
        assert_eq!(b.as_ref().sequence_to_vec(), seq2);
        assert!(!r.read_record(&mut b).unwrap());
    }
}

#[test]
fn record_editor_splices_odd_window_and_aux() {
    let seq = b"AACCGTTGGCCAATTGGCC";
    let qual: Vec<u8> = (10..10 + seq.len() as u8).collect();
    let kinetics: Vec<u16> = (100..100 + seq.len() as u16).collect();
    let rec = RecordBuilder::new()
        .set_name(b"r_orig")
        .set_flags(Flags::UNMAPPED)
        .set_sequence(seq)
        .set_quality_scores(&qual)
        .push_aux(Tag::READ_GROUP, AuxValueBuf::String(b"grp0".to_vec()))
        .push_aux(
            Tag::new(b'i', b'p'),
            AuxValueBuf::Array(AuxArrayBuf::UInt16(kinetics.clone())),
        )
        .push_aux(
            Tag::new(b'd', b's'),
            AuxValueBuf::String(b"dropme".to_vec()),
        )
        .push_aux(Tag::new(b'q', b's'), AuxValueBuf::Float(10.0))
        .build()
        .unwrap();

    // An odd start: slice SEQ, QUAL and the `ip` B:S array to [3, 14), remove `ds`, replace
    // `qs` with 22.5 and append `MN` = 11.
    let mut edited_body = Vec::new();
    RecordEditor::new(rec.as_ref())
        .slice_sequence(3, 14)
        .set_name(b"r_orig_segment_1")
        .slice_aux_array(Tag::new(b'i', b'p'), 3, 14)
        .remove_aux(Tag::new(b'd', b's'))
        .set_aux(Tag::new(b'q', b's'), AuxValueBuf::Float(22.5))
        .set_aux(
            Tag::BASE_MODIFICATION_SEQUENCE_LENGTH,
            AuxValueBuf::Int32(11),
        )
        .encode_body_into(&mut edited_body)
        .unwrap();

    let edited = RecordRef::from_bytes(&edited_body).unwrap();
    let header = Header::new();
    let mut bam_bytes = Vec::new();
    {
        let mut w = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
            &mut bam_bytes,
            CompressionLevel::FAST,
        ));
        w.write_header(&header).unwrap();
        w.write_record(edited).unwrap();
        w.into_inner().finish().unwrap();
    }

    let mut r = Reader::new(Cursor::new(&bam_bytes));
    r.read_header().unwrap();
    let mut b = Record::default();
    assert!(r.read_record(&mut b).unwrap());
    let got = b.as_ref();
    assert_eq!(got.name(), Some(b"r_orig_segment_1".as_slice()));
    assert_eq!(got.sequence_to_vec(), &seq[3..14]);
    assert_eq!(got.quality_scores(), &qual[3..14]);
    let aux = |tag: Tag| got.aux_get(tag).unwrap().map(|v| v.to_owned_buf());
    assert_eq!(
        aux(Tag::READ_GROUP),
        Some(AuxValueBuf::String(b"grp0".to_vec()))
    );
    assert_eq!(aux(Tag::new(b'd', b's')), None);
    assert_eq!(aux(Tag::new(b'q', b's')), Some(AuxValueBuf::Float(22.5)));
    assert_eq!(
        aux(Tag::BASE_MODIFICATION_SEQUENCE_LENGTH),
        Some(AuxValueBuf::Int32(11))
    );
    assert_eq!(
        aux(Tag::new(b'i', b'p')),
        Some(AuxValueBuf::Array(AuxArrayBuf::UInt16(
            kinetics[3..14].to_vec()
        )))
    );
    assert!(!r.read_record(&mut b).unwrap());
}

#[test]
fn header_pg_handles_dangling_and_cyclic_chains_safely() {
    let dangling = Header::parse_sam_text(b"@PG\tID:pg1\tPP:ghost\n").unwrap();
    let mut h1 = dangling;
    assert!(
        h1.push_program(b"okazaki", Some(b"okazaki"), Some(b"0.1.0"), None)
            .is_err()
    );
    assert_eq!(h1.programs().count(), 1);

    let mut cyclic =
        Header::parse_sam_text(b"@PG\tID:a\tPP:b\n@PG\tID:b\tPP:c\n@PG\tID:c\tPP:b\n").unwrap();
    assert!(
        cyclic
            .push_program(b"okazaki", Some(b"okazaki"), None, None)
            .is_err()
    );
    assert_eq!(cyclic.programs().count(), 3);
}

#[test]
fn sam_aux_text_roundtrip() {
    let text = b"MM:Z:C+m,1;\tML:B:C,200,7\tMN:i:4\tqs:f:12.5\tXA:A:x\tXH:H:1A2B\tXS:B:s,-3,4";
    let parsed = parse_aux_text_fields(text).unwrap();
    let mut bin = Vec::new();
    for (t, v) in &parsed {
        v.encode_bam(*t, &mut bin).unwrap();
    }
    let mut rendered = Vec::new();
    for (i, field) in okazaki_sam::AuxIter::new(&bin).enumerate() {
        let field = field.unwrap();
        if i > 0 {
            rendered.push(b'\t');
        }
        format_aux_text(&mut rendered, field.tag, field.value);
    }
    assert_eq!(rendered.as_slice(), text);
}

#[test]
fn zero_copy_par_reader_matches_sequential_on_real_pacbio_bam() {
    use std::sync::Arc;
    use std::sync::atomic::{AtomicU64, Ordering};

    let sample_buf = std::env::var_os("OKAZAKI_TEST_BAM").map_or_default(std::path::PathBuf::from);
    let sample = sample_buf.as_path();
    if !sample.exists() {
        return;
    }

    // Expected totals from sequential `read_record`.
    let mut seq_reader = Reader::from_path(sample).unwrap();
    seq_reader.read_header().unwrap();
    let mut rec = Record::default();
    let (mut exp_reads, mut exp_bases, mut exp_gc, mut exp_name_sum, mut exp_qual_sum) =
        (0u64, 0u64, 0u64, 0u64, 0u64);
    while seq_reader.read_record(&mut rec).unwrap() {
        let r = rec.as_ref();
        exp_reads += 1;
        exp_bases += r.sequence_len() as u64;
        exp_gc += r.gc_count() as u64;
        exp_name_sum += r
            .name()
            .unwrap_or(&[])
            .iter()
            .map(|&b| u64::from(b))
            .sum::<u64>();
        exp_qual_sum += r
            .quality_scores()
            .iter()
            .map(|&q| u64::from(q))
            .sum::<u64>();
    }

    // Zero-copy parallel reader on a shared 4-thread pool.
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap(),
    );
    let mut par_reader = ReaderBuilder::new()
        .set_rayon_pool(Arc::clone(&pool))
        .build_from_path(sample)
        .unwrap();
    par_reader.read_header().unwrap();
    let reads = AtomicU64::new(0);
    let bases = AtomicU64::new(0);
    let gc = AtomicU64::new(0);
    let name_sum = AtomicU64::new(0);
    let qual_sum = AtomicU64::new(0);

    par_reader
        .into_par_for_each_zero_copy_on_pool(&pool, |batch| {
            let (mut lr, mut lb, mut lg, mut ln, mut lq) = (0, 0, 0, 0, 0);
            for r in batch.iter() {
                lr += 1;
                lb += r.sequence_len() as u64;
                lg += r.gc_count() as u64;
                ln += r
                    .name()
                    .unwrap_or(&[])
                    .iter()
                    .map(|&b| u64::from(b))
                    .sum::<u64>();
                lq += r
                    .quality_scores()
                    .iter()
                    .map(|&q| u64::from(q))
                    .sum::<u64>();
            }
            reads.fetch_add(lr, Ordering::Relaxed);
            bases.fetch_add(lb, Ordering::Relaxed);
            gc.fetch_add(lg, Ordering::Relaxed);
            name_sum.fetch_add(ln, Ordering::Relaxed);
            qual_sum.fetch_add(lq, Ordering::Relaxed);
            Ok(())
        })
        .unwrap();

    assert_eq!(reads.load(Ordering::Relaxed), exp_reads);
    assert_eq!(bases.load(Ordering::Relaxed), exp_bases);
    assert_eq!(gc.load(Ordering::Relaxed), exp_gc);
    assert_eq!(name_sum.load(Ordering::Relaxed), exp_name_sum);
    assert_eq!(qual_sum.load(Ordering::Relaxed), exp_qual_sum);
}

#[test]
fn zero_copy_par_reader_handles_mega_record_straddling_multiple_batches() {
    use std::sync::{Arc, Mutex};

    let header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:unsorted\n").unwrap();
    let mut expected_records: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let mut bam_bytes = Vec::new();
    {
        let mut w = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
            &mut bam_bytes,
            CompressionLevel::FAST,
        ));
        w.write_header(&header).unwrap();

        // 50 short records before the long one.
        for i in 0..50 {
            let name = format!("pre_{i}").into_bytes();
            let seq = b"ACGT".repeat(100);
            let qual = vec![30u8; seq.len()];
            let r = RecordBuilder::new()
                .set_name(&name)
                .set_flags(Flags::UNMAPPED)
                .set_sequence(&seq)
                .set_quality_scores(&qual)
                .build()
                .unwrap();
            w.write_record(r.as_ref()).unwrap();
            expected_records.push((name, seq));
        }

        // A 900,000-base record (about 1.35 MiB of BAM), longer than several batches.
        let mega_name = b"mega_read_straddling_batches".to_vec();
        let mega_seq: Vec<u8> = (0..900_000).map(|i| b"ACGT"[(i * 3 + i / 7) & 3]).collect();
        let mega_qual = vec![35u8; mega_seq.len()];
        let mega_rec = RecordBuilder::new()
            .set_name(&mega_name)
            .set_flags(Flags::UNMAPPED)
            .set_sequence(&mega_seq)
            .set_quality_scores(&mega_qual)
            .build()
            .unwrap();
        w.write_record(mega_rec.as_ref()).unwrap();
        expected_records.push((mega_name, mega_seq));

        // 50 short records after it.
        for i in 0..50 {
            let name = format!("post_{i}").into_bytes();
            let seq = b"TGCA".repeat(120);
            let qual = vec![28u8; seq.len()];
            let r = RecordBuilder::new()
                .set_name(&name)
                .set_flags(Flags::UNMAPPED)
                .set_sequence(&seq)
                .set_quality_scores(&qual)
                .build()
                .unwrap();
            w.write_record(r.as_ref()).unwrap();
            expected_records.push((name, seq));
        }

        w.into_inner().finish().unwrap();
    }

    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap(),
    );
    let bgzf = okazaki_bgzf::ReaderBuilder::new()
        .set_rayon_pool(Arc::clone(&pool))
        .set_blocks_per_batch(4) // Batches of at most 256 KiB.
        .build_from_reader(Cursor::new(bam_bytes))
        .unwrap();
    let mut reader = Reader::from_decompressed(bgzf);
    reader.read_header().unwrap();

    let seen: Mutex<Vec<(Vec<u8>, Vec<u8>)>> = Mutex::new(Vec::new());
    reader
        .into_par_for_each_zero_copy_on_pool(&pool, |batch| {
            let mut local = Vec::new();
            for r in batch.iter() {
                local.push((r.name().unwrap().to_vec(), r.sequence_to_vec()));
            }
            seen.lock().unwrap().extend(local);
            Ok(())
        })
        .unwrap();

    let mut actual = seen.into_inner().unwrap();
    expected_records.sort_by(|a, b| a.0.cmp(&b.0));
    actual.sort_by(|a, b| a.0.cmp(&b.0));
    assert_eq!(actual.len(), expected_records.len());
    for (a, e) in actual.iter().zip(expected_records.iter()) {
        assert_eq!(a.0, e.0);
        assert_eq!(a.1, e.1);
    }
}

#[test]
fn bai_build_write_parse_and_query_matches_linear_scan() {
    use okazaki_bam::IndexedReader;
    use okazaki_bam::bai::Index as BaiIndex;

    let mut header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:coordinate\n").unwrap();
    header.add_reference(b"chr1", 500_000).unwrap();
    header.add_reference(b"chr2", 300_000).unwrap();
    header.add_reference(b"chr3_empty", 100_000).unwrap();

    // Coordinate-sorted records spanning several 16 kbp linear-index windows and BAI bins.
    #[derive(Clone)]
    struct Spec {
        name: String,
        ref_id: Option<usize>,
        pos: Option<u32>,
        span: u32,
        unmapped: bool,
    }

    let mut specs = Vec::new();
    // chr1: 150 bp reads every 500 bp from 0 to 120,000, plus two long spliced alignments.
    let mut chr1_specs = Vec::new();
    for i in 0..240u32 {
        let pos = i * 500;
        chr1_specs.push(Spec {
            name: format!("c1_short_{i}"),
            ref_id: Some(0),
            pos: Some(pos),
            span: 150,
            unmapped: false,
        });
    }
    // Long reads crossing 16 kbp window and 2^17-base bin boundaries.
    chr1_specs.push(Spec {
        name: "c1_giant_10k_to_50k".into(),
        ref_id: Some(0),
        pos: Some(10_000),
        span: 40_000,
        unmapped: false,
    });
    chr1_specs.push(Spec {
        name: "c1_giant_120k_to_260k".into(),
        ref_id: Some(0),
        pos: Some(120_000),
        span: 140_000,
        unmapped: false,
    });
    // A placed unmapped read on chr1 at 0-based position 30,000.
    chr1_specs.push(Spec {
        name: "c1_placed_unmapped".into(),
        ref_id: Some(0),
        pos: Some(30_000),
        span: 1,
        unmapped: true,
    });
    chr1_specs.sort_by_key(|s| (s.pos.unwrap(), s.name.clone()));
    specs.extend(chr1_specs);

    // chr2: reads from 10,000 to 80,000.
    for i in 0..100u32 {
        let pos = 10_000 + i * 700;
        specs.push(Spec {
            name: format!("c2_r_{i}"),
            ref_id: Some(1),
            pos: Some(pos),
            span: 200,
            unmapped: false,
        });
    }

    // 5 unplaced unmapped reads at the end.
    for i in 0..5 {
        specs.push(Spec {
            name: format!("unplaced_{i}"),
            ref_id: None,
            pos: None,
            span: 0,
            unmapped: true,
        });
    }

    let mut bam_bytes = Vec::new();
    {
        let mut w = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
            &mut bam_bytes,
            CompressionLevel::FAST,
        ));
        w.write_header(&header).unwrap();
        for s in &specs {
            let mut b = RecordBuilder::new().set_name(s.name.as_bytes());
            if s.unmapped {
                b = b
                    .set_flags(Flags::UNMAPPED)
                    .set_reference_id(s.ref_id)
                    .set_alignment_start(s.pos.map(|p| p + 1))
                    .set_sequence(b"ACGTACGT")
                    .set_quality_scores([30u8; 8]);
            } else {
                // Long spans use a reference skip, so the record stays small while its reference
                // span is exact.
                let cigar = if s.span > 500 {
                    vec![
                        CigarOp::new(CigarKind::Match, 50),
                        CigarOp::new(CigarKind::Skip, s.span - 100),
                        CigarOp::new(CigarKind::Match, 50),
                    ]
                } else {
                    vec![CigarOp::new(CigarKind::Match, s.span)]
                };
                let seq_len = if s.span > 500 { 100 } else { s.span as usize };
                let seq = vec![b'A'; seq_len];
                let qual = vec![32u8; seq_len];
                b = b
                    .set_flags(Flags::empty())
                    .set_reference_id(s.ref_id)
                    .set_alignment_start(s.pos.map(|p| p + 1))
                    .set_mapping_quality(Some(60))
                    .set_cigar(cigar)
                    .set_sequence(&seq)
                    .set_quality_scores(&qual);
            }
            let rec = b.build().unwrap();
            w.write_record(rec.as_ref()).unwrap();
        }
        w.into_inner().finish().unwrap();
    }

    let index = BaiIndex::build_from_bgzf(BgzfReader::new(Cursor::new(&bam_bytes))).unwrap();
    assert_eq!(index.references.len(), 3);
    assert_eq!(index.unplaced_unmapped_count, Some(5));
    assert_eq!(
        index.references[0].metadata.unwrap().mapped_record_count,
        242
    );
    assert_eq!(
        index.references[0].metadata.unwrap().unmapped_record_count,
        1
    );
    assert_eq!(
        index.references[1].metadata.unwrap().mapped_record_count,
        100
    );
    assert!(index.references[2].metadata.is_none());

    // Serialization round trip.
    let mut bai_bytes = Vec::new();
    index.write(&mut bai_bytes).unwrap();
    let parsed_back = BaiIndex::read(&mut Cursor::new(&bai_bytes)).unwrap();
    assert_eq!(parsed_back, index);

    // Each query returns exactly the records a linear scan of the specs finds.
    let queries: &[(usize, u32, u32)] = &[
        (0, 0, 100),           // start of chr1
        (0, 16_380, 16_400),   // across a 16 kbp window edge, inside c1_giant_10k_to_50k
        (0, 30_000, 30_001),   // one base inside a short read, the unmapped read and a long one
        (0, 45_000, 46_000),   // inside c1_giant_10k_to_50k
        (0, 150_000, 200_000), // past the short reads, inside c1_giant_120k_to_260k only
        (0, 259_999, 260_005), // last base of c1_giant_120k_to_260k
        (0, 260_000, 300_000), // past every read on chr1
        (1, 0, 5_000),         // before first read on chr2
        (1, 20_000, 25_000),   // middle of chr2
        (1, 79_000, 90_000),   // end of chr2
        (2, 0, 50_000),        // empty chromosome chr3
    ];

    let mut idx_reader = IndexedReader::new(Cursor::new(&bam_bytes), parsed_back);
    idx_reader.read_header().unwrap();
    let unknown = "chr99:1-100".parse().unwrap();
    assert!(idx_reader.query(&unknown).is_err());

    for &(ref_id, start, end) in queries {
        let expected: Vec<String> = specs
            .iter()
            .filter(|s| {
                s.ref_id == Some(ref_id) && s.pos.is_some_and(|p| p < end && p + s.span > start)
            })
            .map(|s| s.name.clone())
            .collect();

        let name = String::from_utf8(header.references()[ref_id].name.clone()).unwrap();
        let region = okazaki_bam::Region::new(name, u64::from(start) + 1..=u64::from(end)).unwrap();
        let actual: Vec<String> = idx_reader
            .query(&region)
            .unwrap()
            .map(|r| {
                let rec = r.unwrap();
                String::from_utf8(rec.as_ref().name().unwrap().to_vec()).unwrap()
            })
            .collect();

        assert_eq!(
            actual, expected,
            "BAI query mismatch for ref={ref_id} [{start}, {end})"
        );

        // `Query::read_record` matches `Iterator` and reuses `dst`.
        let mut q = idx_reader.query(&region).unwrap();
        let mut reused = Record::default();
        let mut via_read_record = Vec::new();
        while q.read_record(&mut reused).unwrap() {
            via_read_record
                .push(String::from_utf8(reused.as_ref().name().unwrap().to_vec()).unwrap());
        }
        assert_eq!(via_read_record, expected);
        assert!(!q.read_record(&mut reused).unwrap());
    }

    // `query_unmapped().read_record` matches `query_unmapped()` iterator.
    let expected_unmapped: Vec<Record> = idx_reader
        .query_unmapped()
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap();
    let mut uq = idx_reader.query_unmapped().unwrap();
    let mut reused = Record::default();
    let mut got_unmapped = Vec::new();
    while uq.read_record(&mut reused).unwrap() {
        got_unmapped.push(reused.clone());
    }
    assert_eq!(got_unmapped, expected_unmapped);
}

#[test]
fn simd_unpack_append_and_phred_to_ascii_match_scalar() {
    use okazaki_bam::simd;

    for len in 0..=150 {
        let seq: Vec<u8> = (0..len)
            .map(|i| simd::BAM_BASES[(i * 7 + 3) % 16])
            .collect();
        let mut packed = Vec::new();
        simd::pack_seq(&seq, &mut packed);

        let mut dst = b"prefix:".to_vec();
        simd::unpack_seq_append(&packed, len, &mut dst);
        assert_eq!(&dst[..7], b"prefix:");
        assert_eq!(&dst[7..], seq.as_slice(), "len={len}");

        let qual: Vec<u8> = (0..len)
            .map(|i| match i % 8 {
                0 => 0,
                1 => 1,
                2 => 40,
                3 => 93,
                4 => 94,
                5 => 127,
                6 => 128,
                _ => 255,
            })
            .collect();
        let expected: Vec<u8> = qual.iter().map(|&q| q.min(93) + 33).collect();
        let mut qdst = b"q:".to_vec();
        simd::append_phred_as_ascii(&qual, &mut qdst);
        assert_eq!(&qdst[..2], b"q:");
        assert_eq!(&qdst[2..], expected.as_slice(), "len={len}");
    }
}

#[test]
fn cigar_lengths_bitmasks_and_invalid_op_rejection() {
    let ops = vec![
        CigarOp::new(CigarKind::HardClip, 2),
        CigarOp::new(CigarKind::SoftClip, 3),
        CigarOp::new(CigarKind::Match, 10),
        CigarOp::new(CigarKind::Insertion, 4),
        CigarOp::new(CigarKind::Deletion, 5),
        CigarOp::new(CigarKind::Skip, 6),
        CigarOp::new(CigarKind::Pad, 7),
        CigarOp::new(CigarKind::SequenceMatch, 8),
        CigarOp::new(CigarKind::SequenceMismatch, 9),
    ];
    let rec = RecordBuilder::new()
        .set_name("cigar_all")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(1))
        .set_cigar(ops)
        .set_sequence(vec![b'A'; 3 + 10 + 4 + 8 + 9])
        .build()
        .unwrap();
    // ref: 10(M) + 5(D) + 6(N) + 8(=) + 9(X) = 38
    // query: 3(S) + 10(M) + 4(I) + 8(=) + 9(X) = 34
    assert_eq!(rec.as_ref().cigar().unwrap().lengths().unwrap(), (38, 34));

    for bad_code in 9u32..=15 {
        let mut bytes = rec.as_bytes().to_vec();
        let cigar_off = 32 + rec.as_ref().l_read_name();
        let bad_word = (5u32 << 4) | bad_code;
        bytes[cigar_off..cigar_off + 4].copy_from_slice(&bad_word.to_le_bytes());
        let bad_rec = Record::from_bytes(bytes).unwrap();
        let err = bad_rec.as_ref().cigar().unwrap().lengths().unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    }
}

#[test]
fn read_batch_fast_path_and_straddling_buffers() {
    use std::io::BufReader;

    let mut header = Header::new();
    header.add_reference("chr1", 10_000).unwrap();
    let recs: Vec<Record> = (0..40)
        .map(|i| {
            let len = 10 + (i % 25) * 3;
            RecordBuilder::new()
                .set_name(format!("read_{i}"))
                .set_flags(Flags::UNMAPPED)
                .set_sequence(vec![b'A'; len])
                .set_quality_scores(vec![30; len])
                .build()
                .unwrap()
        })
        .collect();
    let mut raw = Vec::new();
    okazaki_bam::write_header(&mut raw, &header).unwrap();
    for r in &recs {
        r.as_ref().write_framed_into(&mut raw);
    }

    for buf_cap in [1usize, 3, 4, 7, 32, 128, 4096] {
        let mut reader = Reader::from_decompressed(BufReader::with_capacity(
            buf_cap,
            Cursor::new(raw.as_slice()),
        ));
        reader.read_header().unwrap();
        let mut batch = okazaki_bam::RecordBatch::default();
        let mut got = Vec::new();
        while reader.read_batch(&mut batch, 256).unwrap() > 0 {
            let expected_raw: usize = batch.iter().map(|r| r.as_bytes().len()).sum();
            assert_eq!(batch.raw_bytes_len(), expected_raw);
            for (idx, r) in batch.iter().enumerate() {
                assert_eq!(batch.get(idx).unwrap().as_bytes(), r.as_bytes());
                got.push(r.to_owned());
            }
        }
        assert_eq!(got, recs, "buf_cap={buf_cap}");
    }

    // Corrupt record following valid records in the same buffer preserves the valid prefix.
    let mut bad_stream = Vec::new();
    okazaki_bam::write_header(&mut bad_stream, &header).unwrap();
    recs[0].as_ref().write_framed_into(&mut bad_stream);
    recs[1].as_ref().write_framed_into(&mut bad_stream);
    let mut corrupt = recs[2].as_bytes()[..36].to_vec();
    corrupt[8] = 0; // invalid l_read_name == 0
    bad_stream.extend_from_slice(&(corrupt.len() as u32).to_le_bytes());
    bad_stream.extend_from_slice(&corrupt);

    let mut reader = Reader::from_decompressed(Cursor::new(bad_stream));
    reader.read_header().unwrap();
    let mut batch = okazaki_bam::RecordBatch::default();
    let err = reader.read_batch(&mut batch, 64 * 1024).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    assert_eq!(batch.len(), 2);
    assert_eq!(batch.get(0).unwrap().as_bytes(), recs[0].as_bytes());
    assert_eq!(batch.get(1).unwrap().as_bytes(), recs[1].as_bytes());
}
