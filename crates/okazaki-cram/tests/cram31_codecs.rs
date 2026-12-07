//! Integration tests for CRAM 3.1 `arith`, `tok3`, and `fqzcomp` encoding through `Writer`,
//! `Reader`, `MultithreadedWriter`, and `MultithreadedReader`.

use std::collections::BTreeSet;
use std::io;
use std::sync::Arc;

use okazaki_cram::codecs::{Encoder, arith};
use okazaki_cram::{
    MemoryReference, ReaderBuilder, Record, ReferenceMode, SyncReferenceSource, Version,
    WriterBuilder,
};
use okazaki_sam::{AuxArrayBuf, AuxValueBuf, CigarKind, CigarOp, Flags, Header, Tag};

fn read_itf8(src: &mut &[u8]) -> i32 {
    let b0 = src[0];
    *src = &src[1..];
    if b0 & 0x80 == 0 {
        i32::from(b0)
    } else if b0 & 0x40 == 0 {
        let b1 = src[0];
        *src = &src[1..];
        (i32::from(b0 & 0x3f) << 8) | i32::from(b1)
    } else if b0 & 0x20 == 0 {
        let (b1, b2) = (src[0], src[1]);
        *src = &src[2..];
        (i32::from(b0 & 0x1f) << 16) | (i32::from(b1) << 8) | i32::from(b2)
    } else if b0 & 0x10 == 0 {
        let (b1, b2, b3) = (src[0], src[1], src[2]);
        *src = &src[3..];
        (i32::from(b0 & 0x0f) << 24) | (i32::from(b1) << 16) | (i32::from(b2) << 8) | i32::from(b3)
    } else {
        let (b1, b2, b3, b4) = (src[0], src[1], src[2], src[3]);
        *src = &src[4..];
        ((i32::from(b0 & 0x0f)) << 28)
            | (i32::from(b1) << 20)
            | (i32::from(b2) << 12)
            | (i32::from(b3) << 4)
            | i32::from(b4 & 0x0f)
    }
}

fn read_ltf8(src: &mut &[u8]) -> i64 {
    let b0 = src[0];
    *src = &src[1..];
    let ones = (!b0).leading_zeros() as usize;
    let mut val = if ones < 8 {
        u64::from(b0 & (0xffu8 >> ones))
    } else {
        0
    };
    for _ in 0..ones {
        let b = src[0];
        *src = &src[1..];
        val = (val << 8) | u64::from(b);
    }
    val as i64
}

/// Scans all block compression method IDs present in data containers of a CRAM 3.x stream.
fn collect_block_methods(cram: &[u8]) -> BTreeSet<u8> {
    let mut src = &cram[26..]; // Skip 26-byte FileDefinition.
    let mut methods = BTreeSet::new();
    let mut container_idx = 0usize;
    while !src.is_empty() {
        let length = i32::from_le_bytes(src[..4].try_into().unwrap()) as usize;
        src = &src[4..];
        let _ref_id = read_itf8(&mut src);
        let start = read_itf8(&mut src);
        let _span = read_itf8(&mut src);
        let rec_count = read_itf8(&mut src);
        let _rec_counter = read_ltf8(&mut src);
        let _base_count = read_ltf8(&mut src);
        let block_count = read_itf8(&mut src) as usize;
        let landmark_count = read_itf8(&mut src) as usize;
        for _ in 0..landmark_count {
            let _ = read_itf8(&mut src);
        }
        src = &src[4..]; // Container header CRC32.
        let mut payload = &src[..length];
        src = &src[length..];

        // Skip file header container (index 0) and EOF container.
        if container_idx > 0 && !(length == 15 && start == 4_542_278) && rec_count > 0 {
            for _ in 0..block_count {
                let method = payload[0];
                let content_type = payload[1];
                payload = &payload[2..];
                let _content_id = read_itf8(&mut payload);
                let comp_size = read_itf8(&mut payload) as usize;
                let _raw_size = read_itf8(&mut payload);
                payload = &payload[comp_size + 4..]; // payload + CRC32
                if content_type == 4 {
                    // ExternalData block.
                    methods.insert(method);
                }
            }
        }
        container_idx += 1;
    }
    methods
}

fn illumina_dataset() -> (Header, Vec<Record>, Arc<dyn SyncReferenceSource>) {
    let mut seq = Vec::with_capacity(8192);
    for i in 0..8192 {
        seq.push(b"ACGT"[(i * 11 + 3) % 4]);
    }
    let mut header = Header::new();
    header.add_reference("chr1", seq.len() as u32).unwrap();

    let mut records = Vec::new();
    let qual_bins = [2u8, 12, 23, 37];
    for i in 0..200usize {
        let pos = (i * 30 + 1) as u32;
        let len = 100usize;
        let mut read_seq = seq[(pos - 1) as usize..(pos - 1) as usize + len].to_vec();
        // Include an IUPAC base on one read to exercise `B` feature quality bytes.
        if i == 10 {
            read_seq[5] = b'R';
        }
        let mut quals = vec![37u8; len];
        for (j, q) in quals.iter_mut().enumerate() {
            if j > 85 {
                *q = qual_bins[(i + j) % 3];
            } else if (i + j) % 17 == 0 {
                *q = 23;
            }
        }
        records.push(Record {
            name: format!(
                "LH00123:45:223344:1:1101:{}:{}",
                1000 + i / 2,
                5000 + (i % 9) * 11
            )
            .into_bytes(),
            flags: Flags::empty(),
            reference_id: Some(0),
            alignment_start: Some(pos),
            mapping_quality: Some(60),
            cigar: vec![CigarOp::new(CigarKind::Match, len as u32)],
            sequence: read_seq,
            quality_scores: quals,
            ..Record::default()
        });
    }
    // Include a no-sequence record to verify zero-length quality skips in fqzcomp.
    records.push(Record {
        name: b"LH00123:45:223344:1:1101:2000:5000".to_vec(),
        flags: Flags::UNMAPPED,
        mapping_quality: Some(0),
        ..Record::default()
    });

    let mem: Arc<dyn SyncReferenceSource> =
        Arc::new(MemoryReference::new().with_sequence("chr1", seq));
    (header, records, mem)
}

#[test]
fn cram31_emits_tok3_fqzcomp_and_arith_blocks_and_round_trips() {
    let (header, records, mem) = illumina_dataset();

    // 1. Explicit CRAM 3.1 codec set forcing tok3 (8), fqzcomp (7), and arith (6).
    let mut writer = WriterBuilder::new()
        .set_version(Version::V3_1)
        .set_records_per_slice(250)
        .set_shared_reference(Arc::clone(&mem))
        .set_reference_mode(ReferenceMode::External)
        .set_block_encoders([
            Encoder::Arith(0),
            Encoder::Arith(arith::ORDER),
            Encoder::Arith(arith::RLE),
            Encoder::Fqzcomp,
            Encoder::NameTokeniser,
        ])
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    for r in &records {
        writer.write_record(r).unwrap();
    }
    let cram = writer.finish().unwrap();

    let methods = collect_block_methods(&cram);
    assert!(
        methods.contains(&6),
        "expected Arith (6) block in {methods:?}"
    );
    assert!(
        methods.contains(&7),
        "expected Fqzcomp (7) block in {methods:?}"
    );
    assert!(
        methods.contains(&8),
        "expected NameTokeniser (8) block in {methods:?}"
    );

    let mut reader = ReaderBuilder::new()
        .set_shared_reference(Arc::clone(&mem))
        .set_generate_md_nm(false)
        .build_from_reader(cram.as_slice());
    reader.read_header().unwrap();
    let decoded: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
    assert_eq!(decoded, records);

    // 2. Default CRAM 3.1 encoders should automatically pick tok3 and fqzcomp on Illumina data.
    let mut default_writer = WriterBuilder::new()
        .set_version(Version::V3_1)
        .set_records_per_slice(250)
        .set_shared_reference(Arc::clone(&mem))
        .build_from_writer(Vec::new())
        .unwrap();
    default_writer.write_header(&header).unwrap();
    for r in &records {
        default_writer.write_record(r).unwrap();
    }
    let default_cram = default_writer.finish().unwrap();
    let default_methods = collect_block_methods(&default_cram);
    assert!(
        default_methods.contains(&7),
        "default CRAM 3.1 should emit Fqzcomp (7) on Illumina qualities: {default_methods:?}"
    );
    assert!(
        default_methods.contains(&8),
        "default CRAM 3.1 should emit NameTokeniser (8) on Illumina read names: {default_methods:?}"
    );

    let mut reader = ReaderBuilder::new()
        .set_shared_reference(Arc::clone(&mem))
        .set_generate_md_nm(false)
        .build_from_reader(default_cram.as_slice());
    reader.read_header().unwrap();
    let decoded_default: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
    assert_eq!(decoded_default, records);

    // 3. MultithreadedWriter and MultithreadedReader round-trip CRAM 3.1 codecs identically.
    #[cfg(feature = "rayon")]
    {
        use std::io::Cursor;

        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(2)
                .build()
                .unwrap(),
        );
        let mut mt_writer = WriterBuilder::new()
            .set_version(Version::V3_1)
            .set_records_per_slice(70)
            .set_shared_reference(Arc::clone(&mem))
            .set_rayon_pool(Arc::clone(&pool))
            .set_block_encoders([
                Encoder::Arith(0),
                Encoder::Arith(arith::ORDER),
                Encoder::Fqzcomp,
                Encoder::NameTokeniser,
            ])
            .build_multithreaded_from_writer(Vec::new())
            .unwrap();
        mt_writer.write_header(&header).unwrap();
        for r in &records {
            mt_writer.write_record(r).unwrap();
        }
        let mt_cram = mt_writer.finish().unwrap();
        let mt_methods = collect_block_methods(&mt_cram);
        assert!(mt_methods.contains(&6), "MT CRAM 3.1 Arith: {mt_methods:?}");
        assert!(
            mt_methods.contains(&7),
            "MT CRAM 3.1 Fqzcomp: {mt_methods:?}"
        );
        assert!(mt_methods.contains(&8), "MT CRAM 3.1 tok3: {mt_methods:?}");

        let mut mt_reader = ReaderBuilder::new()
            .set_shared_reference(Arc::clone(&mem))
            .set_generate_md_nm(false)
            .set_rayon_pool(pool)
            .build_multithreaded_from_reader(Cursor::new(mt_cram));
        mt_reader.read_header().unwrap();
        let mt_decoded: Vec<Record> = mt_reader.records().collect::<io::Result<_>>().unwrap();
        assert_eq!(mt_decoded, records);
    }
}

#[test]
fn cram30_rejects_cram31_codecs() {
    for enc in [
        Encoder::Arith(0),
        Encoder::Arith(arith::ORDER),
        Encoder::Fqzcomp,
        Encoder::NameTokeniser,
    ] {
        let err = WriterBuilder::new()
            .set_version(Version::V3_0)
            .set_block_encoders([enc])
            .build_from_writer(Vec::new())
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{enc:?}");
    }
}

/// Returns `OKAZAKI_TEST_SAMTOOLS` (which must then run) or `samtools` from `PATH`.
fn find_samtools() -> Option<std::path::PathBuf> {
    if let Some(p) = std::env::var_os("OKAZAKI_TEST_SAMTOOLS") {
        let path = std::path::PathBuf::from(p);
        assert!(
            std::process::Command::new(&path)
                .arg("--version")
                .output()
                .is_ok_and(|o| o.status.success()),
            "OKAZAKI_TEST_SAMTOOLS={} does not run",
            path.display()
        );
        return Some(path);
    }
    let path = std::path::PathBuf::from("samtools");
    if std::process::Command::new(&path)
        .arg("--version")
        .output()
        .is_ok_and(|o| o.status.success())
    {
        return Some(path);
    }
    None
}

fn verify_cram_round_trip_and_samtools(
    label: &str,
    ref_seq: &[u8],
    mem: &Arc<dyn SyncReferenceSource>,
    records: &[Record],
    cram: &[u8],
    required_methods: &[u8],
) {
    let methods = collect_block_methods(cram);
    for &m in required_methods {
        assert!(
            methods.contains(&m),
            "{label}: expected block compression method {m} in {methods:?}"
        );
    }

    let mut reader = ReaderBuilder::new()
        .set_shared_reference(Arc::clone(mem))
        .set_generate_md_nm(false)
        .build_from_reader(cram);
    reader.read_header().unwrap();
    let decoded: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
    assert_eq!(
        decoded, records,
        "{label}: okazaki-cram round-trip mismatch"
    );

    let Some(samtools) = find_samtools() else {
        assert!(
            std::env::var_os("CI").is_none(),
            "{label}: samtools is required in CI; put it on PATH or set OKAZAKI_TEST_SAMTOOLS"
        );
        eprintln!(
            "{label}: samtools not found, skipping the samtools comparison (set \
             OKAZAKI_TEST_SAMTOOLS)"
        );
        return;
    };

    // okazaki's SAM rendering of the same file, with MD/NM generated as htslib does.
    let mut reader = ReaderBuilder::new()
        .set_shared_reference(Arc::clone(mem))
        .build_from_reader(cram);
    let header = reader.read_header().unwrap();
    let mut sam_writer = okazaki_sam::Writer::new(Vec::new());
    for record in reader.records() {
        let record = record.unwrap().to_sam_record(&header).unwrap();
        sam_writer.write_record(&record).unwrap();
    }
    let expected_sam = String::from_utf8(sam_writer.into_inner().unwrap()).unwrap();

    let dir = std::env::temp_dir().join(format!(
        "okazaki-cram31-interop-{}-{label}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let fa_path = dir.join("ref.fa");
    let cram_path = dir.join("out.cram");
    std::fs::write(
        &fa_path,
        format!(">chr1\n{}\n", std::str::from_utf8(ref_seq).unwrap()),
    )
    .unwrap();
    std::fs::write(&cram_path, cram).unwrap();

    let out = std::process::Command::new(&samtools)
        .args(["view", "-T"])
        .arg(&fa_path)
        .arg(&cram_path)
        .output()
        .unwrap();
    let _ = std::fs::remove_dir_all(&dir);

    assert!(
        out.status.success(),
        "{label}: samtools view failed (status={:?}): {}",
        out.status.code(),
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(
        lines.len(),
        records.len(),
        "{label}: samtools record count mismatch"
    );
    for (idx, (line, expected)) in lines.iter().zip(expected_sam.lines()).enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        let want: Vec<&str> = expected.split('\t').collect();
        assert!(cols.len() >= 11, "{label} rec {idx}: short SAM line {line}");
        assert_eq!(
            cols[..11],
            want[..11],
            "{label} rec {idx}: mandatory fields differ"
        );
        let tags: BTreeSet<&str> = cols[11..].iter().copied().collect();
        let want_tags: BTreeSet<&str> = want[11..].iter().copied().collect();
        assert_eq!(tags, want_tags, "{label} rec {idx}: tags differ");
    }
}

#[test]
fn cram31_arith_fqzcomp_and_tok3_interop_with_samtools() {
    let mut ref_seq = Vec::with_capacity(8192);
    for i in 0..8192 {
        ref_seq.push(b"ACGT"[(i * 11 + 3) % 4]);
    }
    let mut header = Header::new();
    header.add_reference("chr1", ref_seq.len() as u32).unwrap();
    let mem: Arc<dyn SyncReferenceSource> =
        Arc::new(MemoryReference::new().with_sequence("chr1", ref_seq.clone()));

    let write_cram = |recs: &[Record], encoders: &[Encoder]| -> Vec<u8> {
        let mut writer = WriterBuilder::new()
            .set_version(Version::V3_1)
            .set_records_per_slice(300)
            .set_shared_reference(Arc::clone(&mem))
            .set_reference_mode(ReferenceMode::External)
            .set_block_encoders(encoders.iter().copied())
            .build_from_writer(Vec::new())
            .unwrap();
        writer.write_header(&header).unwrap();
        for r in recs {
            writer.write_record(r).unwrap();
        }
        writer.finish().unwrap()
    };

    // 1. Uniform Illumina slice with B-feature, dedup quality runs, and zero-length unmapped read.
    let (_, uniform_recs, _) = illumina_dataset();
    let cram_arith0 = write_cram(&uniform_recs, &[Encoder::Arith(0)]);
    verify_cram_round_trip_and_samtools(
        "arith_o0",
        &ref_seq,
        &mem,
        &uniform_recs,
        &cram_arith0,
        &[6],
    );

    let cram_arith_opr = write_cram(
        &uniform_recs,
        &[Encoder::Arith(arith::ORDER | arith::PACK | arith::RLE)],
    );
    verify_cram_round_trip_and_samtools(
        "arith_order_pack_rle",
        &ref_seq,
        &mem,
        &uniform_recs,
        &cram_arith_opr,
        &[6],
    );

    let cram_fqz_uniform = write_cram(&uniform_recs, &[Encoder::Fqzcomp, Encoder::Arith(0)]);
    verify_cram_round_trip_and_samtools(
        "fqzcomp_uniform_b_dedup",
        &ref_seq,
        &mem,
        &uniform_recs,
        &cram_fqz_uniform,
        &[7],
    );

    // 2. Variable-length reads with high-Q scores (up to Phred 93).
    let mut var_recs = Vec::new();
    for i in 0..80usize {
        let len = 40 + (i * 17) % 140;
        let pos = (i * 40 + 1) as u32;
        let read_seq = ref_seq[(pos - 1) as usize..(pos - 1) as usize + len].to_vec();
        let quals: Vec<u8> = (0..len).map(|j| ((i + j) % 94) as u8).collect();
        var_recs.push(Record {
            name: format!("var_read_{i:04}").into_bytes(),
            flags: Flags::empty(),
            reference_id: Some(0),
            alignment_start: Some(pos),
            mapping_quality: Some(60),
            cigar: vec![CigarOp::new(CigarKind::Match, len as u32)],
            sequence: read_seq,
            quality_scores: quals,
            ..Record::default()
        });
    }
    let cram_fqz_var = write_cram(&var_recs, &[Encoder::Fqzcomp, Encoder::Arith(0)]);
    verify_cram_round_trip_and_samtools(
        "fqzcomp_var_highq",
        &ref_seq,
        &mem,
        &var_recs,
        &cram_fqz_var,
        &[7],
    );

    // 3. Constant-quality slice (exercises single-symbol PACK in arith and constant Q in fqzcomp).
    let mut const_recs = Vec::new();
    for i in 0..60usize {
        let pos = (i * 30 + 1) as u32;
        let len = 80usize;
        const_recs.push(Record {
            name: format!("inst:1:N:0:ACGT:{i}").into_bytes(),
            flags: Flags::empty(),
            reference_id: Some(0),
            alignment_start: Some(pos),
            mapping_quality: Some(60),
            cigar: vec![CigarOp::new(CigarKind::Match, len as u32)],
            sequence: ref_seq[(pos - 1) as usize..(pos - 1) as usize + len].to_vec(),
            quality_scores: vec![37u8; len],
            ..Record::default()
        });
    }
    let cram_const_fqz = write_cram(&const_recs, &[Encoder::Fqzcomp, Encoder::NameTokeniser]);
    verify_cram_round_trip_and_samtools(
        "fqzcomp_const_q_and_tok3_zero",
        &ref_seq,
        &mem,
        &const_recs,
        &cram_const_fqz,
        &[7, 8],
    );

    let cram_const_arith = write_cram(&const_recs, &[Encoder::Arith(arith::STRIPE | arith::PACK)]);
    verify_cram_round_trip_and_samtools(
        "arith_stripe_pack_const",
        &ref_seq,
        &mem,
        &const_recs,
        &cram_const_arith,
        &[6],
    );

    // 4. tok3 edge cases: uniform-length names, standalone '0', duplicates, and a 240-token name
    //    within SAM's 254-byte QNAME limit.
    let mut tok3_recs = Vec::new();
    let long_alt = "0:1:".repeat(60);
    for i in 0..120usize {
        let pos = (i * 25 + 1) as u32;
        let len = 50usize;
        let name = match i {
            0 => long_alt.clone(),
            1 => "0".to_owned(),
            2 => "inst:1:N:0:ACGT".to_owned(),
            3 => "inst:1:N:0:ACGT".to_owned(),
            _ => format!("LH00123:0:223344:1:1101:{}:0", 1000 + i / 2),
        };
        tok3_recs.push(Record {
            name: name.into_bytes(),
            flags: Flags::empty(),
            reference_id: Some(0),
            alignment_start: Some(pos),
            mapping_quality: Some(60),
            cigar: vec![CigarOp::new(CigarKind::Match, len as u32)],
            sequence: ref_seq[(pos - 1) as usize..(pos - 1) as usize + len].to_vec(),
            quality_scores: vec![35u8; len],
            ..Record::default()
        });
    }
    let cram_tok3_edge = write_cram(&tok3_recs, &[Encoder::NameTokeniser, Encoder::Fqzcomp]);
    verify_cram_round_trip_and_samtools(
        "tok3_edge_cases",
        &ref_seq,
        &mem,
        &tok3_recs,
        &cram_tok3_edge,
        &[7, 8],
    );
}

#[test]
fn cram31_mates_and_tags_interop_with_samtools() {
    let mut ref_seq = Vec::with_capacity(8192);
    for i in 0..8192 {
        ref_seq.push(b"ACGT"[(i * 7 + i / 5) % 4]);
    }
    let mut header = Header::new();
    header.add_reference("chr1", ref_seq.len() as u32).unwrap();
    let mem: Arc<dyn SyncReferenceSource> =
        Arc::new(MemoryReference::new().with_sequence("chr1", ref_seq.clone()));

    let len = 60usize;
    let mut records = Vec::new();
    for i in 0..40usize {
        let pos1 = (i * 150 + 1) as u32;
        let pos2 = pos1 + 140;
        let span = (pos2 + len as u32 - 1 - pos1 + 1) as i32;
        let read = |pos: u32, mismatch: Option<usize>| {
            let mut seq = ref_seq[(pos - 1) as usize..(pos - 1) as usize + len].to_vec();
            if let Some(k) = mismatch {
                seq[k] = if seq[k] == b'A' { b'C' } else { b'A' };
            }
            seq
        };
        let tags = |n: i32| {
            vec![
                (Tag::new(b'X', b'S'), AuxValueBuf::Int32(n)),
                (
                    Tag::new(b'X', b'Z'),
                    AuxValueBuf::String(format!("note{n}").into_bytes()),
                ),
                (Tag::new(b'X', b'A'), AuxValueBuf::Character(b'P')),
                (
                    Tag::new(b'X', b'B'),
                    AuxValueBuf::Array(AuxArrayBuf::Int16(vec![-3, n as i16, 700])),
                ),
            ]
        };
        records.push(Record {
            name: format!("pair_{i}").into_bytes(),
            flags: Flags::SEGMENTED
                | Flags::PROPERLY_SEGMENTED
                | Flags::MATE_REVERSE_COMPLEMENTED
                | Flags::FIRST_SEGMENT,
            reference_id: Some(0),
            alignment_start: Some(pos1),
            mapping_quality: Some(60),
            cigar: vec![CigarOp::new(CigarKind::Match, len as u32)],
            mate_reference_id: Some(0),
            mate_alignment_start: Some(pos2),
            template_length: span,
            sequence: read(pos1, Some(i % len)),
            quality_scores: vec![30; len],
            aux: tags(i as i32),
        });
        records.push(Record {
            name: format!("pair_{i}").into_bytes(),
            flags: Flags::SEGMENTED
                | Flags::PROPERLY_SEGMENTED
                | Flags::REVERSE_COMPLEMENTED
                | Flags::LAST_SEGMENT,
            reference_id: Some(0),
            alignment_start: Some(pos2),
            mapping_quality: Some(50),
            cigar: vec![CigarOp::new(CigarKind::Match, len as u32)],
            mate_reference_id: Some(0),
            mate_alignment_start: Some(pos1),
            template_length: -span,
            sequence: read(pos2, None),
            quality_scores: vec![25; len],
            aux: tags(-(i as i32)),
        });
    }
    records.sort_by_key(|r| r.alignment_start);

    let mut writer = WriterBuilder::new()
        .set_version(Version::V3_1)
        .set_records_per_slice(25)
        .set_shared_reference(Arc::clone(&mem))
        .set_reference_mode(ReferenceMode::External)
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    for r in &records {
        writer.write_record(r).unwrap();
    }
    let cram = writer.finish().unwrap();
    verify_cram_round_trip_and_samtools("mates_and_tags", &ref_seq, &mem, &records, &cram, &[]);
}
