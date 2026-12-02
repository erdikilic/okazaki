//! CSI index tests: construction, serialization, region queries, and agreement with BAI and a
//! linear scan.

use std::io::{self, Cursor, Read, Write};

use okazaki_bam::bai::Index as BaiIndex;
use okazaki_bam::csi::{self, Index as CsiIndex};
use okazaki_bam::{
    BinningIndex, Index, IndexFormat, IndexedReader, Record, RecordBuilder, Region, Writer,
    WriterBuilder,
};
use okazaki_bgzf::{CompressionLevel, Reader as BgzfReader};
use okazaki_sam::{CigarKind, CigarOp, Flags, Header};

#[derive(Clone, Debug)]
struct Spec {
    name: String,
    ref_id: Option<usize>,
    pos: Option<u32>,
    span: u32,
    unmapped: bool,
}

impl Spec {
    fn mapped(name: impl Into<String>, ref_id: usize, pos: u32, span: u32) -> Self {
        Self {
            name: name.into(),
            ref_id: Some(ref_id),
            pos: Some(pos),
            span,
            unmapped: false,
        }
    }

    fn overlaps(&self, ref_id: usize, start: u32, end: u32) -> bool {
        let span = if self.unmapped { 1 } else { self.span.max(1) };
        self.ref_id == Some(ref_id)
            && self
                .pos
                .is_some_and(|p| p < end && u64::from(p) + u64::from(span) > u64::from(start))
    }
}

fn build(s: &Spec) -> Record {
    let mut b = RecordBuilder::new().set_name(s.name.as_bytes());
    if s.unmapped {
        b = b
            .set_flags(Flags::UNMAPPED)
            .set_reference_id(s.ref_id)
            .set_alignment_start(s.pos.map(|p| p + 1))
            .set_sequence(b"ACGTACGT")
            .set_quality_scores([30u8; 8]);
    } else {
        let cigar = if s.span > 100 {
            vec![
                CigarOp::new(CigarKind::Match, 50),
                CigarOp::new(CigarKind::Skip, s.span - 100),
                CigarOp::new(CigarKind::Match, 50),
            ]
        } else {
            vec![CigarOp::new(CigarKind::Match, s.span)]
        };
        let len = s.span.min(100) as usize;
        b = b
            .set_flags(Flags::empty())
            .set_reference_id(s.ref_id)
            .set_alignment_start(s.pos.map(|p| p + 1))
            .set_mapping_quality(Some(60))
            .set_cigar(cigar)
            .set_sequence(vec![b'A'; len])
            .set_quality_scores(vec![32u8; len]);
    }
    b.build().unwrap()
}

fn encode(header: &Header, specs: &[Spec]) -> Vec<u8> {
    let mut bam = Vec::new();
    let mut w = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
        &mut bam,
        CompressionLevel::FAST,
    ));
    w.write_header(header).unwrap();
    for s in specs {
        w.write_record(build(s).as_ref()).unwrap();
    }
    w.into_inner().finish().unwrap();
    bam
}

fn expected(specs: &[Spec], ref_id: usize, start: u32, end: u32) -> Vec<String> {
    specs
        .iter()
        .filter(|s| s.overlaps(ref_id, start, end))
        .map(|s| s.name.clone())
        .collect()
}

/// The 1-based region of the 0-based half-open interval `[start, end)` on `ref_id`.
fn region(header: &Header, ref_id: usize, start: u32, end: u32) -> Region {
    let name = String::from_utf8(header.references()[ref_id].name.clone()).unwrap();
    Region::new(name, u64::from(start) + 1..=u64::from(end)).unwrap()
}

fn query_names<I: BinningIndex>(
    reader: &mut IndexedReader<Cursor<&Vec<u8>>, I>,
    header: &Header,
    ref_id: usize,
    start: u32,
    end: u32,
) -> Vec<String> {
    reader
        .query(&region(header, ref_id, start, end))
        .unwrap()
        .map(|r| String::from_utf8(r.unwrap().as_ref().raw_name().to_vec()).unwrap())
        .collect()
}

fn to_bytes(index: &CsiIndex) -> Vec<u8> {
    let mut out = Vec::new();
    index.write(&mut out).unwrap();
    out
}

/// Deterministic pseudo-random queries within `[0, len)`.
fn random_queries(seed: u64, len: u32, count: usize, max_width: u32) -> Vec<(u32, u32)> {
    let mut state = seed;
    let mut next = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as u32
    };
    (0..count)
        .map(|_| {
            let start = next() % len;
            let width = 1 + next() % max_width;
            (start, start.saturating_add(width).min(len))
        })
        .collect()
}

fn normal_dataset() -> (Header, Vec<Spec>) {
    let mut header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:coordinate\n").unwrap();
    header.add_reference(b"chr1", 500_000).unwrap();
    header.add_reference(b"chr2", 300_000).unwrap();
    header.add_reference(b"chr3", 100_000).unwrap();

    let mut chr1 = Vec::new();
    for i in 0..400u32 {
        chr1.push(Spec::mapped(format!("c1_{i}"), 0, i * 600, 150));
    }
    chr1.push(Spec::mapped("c1_cross_window", 0, 16_000, 4_000));
    chr1.push(Spec::mapped("c1_giant_10k", 0, 10_000, 40_000));
    chr1.push(Spec::mapped("c1_giant_120k", 0, 120_000, 140_000));
    chr1.push(Spec::mapped("c1_giant_from_0", 0, 0, 20_000));
    chr1.push(Spec {
        name: "c1_placed_unmapped".into(),
        ref_id: Some(0),
        pos: Some(30_000),
        span: 0,
        unmapped: true,
    });
    chr1.sort_by_key(|s| (s.pos, s.name.clone()));

    let mut specs = chr1;
    for i in 0..150u32 {
        specs.push(Spec::mapped(format!("c2_{i}"), 1, 10_000 + i * 900, 200));
    }
    for i in 0..4 {
        specs.push(Spec {
            name: format!("unplaced_{i}"),
            ref_id: None,
            pos: None,
            span: 0,
            unmapped: true,
        });
    }
    (header, specs)
}

#[test]
fn csi_queries_match_bai_and_linear_scan() {
    let (header, specs) = normal_dataset();
    let bam = encode(&header, &specs);

    let csi = csi::build_from_bgzf(BgzfReader::new(Cursor::new(&bam))).unwrap();
    assert_eq!((csi.min_shift, csi.depth), (14, 5));
    assert_eq!(csi.references.len(), 3);
    assert_eq!(csi.unplaced_unmapped_count, Some(4));
    let meta = csi.references[0].metadata.unwrap();
    assert_eq!(
        (meta.mapped_record_count, meta.unmapped_record_count),
        (404, 1)
    );
    assert!(csi.references[2].metadata.is_none());
    assert!(csi.references[2].bins.is_empty());

    let bai = BaiIndex::build_from_bgzf(BgzfReader::new(Cursor::new(&bam))).unwrap();
    // With the default parameters the bins and chunks equal the BAI ones.
    for (c, b) in csi.references.iter().zip(&bai.references) {
        assert_eq!(c.metadata, b.metadata);
        let c_bins: Vec<_> = c.bins.iter().map(|(&k, v)| (k, v.chunks.clone())).collect();
        let b_bins: Vec<_> = b.bins.iter().map(|(&k, v)| (k, v.clone())).collect();
        assert_eq!(c_bins, b_bins);
    }

    let bytes = to_bytes(&csi);
    assert!(okazaki_bgzf::is_bgzf(&bytes));
    let parsed = CsiIndex::read(&mut bytes.as_slice()).unwrap();
    assert_eq!(parsed, csi);

    let mut csi_reader = IndexedReader::new(Cursor::new(&bam), parsed);
    let mut bai_reader = IndexedReader::new(Cursor::new(&bam), bai);
    csi_reader.read_header().unwrap();
    bai_reader.read_header().unwrap();
    let lengths = [500_000u32, 300_000, 100_000];

    let mut queries: Vec<(usize, u32, u32)> = vec![
        (0, 0, 1),
        (0, 16_383, 16_385),
        (0, 16_500, 16_600),
        (0, 19_999, 20_000),
        (0, 30_000, 30_001),
        (0, 150_000, 200_000),
        (0, 259_999, 260_005),
        (0, 260_000, 500_000),
        (1, 0, 5_000),
        (1, 140_000, 300_000),
        (2, 0, 100_000),
    ];
    for (r, &len) in lengths.iter().enumerate() {
        for (s, e) in random_queries(r as u64 + 7, len, 80, 40_000) {
            queries.push((r, s, e));
        }
    }

    for &(r, start, end) in &queries {
        let want = expected(&specs, r, start, end);
        assert_eq!(
            query_names(&mut csi_reader, &header, r, start, end),
            want,
            "CSI {r}:[{start}, {end})"
        );
        assert_eq!(
            query_names(&mut bai_reader, &header, r, start, end),
            want,
            "BAI {r}:[{start}, {end})"
        );
    }
    let unknown = Region::new("chr9", 1..=100).unwrap();
    assert_eq!(
        csi_reader.query(&unknown).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    assert!(csi_reader.index().query_chunks(0, 100, 100).is_empty());
}

#[test]
fn long_reference_beyond_bai_limit() {
    const LEN: u32 = i32::MAX as u32;
    let mut header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:coordinate\n").unwrap();
    header.add_reference(b"big", LEN).unwrap();
    header.add_reference(b"small", 50_000).unwrap();

    let mut specs = vec![
        Spec::mapped("near_start", 0, 100, 50),
        Spec::mapped("cross_2_29", 0, (1 << 29) - 10, 30),
        Spec::mapped("at_2_30", 0, 1 << 30, 50),
        Spec::mapped("long_skip", 0, 1_500_000_000, 1_000_000),
        Spec::mapped("inside_skip", 0, 1_500_400_000, 80),
        Spec::mapped("cross_2_31_region", 0, 2_000_000_000, 100_000_000),
        Spec::mapped("near_end", 0, LEN - 1_000, 900),
        Spec::mapped("small_1", 1, 1_000, 40),
    ];
    for i in 0..50u32 {
        specs.push(Spec::mapped(
            format!("dense_{i}"),
            0,
            1_800_000_000 + i * 20_000,
            60,
        ));
    }
    specs.sort_by_key(|s| (s.ref_id, s.pos));
    let bam = encode(&header, &specs);

    let err = BaiIndex::build_from_bgzf(BgzfReader::new(Cursor::new(&bam))).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let err = csi::build_from_bgzf_with(BgzfReader::new(Cursor::new(&bam)), 14, 5).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert!(err.to_string().contains("CSI coordinate limit"), "{err}");

    let csi = csi::build_from_bgzf(BgzfReader::new(Cursor::new(&bam))).unwrap();
    assert_eq!((csi.min_shift, csi.depth), (14, 6));
    assert_eq!(csi.max_position(), 1 << 32);
    assert!(
        csi.references[0]
            .bins
            .keys()
            .all(|&b| b < csi::binning::bin_count(6))
    );

    let bytes = to_bytes(&csi);
    let parsed = CsiIndex::read(&mut bytes.as_slice()).unwrap();
    assert_eq!(parsed, csi);

    let mut reader = IndexedReader::new(Cursor::new(&bam), parsed);
    reader.read_header().unwrap();
    let mut queries = vec![
        (0usize, 0u32, 200u32),
        (0, (1 << 29) - 1, (1 << 29) + 1),
        (0, 1 << 30, (1 << 30) + 1),
        (0, 1_500_500_000, 1_500_500_001),
        (0, 1_500_400_050, 1_500_400_060),
        (0, 2_050_000_000, 2_050_000_010),
        (0, LEN - 1, LEN),
        (0, 0, LEN),
        (1, 0, 50_000),
    ];
    for (s, e) in random_queries(99, LEN, 60, 200_000_000) {
        queries.push((0, s, e));
    }
    for &(r, start, end) in &queries {
        assert_eq!(
            query_names(&mut reader, &header, r, start, end),
            expected(&specs, r, start, end),
            "{r}:[{start}, {end})"
        );
    }
}

#[test]
fn custom_parameters_answer_queries() {
    let (header, specs) = normal_dataset();
    let bam = encode(&header, &specs);
    for (min_shift, depth) in [(10, 6), (12, 4), (16, 3), (19, 0), (0, 10)] {
        let csi = csi::build_from_bgzf_with(BgzfReader::new(Cursor::new(&bam)), min_shift, depth)
            .unwrap();
        let parsed = CsiIndex::read(&mut to_bytes(&csi).as_slice()).unwrap();
        assert_eq!(parsed, csi);
        let mut reader = IndexedReader::new(Cursor::new(&bam), parsed);
        reader.read_header().unwrap();
        for (start, end) in random_queries(u64::from(depth), 500_000, 40, 50_000) {
            assert_eq!(
                query_names(&mut reader, &header, 0, start, end),
                expected(&specs, 0, start, end),
                "min_shift={min_shift} depth={depth} [{start}, {end})"
            );
        }
    }
}

#[test]
fn rejects_coordinates_beyond_limit_and_bad_parameters() {
    let (header, specs) = normal_dataset();
    let bam = encode(&header, &specs);
    // 2^(10 + 3 * 2) = 65536 is below the chr1 records.
    let err = csi::build_from_bgzf_with(BgzfReader::new(Cursor::new(&bam)), 10, 2).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let err = csi::build_from_bgzf_with(BgzfReader::new(Cursor::new(&bam)), 14, 11).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    let err = csi::build_from_bgzf_with(BgzfReader::new(Cursor::new(&bam)), 40, 8).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    let bad = CsiIndex {
        depth: 11,
        ..CsiIndex::default()
    };
    assert_eq!(
        bad.write(&mut Vec::new()).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    assert!(bad.query_chunks(0, 0, 100).is_empty());
}

#[test]
fn parses_uncompressed_and_rejects_malformed_input() {
    let (header, specs) = normal_dataset();
    let bam = encode(&header, &specs);
    let csi = csi::build_from_bgzf(BgzfReader::new(Cursor::new(&bam))).unwrap();
    let mut raw = Vec::new();
    BgzfReader::new(Cursor::new(to_bytes(&csi)))
        .read_to_end(&mut raw)
        .unwrap();
    assert_eq!(&raw[..4], b"CSI\x01");
    assert_eq!(CsiIndex::read(&mut raw.as_slice()).unwrap(), csi);

    // Without the trailing unplaced count.
    let without_tail = &raw[..raw.len() - 8];
    let parsed = CsiIndex::read(&mut &without_tail[..]).unwrap();
    assert_eq!(parsed.unplaced_unmapped_count, None);
    assert_eq!(parsed.references, csi.references);

    let mut bad_magic = raw.clone();
    bad_magic[0] = b'X';
    let err = CsiIndex::read(&mut bad_magic.as_slice()).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let bai_magic = b"BAI\x01\0\0\0\0";
    assert!(CsiIndex::read(&mut &bai_magic[..]).is_err());

    let err = CsiIndex::read(&mut &raw[..40]).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

    let mut negative = raw.clone();
    negative[16..20].copy_from_slice(&(-1i32).to_le_bytes());
    let err = CsiIndex::read(&mut negative.as_slice()).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let mut deep = raw;
    deep[8..12].copy_from_slice(&20i32.to_le_bytes());
    let err = CsiIndex::read(&mut deep.as_slice()).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

#[test]
fn indexed_reader_opens_bam_and_csi_paths() {
    let (header, specs) = normal_dataset();
    let bam = encode(&header, &specs);
    let csi = csi::build_from_bgzf(BgzfReader::new(Cursor::new(&bam))).unwrap();

    let dir = std::env::temp_dir().join(format!("okazaki-csi-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let bam_path = dir.join("sample.bam");
    let csi_path = dir.join("sample.bam.csi");
    std::fs::write(&bam_path, &bam).unwrap();
    let mut f = std::fs::File::create(&csi_path).unwrap();
    csi.write(&mut f).unwrap();
    f.flush().unwrap();
    drop(f);

    let mut reader = IndexedReader::from_path_csi(&bam_path).unwrap();
    assert_eq!(reader.index(), &csi);
    reader.read_header().unwrap();
    let got: Vec<String> = reader
        .query(&"chr2:20,001-30,000".parse().unwrap())
        .unwrap()
        .map(|r| String::from_utf8(r.unwrap().as_ref().raw_name().to_vec()).unwrap())
        .collect();
    assert_eq!(got, expected(&specs, 1, 20_000, 30_000));

    let unplaced: Vec<String> = reader
        .query_unmapped()
        .unwrap()
        .map(|r| String::from_utf8(r.unwrap().as_ref().raw_name().to_vec()).unwrap())
        .collect();
    assert_eq!(
        unplaced,
        ["unplaced_0", "unplaced_1", "unplaced_2", "unplaced_3"]
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

fn encode_indexed(header: &Header, specs: &[Spec], format: IndexFormat) -> (Vec<u8>, Index) {
    let mut w = WriterBuilder::new()
        .set_compression_level(CompressionLevel::FAST)
        .set_index_format(format)
        .build_from_writer(Vec::new())
        .unwrap();
    w.write_header(header).unwrap();
    // Records go through every write method, some framed several at a time.
    for (i, chunk) in specs.chunks(7).enumerate() {
        let encoded: Vec<_> = chunk.iter().map(build).collect();
        if i % 2 == 0 {
            for r in &encoded {
                w.write_record(r.as_ref()).unwrap();
            }
        } else {
            let mut framed = Vec::new();
            for r in &encoded {
                r.as_ref().write_framed_into(&mut framed);
            }
            w.write_framed_bytes(&framed).unwrap();
        }
    }
    w.finish_with_index().unwrap()
}

#[test]
fn indexes_built_while_writing_match_indexes_of_the_file() {
    let (header, specs) = normal_dataset();
    let (bam, index) = encode_indexed(&header, &specs, IndexFormat::Bai);
    let built = BaiIndex::build_from_bgzf(BgzfReader::new(Cursor::new(&bam))).unwrap();
    assert_eq!(index, Index::Bai(built));

    let (bam, index) = encode_indexed(&header, &specs, IndexFormat::Csi);
    let built = csi::build_from_bgzf(BgzfReader::new(Cursor::new(&bam))).unwrap();
    assert_eq!(index, Index::Csi(built));

    // Without unplaced records the file ends with a placed one, whose end is the start of the
    // end-of-file block in an index built from the file.
    let placed: Vec<Spec> = specs
        .iter()
        .filter(|s| s.ref_id.is_some())
        .cloned()
        .collect();
    let (placed_bam, placed_index) = encode_indexed(&header, &placed, IndexFormat::Bai);
    let built = BaiIndex::build_from_bgzf(BgzfReader::new(Cursor::new(&placed_bam))).unwrap();
    assert_eq!(placed_index, Index::Bai(built));
    let (placed_bam, placed_index) = encode_indexed(&header, &placed, IndexFormat::Csi);
    let built = csi::build_from_bgzf(BgzfReader::new(Cursor::new(&placed_bam))).unwrap();
    assert_eq!(placed_index, Index::Csi(built));

    let mut reader = IndexedReader::new(Cursor::new(&bam), index);
    reader.read_header().unwrap();
    assert_eq!(
        query_names(&mut reader, &header, 1, 20_000, 30_000),
        expected(&specs, 1, 20_000, 30_000)
    );
    assert_eq!(reader.query_unmapped().unwrap().count(), 4);
}

#[test]
fn indexing_while_writing_rejects_unsorted_records_and_invalid_settings() {
    let (header, mut specs) = normal_dataset();
    specs.swap(3, 4);
    let mut w = WriterBuilder::new()
        .set_index_format(IndexFormat::Csi)
        .build_from_writer(Vec::new())
        .unwrap();
    w.write_header(&header).unwrap();
    let mut errors = 0;
    for s in &specs {
        if let Err(e) = w.write_record(build(s).as_ref()) {
            assert_eq!(e.kind(), io::ErrorKind::InvalidData);
            errors += 1;
        }
    }
    assert!(errors > 0);
    assert_eq!(
        w.finish_with_index().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );

    let mut w = WriterBuilder::new().build_from_writer(Vec::new()).unwrap();
    w.write_header(&header).unwrap();
    w.write_record(build(&specs[0]).as_ref()).unwrap();
    assert_eq!(
        w.finish_with_index().unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    let w = WriterBuilder::new()
        .set_index_format(IndexFormat::Bai)
        .build_from_writer(Vec::new())
        .unwrap();
    assert_eq!(
        w.finish_with_index().unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );

    let both = WriterBuilder::new()
        .set_index_format(IndexFormat::Bai)
        .set_worker_count(std::num::NonZeroUsize::new(2).unwrap());
    assert_eq!(
        both.clone()
            .build_from_writer(Vec::new())
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    let path = std::env::temp_dir().join(format!(
        "okazaki-bam-test-{}-rejected.bam",
        std::process::id()
    ));
    assert_eq!(
        both.build_from_path(&path).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    assert!(!path.exists());
}
