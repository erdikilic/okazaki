//! Edge-case tests for BAM header and record validation, record building and editing, BAI
//! indexing, and region queries.

use std::io::{self, Cursor, Read, Write};

use okazaki_bam::bai::{BAI_MAX_POS, Index as BaiIndex};
use okazaki_bam::{
    IndexedReader, Reader, Record, RecordBuilder, RecordEditor, Writer, read_header, write_header,
};
use okazaki_bgzf::{CompressionLevel, Reader as BgzfReader, Writer as BgzfWriter};
use okazaki_sam::{CigarKind, CigarOp, Flags, Header};

fn coordinate_header(ref_len: u32) -> Header {
    let mut header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:coordinate\n").unwrap();
    header.add_reference(b"chr1", ref_len).unwrap();
    header
}

fn make_bam(header: &Header, recs: &[Record]) -> Vec<u8> {
    let mut bam = Vec::new();
    let mut w = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
        &mut bam,
        CompressionLevel::FAST,
    ));
    w.write_header(header).unwrap();
    for r in recs {
        w.write_record(r.as_ref()).unwrap();
    }
    w.into_inner().finish().unwrap();
    bam
}

fn compress(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut w = BgzfWriter::with_level(&mut out, CompressionLevel::FAST);
    w.write_all(data).unwrap();
    w.finish().unwrap();
    out
}

fn decompress(bam: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    BgzfReader::new(Cursor::new(bam))
        .read_to_end(&mut out)
        .unwrap();
    out
}

/// Mapped record at `pos` with a `10M` CIGAR followed by a skip, covering `span` reference bases.
fn mapped(name: &str, pos: u32, span: u32) -> Record {
    let mut cigar = vec![CigarOp::new(CigarKind::Match, span.min(10))];
    if span > 10 {
        cigar.push(CigarOp::new(CigarKind::Skip, span - 10));
    }
    let read_len = span.min(10) as usize;
    RecordBuilder::new()
        .set_name(name)
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(pos + 1))
        .set_mapping_quality(Some(60))
        .set_cigar(cigar)
        .set_sequence(vec![b'A'; read_len])
        .set_quality_scores(vec![30u8; read_len])
        .build()
        .unwrap()
}

fn unplaced(name: &str) -> Record {
    RecordBuilder::new()
        .set_name(name)
        .set_flags(Flags::UNMAPPED)
        .set_sequence(b"ACGT")
        .build()
        .unwrap()
}

fn build_index(bam: &[u8]) -> io::Result<BaiIndex> {
    BaiIndex::build_from_bgzf(BgzfReader::new(Cursor::new(bam)))
}

#[test]
fn query_with_end_beyond_i32_range_returns_overlapping_records() {
    let header = coordinate_header(1_000_000);
    let bam = make_bam(&header, &[mapped("r1", 100, 50), mapped("r2", 5000, 50)]);
    let index = build_index(&bam).unwrap();
    let mut rdr = IndexedReader::new(Cursor::new(&bam), index);
    rdr.read_header().unwrap();
    let mut count = |region: &str| rdr.query(&region.parse().unwrap()).unwrap().count();

    assert_eq!(count("chr1:1-1000000"), 2);
    assert_eq!(count("chr1"), 2);
    assert_eq!(count(&format!("chr1:1-{}", u32::MAX)), 2);
    assert_eq!(count("chr1:4001"), 1);
    assert_eq!(count(&format!("chr1:{}", BAI_MAX_POS + 1)), 0);
}

#[test]
fn bai_build_rejects_alignment_beyond_coordinate_limit() {
    let header = coordinate_header(1 << 30);
    for (pos, span) in [(BAI_MAX_POS + 16384, 50), (BAI_MAX_POS - 20, 50)] {
        let bam = make_bam(
            &header,
            &[mapped("low", 1000, 50), mapped("big", pos, span)],
        );
        let err = build_index(&bam).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("CSI"), "{err}");
    }
}

#[test]
fn bai_build_accepts_alignment_ending_at_coordinate_limit() {
    let header = coordinate_header(1 << 30);
    let pos = BAI_MAX_POS - 50;
    let bam = make_bam(&header, &[mapped("low", 1000, 50), mapped("edge", pos, 50)]);
    let index = build_index(&bam).unwrap();
    assert!(index.references[0].bins.keys().all(|&b| b < 37450));

    let mut bytes = Vec::new();
    index.write(&mut bytes).unwrap();
    assert_eq!(BaiIndex::read(&mut Cursor::new(&bytes)).unwrap(), index);

    let mut rdr = IndexedReader::new(Cursor::new(&bam), index);
    rdr.read_header().unwrap();
    let names: Vec<Vec<u8>> = rdr
        .query(&format!("chr1:{}", pos + 1).parse().unwrap())
        .unwrap()
        .map(|r| r.unwrap().as_ref().raw_name().to_vec())
        .collect();
    assert_eq!(names, vec![b"edge".to_vec()]);
}

#[test]
fn bai_build_rejects_unsorted_records() {
    let header = coordinate_header(1_000_000);
    let bam = make_bam(&header, &[mapped("r1", 5000, 50), mapped("r2", 100, 50)]);
    let err = build_index(&bam).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

#[test]
fn bai_build_rejects_placed_record_after_unplaced_records() {
    let header = coordinate_header(1_000_000);
    let bam = make_bam(&header, &[unplaced("u1"), mapped("r1", 100, 50)]);
    let err = build_index(&bam).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

#[test]
fn bai_build_accepts_unplaced_records_at_end() {
    let header = coordinate_header(1_000_000);
    let recs = [
        mapped("r1", 100, 50),
        mapped("r2", 100, 50),
        unplaced("u1"),
        unplaced("u2"),
    ];
    let index = build_index(&make_bam(&header, &recs)).unwrap();
    assert_eq!(index.unplaced_unmapped_count, Some(2));
}

#[test]
fn query_errors_when_stream_ends_inside_indexed_chunk() {
    let header = coordinate_header(1_000_000);
    // `far` lies outside every bin overlapping the query, so the queried chunk ends mid-block.
    let recs = [
        mapped("r1", 100, 50),
        mapped("r2", 5000, 50),
        mapped("far", 900_000, 50),
    ];
    let bam = make_bam(&header, &recs);
    let index = build_index(&bam).unwrap();

    let raw = decompress(&bam);
    let tail: usize = recs[1..].iter().map(|r| 4 + r.as_bytes().len()).sum();
    let r2_start = raw.len() - tail;
    // Cut inside r2's block_size prefix and inside its body.
    for cut in [r2_start + 2, r2_start + 20] {
        let truncated = compress(&raw[..cut]);
        let mut rdr = IndexedReader::new(Cursor::new(&truncated), index.clone());
        rdr.read_header().unwrap();
        let region = "chr1:1-6000".parse().unwrap();
        let results: Vec<io::Result<Record>> = rdr.query(&region).unwrap().collect();
        assert_eq!(results.len(), 2, "cut at {cut}");
        assert_eq!(results[0].as_ref().unwrap().as_ref().raw_name(), b"r1");
        let err = results[1].as_ref().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "cut at {cut}");
    }
}

#[test]
fn editor_rejects_partial_slice_of_record_with_cigar() {
    let rec = mapped("r", 100, 10);
    let mut out = vec![0xaa];
    let err = RecordEditor::new(rec.as_ref())
        .slice_sequence(2, 8)
        .encode_body_into(&mut out)
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    assert_eq!(out, vec![0xaa]);
}

#[test]
fn editor_full_range_slice_of_record_with_cigar_is_unchanged() {
    let rec = mapped("r", 100, 10);
    let mut out = Vec::new();
    RecordEditor::new(rec.as_ref())
        .slice_sequence(0, 10)
        .encode_body_into(&mut out)
        .unwrap();
    assert_eq!(out, rec.as_bytes());
}

#[test]
fn editor_long_cigar_record_keeps_cg_overflow_and_rejects_partial_slice() {
    let n_ops = 70_000usize;
    let cigar: Vec<CigarOp> = (0..n_ops)
        .map(|i| {
            let kind = if i % 2 == 0 {
                CigarKind::Match
            } else {
                CigarKind::Insertion
            };
            CigarOp::new(kind, 1)
        })
        .collect();
    let rec = RecordBuilder::new()
        .set_name("long")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(1))
        .set_cigar(cigar)
        .set_sequence(vec![b'A'; n_ops])
        .build()
        .unwrap();
    assert_eq!(rec.as_ref().cigar().unwrap().len(), n_ops);

    let err = RecordEditor::new(rec.as_ref())
        .slice_sequence(1, n_ops)
        .encode_body_into(&mut Vec::new())
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    let mut out = Vec::new();
    RecordEditor::new(rec.as_ref())
        .slice_sequence(0, n_ops)
        .encode_body_into(&mut out)
        .unwrap();
    let edited = Record::from_bytes(out).unwrap();
    assert_eq!(edited.as_ref().cigar().unwrap().len(), n_ops);
}

#[test]
fn editor_write_framed_into_leaves_dst_unchanged_on_error() {
    let rec = unplaced("r");
    let mut dst = b"prefix".to_vec();
    let err = RecordEditor::new(rec.as_ref())
        .slice_sequence(0, 99)
        .write_framed_into(&mut dst)
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    assert_eq!(dst, b"prefix");

    let long_name = [b'n'; 300];
    let err = RecordEditor::new(rec.as_ref())
        .set_name(&long_name)
        .write_framed_into(&mut dst)
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    assert_eq!(dst, b"prefix");
}

#[test]
fn builder_rejects_alignment_end_beyond_i32_max() {
    let res = std::panic::catch_unwind(|| {
        RecordBuilder::new()
            .set_name("r")
            .set_flags(Flags::empty())
            .set_reference_id(Some(0))
            .set_alignment_start(Some(i32::MAX as u32 - 4))
            .set_cigar(vec![CigarOp::new(CigarKind::Match, 100)])
            .set_sequence(vec![b'A'; 100])
            .build()
    })
    .expect("RecordBuilder::build must not panic");
    assert_eq!(res.unwrap_err().kind(), io::ErrorKind::InvalidInput);
}

#[test]
fn read_header_rejects_huge_counts_on_truncated_input() {
    // n_ref = u32::MAX with no reference entries.
    let mut b = Vec::new();
    b.extend_from_slice(b"BAM\x01");
    b.extend_from_slice(&0u32.to_le_bytes());
    b.extend_from_slice(&u32::MAX.to_le_bytes());
    let err = read_header(&mut Cursor::new(&b)).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

    // l_text = u32::MAX with a few bytes of text.
    let mut b = Vec::new();
    b.extend_from_slice(b"BAM\x01");
    b.extend_from_slice(&u32::MAX.to_le_bytes());
    b.extend_from_slice(b"@HD");
    let err = read_header(&mut Cursor::new(&b)).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

    // One reference with l_name = u32::MAX.
    let mut b = Vec::new();
    b.extend_from_slice(b"BAM\x01");
    b.extend_from_slice(&0u32.to_le_bytes());
    b.extend_from_slice(&1u32.to_le_bytes());
    b.extend_from_slice(&u32::MAX.to_le_bytes());
    b.extend_from_slice(b"chr1");
    let err = read_header(&mut Cursor::new(&b)).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
}

#[test]
fn bai_read_rejects_huge_counts_on_truncated_input() {
    let huge = u32::MAX.to_le_bytes();
    let one = 1u32.to_le_bytes();
    let zero = 0u32.to_le_bytes();
    let cases: [&[&[u8]]; 3] = [
        // n_ref
        &[b"BAI\x01", &huge],
        // n_chunk
        &[b"BAI\x01", &one, &one, &4681u32.to_le_bytes(), &huge],
        // n_intv
        &[b"BAI\x01", &one, &zero, &huge],
    ];
    for parts in cases {
        let bytes = parts.concat();
        let err = BaiIndex::read(&mut Cursor::new(&bytes)).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
    }
}

#[test]
fn read_record_resets_destination_on_error() {
    let header = coordinate_header(1_000_000);
    let good = mapped("good", 100, 50);

    let mut stream = Vec::new();
    write_header(&mut stream, &header).unwrap();
    stream.extend_from_slice(&(good.as_bytes().len() as u32).to_le_bytes());
    stream.extend_from_slice(good.as_bytes());
    // A 40-byte record whose l_read_name (byte 8) points past the end of the record.
    let mut bad = good.as_bytes()[..40].to_vec();
    bad[8] = 200;
    stream.extend_from_slice(&(bad.len() as u32).to_le_bytes());
    stream.extend_from_slice(&bad);
    // A record claiming u32::MAX bytes, truncated.
    stream.extend_from_slice(&u32::MAX.to_le_bytes());
    stream.extend_from_slice(&[0u8; 16]);

    let mut rdr = Reader::from_decompressed(Cursor::new(&stream));
    rdr.read_header().unwrap();
    let mut rec = Record::default();
    assert!(rdr.read_record(&mut rec).unwrap());
    assert_eq!(rec, good);

    assert_eq!(
        rdr.read_record(&mut rec).unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
    assert_eq!(rec, Record::default());

    rec = good.clone();
    assert_eq!(
        rdr.read_record(&mut rec).unwrap_err().kind(),
        io::ErrorKind::UnexpectedEof
    );
    assert_eq!(rec, Record::default());
}

/// Tags and values of every aux field of `rec`, in order.
fn aux_fields(rec: &Record) -> Vec<(okazaki_sam::Tag, okazaki_sam::AuxValueBuf)> {
    rec.as_ref()
        .aux_iter()
        .map(|f| {
            let f = f.unwrap();
            (f.tag, f.value.to_owned_buf())
        })
        .collect()
}

fn edited(rec: &Record, f: fn(RecordEditor<'_>) -> RecordEditor<'_>) -> Record {
    let mut out = Vec::new();
    f(RecordEditor::new(rec.as_ref()))
        .write_framed_into(&mut out)
        .unwrap();
    Record::from_bytes(out[4..].to_vec()).unwrap()
}

#[test]
fn editor_repeated_edits_of_one_tag_apply_the_last() {
    use okazaki_sam::{AuxValueBuf, Tag};
    const NM: Tag = Tag::new(b'N', b'M');
    const XY: Tag = Tag::new(b'X', b'Y');
    let with_nm = RecordBuilder::new()
        .set_name("r")
        .set_sequence(b"ACGT")
        .push_aux(NM, AuxValueBuf::Int32(7))
        .build()
        .unwrap();
    let without = unplaced("r");

    fn set_twice(e: RecordEditor<'_>) -> RecordEditor<'_> {
        e.set_aux(NM, AuxValueBuf::Int32(1))
            .set_aux(NM, AuxValueBuf::Int32(2))
    }
    fn set_then_remove(e: RecordEditor<'_>) -> RecordEditor<'_> {
        e.set_aux(XY, AuxValueBuf::Int32(3)).remove_aux(XY)
    }

    let nm2 = [(NM, AuxValueBuf::Int32(2))];
    assert_eq!(aux_fields(&edited(&with_nm, set_twice)), nm2);
    assert_eq!(aux_fields(&edited(&without, set_twice)), nm2);
    assert_eq!(aux_fields(&edited(&without, set_then_remove)), []);
    assert_eq!(
        aux_fields(&edited(&with_nm, set_then_remove)),
        [(NM, AuxValueBuf::Int32(7))]
    );
}

#[test]
fn builder_rejects_fields_beyond_bam_range() {
    let base = || {
        RecordBuilder::new()
            .set_name("r")
            .set_flags(Flags::empty())
            .set_reference_id(Some(0))
            .set_alignment_start(Some(1))
            .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
            .set_sequence(b"ACGT")
    };
    let too_far = 1u32 << 31;
    for builder in [
        base().set_alignment_start(Some(too_far + 1)),
        base().set_mate_alignment_start(Some(u32::MAX)),
        base().set_reference_id(Some(1 << 31)),
        base().set_mate_reference_id(Some(1 << 31)),
        base().set_reference_id(Some(usize::MAX)),
    ] {
        let err = builder.build().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{err}");
    }
    let rec = base()
        .set_reference_id(Some(i32::MAX as usize))
        .set_mate_reference_id(Some(i32::MAX as usize))
        .build()
        .unwrap();
    assert_eq!(rec.as_ref().reference_id(), Some(i32::MAX as usize));
    assert_eq!(rec.as_ref().mate_reference_id(), Some(i32::MAX as usize));
}

#[test]
fn write_header_rejects_reference_lengths_outside_sam_range() {
    for length in [0, 1 << 31, u32::MAX] {
        let mut header = Header::default();
        header.add_reference(b"chr1", length).unwrap();
        let err = write_header(&mut Vec::new(), &header).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{err}");
    }
}
