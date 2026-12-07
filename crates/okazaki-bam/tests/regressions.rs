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

#[test]
fn par_for_each_batch_on_pool_propagates_callback_panic() {
    let header = coordinate_header(1_000_000);
    let rec = mapped("r", 100, 10);
    // Exceed 4 batches of 64 KiB so the producer blocks waiting on recycled batches.
    let n_recs = 6_000;
    let mut raw = Vec::new();
    write_header(&mut raw, &header).unwrap();
    for _ in 0..n_recs {
        raw.extend_from_slice(&(rec.as_bytes().len() as u32).to_le_bytes());
        raw.extend_from_slice(rec.as_bytes());
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();
    let mut rdr = Reader::from_decompressed(Cursor::new(&raw));
    rdr.read_header().unwrap();
    let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _ = rdr.par_for_each_batch_on_pool(&pool, 64 * 1024, |_batch| {
            panic!("boom in batch callback");
        });
    }));
    assert!(res.is_err());
}

#[test]
fn par_for_each_batch_on_pool_works_from_inside_single_thread_pool() {
    use std::sync::atomic::{AtomicUsize, Ordering};

    let header = coordinate_header(1_000_000);
    let rec = mapped("r", 100, 10);
    let n_recs = 5_000;
    let mut raw = Vec::new();
    write_header(&mut raw, &header).unwrap();
    for _ in 0..n_recs {
        raw.extend_from_slice(&(rec.as_bytes().len() as u32).to_le_bytes());
        raw.extend_from_slice(rec.as_bytes());
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let count = AtomicUsize::new(0);
    pool.install(|| {
        let mut rdr = Reader::from_decompressed(Cursor::new(&raw));
        rdr.read_header().unwrap();
        rdr.par_for_each_batch_on_pool(&pool, 64 * 1024, |batch| {
            count.fetch_add(batch.len(), Ordering::Relaxed);
            Ok(())
        })
        .unwrap();
    });
    assert_eq!(count.load(Ordering::Relaxed), n_recs);

    let panicked = pool.install(|| {
        let mut rdr = Reader::from_decompressed(Cursor::new(&raw));
        rdr.read_header().unwrap();
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _ = rdr.par_for_each_batch_on_pool(&pool, 64 * 1024, |_batch| {
                panic!("boom on 1-thread pool");
            });
        }))
        .is_err()
    });
    assert!(panicked);
}

#[test]
fn bai_reg2bins_clamps_negative_and_past_max_intervals() {
    use okazaki_bam::bai::reg2bins;

    assert!(reg2bins(-10, -5).is_empty());
    assert!(reg2bins(-10, 0).is_empty());
    assert!(reg2bins(i32::MIN, 0).is_empty());
    assert!(reg2bins(BAI_MAX_POS as i32, i32::MAX).is_empty());
    assert_eq!(reg2bins(-10, 1), reg2bins(0, 1));
}

#[test]
fn bai_read_distinguishes_clean_eof_from_truncated_tail_and_retries_eintr() {
    struct InterruptingReader<'a> {
        data: &'a [u8],
        pos: usize,
        interrupt_next: bool,
    }

    impl Read for InterruptingReader<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            self.interrupt_next = !self.interrupt_next;
            if self.interrupt_next {
                return Err(io::Error::new(io::ErrorKind::Interrupted, "retry"));
            }
            if self.pos >= self.data.len() {
                return Ok(0);
            }
            let n = buf.len().min(3).min(self.data.len() - self.pos);
            buf[..n].copy_from_slice(&self.data[self.pos..self.pos + n]);
            self.pos += n;
            Ok(n)
        }
    }

    // Minimal valid BAI with 0 references and no trailing n_no_coor.
    let base = [b'B', b'A', b'I', 1, 0, 0, 0, 0];
    let idx = BaiIndex::read(&mut Cursor::new(&base)).unwrap();
    assert_eq!(idx.unplaced_unmapped_count, None);

    for extra in 1..=7 {
        let mut bytes = base.to_vec();
        bytes.extend(std::iter::repeat_n(0u8, extra));
        let err = BaiIndex::read(&mut Cursor::new(&bytes)).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "extra={extra}");
    }

    let mut with_tail = base.to_vec();
    with_tail.extend_from_slice(&42u64.to_le_bytes());
    let mut reader = InterruptingReader {
        data: &with_tail,
        pos: 0,
        interrupt_next: false,
    };
    let idx = BaiIndex::read(&mut reader).unwrap();
    assert_eq!(idx.unplaced_unmapped_count, Some(42));
}

#[test]
fn clip_rejects_i32_overflow_two_op_cg_and_zero_length_only_remaining() {
    use okazaki_bam::ClipMode;
    use okazaki_sam::{AuxArrayBuf, AuxValueBuf, Tag};

    // 1. Overhanging record near i32::MAX must return InvalidInput rather than wrap.
    let rec = RecordBuilder::new()
        .set_name("edge")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(1))
        .set_cigar(vec![CigarOp::new(CigarKind::Match, 20)])
        .set_sequence(vec![b'A'; 20])
        .build()
        .unwrap();
    let mut raw = rec.as_bytes().to_vec();
    raw[4..8].copy_from_slice(&(i32::MAX - 5).to_le_bytes());
    let edge = Record::from_bytes(raw).unwrap();
    for n in [2u32, 10] {
        let err = RecordEditor::new(edge.as_ref())
            .clip_alignment_start(n, ClipMode::Soft)
            .encode_body_into(&mut Vec::new())
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "n={n}");
    }

    // 2. A 2-op CIGAR stored in a CG tag must still be rejected by clipping.
    let cg_words = vec![
        CigarOp::new(CigarKind::Match, 5).to_bam_u32().unwrap(),
        CigarOp::new(CigarKind::Match, 5).to_bam_u32().unwrap(),
    ];
    let cg_rec = RecordBuilder::new()
        .set_name("cg2")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(10))
        .set_cigar(vec![
            CigarOp::new(CigarKind::SoftClip, 10),
            CigarOp::new(CigarKind::Skip, 10),
        ])
        .set_sequence(vec![b'A'; 10])
        .push_aux(
            Tag::CIGAR_OVERFLOW,
            AuxValueBuf::Array(AuxArrayBuf::UInt32(cg_words)),
        )
        .build()
        .unwrap();
    assert_eq!(cg_rec.as_ref().n_cigar_op(), 2);
    assert_eq!(cg_rec.as_ref().cigar().unwrap().len(), 2);
    let err = RecordEditor::new(cg_rec.as_ref())
        .clip_alignment_start(1, ClipMode::Soft)
        .encode_body_into(&mut Vec::new())
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    // 3. Zero-length M ops do not count as remaining aligned bases and are skipped at boundary.
    let trailing_zero = RecordBuilder::new()
        .set_name("z0")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(10))
        .set_cigar(vec![
            CigarOp::new(CigarKind::Match, 10),
            CigarOp::new(CigarKind::Match, 0),
        ])
        .set_sequence(vec![b'A'; 10])
        .build()
        .unwrap();
    let err = RecordEditor::new(trailing_zero.as_ref())
        .clip_alignment_start(10, ClipMode::Soft)
        .encode_body_into(&mut Vec::new())
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    let boundary_zero = RecordBuilder::new()
        .set_name("z1")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(10))
        .set_cigar(vec![
            CigarOp::new(CigarKind::Match, 5),
            CigarOp::new(CigarKind::Match, 0),
            CigarOp::new(CigarKind::Insertion, 5),
            CigarOp::new(CigarKind::Match, 5),
        ])
        .set_sequence(vec![b'A'; 15])
        .build()
        .unwrap();
    let mut dst = Vec::new();
    RecordEditor::new(boundary_zero.as_ref())
        .clip_alignment_start(5, ClipMode::Soft)
        .encode_body_into(&mut dst)
        .unwrap();
    let clipped = Record::from_bytes(dst).unwrap();
    let ops: Vec<_> = clipped
        .as_ref()
        .cigar()
        .unwrap()
        .iter()
        .map(io::Result::unwrap)
        .collect();
    assert_eq!(
        ops,
        vec![
            CigarOp::new(CigarKind::SoftClip, 10),
            CigarOp::new(CigarKind::Match, 5),
        ]
    );
}

#[test]
fn builder_rejects_long_cigar_duplicate_cg_and_ref_span_overflow() {
    use okazaki_sam::{AuxValueBuf, Tag};

    let n_ops = 65_536usize;
    let cigar = vec![CigarOp::new(CigarKind::Match, 1); n_ops];
    let mut dst = b"keep".to_vec();
    let err = RecordBuilder::new()
        .set_name("dup_cg")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(1))
        .set_cigar(cigar)
        .set_sequence(vec![b'A'; n_ops])
        .push_aux(Tag::CIGAR_OVERFLOW, AuxValueBuf::UInt8(1))
        .encode_into(&mut dst)
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    assert_eq!(dst, b"keep");

    // Total ref_span = 65536 * 65536 = 2^32, which would wrap to 0 if cast with `as u32`.
    let huge_span_cigar = vec![CigarOp::new(CigarKind::Skip, 65_536); 65_536];
    let err = RecordBuilder::new()
        .set_name("huge_span")
        .set_flags(Flags::UNMAPPED)
        .set_cigar(huge_span_cigar)
        .build()
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
}

#[test]
fn unmapped_placed_bin_uses_span_one_in_builder_and_editor() {
    use okazaki_bam::reg2bin;

    // Position 16000 (0-based) with 1000M spans [16000, 17000), crossing the 16384 window
    // boundary, so mapped bin (585) differs from unmapped placed bin (4681).
    let mapped_bin = reg2bin(16_000, 17_000);
    let unmapped_placed_bin = reg2bin(16_000, 16_001);
    assert_ne!(mapped_bin, unmapped_placed_bin);

    let unmapped_rec = RecordBuilder::new()
        .set_name("u")
        .set_flags(Flags::UNMAPPED)
        .set_reference_id(Some(0))
        .set_alignment_start(Some(16_001))
        .set_cigar(vec![CigarOp::new(CigarKind::Match, 1000)])
        .set_sequence(vec![b'A'; 1000])
        .build()
        .unwrap();
    assert_eq!(unmapped_rec.as_ref().bin(), unmapped_placed_bin);

    // Editing a mapped record to set Flags::UNMAPPED updates bin to span 1.
    let mapped_rec = RecordBuilder::new()
        .set_name("m")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(16_001))
        .set_cigar(vec![CigarOp::new(CigarKind::Match, 1000)])
        .set_sequence(vec![b'A'; 1000])
        .build()
        .unwrap();
    assert_eq!(mapped_rec.as_ref().bin(), mapped_bin);

    let flipped_unmapped = edited(&mapped_rec, |e| e.set_flags(Flags::UNMAPPED));
    assert_eq!(flipped_unmapped.as_ref().bin(), unmapped_placed_bin);

    // Flipping back to mapped restores the CIGAR-span bin.
    let flipped_mapped = edited(&flipped_unmapped, |e| e.set_flags(Flags::empty()));
    assert_eq!(flipped_mapped.as_ref().bin(), mapped_bin);

    // Moving an unmapped placed record preserves span-1 binning.
    let moved_unmapped = edited(&unmapped_rec, |e| e.set_alignment_start(Some(16_001)));
    assert_eq!(moved_unmapped.as_ref().bin(), unmapped_placed_bin);
}

#[test]
fn read_header_validates_binary_reference_lengths() {
    let make_raw_header = |l_ref: u32| {
        let mut b = Vec::new();
        b.extend_from_slice(b"BAM\x01");
        b.extend_from_slice(&0u32.to_le_bytes()); // l_text
        b.extend_from_slice(&1u32.to_le_bytes()); // n_ref
        b.extend_from_slice(&5u32.to_le_bytes()); // l_name ("chr1\0")
        b.extend_from_slice(b"chr1\0");
        b.extend_from_slice(&l_ref.to_le_bytes());
        b
    };

    for bad in [0u32, 1 << 31, u32::MAX] {
        let raw = make_raw_header(bad);
        let err = read_header(&mut Cursor::new(&raw)).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "l_ref={bad}");
    }

    let ok_raw = make_raw_header(i32::MAX as u32);
    let h = read_header(&mut Cursor::new(&ok_raw)).unwrap();
    assert_eq!(h.references()[0].length, i32::MAX as u32);
}

#[test]
fn reader_bufread_retries_eintr_and_batch_iter_terminates_after_error() {
    use std::io::BufRead;

    struct InterruptingBufRead<'a> {
        data: &'a [u8],
        pos: usize,
        interrupt_next: bool,
    }

    impl Read for InterruptingBufRead<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let avail = self.fill_buf()?;
            let n = avail.len().min(buf.len());
            buf[..n].copy_from_slice(&avail[..n]);
            self.consume(n);
            Ok(n)
        }
    }

    impl BufRead for InterruptingBufRead<'_> {
        fn fill_buf(&mut self) -> io::Result<&[u8]> {
            self.interrupt_next = !self.interrupt_next;
            if self.interrupt_next {
                return Err(io::Error::new(io::ErrorKind::Interrupted, "retry"));
            }
            let end = (self.pos + 7).min(self.data.len());
            Ok(&self.data[self.pos..end])
        }

        fn consume(&mut self, amt: usize) {
            self.pos += amt;
        }
    }

    let header = coordinate_header(1_000_000);
    let recs = [mapped("r1", 100, 10), mapped("r2", 200, 10)];
    let mut raw = Vec::new();
    write_header(&mut raw, &header).unwrap();
    for r in &recs {
        raw.extend_from_slice(&(r.as_bytes().len() as u32).to_le_bytes());
        raw.extend_from_slice(r.as_bytes());
    }

    let mut rdr = Reader::from_decompressed(InterruptingBufRead {
        data: &raw,
        pos: 0,
        interrupt_next: false,
    });
    rdr.read_header().unwrap();
    let mut batch = okazaki_bam::RecordBatch::default();
    let n = rdr.read_batch(&mut batch, 64 * 1024).unwrap();
    assert_eq!(n, 2);
    assert_eq!(rdr.read_batch(&mut batch, 64 * 1024).unwrap(), 0);

    // BatchIter stops after yielding an error even when more bytes follow.
    let mut bad_stream = Vec::new();
    write_header(&mut bad_stream, &header).unwrap();
    let mut corrupt = recs[0].as_bytes()[..40].to_vec();
    corrupt[8] = 200; // invalid l_read_name
    bad_stream.extend_from_slice(&(corrupt.len() as u32).to_le_bytes());
    bad_stream.extend_from_slice(&corrupt);
    bad_stream.extend_from_slice(&(recs[1].as_bytes().len() as u32).to_le_bytes());
    bad_stream.extend_from_slice(recs[1].as_bytes());

    let mut rdr = Reader::from_decompressed(Cursor::new(&bad_stream));
    rdr.read_header().unwrap();
    let mut iter = rdr.batches(64 * 1024);
    assert_eq!(
        iter.next().unwrap().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
    assert!(iter.next().is_none());
    assert!(iter.next().is_none());
}

#[test]
fn write_framed_bytes_indexed_rejects_oversized_block_size() {
    use okazaki_bam::{IndexFormat, WriterBuilder};

    let header = coordinate_header(1_000_000);
    let mut w = WriterBuilder::new()
        .set_index_format(IndexFormat::Bai)
        .build_from_writer(Vec::new())
        .unwrap();
    w.write_header(&header).unwrap();
    let err = w.write_framed_bytes(&u32::MAX.to_le_bytes()).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
}
