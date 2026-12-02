//! Asynchronous indexed queries checked against the blocking `IndexedReader`.
#![cfg(feature = "async")]

use std::io::Cursor;
use std::path::PathBuf;

use okazaki_bam::r#async::IndexedReader as AsyncIndexedReader;
use okazaki_bam::{IndexedReader, Record, RecordBuilder, Region, Writer, bai, csi};
use okazaki_bgzf::{CompressionLevel, Reader as BgzfReader};
use okazaki_sam::{CigarKind, CigarOp, Flags, Header};

/// A coordinate-sorted BAM with reads of varying spans on two references.
fn sorted_bam() -> (Vec<u8>, Header) {
    let mut header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:coordinate\n").unwrap();
    header.add_reference(b"chr1", 2_000_000).unwrap();
    header.add_reference(b"chr2", 500_000).unwrap();
    let mut x = 0x1234_5678_9abc_def1u64;
    let mut recs = Vec::new();
    for (ref_id, len) in [(0usize, 2_000_000u32), (1, 500_000)] {
        let mut pos = 0u32;
        while pos < len - 20_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            pos += (x % 400) as u32;
            let span = 50 + (x >> 20) as u32 % 15_000;
            let read_len = (span.min(150)) as usize;
            let mut cigar = vec![CigarOp::new(CigarKind::Match, read_len as u32)];
            if span > read_len as u32 {
                cigar.push(CigarOp::new(CigarKind::Skip, span - read_len as u32));
            }
            recs.push(
                RecordBuilder::new()
                    .set_name(format!("r{}", recs.len()))
                    .set_flags(Flags::empty())
                    .set_reference_id(Some(ref_id))
                    .set_alignment_start(Some(pos + 1))
                    .set_mapping_quality(Some(60))
                    .set_cigar(cigar)
                    .set_sequence(vec![b'A'; read_len])
                    .set_quality_scores(vec![30u8; read_len])
                    .build()
                    .unwrap(),
            );
        }
    }
    let mut bam = Vec::new();
    let mut w = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
        &mut bam,
        CompressionLevel::FAST,
    ));
    w.write_header(&header).unwrap();
    for r in &recs {
        w.write_record(r.as_ref()).unwrap();
    }
    w.into_inner().finish().unwrap();
    (bam, header)
}

fn names(recs: &[Record]) -> Vec<Vec<u8>> {
    recs.iter()
        .map(|r| r.as_ref().name().unwrap().to_vec())
        .collect()
}

#[tokio::test(flavor = "current_thread")]
async fn async_queries_match_blocking_queries_with_bai_and_csi() {
    let (bam, _) = sorted_bam();
    let dir = std::env::temp_dir().join(format!("okazaki_async_idx_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let bam_path: PathBuf = dir.join("x.bam");
    std::fs::write(&bam_path, &bam).unwrap();
    let bai = bai::Index::build_from_bgzf(BgzfReader::new(Cursor::new(&bam))).unwrap();
    let csi = csi::build_from_bgzf(BgzfReader::new(Cursor::new(&bam))).unwrap();
    let (bai_path, csi_path) = (dir.join("x.bam.bai"), dir.join("x.bam.csi"));
    let mut bytes = Vec::new();
    bai.write(&mut bytes).unwrap();
    std::fs::write(&bai_path, &bytes).unwrap();
    bytes.clear();
    csi.write(&mut bytes).unwrap();
    std::fs::write(&csi_path, &bytes).unwrap();

    let mut sync = IndexedReader::from_paths(&bam_path, &bai_path).unwrap();
    let mut async_bai = AsyncIndexedReader::from_path(&bam_path).await.unwrap();
    let mut async_csi = AsyncIndexedReader::from_paths_csi(&bam_path, &csi_path)
        .await
        .unwrap();
    assert_eq!(async_bai.read_header().await.unwrap().references().len(), 2);
    async_csi.read_header().await.unwrap();
    sync.read_header().unwrap();

    let mut x = 0x9e37_79b9_7f4a_7c15u64;
    let mut total = 0;
    for _ in 0..150 {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        let ref_id = (x % 2) as usize;
        let len = if ref_id == 0 { 2_000_000 } else { 500_000 };
        let start = (x >> 8) as u32 % len;
        let end = start + 1 + (x >> 40) as u32 % 50_000;
        let name = ["chr1", "chr2"][ref_id];
        let region = Region::new(name, u64::from(start) + 1..=u64::from(end)).unwrap();
        let expected: Vec<Record> = sync
            .query(&region)
            .unwrap()
            .collect::<std::io::Result<_>>()
            .unwrap();
        let mut q = async_bai.query(&region).unwrap();
        let mut got = Vec::new();
        while let Some(r) = q.next().await {
            got.push(r.unwrap());
        }
        assert_eq!(names(&got), names(&expected), "bai {ref_id}:{start}-{end}");
        let mut q = async_csi.query(&region).unwrap();
        let mut got = Vec::new();
        while let Some(r) = q.next().await {
            got.push(r.unwrap());
        }
        assert_eq!(names(&got), names(&expected), "csi {ref_id}:{start}-{end}");
        total += expected.len();
    }
    assert!(total > 1_000, "queries returned only {total} records");
    let mut q = async_csi.query_unmapped().await.unwrap();
    assert!(q.next().await.is_none());
    let _ = std::fs::remove_dir_all(&dir);
}
