//! Asynchronous BAM writer checked against the blocking writer.
#![cfg(feature = "async")]

use okazaki_bam::r#async::WriterBuilder as AsyncWriterBuilder;
use okazaki_bam::{Record, RecordBuilder, Writer};
use okazaki_bgzf::CompressionLevel;
use okazaki_sam::{Flags, Header};

fn records(n: usize) -> Vec<Record> {
    (0..n)
        .map(|i| {
            let len = 50 + i % 300;
            let seq: Vec<u8> = (0..len).map(|k| b"ACGT"[(k * 7 + i) % 4]).collect();
            RecordBuilder::new()
                .set_name(format!("read{i}"))
                .set_flags(Flags::UNMAPPED)
                .set_sequence(seq)
                .set_quality_scores(vec![(i % 41) as u8; len])
                .build()
                .unwrap()
        })
        .collect()
}

#[tokio::test(flavor = "current_thread")]
async fn async_output_matches_blocking_writer() {
    let header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:unknown\n@CO\tasync\n").unwrap();
    let recs = records(5_000);

    let mut blocking = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
        Vec::new(),
        CompressionLevel::FAST,
    ));
    blocking.write_header(&header).unwrap();
    for r in &recs {
        blocking.write_record(r.as_ref()).unwrap();
    }
    let expected = blocking.into_inner().finish().unwrap();

    let mut writer = AsyncWriterBuilder::new()
        .set_compression_level(CompressionLevel::FAST)
        .build_from_writer(Vec::new());
    writer.write_header(&header).await.unwrap();
    for (i, r) in recs.iter().enumerate() {
        if i % 2 == 0 {
            writer.write_record(r.as_ref()).await.unwrap();
        } else {
            writer
                .write_raw_record(r.as_ref().as_bytes())
                .await
                .unwrap();
        }
    }
    let out = writer.finish().await.unwrap();
    assert_eq!(out, expected);
}
