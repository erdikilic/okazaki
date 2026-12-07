//! Tests of the asynchronous CRAM reader against the blocking reader.
#![cfg(feature = "async")]

use std::io::Cursor;

use okazaki_cram::r#async::Reader as AsyncReader;
use okazaki_cram::{MemoryReference, ReaderBuilder, Record, ReferenceMode, Version, WriterBuilder};
use okazaki_sam::{AuxValueBuf, CigarKind, CigarOp, Flags, Header, Tag};

fn sample_reference() -> MemoryReference {
    let mut mem = MemoryReference::new();
    let seq1 = b"ACGTACGTAAACCCGGGTTTACGTACGTACGTACGTAAACCCGGGTTTACGTACGTACGTACGT";
    let seq2 = b"TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG";
    mem.insert("chr1", seq1.to_vec());
    mem.insert("chr2", seq2.to_vec());
    mem
}

fn sample_header() -> Header {
    let mut header = Header::new();
    header.add_reference("chr1", 64).unwrap();
    header.add_reference("chr2", 64).unwrap();
    header
}

fn sample_records() -> Vec<Record> {
    let mut out = Vec::new();
    for i in 0..24u32 {
        let ref_id = (i / 12) as usize;
        let start = (i % 12) * 3 + 1;
        let seq = if ref_id == 0 {
            b"ACGTACGT".to_vec()
        } else {
            b"TTTTCCCC".to_vec()
        };
        out.push(Record {
            name: format!("r{i}").into_bytes(),
            flags: Flags::empty(),
            reference_id: Some(ref_id),
            alignment_start: Some(start),
            mapping_quality: Some(60),
            cigar: vec![CigarOp::new(CigarKind::Match, 8)],
            sequence: seq,
            quality_scores: vec![30 + (i % 10) as u8; 8],
            aux: vec![(Tag::new(b'X', b'I'), AuxValueBuf::Int32(i as i32))],
            ..Record::default()
        });
    }
    // Unmapped record at the end.
    out.push(Record {
        name: b"unmapped".to_vec(),
        flags: Flags::UNMAPPED,
        reference_id: None,
        alignment_start: None,
        mapping_quality: Some(0),
        cigar: Vec::new(),
        sequence: b"GGGGAAAA".to_vec(),
        quality_scores: vec![25; 8],
        ..Record::default()
    });
    out
}

#[tokio::test]
async fn reference_free_multi_container_multi_slice_matches_sync() {
    let header = sample_header();
    let records = sample_records();

    let mut writer = WriterBuilder::new()
        .set_reference_mode(ReferenceMode::None)
        .set_records_per_slice(5)
        .set_slices_per_container(2)
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    for rec in &records {
        writer.write_record(rec).unwrap();
    }
    let cram = writer.finish().unwrap();

    let mut sync_reader = ReaderBuilder::new().build_from_reader(Cursor::new(cram.as_slice()));
    let sync_header = sync_reader.read_header().unwrap();
    let sync_records: Vec<Record> = sync_reader.records().collect::<Result<_, _>>().unwrap();

    let mut async_reader = AsyncReader::new(cram.as_slice());
    let async_header = async_reader.read_header().await.unwrap();
    assert_eq!(async_header, sync_header);
    assert!(async_reader.file_definition().is_some());

    let mut async_records = Vec::new();
    let mut rec = Record::default();
    while async_reader.read_record(&mut rec).await.unwrap() {
        async_records.push(rec.clone());
    }
    assert_eq!(async_records, sync_records);
    assert_eq!(async_records.len(), records.len());
    assert!(!async_reader.read_record(&mut rec).await.unwrap());
}

#[tokio::test]
async fn reference_based_cram31_matches_sync_and_from_path() {
    let header = sample_header();
    let records = sample_records();

    let mut writer = WriterBuilder::new()
        .set_version(Version::V3_1)
        .set_reference(sample_reference())
        .set_records_per_slice(4)
        .set_slices_per_container(3)
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    for rec in &records {
        writer.write_record(rec).unwrap();
    }
    let cram = writer.finish().unwrap();

    let path = std::env::temp_dir().join(format!("okazaki-cram-async-{}.cram", std::process::id()));
    tokio::fs::write(&path, &cram).await.unwrap();

    let mut sync_reader = ReaderBuilder::new()
        .set_reference(sample_reference())
        .build_from_path(&path)
        .unwrap();
    let sync_header = sync_reader.read_header().unwrap();
    let sync_records: Vec<Record> = sync_reader.records().collect::<Result<_, _>>().unwrap();

    // Test via from_path_with_reference
    let mut async_reader = AsyncReader::from_path_with_reference(&path, sample_reference())
        .await
        .unwrap();
    let async_header = async_reader.read_header().await.unwrap();
    assert_eq!(async_header, sync_header);
    let mut cursor = async_reader.records();
    let mut async_records = Vec::new();
    while let Some(res) = cursor.next().await {
        async_records.push(res.unwrap());
    }
    assert_eq!(async_records, sync_records);

    // Test via with_reference on a boxed dyn ReferenceSource
    let boxed: Box<dyn okazaki_cram::ReferenceSource> = Box::new(sample_reference());
    let mut async_reader2 = AsyncReader::with_reference(cram.as_slice(), boxed);
    let _ = async_reader2.read_header().await.unwrap();
    let mut count = 0usize;
    let mut rec = Record::default();
    while async_reader2.read_record(&mut rec).await.unwrap() {
        assert_eq!(rec, sync_records[count]);
        count += 1;
    }
    assert_eq!(count, sync_records.len());

    let _ = tokio::fs::remove_file(&path).await;
}

#[tokio::test]
async fn empty_cram_and_read_before_header() {
    let header = sample_header();
    let mut writer = WriterBuilder::new()
        .set_reference_mode(ReferenceMode::None)
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    let cram = writer.finish().unwrap();

    // Calling read_record before read_header returns InvalidInput.
    let mut reader = AsyncReader::new(cram.as_slice());
    let mut rec = Record::default();
    let err = reader.read_record(&mut rec).await.unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);

    // Empty CRAM (header + EOF container only) yields 0 records cleanly.
    let mut reader = AsyncReader::new(cram.as_slice());
    let read_header = reader.read_header().await.unwrap();
    assert_eq!(read_header, header);
    assert!(!reader.read_record(&mut rec).await.unwrap());
}
