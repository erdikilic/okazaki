//! Tests of the asynchronous SAM reader against the blocking reader.
#![cfg(feature = "async")]

use std::io::Cursor;

use okazaki_sam::r#async::Reader as AsyncReader;
use okazaki_sam::{AuxValueBuf, CigarKind, CigarOp, Flags, Header, Reader, Record, Tag, Writer};

fn sample_sam() -> Vec<u8> {
    let mut header = Header::parse_sam_text(
        b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:50000\n@RG\tID:rg1\tSM:s1\n",
    )
    .unwrap();
    header
        .push_program(b"okazaki", Some(b"okazaki"), None, None)
        .unwrap();

    let mut writer = Writer::new(Vec::new());
    writer.write_header(&header).unwrap();

    let r1 = Record {
        name: b"read1".to_vec(),
        flags: Flags::SEGMENTED | Flags::FIRST_SEGMENT,
        reference_name: Some(b"chr1".to_vec()),
        alignment_start: Some(100),
        mapping_quality: Some(60),
        cigar: vec![CigarOp::new(CigarKind::Match, 8)],
        mate_reference_name: Some(b"chr1".to_vec()),
        mate_alignment_start: Some(200),
        template_length: 108,
        sequence: b"ACGTACGT".to_vec(),
        quality_scores: vec![30, 31, 32, 33, 34, 35, 36, 37],
        aux: vec![
            (Tag::EDIT_DISTANCE, AuxValueBuf::UInt8(0)),
            (Tag::READ_GROUP, AuxValueBuf::String(b"rg1".to_vec())),
        ],
    };
    let r2 = Record {
        name: b"read2".to_vec(),
        flags: Flags::UNMAPPED,
        reference_name: None,
        alignment_start: None,
        mapping_quality: Some(0),
        cigar: Vec::new(),
        mate_reference_name: None,
        mate_alignment_start: None,
        template_length: 0,
        sequence: b"NNNN".to_vec(),
        quality_scores: Vec::new(),
        aux: Vec::new(),
    };
    let r3 = Record {
        name: b"read3".to_vec(),
        flags: Flags::REVERSE_COMPLEMENTED,
        reference_name: Some(b"chr2".to_vec()),
        alignment_start: Some(500),
        mapping_quality: None,
        cigar: vec![
            CigarOp::new(CigarKind::Match, 4),
            CigarOp::new(CigarKind::Insertion, 2),
            CigarOp::new(CigarKind::Match, 4),
        ],
        mate_reference_name: None,
        mate_alignment_start: None,
        template_length: 0,
        sequence: b"ACGTAAACGT".to_vec(),
        quality_scores: vec![40; 10],
        aux: vec![(Tag::new(b'X', b'T'), AuxValueBuf::Float(1.5))],
    };

    for rec in [&r1, &r2, &r3] {
        writer.write_record(rec).unwrap();
    }
    writer.finish().unwrap()
}

#[tokio::test]
async fn matches_sync_reader_with_header_and_records() {
    let data = sample_sam();

    let mut sync_reader = Reader::new(Cursor::new(data.as_slice()));
    let sync_header = sync_reader.read_header().unwrap();
    let sync_records: Vec<Record> = sync_reader.records().collect::<Result<_, _>>().unwrap();

    let mut async_reader = AsyncReader::new(data.as_slice());
    let async_header = async_reader.read_header().await.unwrap();
    assert_eq!(async_header, sync_header);

    let mut async_records = Vec::new();
    let mut rec = Record::new();
    while async_reader.read_record(&mut rec).await.unwrap() {
        async_records.push(rec.clone());
    }
    assert_eq!(async_records, sync_records);
    assert!(!async_reader.read_record(&mut rec).await.unwrap());
}

#[tokio::test]
async fn handles_crlf_and_blank_lines() {
    let sam = b"@HD\tVN:1.6\r\n@SQ\tSN:chr1\tLN:1000\r\n\r\n\
                r1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\r\n\
                \r\n\
                r2\t4\t*\t0\t0\t*\t*\t0\t0\tGG\t!!\r\n";

    let mut sync_reader = Reader::new(Cursor::new(&sam[..]));
    let sync_header = sync_reader.read_header().unwrap();
    let sync_records: Vec<Record> = sync_reader.records().collect::<Result<_, _>>().unwrap();

    let mut async_reader = AsyncReader::new(&sam[..]);
    let async_header = async_reader.read_header().await.unwrap();
    assert_eq!(async_header, sync_header);

    let mut cursor = async_reader.records();
    let mut async_records = Vec::new();
    while let Some(res) = cursor.next().await {
        async_records.push(res.unwrap());
    }
    assert_eq!(async_records, sync_records);
}

#[tokio::test]
async fn handles_headerless_sam_with_and_without_read_header() {
    let sam = b"r1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
                r2\t0\tchr1\t20\t50\t4M\t*\t0\t0\tTGCA\tHHHH";

    // Path 1: read_header() called on headerless SAM buffers the first line.
    let mut reader = AsyncReader::new(&sam[..]);
    let header = reader.read_header().await.unwrap();
    assert!(header.records().is_empty());
    let mut rec = Record::new();
    assert!(reader.read_record(&mut rec).await.unwrap());
    assert_eq!(rec.name, b"r1");
    assert!(reader.read_record(&mut rec).await.unwrap());
    assert_eq!(rec.name, b"r2");
    assert!(!reader.read_record(&mut rec).await.unwrap());

    // Path 2: read_record() called directly without read_header().
    let mut reader = AsyncReader::new(&sam[..]);
    assert!(reader.read_record(&mut rec).await.unwrap());
    assert_eq!(rec.name, b"r1");
    assert!(reader.read_record(&mut rec).await.unwrap());
    assert_eq!(rec.name, b"r2");
    assert!(!reader.read_record(&mut rec).await.unwrap());

    // Path 3: read_line_ref() after read_header() on headerless SAM.
    let mut reader = AsyncReader::new(&sam[..]);
    let _ = reader.read_header().await.unwrap();
    let mut buf = Vec::new();
    let first = reader.read_line_ref(&mut buf).await.unwrap().unwrap();
    assert_eq!(first.name(), Some(&b"r1"[..]));
    let second = reader.read_line_ref(&mut buf).await.unwrap().unwrap();
    assert_eq!(second.name(), Some(&b"r2"[..]));
    assert!(reader.read_line_ref(&mut buf).await.unwrap().is_none());
}

#[tokio::test]
async fn from_path_reads_file() {
    let data = sample_sam();
    let path = std::env::temp_dir().join(format!("okazaki-sam-async-{}.sam", std::process::id()));
    tokio::fs::write(&path, &data).await.unwrap();

    let mut reader = AsyncReader::from_path(&path).await.unwrap();
    let header = reader.read_header().await.unwrap();
    assert_eq!(header.references().len(), 2);
    let mut count = 0usize;
    let mut rec = Record::new();
    while reader.read_record(&mut rec).await.unwrap() {
        count += 1;
    }
    assert_eq!(count, 3);

    let _ = tokio::fs::remove_file(&path).await;
}
