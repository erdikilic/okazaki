//! Tests of the asynchronous BAM reader against the blocking reader.
#![cfg(feature = "async")]

use std::io::{self, Cursor, Read};

use okazaki_bam::r#async::Reader as AsyncReader;
use okazaki_bam::{Reader, Record, RecordBuilder, Writer};
use okazaki_bgzf::{CompressionLevel, Reader as BgzfReader};
use okazaki_sam::{CigarKind, CigarOp, Flags, Header};

fn header() -> Header {
    let mut text = b"@HD\tVN:1.6\tSO:coordinate\n".to_vec();
    for i in 0..200 {
        text.extend_from_slice(format!("@CO\tcomment line {i}\n").as_bytes());
    }
    let mut header = Header::parse_sam_text(&text).unwrap();
    for i in 0..50 {
        header
            .add_reference(format!("contig_{i}"), 1_000_000 + i)
            .unwrap();
    }
    header
}

fn records(n: u32) -> Vec<Record> {
    (0..n)
        .map(|i| {
            let len = 50 + (i as usize * 37) % 400;
            let seq: Vec<u8> = (0..len).map(|j| b"ACGT"[(j + i as usize) % 4]).collect();
            let qual: Vec<u8> = (0..len).map(|j| (j % 41) as u8).collect();
            RecordBuilder::new()
                .set_name(format!("read_{i}"))
                .set_flags(Flags::empty())
                .set_reference_id(Some((i % 50) as usize))
                .set_alignment_start(Some(i * 10 + 1))
                .set_mapping_quality(Some(60))
                .set_cigar(vec![CigarOp::new(CigarKind::Match, len as u32)])
                .set_sequence(seq)
                .set_quality_scores(qual)
                .build()
                .unwrap()
        })
        .collect()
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

fn decompress(bam: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    BgzfReader::new(Cursor::new(bam))
        .read_to_end(&mut out)
        .unwrap();
    out
}

async fn read_async(bam: &[u8]) -> io::Result<(Header, Vec<Vec<u8>>)> {
    let mut reader = AsyncReader::new(bam);
    let header = reader.read_header().await?;
    let mut rec = Record::default();
    let mut out = Vec::new();
    while reader.read_record(&mut rec).await? {
        out.push(rec.as_bytes().to_vec());
    }
    Ok((header, out))
}

#[tokio::test(flavor = "current_thread")]
async fn matches_blocking_reader() {
    let header = header();
    let recs = records(2_000);
    let bam = make_bam(&header, &recs);

    let mut sync_reader = Reader::new(Cursor::new(&bam[..]));
    let sync_header = sync_reader.read_header().unwrap();
    let mut expected = Vec::new();
    let mut rec = Record::default();
    while sync_reader.read_record(&mut rec).unwrap() {
        expected.push(rec.as_bytes().to_vec());
    }

    let (async_header, got) = read_async(&bam).await.unwrap();
    assert_eq!(async_header, sync_header);
    assert_eq!(got, expected);
    assert_eq!(got.len(), recs.len());
}

#[tokio::test(flavor = "current_thread")]
async fn reads_decompressed_stream() {
    let header = header();
    let recs = records(10);
    let raw = decompress(&make_bam(&header, &recs));

    let mut reader = AsyncReader::from_decompressed(raw.as_slice());
    assert_eq!(reader.read_header().await.unwrap().references().len(), 50);
    let mut rec = Record::default();
    let mut n = 0;
    while reader.read_record(&mut rec).await.unwrap() {
        assert_eq!(rec.as_bytes(), recs[n].as_bytes());
        n += 1;
    }
    assert_eq!(n, recs.len());
}

#[tokio::test(flavor = "current_thread")]
async fn rejects_bad_magic_and_truncation() {
    let mut reader = AsyncReader::from_decompressed(&b"BAM\x02\0\0\0\0\0\0\0\0"[..]);
    let err = reader.read_header().await.unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let header = header();
    let recs = records(3);
    let raw = decompress(&make_bam(&header, &recs));

    // Truncated inside the reference dictionary.
    let mut reader = AsyncReader::from_decompressed(&raw[..raw.len() / 4]);
    let err = reader.read_header().await.unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

    // Truncated inside the last record and inside a block_size field.
    for cut in [1, recs[2].as_bytes().len() + 2] {
        let data = &raw[..raw.len() - cut];
        let mut reader = AsyncReader::from_decompressed(data);
        reader.read_header().await.unwrap();
        let mut rec = Record::default();
        let err = loop {
            match reader.read_record(&mut rec).await {
                Ok(false) => panic!("truncated stream read to the end"),
                Ok(true) => {},
                Err(e) => break e,
            }
        };
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
        assert_eq!(rec.as_bytes(), Record::default().as_bytes());
    }
}

#[tokio::test(flavor = "current_thread")]
async fn rejects_invalid_record() {
    let header = header();
    let mut raw = decompress(&make_bam(&header, &records(1)));
    // The single record follows the header; shrink its l_read_name below the name length so
    // the record fails validation.
    let mut header_bytes = Vec::new();
    okazaki_bam::write_header(&mut header_bytes, &header).unwrap();
    let rec_start = header_bytes.len() + 4;
    raw[rec_start + 8] = 0;
    let mut reader = AsyncReader::from_decompressed(raw.as_slice());
    reader.read_header().await.unwrap();
    let err = reader
        .read_record(&mut Record::default())
        .await
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

#[tokio::test(flavor = "current_thread")]
async fn async_reader_reports_and_enforces_missing_eof_block() {
    let header = header();
    let full = make_bam(&header, &records(3));
    let truncated = full[..full.len() - okazaki_bgzf::EOF_BLOCK.len()].to_vec();

    let mut lenient = AsyncReader::new(truncated.as_slice());
    let status = lenient.eof_block_status();
    lenient.read_header().await.unwrap();
    let mut rec = Record::default();
    let mut count = 0;
    while lenient.read_record(&mut rec).await.unwrap() {
        count += 1;
    }
    assert_eq!(count, 3);
    assert!(lenient.eof_block_missing());
    assert!(status.eof_block_missing());

    let mut strict = AsyncReader::new(truncated.as_slice());
    strict.set_require_eof_block(true);
    strict.read_header().await.unwrap();
    let mut rec = Record::default();
    let err = loop {
        match strict.read_record(&mut rec).await {
            Ok(true) => {},
            Ok(false) => panic!("expected UnexpectedEof"),
            Err(e) => break e,
        }
    };
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
}
