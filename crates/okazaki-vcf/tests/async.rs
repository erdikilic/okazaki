//! Asynchronous VCF reader and writer checked against the blocking ones.
#![cfg(feature = "async")]

use std::io::{Cursor, Write};

use okazaki_bgzf::{CompressionLevel, Writer as BgzfWriter};
use okazaki_vcf::r#async::{Reader as AsyncReader, Writer as AsyncWriter};
use okazaki_vcf::{Reader, Record, Writer};

const FIXTURE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/sample.vcf");

fn blocking_lines(text: &[u8]) -> (String, Vec<String>) {
    let mut reader = Reader::new(Cursor::new(text));
    let header = reader.read_header().unwrap();
    let mut rec = Record::default();
    let mut lines = Vec::new();
    while reader.read_record(&mut rec).unwrap() {
        lines.push(rec.as_str().to_owned());
    }
    (header.to_text(), lines)
}

#[tokio::test(flavor = "current_thread")]
async fn reader_and_writer_match_blocking_for_plain_bgzf_and_gzip() {
    let text = std::fs::read(FIXTURE).unwrap();
    let (header_text, lines) = blocking_lines(&text);

    let mut bgzf = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
    bgzf.write_all(&text).unwrap();
    let bgzf = bgzf.finish().unwrap();
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    gz.write_all(&text).unwrap();
    let gz = gz.finish().unwrap();

    for input in [text.clone(), bgzf, gz] {
        let mut reader = AsyncReader::from_compressed(Cursor::new(input))
            .await
            .unwrap();
        let header = reader.read_header().await.unwrap();
        assert_eq!(header.to_text(), header_text);
        let mut rec = Record::default();
        let mut got = Vec::new();
        while reader.read_record(&mut rec).await.unwrap() {
            got.push(rec.as_str().to_owned());
        }
        assert_eq!(got, lines);

        let mut blocking = Writer::new(Vec::new());
        let mut writer = AsyncWriter::new(Vec::new());
        blocking.write_header(&header).unwrap();
        writer.write_header(&header).await.unwrap();
        let mut reader = Reader::new(Cursor::new(&text));
        reader.read_header().unwrap();
        while reader.read_record(&mut rec).unwrap() {
            blocking.write_record(&rec).unwrap();
            writer.write_record(&rec).await.unwrap();
        }
        assert_eq!(writer.finish().await.unwrap(), blocking.into_inner());
    }
}

#[tokio::test(flavor = "current_thread")]
async fn async_reader_detects_bgzf_with_leading_extra_subfields() {
    let text = b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t5\t.\tA\tG\t.\tPASS\t.\n";
    let mut bgzf = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
    bgzf.write_all(text).unwrap();
    let mut block = bgzf.finish().unwrap();

    // Insert a 12-byte custom gzip extra subfield ('X','X', len=8, 8 zero bytes) before the BC
    // subfield so the BC subfield sits past byte 18, and update XLEN and BSIZE accordingly.
    let extra = [b'X', b'X', 8, 0, 0, 0, 0, 0, 0, 0, 0, 0];
    let old_xlen = u16::from_le_bytes([block[10], block[11]]);
    let new_xlen = old_xlen + extra.len() as u16;
    block[10..12].copy_from_slice(&new_xlen.to_le_bytes());
    let old_bsize = u16::from_le_bytes([block[16], block[17]]);
    let new_bsize = old_bsize + extra.len() as u16;
    block[16..18].copy_from_slice(&new_bsize.to_le_bytes());
    block.splice(12..12, extra);
    assert!(okazaki_bgzf::is_bgzf(&block));

    let mut reader = AsyncReader::from_compressed(Cursor::new(block))
        .await
        .unwrap();
    let header = reader.read_header().await.unwrap();
    assert_eq!(header.file_format(), "VCFv4.3");
    let mut rec = Record::default();
    assert!(reader.read_record(&mut rec).await.unwrap());
    assert_eq!(rec.position().unwrap(), 5);
}
