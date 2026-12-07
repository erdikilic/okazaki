//! Asynchronous VCF reader and writer checked against the blocking ones.
#![cfg(feature = "async")]

use std::io::{Cursor, Write};

use okazaki_bgzf::{CompressionLevel, Writer as BgzfWriter};
use okazaki_vcf::r#async::{
    BcfReader as AsyncBcfReader, Reader as AsyncReader, TabixIndexedReader as AsyncTabixReader,
    Writer as AsyncWriter,
};
use okazaki_vcf::{Header, Reader, Record, Region, Writer, bcf, tabix};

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

#[tokio::test(flavor = "current_thread")]
async fn async_bcf_reader_matches_sync_owned_and_zero_copy() {
    let text = std::fs::read(FIXTURE).unwrap();
    let mut vcf_reader = Reader::new(Cursor::new(text.as_slice()));
    let header = vcf_reader.read_header().unwrap();
    let vcf_records: Vec<Record> = vcf_reader.records().collect::<Result<_, _>>().unwrap();

    // Write both BGZF-compressed and uncompressed BCF.
    let mut bcf_bgzf_writer = bcf::Writer::new(Vec::new());
    bcf_bgzf_writer.write_header(&header).unwrap();
    let mut bcf_raw_writer = bcf::Writer::from_uncompressed(Vec::new());
    bcf_raw_writer.write_header(&header).unwrap();
    for rec in &vcf_records {
        bcf_bgzf_writer.write_record(rec).unwrap();
        bcf_raw_writer.write_record(rec).unwrap();
    }
    let bcf_bgzf = bcf_bgzf_writer.finish().unwrap();
    let bcf_raw = bcf_raw_writer.into_inner();

    // Sync reference output.
    let mut sync_bcf = bcf::Reader::new(Cursor::new(bcf_bgzf.as_slice()));
    let sync_header = sync_bcf.read_header().unwrap();
    let sync_lines: Vec<String> = sync_bcf
        .records()
        .map(|r| r.unwrap().as_str().to_owned())
        .collect();

    // Async BGZF via BcfReader::new -> read_record.
    let mut async_bcf = AsyncBcfReader::new(bcf_bgzf.as_slice());
    let async_header = async_bcf.read_header().await.unwrap();
    assert_eq!(async_header.to_text(), sync_header.to_text());
    let mut rec = Record::default();
    let mut async_lines = Vec::new();
    while async_bcf.read_record(&mut rec).await.unwrap() {
        async_lines.push(rec.as_str().to_owned());
    }
    assert_eq!(async_lines, sync_lines);

    // Async BGZF -> read_record_ref parity with sync read_record_ref.
    let mut sync_ref_reader = bcf::Reader::new(Cursor::new(bcf_bgzf.as_slice()));
    sync_ref_reader.read_header().unwrap();
    let mut async_ref_reader = AsyncBcfReader::new(bcf_bgzf.as_slice());
    async_ref_reader.read_header().await.unwrap();
    let mut ref_count = 0usize;
    loop {
        let s = sync_ref_reader.read_record_ref().unwrap();
        let a = async_ref_reader.read_record_ref().await.unwrap();
        match (s, a) {
            (Some(sr), Some(ar)) => {
                assert_eq!(sr.contig_id(), ar.contig_id());
                assert_eq!(sr.pos_0based(), ar.pos_0based());
                assert_eq!(sr.pos_1based(), ar.pos_1based());
                assert_eq!(sr.rlen(), ar.rlen());
                assert_eq!(sr.ref_allele(), ar.ref_allele());
                assert_eq!(sr.n_sample(), ar.n_sample());
                assert_eq!(sr.n_info(), ar.n_info());
                assert_eq!(sr.n_fmt(), ar.n_fmt());
                ref_count += 1;
            },
            (None, None) => break,
            _ => panic!("record count mismatch between sync and async BCF readers"),
        }
    }
    assert_eq!(ref_count, sync_lines.len());

    // Async from_path on both BGZF and uncompressed BCF files.
    let dir = std::env::temp_dir();
    let bgzf_path = dir.join(format!("okazaki-bcf-async-{}.bcf", std::process::id()));
    let raw_path = dir.join(format!("okazaki-bcf-async-raw-{}.bcf", std::process::id()));
    tokio::fs::write(&bgzf_path, &bcf_bgzf).await.unwrap();
    tokio::fs::write(&raw_path, &bcf_raw).await.unwrap();

    for path in [&bgzf_path, &raw_path] {
        let mut r = AsyncBcfReader::from_path(path).await.unwrap();
        let _ = r.read_header().await.unwrap();
        let mut got = Vec::new();
        let mut rec = Record::default();
        while r.read_record(&mut rec).await.unwrap() {
            got.push(rec.as_str().to_owned());
        }
        assert_eq!(got, sync_lines);
    }

    let _ = tokio::fs::remove_file(&bgzf_path).await;
    let _ = tokio::fs::remove_file(&raw_path).await;
}

#[tokio::test(flavor = "current_thread")]
async fn async_tabix_query_and_multi_region_dedup() {
    let header = Header::parse(
        b"##fileformat=VCFv4.3\n\
          ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n\
          ##contig=<ID=chr1,length=100000>\n\
          ##contig=<ID=chr2,length=100000>\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    .unwrap();

    let lines = [
        "chr1\t100\tv1\tA\tG\t.\tPASS\t.",
        // Long SV spanning 500..2500 (overlaps multiple queried regions).
        "chr1\t500\tsv1\tA\t<DEL>\t.\tPASS\tEND=2500",
        "chr1\t1000\tv2\tC\tT\t.\tPASS\t.",
        "chr1\t2000\tv3\tG\tA\t.\tPASS\t.",
        "chr1\t50000\tv4\tT\tC\t.\tPASS\t.",
        "chr2\t300\tv5\tA\tT\t.\tPASS\t.",
        "chr2\t20000\tv6\tG\tC\t.\tPASS\t.",
    ];

    let mut bgzf = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
    bgzf.write_all(header.to_text().as_bytes()).unwrap();
    for line in &lines {
        bgzf.write_all(line.as_bytes()).unwrap();
        bgzf.write_all(b"\n").unwrap();
    }
    let compressed = bgzf.finish().unwrap();
    let index = tabix::Index::build(
        okazaki_bgzf::Reader::new(Cursor::new(compressed.as_slice())),
        &tabix::Config::VCF,
    )
    .unwrap();

    // Single-region query parity with sync tabix::IndexedReader.
    let mut sync_reader =
        tabix::IndexedReader::new(Cursor::new(compressed.as_slice()), index.clone()).unwrap();
    let mut async_reader =
        AsyncTabixReader::new(Cursor::new(compressed.as_slice()), index.clone()).unwrap();
    let async_header = async_reader.read_header().await.unwrap();
    assert_eq!(async_header.to_text(), header.to_text());

    for region_str in [
        "chr1:400-1500",
        "chr1:1800-2200",
        "chr2:1-500",
        "chr3:1-100",
    ] {
        let region: Region = region_str.parse().unwrap();
        let expected: Vec<String> = sync_reader
            .query(&region)
            .unwrap()
            .map(|r| r.unwrap().ids().next().unwrap().to_owned())
            .collect();

        let mut query = async_reader.query(&region).unwrap();
        let mut got = Vec::new();
        let mut rec = Record::default();
        while query.read_record(&mut rec).await.unwrap() {
            got.push(rec.ids().next().unwrap().to_owned());
        }
        assert_eq!(got, expected, "region {region_str}");
    }

    // Multi-region union query: out-of-order, overlapping regions, and spanning SV (zero
    // duplicates).
    let regions: Vec<Region> = [
        "chr2:100-400",
        "chr1:1900-2100",
        "chr1:600-1100",
        "chr1:900-1200",
        "chrX:1-50",
    ]
    .into_iter()
    .map(|s| s.parse().unwrap())
    .collect();

    let expected_multi: Vec<String> = sync_reader
        .query_regions(&regions)
        .unwrap()
        .map(|r| r.unwrap().ids().next().unwrap().to_owned())
        .collect();
    assert_eq!(expected_multi, ["sv1", "v2", "v3", "v5"]);

    let mut multi = async_reader.query_regions(&regions).unwrap();
    let mut got_multi = Vec::new();
    while let Some(res) = multi.next().await {
        got_multi.push(res.unwrap().ids().next().unwrap().to_owned());
    }
    assert_eq!(got_multi, expected_multi);

    // Also verify from_path on disk with <path>.tbi.
    let dir = std::env::temp_dir();
    let vcf_path = dir.join(format!("okazaki-tbi-async-{}.vcf.gz", std::process::id()));
    let mut tbi_os = vcf_path.clone().into_os_string();
    tbi_os.push(".tbi");
    let tbi_path = std::path::PathBuf::from(tbi_os);

    tokio::fs::write(&vcf_path, &compressed).await.unwrap();
    index.write_to_path(&tbi_path).unwrap();

    let mut file_reader = AsyncTabixReader::from_path(&vcf_path).await.unwrap();
    let _ = file_reader.read_header().await.unwrap();
    let mut multi_file = file_reader.query_regions(&regions).unwrap();
    let mut rec = Record::default();
    let mut got_file = Vec::new();
    while multi_file.read_record(&mut rec).await.unwrap() {
        got_file.push(rec.ids().next().unwrap().to_owned());
    }
    assert_eq!(got_file, expected_multi);

    let _ = tokio::fs::remove_file(&vcf_path).await;
    let _ = tokio::fs::remove_file(&tbi_path).await;
}

#[tokio::test(flavor = "current_thread")]
async fn async_bcf_read_record_ref_rejects_sample_count_mismatch() {
    use okazaki_vcf::bcf::Writer as BcfWriter;

    let header = Header::parse(
        b"##fileformat=VCFv4.3\n\
          ##contig=<ID=chr1,length=1000>\n\
          ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n",
    )
    .unwrap();
    let rec = Record::parse("chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1").unwrap();

    let mut writer = BcfWriter::from_uncompressed(Vec::new());
    writer.write_header(&header).unwrap();
    writer.write_record(&rec).unwrap();
    let mut raw = writer.into_inner();

    // Locate the record's `n_fmt_sample` field (shared offset 20 after the header and 8-byte
    // [l_shared, l_indiv] prefix) and alter n_sample from 2 to 1 while keeping n_fmt = 1.
    let l_text = u32::from_le_bytes(raw[5..9].try_into().unwrap()) as usize;
    let rec_start = 9 + l_text;
    let l_shared = u32::from_le_bytes(raw[rec_start..rec_start + 4].try_into().unwrap()) as usize;
    let shared_start = rec_start + 8;
    let n_fmt_sample = u32::from_le_bytes(
        raw[shared_start + 20..shared_start + 24]
            .try_into()
            .unwrap(),
    );
    assert_eq!(n_fmt_sample >> 24, 1);
    assert_eq!(n_fmt_sample & 0x00ff_ffff, 2);
    // Keep n_fmt = 1, set n_sample = 1, and trim indiv length to match 1 sample so binary
    // parsing succeeds and the header sample-count check triggers.
    let patched_n_fmt_sample = (1u32 << 24) | 1u32;
    raw[shared_start + 20..shared_start + 24].copy_from_slice(&patched_n_fmt_sample.to_le_bytes());
    let indiv_start = shared_start + l_shared;
    // Key (2 bytes) + descriptor (1 byte) + 1 sample * 2 bytes = 5 bytes.
    let new_l_indiv = 5u32;
    raw[rec_start + 4..rec_start + 8].copy_from_slice(&new_l_indiv.to_le_bytes());
    raw.truncate(indiv_start + new_l_indiv as usize);

    let mut async_reader = AsyncBcfReader::from_decompressed(Cursor::new(raw));
    let _ = async_reader.read_header().await.unwrap();
    let err = async_reader.read_record_ref().await.unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    assert!(err.to_string().contains("samples"), "{err}");
}

/// The async tabix reader finds each record of `extents.vcf` (written by bgzip and tabix 1.24)
/// up to the last position at which tabix 1.24 returns it, and not past it.
#[tokio::test(flavor = "current_thread")]
async fn async_tabix_queries_use_htslib_record_extents() {
    const ENDS: [u64; 24] = [
        30999, 1499, 17, 599, 1299, 402, 100, 299, 100, 899, 149, 100, 399, 399, 100, 103, 349,
        109, 100, 139, 109, 189, 180, 149,
    ];
    let data: &[u8] = include_bytes!("data/extents.vcf.gz");
    let index = tabix::Index::read(&include_bytes!("data/extents.vcf.gz.tbi")[..]).unwrap();
    let mut reader = AsyncTabixReader::new(Cursor::new(data), index).unwrap();
    reader.read_header().await.unwrap();
    let region =
        |i: usize, pos: u64| -> Region { format!("c{}:{pos}-{pos}", i + 1).parse().unwrap() };
    let mut rec = Record::default();
    let mut all = Vec::new();
    for (i, &end) in ENDS.iter().enumerate() {
        for (pos, hit) in [(end, true), (end + 1, false)] {
            let mut query = reader.query(&region(i, pos)).unwrap();
            assert_eq!(
                query.read_record(&mut rec).await.unwrap(),
                hit,
                "c{}:{pos}",
                i + 1
            );
        }
        all.push(region(i, end));
    }
    let mut multi = reader.query_regions(&all).unwrap();
    let mut n = 0;
    while multi.read_record(&mut rec).await.unwrap() {
        n += 1;
    }
    assert_eq!(n, ENDS.len());
    let past: Vec<Region> = ENDS
        .iter()
        .enumerate()
        .map(|(i, &e)| region(i, e + 1))
        .collect();
    let mut multi = reader.query_regions(&past).unwrap();
    assert!(!multi.read_record(&mut rec).await.unwrap());
}
