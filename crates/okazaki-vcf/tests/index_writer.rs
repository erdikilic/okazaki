//! Index building: tabix and CSI indexes built by this crate give the same region query results
//! as a linear scan.

mod common;

use std::io::{self, BufRead, Seek, Write};
use std::path::{Path, PathBuf};

use common::*;
use okazaki_vcf::tabix::{Config, Index, IndexedReader};
use okazaki_vcf::{Record, Region, bcf};

fn bgzf(data: &[u8]) -> Vec<u8> {
    let mut writer = okazaki_bgzf::Writer::new(Vec::new());
    writer.write_all(data).unwrap();
    writer.finish().unwrap()
}

fn tbi_path(path: &Path) -> PathBuf {
    let mut tbi = path.to_path_buf().into_os_string();
    tbi.push(".tbi");
    PathBuf::from(tbi)
}

/// Generated VCF records with some long variants: INFO `END` spans up to 300 kbp and long REF
/// alleles, so records overlap several linear index windows and land in upper bins.
fn vcf_with_spans(seed: u64, n: usize) -> Vec<u8> {
    let mut rng = Rng(seed ^ 0x5eed);
    let text = String::from_utf8(generated_vcf(seed, n)).unwrap();
    let mut out = String::new();
    for line in text.lines() {
        if line.starts_with("##fileformat") {
            out.push_str(line);
            out.push_str("\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n");
            continue;
        }
        if line.starts_with('#') || !rng.chance(8) {
            out.push_str(line);
            out.push('\n');
            continue;
        }
        let mut cols: Vec<String> = line.split('\t').map(str::to_owned).collect();
        let pos: u64 = cols[1].parse().unwrap();
        let max_span = if rng.chance(20) { 300_000 } else { 40_000 };
        let span = 1 + rng.below(max_span);
        if rng.chance(50) {
            let end = format!("END={}", pos + span);
            cols[7] = if cols[7] == "." {
                end
            } else {
                format!("{};{end}", cols[7])
            };
        } else {
            cols[3] = "A".repeat(span.min(5_000) as usize);
        }
        out.push_str(&cols.join("\t"));
        out.push('\n');
    }
    out.into_bytes()
}

/// The region `chrom:start-end` (1-based, inclusive).
fn reg(chrom: &str, start: u64, end: u64) -> Region {
    Region::new(chrom, start..=end).unwrap()
}

/// Queries a region with the tabix-indexed reader of this crate; returns the positions found.
fn query_ours<R: io::Read + Seek>(
    reader: &mut IndexedReader<R>,
    chrom: &str,
    start: u64,
    end: u64,
) -> Vec<u64> {
    reader
        .query(&reg(chrom, start, end))
        .unwrap()
        .map(|r| r.unwrap().position().unwrap())
        .collect()
}

#[test]
fn built_tabix_index_answers_queries() {
    let dir = TempDir::new("tbi-build");
    let vcf = vcf_with_spans(5, 8_000);
    let path = dir.path("spans.vcf.gz");
    std::fs::write(&path, bgzf(&vcf)).unwrap();

    let ours = Index::build_from_path(&path, &Config::VCF).unwrap();
    assert_eq!(ours.names, ["chr1", "chr2"]);
    assert_eq!(ours.config(), Config::VCF);
    let tbi = tbi_path(&path);
    ours.write_to_path(&tbi).unwrap();
    assert_eq!(Index::read_from_path(&tbi).unwrap(), ours);

    let (_, records) = okazaki_records(&vcf);
    let mut with_ours = IndexedReader::from_path(&path).unwrap();

    let mut rng = Rng(11);
    let mut total = 0;
    for i in 0..250 {
        let chrom = if i % 2 == 0 { "chr1" } else { "chr2" };
        let start = 1 + rng.below(6_500_000);
        let end = start
            + match i % 5 {
                0 => rng.below(2_000_000),
                1 => 0,
                _ => rng.below(20_000),
            };
        let expected: Vec<u64> = records
            .iter()
            .filter(|r| r.chromosome() == chrom && overlaps(r, start, end))
            .map(|r| r.position().unwrap())
            .collect();
        total += expected.len();
        let region = format!("{chrom}:{start}-{end}");
        assert_eq!(
            query_ours(&mut with_ours, chrom, start, end),
            expected,
            "{region}"
        );
    }
    assert!(total > 1_000, "queries found only {total} records");
}

#[test]
fn builds_tabix_indexes_of_bed_files() {
    let mut rng = Rng(3);
    let mut bed = String::from("#chrom\tstart\tend\n");
    let mut intervals = Vec::new();
    for chrom in ["a", "b", "c"] {
        let mut pos = 0;
        for _ in 0..3_000 {
            pos += rng.below(800);
            let max_len = if rng.chance(5) { 100_000 } else { 500 };
            let end = pos + rng.below(max_len);
            bed.push_str(&format!("{chrom}\t{pos}\t{end}\tname\n"));
            intervals.push((chrom, pos, end.max(pos + 1)));
        }
    }
    let data = bgzf(bed.as_bytes());
    let index = Index::build(okazaki_bgzf::Reader::new(data.as_slice()), &Config::BED).unwrap();
    assert_eq!(index.config(), Config::BED);
    assert_eq!(index.names, ["a", "b", "c"]);

    let mut tbi = Vec::new();
    index.write(&mut tbi).unwrap();
    assert_eq!(Index::read(tbi.as_slice()).unwrap(), index);

    // Region queries: read the chunks of the index and keep the overlapping lines.
    let mut reader = okazaki_bgzf::Reader::new(io::Cursor::new(&data));
    for i in 0..200 {
        let (id, chrom) = [(0, "a"), (1, "b"), (2, "c")][i % 3];
        let start = rng.below(1_300_000);
        let end = start + 1 + rng.below(30_000);
        let mut got = Vec::new();
        for chunk in index.query_chunks(id, start, end) {
            reader.seek_to_virtual_position(chunk.start).unwrap();
            let mut line = String::new();
            while reader.virtual_position() < chunk.end {
                line.clear();
                if reader.read_line(&mut line).unwrap() == 0 {
                    break;
                }
                let f: Vec<&str> = line.trim_end().split('\t').collect();
                let (b, e): (u64, u64) = (f[1].parse().unwrap(), f[2].parse().unwrap());
                if f[0] == chrom && b < end && e.max(b + 1) > start {
                    got.push((b, e.max(b + 1)));
                }
            }
        }
        let expected: Vec<(u64, u64)> = intervals
            .iter()
            .filter(|&&(c, b, e)| c == chrom && b < end && e > start)
            .map(|&(_, b, e)| (b, e))
            .collect();
        assert_eq!(got, expected, "{chrom}:{start}-{end}");
    }
}

#[test]
fn rejects_unsorted_and_out_of_range_input() {
    let header = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let build = |body: &str| {
        let data = bgzf(format!("{header}{body}").as_bytes());
        Index::build(okazaki_bgzf::Reader::new(data.as_slice()), &Config::VCF)
    };
    let line = |chrom: &str, pos: u64| format!("{chrom}\t{pos}\t.\tA\tC\t.\t.\t.\n");

    let err = build(&(line("c1", 20) + &line("c1", 10))).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    let msg = err.to_string();
    assert!(
        msg.contains("unsorted") && msg.contains("line 4") && msg.contains("c1:10"),
        "{msg}"
    );

    let err = build(&(line("c1", 5) + &line("c2", 1) + &line("c1", 9))).unwrap_err();
    assert!(err.to_string().contains("contiguous"), "{err}");

    let err = build(&line("c1", (1 << 29) + 1)).unwrap_err();
    assert!(err.to_string().contains("CSI"), "{err}");
    build(&line("c1", 1 << 29)).unwrap();

    let err = build("c1\tx\t.\tA\tC\t.\t.\t.\n").unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    let err = build("c1\n").unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let sam = Config {
        format: 1,
        ..Config::VCF
    };
    let data = bgzf(b"");
    let err = Index::build(okazaki_bgzf::Reader::new(data.as_slice()), &sam).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::Unsupported);

    // Empty input and headers only give an index without sequences.
    let index = build("").unwrap();
    assert!(index.names.is_empty() && index.references.is_empty());
    assert_eq!(index.unplaced_unmapped_count, Some(0));
}

/// A query treats an INFO `END` that is not a position at or after POS as the index does: the
/// record ends at POS + len(REF) - 1, and the records after it are returned.
#[test]
fn query_falls_back_to_ref_length_for_unusable_end() {
    let body = concat!(
        "##fileformat=VCFv4.3\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        "c1\t100\t.\tAC\t<DEL>\t.\t.\tEND=-5\n",
        "c1\t110\t.\tA\t<DEL>\t.\t.\tEND=x\n",
        "c1\t120\t.\tA\t<DEL>\t.\t.\tEND=50\n",
        "c1\t130\t.\tA\tC\t.\t.\t.\n",
    );
    let data = bgzf(body.as_bytes());
    let index = Index::build(okazaki_bgzf::Reader::new(data.as_slice()), &Config::VCF).unwrap();
    let mut reader = IndexedReader::new(io::Cursor::new(data), index).unwrap();
    assert_eq!(
        query_ours(&mut reader, "c1", 1, 1_000),
        [100, 110, 120, 130]
    );
    assert_eq!(query_ours(&mut reader, "c1", 101, 101), [100]);
    assert_eq!(query_ours(&mut reader, "c1", 102, 125), [110, 120]);
}

/// Coordinates at the limits of the integer types are rejected as invalid lines, not computed
/// with overflowing arithmetic.
#[test]
fn extreme_coordinates_are_invalid() {
    let vcf = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    for line in [
        "c\t-9223372036854775808\t.\tA\tC\t.\t.\t.\n",
        "c\t9223372036854775807\t.\tACGT\tC\t.\t.\t.\n",
    ] {
        let data = bgzf(format!("{vcf}{line}").as_bytes());
        let err =
            Index::build(okazaki_bgzf::Reader::new(data.as_slice()), &Config::VCF).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{line}");
    }
    let data = bgzf(b"c\t9223372036854775807\t9223372036854775807\n");
    let err = Index::build(okazaki_bgzf::Reader::new(data.as_slice()), &Config::BED).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

#[test]
fn linear_index_points_at_the_first_overlapping_record() {
    let body = concat!(
        "##fileformat=VCFv4.3\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        "c1\t40000\t.\tA\t<DEL>\t.\t.\tEND=70000\n",
        "c1\t60000\t.\tA\tC\t.\t.\t.\n",
    );
    let data = bgzf(body.as_bytes());
    let index = Index::build(okazaki_bgzf::Reader::new(data.as_slice()), &Config::VCF).unwrap();
    let reference = &index.references[0];
    // Windows 2 to 4 hold the first record; windows 0 and 1 precede it.
    let first = reference.intervals[2];
    assert_eq!(reference.intervals.len(), 5);
    assert!(reference.intervals.iter().all(|&v| v == first));
    let meta = reference.bins.iter().find(|b| b.bin == 37_450).unwrap();
    assert_eq!(u64::from(meta.chunks[1].start), 2);
}

/// Writes VCF text as BGZF-compressed BCF with this crate.
fn to_bcf(vcf: &[u8]) -> Vec<u8> {
    let (header, records) = okazaki_records(vcf);
    let mut writer = bcf::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_record(record).unwrap();
    }
    writer.finish().unwrap()
}

/// Random regions on `chr1` and `chr2`, some wide and some single positions.
fn random_regions(seed: u64, n: usize, max_start: u64) -> Vec<(&'static str, u64, u64)> {
    let mut rng = Rng(seed);
    (0..n)
        .map(|i| {
            let chrom = if i % 2 == 0 { "chr1" } else { "chr2" };
            let start = 1 + rng.below(max_start);
            let len = match i % 5 {
                0 => rng.below(2_000_000),
                1 => 0,
                _ => rng.below(20_000),
            };
            (chrom, start, start + len)
        })
        .collect()
}

fn expected_positions(records: &[Record], chrom: &str, start: u64, end: u64) -> Vec<u64> {
    records
        .iter()
        .filter(|r| r.chromosome() == chrom && overlaps(r, start, end))
        .map(|r| r.position().unwrap())
        .collect()
}

#[test]
fn built_csi_for_bcf_answers_queries() {
    let dir = TempDir::new("csi-bcf");
    let vcf = vcf_with_spans(6, 8_000);
    let path = dir.path("spans.bcf");
    let data = to_bcf(&vcf);
    std::fs::write(&path, &data).unwrap();

    let ours = okazaki_vcf::csi::build_from_path(&path).unwrap();
    assert_eq!((ours.min_shift, ours.depth), (14, 5));
    assert!(ours.aux.is_empty() && okazaki_vcf::csi::layout(&ours).unwrap().is_none());
    assert_eq!(ours.references.len(), 2);
    let csi = dir.path("spans.bcf.csi");
    ours.write_to_path(&csi).unwrap();
    assert_eq!(okazaki_vcf::csi::Index::read_from_path(&csi).unwrap(), ours);

    let mut ours_with_ours = bcf::IndexedReader::from_path(&path).unwrap();
    assert_eq!(
        ours_with_ours
            .query(&reg("chr1", 1, 10))
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        ours_with_ours.read_header().unwrap().samples(),
        ["s1", "s2", "s3"]
    );

    let (_, records) = okazaki_records(&vcf);
    let (_, decoded) = bcf_records(&data);
    let mut total = 0;
    for (chrom, start, end) in random_regions(12, 250, 6_500_000) {
        let expected = expected_positions(&records, chrom, start, end);
        total += expected.len();
        let got: Vec<Record> = ours_with_ours
            .query(&reg(chrom, start, end))
            .unwrap()
            .collect::<io::Result<_>>()
            .unwrap();
        let expected_records: Vec<&Record> = decoded
            .iter()
            .filter(|r| r.chromosome() == chrom && overlaps(r, start, end))
            .collect();
        assert_eq!(
            got.iter().collect::<Vec<_>>(),
            expected_records,
            "{chrom}:{start}-{end}"
        );
    }
    assert!(total > 1_000, "queries found only {total} records");
    assert_eq!(
        ours_with_ours
            .query(&reg("chrUn", 1, 1_000))
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert!("chr1:10-9".parse::<Region>().is_err());
    let all: usize = ["chr1", "chr2"]
        .iter()
        .map(|c| ours_with_ours.query(&reg(c, 1, 1 << 31)).unwrap().count())
        .sum();
    assert_eq!(all, records.len());
}

#[test]
fn built_csi_for_vcf_answers_queries() {
    let dir = TempDir::new("csi-vcf");
    let vcf = vcf_with_spans(7, 6_000);
    let path = dir.path("spans.vcf.gz");
    std::fs::write(&path, bgzf(&vcf)).unwrap();

    let ours = okazaki_vcf::csi::build_from_path(&path).unwrap();
    let (config, names) = okazaki_vcf::csi::layout(&ours).unwrap().unwrap();
    assert_eq!(config, Config::VCF);
    assert_eq!(names, ["chr1", "chr2"]);
    let csi = dir.path("spans.vcf.gz.csi");
    ours.write_to_path(&csi).unwrap();
    assert_eq!(okazaki_vcf::csi::Index::read_from_path(&csi).unwrap(), ours);

    // Read the lines of the chunks of each query and keep the overlapping records.
    let (_, records) = okazaki_records(&vcf);
    let mut reader = okazaki_bgzf::Reader::new(io::Cursor::new(std::fs::read(&path).unwrap()));
    for (chrom, start, end) in random_regions(13, 220, 5_000_000) {
        let id = names.iter().position(|n| n == chrom).unwrap();
        let mut got = Vec::new();
        for chunk in ours.query_chunks(id, start - 1, end) {
            reader.seek_to_virtual_position(chunk.start).unwrap();
            let mut line = String::new();
            while reader.virtual_position() < chunk.end {
                line.clear();
                if reader.read_line(&mut line).unwrap() == 0 {
                    break;
                }
                let record = Record::parse(line.trim_end()).unwrap();
                if record.chromosome() == chrom && overlaps(&record, start, end) {
                    got.push(record.position().unwrap());
                }
            }
        }
        assert_eq!(
            got,
            expected_positions(&records, chrom, start, end),
            "{chrom}:{start}-{end}"
        );
    }

    let bcf_data = to_bcf(&vcf);
    let err = bcf::IndexedReader::new(io::Cursor::new(bcf_data), ours).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::Unsupported);
}

#[test]
fn csi_grows_deeper_for_long_contigs() {
    let mut vcf = String::from(concat!(
        "##fileformat=VCFv4.3\n",
        "##contig=<ID=chr1>\n",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    ));
    let positions: Vec<u64> = (0..200).map(|i| 1 + i * 9_000_000).collect();
    for &pos in &positions {
        vcf.push_str(&format!("chr1\t{pos}\t.\tA\tC\t.\t.\t.\n"));
    }
    vcf.push_str("chr1\t2147000000\t.\tA\t<DEL>\t.\t.\tEND=2147483000\n");
    let dir = TempDir::new("csi-deep");
    let path = dir.path("deep.bcf");
    std::fs::write(&path, to_bcf(vcf.as_bytes())).unwrap();
    let ours = okazaki_vcf::csi::build_from_path(&path).unwrap();
    assert_eq!(ours.depth, 6);
    let csi = dir.path("deep.bcf.csi");
    ours.write_to_path(&csi).unwrap();

    assert_eq!(okazaki_vcf::csi::Index::read_from_path(&csi).unwrap(), ours);
    let mut ours_reader = bcf::IndexedReader::from_path(&path).unwrap();
    ours_reader.read_header().unwrap();
    for (start, end) in [
        (1_000_000_000, 1_100_000_000),
        (2_147_400_000, 2_147_400_001),
        (1, 1),
    ] {
        let expected: Vec<u64> = positions
            .iter()
            .copied()
            .filter(|&p| p >= start && p <= end)
            .chain((start <= 2_147_483_000 && end >= 2_147_000_000).then_some(2_147_000_000))
            .collect();
        let got: Vec<u64> = ours_reader
            .query(&reg("chr1", start, end))
            .unwrap()
            .map(|r| r.unwrap().position().unwrap())
            .collect();
        assert_eq!(got, expected, "chr1:{start}-{end}");
    }
}

#[test]
fn csi_rejects_unsorted_bcf() {
    let vcf = concat!(
        "##fileformat=VCFv4.3\n",
        "##contig=<ID=a>\n",
        "##contig=<ID=b>\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        "a\t10\t.\tA\tC\t.\t.\t.\n",
        "b\t5\t.\tA\tC\t.\t.\t.\n",
        "b\t4\t.\tA\tC\t.\t.\t.\n",
    );
    let data = to_bcf(vcf.as_bytes());
    let err =
        okazaki_vcf::csi::build_from_bcf(okazaki_bgzf::Reader::new(data.as_slice())).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert!(
        err.to_string().contains("BCF record 3 at b:4 follows b:5"),
        "{err}"
    );

    let mut raw = Vec::new();
    io::Read::read_to_end(&mut okazaki_bgzf::Reader::new(data.as_slice()), &mut raw).unwrap();
    for cut in [raw.len() - 1, raw.len() - 30] {
        let data = bgzf(&raw[..cut]);
        let res = okazaki_vcf::csi::build_from_bcf(okazaki_bgzf::Reader::new(data.as_slice()));
        assert_eq!(
            res.unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof,
            "cut at {cut}"
        );
    }
}

#[test]
fn csi_built_while_writing_bcf_matches_the_csi_of_the_file() {
    let vcf = vcf_with_spans(9, 6_000);
    let (header, records) = okazaki_records(&vcf);
    let indexed = bcf::WriterBuilder::new().set_index(true);
    let mut writer = indexed.clone().build_from_writer(Vec::new()).unwrap();
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_record(record).unwrap();
    }
    let (data, index) = writer.finish_with_index().unwrap();
    let built =
        okazaki_vcf::csi::build_from_bcf(okazaki_bgzf::Reader::new(data.as_slice())).unwrap();
    assert_eq!(index, built);

    // Out-of-order records are written but leave the index unusable.
    let mut writer = indexed.clone().build_from_writer(Vec::new()).unwrap();
    writer.write_header(&header).unwrap();
    writer.write_record(&records[1]).unwrap();
    let err = writer.write_record(&records[0]).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert_eq!(
        writer.finish_with_index().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
    assert_eq!(
        bcf::WriterBuilder::new()
            .build_from_writer(Vec::new())
            .unwrap()
            .finish_with_index()
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );

    // The index needs BGZF output compressed on the calling thread.
    for builder in [
        indexed
            .clone()
            .set_worker_count(std::num::NonZeroUsize::new(2).unwrap()),
        indexed.set_compression(okazaki_vcf::Compression::Plain),
    ] {
        assert_eq!(
            builder.build_from_writer(Vec::new()).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
    }
}

#[test]
fn bcf_writer_flush_keeps_csi_index_synchronized() {
    let vcf = concat!(
        "##fileformat=VCFv4.3\n",
        "##contig=<ID=chr1>\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        "chr1\t10\t.\tA\tC\t.\t.\t.\n",
        "chr1\t20\t.\tA\tG\t.\t.\t.\n",
        "chr1\t30000\t.\tC\tT\t.\t.\t.\n",
    );
    let (header, records) = okazaki_records(vcf.as_bytes());
    let mut writer = bcf::WriterBuilder::new()
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    writer.write_record(&records[0]).unwrap();
    writer.flush().unwrap();
    writer.write_record(&records[1]).unwrap();
    writer.flush().unwrap();
    writer.write_record(&records[2]).unwrap();
    let (data, index) = writer.finish_with_index().unwrap();
    let built =
        okazaki_vcf::csi::build_from_bcf(okazaki_bgzf::Reader::new(data.as_slice())).unwrap();
    assert_eq!(index, built);
}

#[test]
fn telomere_pos_zero_with_end_indexes_and_queries_consistently() {
    let vcf = concat!(
        "##fileformat=VCFv4.3\n",
        "##contig=<ID=chr1>\n",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        "chr1\t0\t.\tN\t<DEL>\t.\t.\tEND=10\n",
        "chr1\t50\t.\tA\tC\t.\t.\t.\n",
    );

    // Tabix indexing and querying.
    let vcf_bgzf = bgzf(vcf.as_bytes());
    let tbi = Index::build(okazaki_bgzf::Reader::new(vcf_bgzf.as_slice()), &Config::VCF).unwrap();
    let mut tbi_reader = IndexedReader::new(io::Cursor::new(vcf_bgzf), tbi).unwrap();
    assert_eq!(query_ours(&mut tbi_reader, "chr1", 1, 1), [0]);
    assert_eq!(query_ours(&mut tbi_reader, "chr1", 10, 10), [0]);
    assert_eq!(
        query_ours(&mut tbi_reader, "chr1", 11, 49),
        Vec::<u64>::new()
    );
    assert_eq!(query_ours(&mut tbi_reader, "chr1", 10, 50), [0, 50]);

    // BCF streaming CSI, file CSI, and BCF IndexedReader all agree on [0, 10).
    let (header, records) = okazaki_records(vcf.as_bytes());
    let mut writer = bcf::WriterBuilder::new()
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    for r in &records {
        writer.write_record(r).unwrap();
    }
    let (bcf_data, stream_csi) = writer.finish_with_index().unwrap();
    let file_csi =
        okazaki_vcf::csi::build_from_bcf(okazaki_bgzf::Reader::new(bcf_data.as_slice())).unwrap();
    assert_eq!(stream_csi, file_csi);

    let mut bcf_reader = bcf::IndexedReader::new(io::Cursor::new(bcf_data), file_csi).unwrap();
    bcf_reader.read_header().unwrap();
    let bcf_query = |r: &mut bcf::IndexedReader<_>, start: u64, end: u64| -> Vec<u64> {
        r.query(&reg("chr1", start, end))
            .unwrap()
            .map(|rec| rec.unwrap().position().unwrap())
            .collect()
    };
    assert_eq!(bcf_query(&mut bcf_reader, 1, 1), [0]);
    assert_eq!(bcf_query(&mut bcf_reader, 10, 10), [0]);
    assert_eq!(bcf_query(&mut bcf_reader, 11, 49), Vec::<u64>::new());
    assert_eq!(bcf_query(&mut bcf_reader, 10, 50), [0, 50]);
}

#[test]
fn tabix_query_skips_meta_lines_and_respects_chunk_end_across_blank_lines() {
    // Interleaved comment line and blank lines between records in the same BGZF stream.
    let vcf = concat!(
        "##fileformat=VCFv4.3\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        "chr1\t10\t.\tA\tC\t.\t.\t.\n",
        "#comment inside chunk\n",
        "\n",
        "\n",
        "chr1\t20\t.\tG\tT\t.\t.\t.\n",
        "\n",
        "\n",
        "chr1\t100000\t.\tA\tG\t.\t.\t.\n",
    );
    let data = bgzf(vcf.as_bytes());
    let index = Index::build(okazaki_bgzf::Reader::new(data.as_slice()), &Config::VCF).unwrap();
    let mut reader = IndexedReader::new(io::Cursor::new(data.clone()), index.clone()).unwrap();
    assert_eq!(query_ours(&mut reader, "chr1", 1, 100), [10, 20]);
    assert_eq!(query_ours(&mut reader, "chr1", 99_000, 101_000), [100_000]);

    // Empty and out-of-range query intervals return no chunks.
    assert!(index.query_chunks(0, 10, 10).is_empty());
    assert!(index.query_chunks(0, 20, 10).is_empty());
    assert!(index.query_chunks(0, 1 << 29, (1 << 29) + 100).is_empty());

    // A chunk ending after blank lines does not read a record starting at or after chunk.end.
    let mut bgzf_r = okazaki_bgzf::Reader::new(data.as_slice());
    let mut line = String::new();
    let mut positions = Vec::new();
    loop {
        let start = bgzf_r.virtual_position();
        line.clear();
        if bgzf_r.read_line(&mut line).unwrap() == 0 {
            break;
        }
        positions.push((start, bgzf_r.virtual_position(), line.clone()));
    }
    let rec20 = positions
        .iter()
        .find(|(_, _, l)| l.contains("\t20\t"))
        .unwrap();
    let rec100k = positions
        .iter()
        .find(|(_, _, l)| l.contains("\t100000\t"))
        .unwrap();
    // Build an index whose chunk starts at the header (including `#` lines) and ends right before
    // `chr1:100000` (after the blank lines).
    let mut synthetic = index;
    synthetic.references[0].intervals.clear();
    synthetic.references[0].bins = vec![okazaki_vcf::tabix::Bin {
        bin: 4681,
        chunks: vec![okazaki_vcf::tabix::Chunk::new(positions[0].0, rec100k.0)],
    }];
    let mut reader = IndexedReader::new(io::Cursor::new(data), synthetic).unwrap();
    // Querying 1..=200000 includes bin 4681; stopping at rec100k.0 ensures chr1:100000 is not read.
    let got = query_ours(&mut reader, "chr1", 1, 200_000);
    assert_eq!(got, [10, 20]);
    let _ = rec20;
}

#[test]
fn tabix_rejects_empty_names_negative_positions_and_truncated_tail() {
    // Empty sequence name rejected during build.
    let bad_seq = bgzf(b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\t10\t.\tA\tC\t.\t.\t.\n");
    assert_eq!(
        Index::build(okazaki_bgzf::Reader::new(bad_seq.as_slice()), &Config::VCF)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );

    // Negative start position rejected in VCF and BED indexing.
    let neg_vcf = bgzf(b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t-5\t.\tA\tC\t.\t.\t.\n");
    assert_eq!(
        Index::build(okazaki_bgzf::Reader::new(neg_vcf.as_slice()), &Config::VCF)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );
    let neg_bed = bgzf(b"chr1\t-1\t10\n");
    assert_eq!(
        Index::build(okazaki_bgzf::Reader::new(neg_bed.as_slice()), &Config::BED)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );

    // Empty sequence name rejected when writing a tabix index.
    let mut idx = Index::build(
        okazaki_bgzf::Reader::new(bgzf(b"chr1\t1\t5\n").as_slice()),
        &Config::BED,
    )
    .unwrap();
    idx.names[0] = String::new();
    assert_eq!(
        idx.write(Vec::new()).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );

    // Truncated trailing n_no_coor (1..7 bytes) returns UnexpectedEof; 0 bytes returns None.
    let idx = Index::build(
        okazaki_bgzf::Reader::new(bgzf(b"chr1\t1\t5\n").as_slice()),
        &Config::BED,
    )
    .unwrap();
    let mut tbi = Vec::new();
    idx.write(&mut tbi).unwrap();
    let mut plain = Vec::new();
    io::Read::read_to_end(&mut okazaki_bgzf::Reader::new(tbi.as_slice()), &mut plain).unwrap();
    // 0 trailing bytes -> unplaced_unmapped_count is None.
    let no_tail = bgzf(&plain[..plain.len() - 8]);
    assert_eq!(
        Index::read(no_tail.as_slice())
            .unwrap()
            .unplaced_unmapped_count,
        None
    );
    // 3 trailing bytes -> UnexpectedEof.
    let partial_tail = bgzf(&plain[..plain.len() - 5]);
    assert_eq!(
        Index::read(partial_tail.as_slice()).unwrap_err().kind(),
        io::ErrorKind::UnexpectedEof
    );
}

#[test]
fn csi_rejects_excessively_sparse_bcf_contigs_and_negative_positions() {
    let sparse_header = okazaki_vcf::Header::parse(
        b"##fileformat=VCFv4.3\n\
          ##contig=<ID=c0,IDX=16000000>\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    .unwrap();
    // Streaming CSI writer rejects excessively sparse contig IDX before allocating.
    let mut indexed_writer = bcf::WriterBuilder::new()
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    assert_eq!(
        indexed_writer
            .write_header(&sparse_header)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );

    // Non-indexed BCF writes fine, and csi::build_from_bcf rejects it cleanly.
    let mut writer = bcf::Writer::new(Vec::new());
    writer.write_header(&sparse_header).unwrap();
    let data = writer.finish().unwrap();
    assert_eq!(
        okazaki_vcf::csi::build_from_bcf(okazaki_bgzf::Reader::new(data.as_slice()))
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );

    // BCF record with pos < -1 is rejected by csi::build_from_bcf.
    let hdr = "##fileformat=VCFv4.3\n##contig=<ID=c0,IDX=0>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\0";
    let mut shared = Vec::new();
    for v in [0i32, -2, 1, 0x7f80_0001u32 as i32, 2 << 16, 0] {
        shared.extend_from_slice(&v.to_le_bytes());
    }
    shared.extend_from_slice(&[0x07, 0x17, b'A', 0x17, b'C', 0x00]);
    let mut raw = b"BCF\x02\x02".to_vec();
    raw.extend_from_slice(&(hdr.len() as u32).to_le_bytes());
    raw.extend_from_slice(hdr.as_bytes());
    raw.extend_from_slice(&(shared.len() as u32).to_le_bytes());
    raw.extend_from_slice(&0u32.to_le_bytes());
    raw.extend_from_slice(&shared);
    let data = bgzf(&raw);
    assert_eq!(
        okazaki_vcf::csi::build_from_bcf(okazaki_bgzf::Reader::new(data.as_slice()))
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );
}

/// `tests/data/extents.vcf`: one record per contig (`c1` to `c24`) whose extent depends on REF,
/// INFO `END`, INFO `SVLEN` and FORMAT `LEN`. `extents.vcf.gz` and its `.tbi` were written by
/// bgzip and tabix 1.24, and `extents.bcf` by `bcftools view -Ob` 1.24.
const EXTENTS_VCF: &[u8] = include_bytes!("data/extents.vcf");
const EXTENTS_VCF_GZ: &[u8] = include_bytes!("data/extents.vcf.gz");
const EXTENTS_TBI: &[u8] = include_bytes!("data/extents.vcf.gz.tbi");
const EXTENTS_BCF: &[u8] = include_bytes!("data/extents.bcf");

/// The last 1-based position at which `tabix extents.vcf.gz c<i>:<p>-<p>` (tabix 1.24) returns
/// the record of contig `c<i>`.
const TABIX_ENDS: [u64; 24] = [
    30999, 1499, 17, 599, 1299, 402, 100, 299, 100, 899, 149, 100, 399, 399, 100, 103, 349, 109,
    100, 139, 109, 189, 180, 149,
];

/// The `rlen` of each record of `extents.bcf` (bcftools 1.24).
const BCFTOOLS_RLENS: [i32; 24] = [
    30001, 501, 8, 500, 1001, 3, 1, 201, 1, 1, 50, 1, 301, 301, 1, 4, 251, 11, 1, 41, 11, 91, 81,
    50,
];

/// Returns the `rlen` of every record of a BGZF-compressed BCF file.
fn bcf_rlens(data: &[u8]) -> Vec<i32> {
    let mut raw = Vec::new();
    io::Read::read_to_end(&mut okazaki_bgzf::Reader::new(data), &mut raw).unwrap();
    let u32_at = |i: usize| u32::from_le_bytes(raw[i..i + 4].try_into().unwrap()) as usize;
    let mut at = 9 + u32_at(5);
    let mut rlens = Vec::new();
    while at < raw.len() {
        rlens.push(i32::from_le_bytes(
            raw[at + 16..at + 20].try_into().unwrap(),
        ));
        at += 8 + u32_at(at) + u32_at(at + 4);
    }
    rlens
}

#[test]
fn tabix_queries_use_htslib_record_extents() {
    let (_, records) = okazaki_records(EXTENTS_VCF);
    let ours_gz = bgzf(EXTENTS_VCF);
    let readers = [
        (
            "htslib index",
            EXTENTS_VCF_GZ.to_vec(),
            Index::read(EXTENTS_TBI).unwrap(),
        ),
        (
            "built index of the htslib file",
            EXTENTS_VCF_GZ.to_vec(),
            Index::build(okazaki_bgzf::Reader::new(EXTENTS_VCF_GZ), &Config::VCF).unwrap(),
        ),
        (
            "built index",
            ours_gz.clone(),
            Index::build(okazaki_bgzf::Reader::new(ours_gz.as_slice()), &Config::VCF).unwrap(),
        ),
    ];
    for (what, data, index) in readers {
        let mut reader = IndexedReader::new(io::Cursor::new(data), index).unwrap();
        for (record, &end) in records.iter().zip(&TABIX_ENDS) {
            let chrom = record.chromosome();
            let pos = record.position().unwrap();
            let msg = format!("{what}: {chrom}:{pos} ends at {end}");
            assert_eq!(query_ours(&mut reader, chrom, pos, pos), [pos], "{msg}");
            assert_eq!(query_ours(&mut reader, chrom, end, end), [pos], "{msg}");
            assert!(
                query_ours(&mut reader, chrom, end + 1, end + 1).is_empty(),
                "{msg}"
            );
        }
    }
}

#[test]
fn csi_of_vcf_uses_htslib_record_extents() {
    let index =
        okazaki_vcf::csi::build_from_vcf(okazaki_bgzf::Reader::new(EXTENTS_VCF_GZ)).unwrap();
    let (_, names) = okazaki_vcf::csi::layout(&index).unwrap().unwrap();
    for (id, &end) in TABIX_ENDS.iter().enumerate() {
        assert_eq!(names[id], format!("c{}", id + 1));
        // A record past the first linear window is still found from a region near its end.
        assert!(
            !index.query_chunks(id, end - 1, end).is_empty(),
            "c{}",
            id + 1
        );
    }
}

#[test]
fn bcf_writer_rlen_matches_bcftools() {
    assert_eq!(bcf_rlens(EXTENTS_BCF), BCFTOOLS_RLENS);
    let ours = to_bcf(EXTENTS_VCF);
    assert_eq!(bcf_rlens(&ours), BCFTOOLS_RLENS);

    let index =
        okazaki_vcf::csi::build_from_bcf(okazaki_bgzf::Reader::new(ours.as_slice())).unwrap();
    let (_, records) = okazaki_records(EXTENTS_VCF);
    let mut reader = bcf::IndexedReader::new(io::Cursor::new(ours), index).unwrap();
    reader.read_header().unwrap();
    for (record, &rlen) in records.iter().zip(&BCFTOOLS_RLENS) {
        let chrom = record.chromosome();
        let pos = record.position().unwrap();
        let end = pos + rlen as u64 - 1;
        let query = |reader: &mut bcf::IndexedReader<_>, at: u64| -> Vec<u64> {
            reader
                .query(&reg(chrom, at, at))
                .unwrap()
                .map(|r| r.unwrap().position().unwrap())
                .collect()
        };
        assert_eq!(query(&mut reader, end), [pos], "{chrom}:{pos}");
        assert!(query(&mut reader, end + 1).is_empty(), "{chrom}:{pos}");
    }
}

/// Checks a query path against the record extents of `extents.vcf`: `query` receives the regions
/// and returns the POS of the records found. Each record is found from its last covered position
/// `ends[i]` (alone, and all records from one multi-region query) and not from the next position.
fn assert_extents(what: &str, ends: &[u64], mut query: impl FnMut(&[Region]) -> Vec<u64>) {
    let (_, records) = okazaki_records(EXTENTS_VCF);
    let positions: Vec<u64> = records.iter().map(|r| r.position().unwrap()).collect();
    let at = |offset: u64| -> Vec<Region> {
        records
            .iter()
            .zip(ends)
            .map(|(r, &end)| reg(r.chromosome(), end + offset, end + offset))
            .collect()
    };
    let (last, past) = (at(0), at(1));
    for (i, &pos) in positions.iter().enumerate() {
        let msg = format!(
            "{what}: {}:{pos} ends at {}",
            records[i].chromosome(),
            ends[i]
        );
        assert_eq!(query(&last[i..=i]), [pos], "{msg}");
        assert!(query(&past[i..=i]).is_empty(), "{msg}");
    }
    assert_eq!(query(&last), positions, "{what}: all regions");
    assert!(query(&past).is_empty(), "{what}: all regions past the ends");
}

/// Runs `query` for one region and `query_regions` for several.
macro_rules! query_positions {
    ($reader:expr, $regions:expr, $pos:expr) => {{
        let regions: &[Region] = $regions;
        if let [region] = regions {
            $reader
                .query(region)
                .unwrap()
                .map(|r| $pos(r.unwrap()))
                .collect::<Vec<u64>>()
        } else {
            $reader
                .query_regions(regions)
                .unwrap()
                .map(|r| $pos(r.unwrap()))
                .collect::<Vec<u64>>()
        }
    }};
}

#[test]
fn every_query_path_uses_htslib_record_extents() {
    let record_pos = |r: Record| r.position().unwrap();
    let line_pos = |line: String| line.split('\t').nth(1).unwrap().parse::<u64>().unwrap();
    let htslib_tbi = || Index::read(EXTENTS_TBI).unwrap();
    let gz = || io::Cursor::new(EXTENTS_VCF_GZ);

    let mut reader = IndexedReader::new(gz(), htslib_tbi()).unwrap();
    assert_extents("tabix reader", &TABIX_ENDS, |r| {
        query_positions!(reader, r, record_pos)
    });

    let mut reader = okazaki_vcf::IndexedReader::with_tabix(gz(), htslib_tbi()).unwrap();
    assert_extents("indexed reader, tbi", &TABIX_ENDS, |r| {
        query_positions!(reader, r, record_pos)
    });

    let csi = okazaki_vcf::csi::build_from_vcf(okazaki_bgzf::Reader::new(EXTENTS_VCF_GZ)).unwrap();
    let mut reader = okazaki_vcf::IndexedReader::with_csi(gz(), csi).unwrap();
    assert_extents("indexed reader, csi", &TABIX_ENDS, |r| {
        query_positions!(reader, r, record_pos)
    });

    let mut reader = okazaki_vcf::tabix::GenericIndexedReader::new(gz(), htslib_tbi()).unwrap();
    assert_extents("generic reader", &TABIX_ENDS, |r| {
        query_positions!(reader, r, line_pos)
    });

    // Index built while writing.
    let (header, records) = okazaki_records(EXTENTS_VCF);
    let mut writer = okazaki_vcf::WriterBuilder::new()
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_record(record).unwrap();
    }
    let (data, tbi) = writer.finish_with_index().unwrap();
    let mut reader = IndexedReader::new(io::Cursor::new(data), tbi).unwrap();
    assert_extents("index built while writing", &TABIX_ENDS, |r| {
        query_positions!(reader, r, record_pos)
    });

    // BCF with the CSI index built while writing.
    let mut writer = bcf::WriterBuilder::new()
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_record(record).unwrap();
    }
    let (data, csi) = writer.finish_with_index().unwrap();
    assert_eq!(bcf_rlens(&data), BCFTOOLS_RLENS);
    let bcf_ends: Vec<u64> = records
        .iter()
        .zip(BCFTOOLS_RLENS)
        .map(|(r, rlen)| r.position().unwrap() + rlen as u64 - 1)
        .collect();
    let mut reader = bcf::IndexedReader::new(io::Cursor::new(data), csi).unwrap();
    reader.read_header().unwrap();
    assert_extents("bcf reader", &bcf_ends, |r| {
        query_positions!(reader, r, record_pos)
    });
}
