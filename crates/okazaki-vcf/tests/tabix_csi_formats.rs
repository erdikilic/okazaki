//! Integration tests for generic tabix queries, BED/GFF/PAF parsers & writers, CSI VCF
//! queries, writer-built tabix indexes, and multi-region union queries across all indexed readers.

mod common;

use std::io::{self, Cursor, Write};

use common::TempDir;
use okazaki_vcf::bed::{self, BedRecord};
use okazaki_vcf::gff::{self, GffRecord};
use okazaki_vcf::paf::{self, PafRecord};
use okazaki_vcf::tabix::{self, Config, GenericIndexedReader};
use okazaki_vcf::{
    Compression, Header, IndexedReader, Record, Region, VcfIndex, WriterBuilder, bcf, csi,
};

fn bgzf_compress(data: &[u8]) -> Vec<u8> {
    let mut w = okazaki_bgzf::Writer::new(Vec::new());
    w.write_all(data).unwrap();
    w.finish().unwrap()
}

fn reg(s: &str) -> Region {
    s.parse().unwrap()
}

#[test]
fn bed_parse_write_round_trip_and_edge_cases() {
    let input = concat!(
        "# comment line\n",
        "track name=demo\n",
        "browser position chr1:1-1000\n",
        "\n",
        "chr1\t100\t200\n",
        "chr1\t300\t450\tgeneA\t500\t+\n",
        "chr2\t10\t90\t.\t.\t-\n",
        "chr2\t1000\t2000\texons\t900\t+\t1100\t1900\t255,0,0\t2\t200,300\t0,700\textra1\textra2\n",
    );

    let mut reader = bed::Reader::new(input.as_bytes());
    let mut out = Vec::new();
    {
        let mut writer = bed::Writer::new(&mut out);
        let mut buf = String::new();
        let mut count = 0;
        while let Some(rec) = reader.read_record(&mut buf).unwrap() {
            match count {
                0 => {
                    assert_eq!(rec.chrom, "chr1");
                    assert_eq!((rec.start, rec.end), (100, 200));
                    assert_eq!(rec.len(), 100);
                    assert_eq!(rec.name, None);
                },
                1 => {
                    assert_eq!(rec.name, Some("geneA"));
                    assert_eq!(rec.score, Some(500.0));
                    assert_eq!(rec.strand, Some(bed::Strand::Plus));
                },
                2 => {
                    assert_eq!(rec.name, None);
                    assert_eq!(rec.score, None);
                    assert_eq!(rec.strand, Some(bed::Strand::Minus));
                },
                3 => {
                    assert_eq!(rec.thick_start, Some(1100));
                    assert_eq!(rec.thick_end, Some(1900));
                    assert_eq!(rec.item_rgb, Some("255,0,0"));
                    assert_eq!(rec.block_count, Some(2));
                    let sizes: Vec<u64> = rec
                        .block_sizes_iter()
                        .unwrap()
                        .collect::<io::Result<_>>()
                        .unwrap();
                    let starts: Vec<u64> = rec
                        .block_starts_iter()
                        .unwrap()
                        .collect::<io::Result<_>>()
                        .unwrap();
                    assert_eq!(sizes, vec![200, 300]);
                    assert_eq!(starts, vec![0, 700]);
                    assert_eq!(
                        rec.extra_fields_iter().collect::<Vec<_>>(),
                        vec!["extra1", "extra2"]
                    );
                },
                _ => panic!("unexpected record"),
            }
            writer.write_record(&rec).unwrap();
            count += 1;
        }
        assert_eq!(count, 4);
    }

    let expected = concat!(
        "chr1\t100\t200\n",
        "chr1\t300\t450\tgeneA\t500\t+\n",
        "chr2\t10\t90\t.\t.\t-\n",
        "chr2\t1000\t2000\texons\t900\t+\t1100\t1900\t255,0,0\t2\t200,300\t0,700\textra1\textra2\n",
    );
    assert_eq!(String::from_utf8(out).unwrap(), expected);

    // Malformed lines.
    for bad in [
        "chr1\t100",
        "\t100\t200",
        "chr1\t200\t100",
        "chr1\t10\t20\tn\tNaN\t+",
        "chr1\t10\t20\tn\t10\t?",
    ] {
        assert_eq!(
            BedRecord::parse(bad).unwrap_err().kind(),
            io::ErrorKind::InvalidData,
            "{bad}"
        );
    }
}

#[test]
fn gff3_and_gtf_parse_write_round_trip_and_attributes() {
    let gff3_text = concat!(
        "##gff-version 3\n",
        "# a comment\n",
        "chr1\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=gene1;Name=BRCA1;Note=tumor suppressor\n",
        "chr1\tRefSeq\tCDS\t150\t300\t42.5\t-\t0\tID=cds1;Parent=gene1\n",
        "##FASTA\n",
        ">chr1\n",
        "ACGTACGT\n",
    );

    let mut reader = gff::Reader::new(gff3_text.as_bytes());
    let mut out = Vec::new();
    let mut recs = Vec::new();
    {
        let mut writer = gff::Writer::new(&mut out);
        writer.write_directive("##gff-version 3").unwrap();
        reader
            .for_each_record(|rec| {
                writer.write_record(&rec)?;
                recs.push((
                    rec.seqid.to_owned(),
                    rec.feature_type.to_owned(),
                    rec.start,
                    rec.end,
                    rec.attribute("ID").map(str::to_owned),
                    rec.attribute("Name").map(str::to_owned),
                ));
                Ok(())
            })
            .unwrap();
    }
    assert_eq!(reader.directives(), &["##gff-version 3", "##FASTA"]);
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].4.as_deref(), Some("gene1"));
    assert_eq!(recs[0].5.as_deref(), Some("BRCA1"));
    assert_eq!(
        String::from_utf8(out).unwrap(),
        concat!(
            "##gff-version 3\n",
            "chr1\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=gene1;Name=BRCA1;Note=tumor suppressor\n",
            "chr1\tRefSeq\tCDS\t150\t300\t42.5\t-\t0\tID=cds1;Parent=gene1\n",
        )
    );

    // GTF attributes including quoted semicolons and unquoted numeric values.
    let gtf_line = "chr1\tHAVANA\texon\t1000\t1200\t.\t+\t.\tgene_id \"ENSG0001\"; transcript_id \"ENST;0001\"; exon_number 2;";
    let gtf = GffRecord::parse(gtf_line).unwrap();
    assert_eq!(gtf.len(), 201);
    assert_eq!(gtf.attribute("gene_id"), Some("ENSG0001"));
    assert_eq!(gtf.attribute("transcript_id"), Some("ENST;0001"));
    assert_eq!(gtf.attribute("exon_number"), Some("2"));
    assert_eq!(gtf.attribute("missing"), None);

    // Malformed lines.
    for bad in [
        "chr1\tsrc\tgene\t1\t10\t.\t+\t.",
        "chr1\tsrc\tgene\t0\t10\t.\t+\t.\t.",
        "chr1\tsrc\tgene\t20\t10\t.\t+\t.\t.",
        "chr1\tsrc\tgene\t1\t10\t.\t+\t3\t.",
        "chr1\tsrc\tgene\t1\t10\t.\t*\t.\t.",
    ] {
        assert_eq!(
            GffRecord::parse(bad).unwrap_err().kind(),
            io::ErrorKind::InvalidData,
            "{bad}"
        );
    }
}

/// Only the header directives are kept: `###` separators and directives between features would
/// grow with the file.
#[test]
fn gff_reader_keeps_header_directives_only() {
    let text = concat!(
        "##gff-version 3\n",
        "##sequence-region chr1 1 1000\n",
        "chr1\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=gene1\n",
        "###\n",
        "##sequence-region chr2 1 1000\n",
        "chr2\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=gene2\n",
        "###\n",
    );
    let mut reader = gff::Reader::new(text.as_bytes());
    let mut n = 0;
    reader
        .for_each_record(|_| {
            n += 1;
            Ok(())
        })
        .unwrap();
    assert_eq!(n, 2);
    assert_eq!(
        reader.directives(),
        &["##gff-version 3", "##sequence-region chr1 1 1000"]
    );
}

#[test]
fn paf_parse_write_round_trip_and_tags() {
    let paf_text = concat!(
        "read1\t1000\t10\t990\t+\tchr1\t50000\t1000\t1980\t950\t980\t60\ttp:A:P\tAS:i:1850\tdv:f:0.0125\tcg:Z:980M\n",
        "read2\t500\t0\t500\t-\tchr2\t10000\t200\t700\t490\t500\t255\n",
    );

    let mut reader = paf::Reader::new(paf_text.as_bytes());
    let mut out = Vec::new();
    let mut writer = paf::Writer::new(&mut out);
    let mut buf = String::new();

    let r1 = reader.read_record(&mut buf).unwrap().unwrap();
    assert_eq!(r1.query_name, "read1");
    assert_eq!((r1.query_start, r1.query_end), (10, 990));
    assert_eq!(r1.strand, '+');
    assert_eq!(r1.target_name, "chr1");
    assert_eq!(r1.mapq, 60);
    assert_eq!(r1.tag("tp").unwrap().as_str(), "P");
    assert_eq!(r1.tag("AS").unwrap().as_i64(), Some(1850));
    assert_eq!(r1.tag("dv").unwrap().as_f64(), Some(0.0125));
    assert_eq!(r1.tag("cg").unwrap().as_str(), "980M");
    assert_eq!(r1.tags().count(), 4);
    writer.write_record(&r1).unwrap();

    let r2 = reader.read_record(&mut buf).unwrap().unwrap();
    assert_eq!(r2.strand, '-');
    assert_eq!(r2.mapq, 255);
    assert_eq!(r2.tags().count(), 0);
    writer.write_record(&r2).unwrap();

    assert!(reader.read_record(&mut buf).unwrap().is_none());
    assert_eq!(String::from_utf8(out).unwrap(), paf_text);

    // An unmapped query as minimap2 2.x writes it with `--paf-no-hit`.
    let no_hit = "q1\t38\t0\t0\t*\t*\t0\t0\t0\t0\t0\t0\trl:i:0";
    let rec = PafRecord::parse(no_hit).unwrap();
    assert_eq!((rec.strand, rec.target_name, rec.target_len), ('*', "*", 0));
    let mut out = Vec::new();
    paf::Writer::new(&mut out).write_record(&rec).unwrap();
    assert_eq!(out, format!("{no_hit}\n").into_bytes());

    // Malformed PAF lines.
    for bad in [
        "q\t10\t0\t10\t+\tt\t10\t0\t10\t10\t10",
        "q\t10\t5\t2\t+\tt\t10\t0\t10\t10\t10\t60",
        "q\t10\t0\t10\t?\tt\t10\t0\t10\t10\t10\t60",
        "q\t10\t0\t10\t+\tt\t10\t0\t10\t10\t10\t60\tBADTAG",
        "q\t10\t0\t10\t+\tt\t10\t0\t10\t10\t10\t60\tXX:Q:1",
    ] {
        assert_eq!(
            PafRecord::parse(bad).unwrap_err().kind(),
            io::ErrorKind::InvalidData,
            "{bad}"
        );
    }
}

/// A BED line whose start equals its end is an empty interval: tabix 1.24 returns it only for a
/// region holding bases on both sides of it.
#[test]
fn generic_tabix_reader_keeps_empty_bed_intervals() {
    let bed = bgzf_compress(b"chr1\t100\t100\tzero\nchr1\t200\t201\tone\nchr1\t300\t300\tz2\n");
    let tbi = tabix::Index::build(okazaki_bgzf::Reader::new(bed.as_slice()), &Config::BED).unwrap();
    let mut reader = GenericIndexedReader::new(Cursor::new(&bed), tbi).unwrap();
    let name = |line: String| line.rsplit('\t').next().unwrap().to_owned();
    // `tabix z.bed.gz chr1:<region>` (tabix 1.24).
    for (region, expected) in [
        ("chr1:100-100", &[][..]),
        ("chr1:100-101", &["zero"][..]),
        ("chr1:101-101", &[]),
        ("chr1:101-200", &[]),
        ("chr1:201-201", &["one"]),
        ("chr1:300-300", &[]),
        ("chr1:300-301", &["z2"]),
        ("chr1:301-301", &[]),
    ] {
        let got: Vec<String> = reader
            .query(&reg(region))
            .unwrap()
            .map(|l| name(l.unwrap()))
            .collect();
        assert_eq!(got, expected, "{region}");
        let got: Vec<String> = reader
            .query_regions(&[reg(region), reg("chr2:1-10")])
            .unwrap()
            .map(|l| name(l.unwrap()))
            .collect();
        assert_eq!(got, expected, "{region} with another region");
    }
}

#[test]
fn generic_tabix_reader_bed_gff_and_point_tsv() {
    // 1. BED (0-based half-open): chr1 [10, 20) covers 1-based bases 11..=20.
    let bed_text = concat!(
        "#bed header\n",
        "chr1\t10\t20\tfeat1\n",
        "chr1\t15\t50\tspanning\n",
        "chr1\t100\t110\tfeat3\n",
        "chr2\t0\t5\tfeat4\n",
    );
    let bed_bgzf = bgzf_compress(bed_text.as_bytes());
    let bed_tbi =
        tabix::Index::build(okazaki_bgzf::Reader::new(bed_bgzf.as_slice()), &Config::BED).unwrap();
    let mut bed_reader = GenericIndexedReader::new(Cursor::new(&bed_bgzf), bed_tbi).unwrap();
    assert_eq!(bed_reader.header_lines().unwrap(), vec!["#bed header"]);

    // 1-based 10-10 is 0-based [9, 10) -> does NOT overlap [10, 20).
    assert_eq!(bed_reader.query(&reg("chr1:10-10")).unwrap().count(), 0);
    // 1-based 11-11 is 0-based [10, 11) -> overlaps [10, 20).
    let hits: Vec<String> = bed_reader
        .query(&reg("chr1:11-11"))
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(hits, vec!["chr1\t10\t20\tfeat1"]);
    // 1-based 21-21 is 0-based [20, 21) -> misses [10, 20), hits [15, 50).
    let hits: Vec<String> = bed_reader
        .query(&reg("chr1:21-21"))
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(hits, vec!["chr1\t15\t50\tspanning"]);
    // `spanning` overlaps two of the regions and is returned once.
    let mut multi = bed_reader
        .query_regions(&[reg("chr1:16-18"), reg("chr1:40-45"), reg("chr2:1-5")])
        .unwrap();
    let mut line = String::new();
    let mut names = Vec::new();
    while multi.read_line(&mut line).unwrap() {
        let rec = bed::parse_line(&line).unwrap();
        names.push(rec.name.unwrap().to_owned());
    }
    assert_eq!(names, vec!["feat1", "spanning", "feat4"]);

    // 2. GFF3 (1-based inclusive): [10, 20] includes both 10 and 20.
    let gff_text = concat!(
        "##gff-version 3\n",
        "#comment\n",
        "chr1\tsrc\tgene\t10\t20\t.\t+\t.\tID=g1\n",
        "chr1\tsrc\tgene\t21\t30\t.\t+\t.\tID=g2\n",
    );
    let gff_bgzf = bgzf_compress(gff_text.as_bytes());
    let gff_tbi =
        tabix::Index::build(okazaki_bgzf::Reader::new(gff_bgzf.as_slice()), &Config::GFF).unwrap();
    let mut gff_reader = GenericIndexedReader::new(Cursor::new(&gff_bgzf), gff_tbi).unwrap();
    assert_eq!(
        gff_reader.header_lines().unwrap(),
        vec!["##gff-version 3", "#comment"]
    );
    let hits: Vec<String> = gff_reader
        .query(&reg("chr1:20-20"))
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(hits.len(), 1);
    assert_eq!(
        GffRecord::parse(&hits[0]).unwrap().attribute("ID"),
        Some("g1")
    );

    // 3. Point-interval TSV (`col_end == 0`, `skip == 1`, `meta == 0`).
    let tsv_text = concat!(
        "chrom\tpos\tval\n",
        "chr1\t50\ta\n",
        "chr1\t51\tb\n",
        "chr1\t100\tc\n",
    );
    let tsv_cfg = Config {
        format: 0,
        col_seq: 1,
        col_beg: 2,
        col_end: 0,
        meta: 0,
        skip: 1,
    };
    let tsv_bgzf = bgzf_compress(tsv_text.as_bytes());
    let tsv_tbi =
        tabix::Index::build(okazaki_bgzf::Reader::new(tsv_bgzf.as_slice()), &tsv_cfg).unwrap();
    let mut tsv_reader = GenericIndexedReader::new(Cursor::new(&tsv_bgzf), tsv_tbi).unwrap();
    assert_eq!(tsv_reader.header_lines().unwrap(), vec!["chrom\tpos\tval"]);
    let hits: Vec<String> = tsv_reader
        .query(&reg("chr1:50-50"))
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(hits, vec!["chr1\t50\ta"]);
    assert_eq!(tsv_reader.query(&reg("chr1:52-99")).unwrap().count(), 0);
}

#[test]
fn csi_region_queries_on_bgzf_vcf_and_auto_detection() {
    let dir = TempDir::new("vcf-csi-query");
    let vcf_text = concat!(
        "##fileformat=VCFv4.3\n",
        "##contig=<ID=chr1,length=1000000000>\n",
        "##contig=<ID=chr2,length=1000000000>\n",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        "chr1\t100\tv1\tA\tG\t.\tPASS\t.\n",
        "chr1\t5000\tv2\tA\t<DEL>\t.\tPASS\tEND=25000\n",
        "chr1\t600000000\tv3\tC\tT\t.\tPASS\t.\n",
        "chr2\t700000000\tv4\tG\tA\t.\tPASS\t.\n",
    );
    let bgzf_vcf = bgzf_compress(vcf_text.as_bytes());
    let vcf_path = dir.path("large.vcf.gz");
    let csi_path = dir.path("large.vcf.gz.csi");
    std::fs::write(&vcf_path, &bgzf_vcf).unwrap();

    // Auto-detection fails with NotFound before any index exists.
    assert_eq!(
        IndexedReader::from_path(&vcf_path).unwrap_err().kind(),
        io::ErrorKind::NotFound
    );

    // Build CSI index (coordinates > 2^29, beyond tabix range!).
    let csi_idx = csi::build_from_path(&vcf_path).unwrap();
    assert!(csi_idx.depth >= 6);
    csi_idx.write_to_path(&csi_path).unwrap();

    // Auto-detection finds `.csi`.
    let mut reader = IndexedReader::from_path(&vcf_path).unwrap();
    assert!(matches!(reader.index(), VcfIndex::Csi(_)));

    let hits: Vec<u64> = reader
        .query(&reg("chr1:600000000-600000000"))
        .unwrap()
        .map(|r| r.unwrap().position().unwrap())
        .collect();
    assert_eq!(hits, vec![600_000_000]);

    // Multi-region query over CSI including spanning SV + > 2^29 positions.
    let multi: Vec<String> = reader
        .query_regions(&[
            reg("chr2:699999999-700000005"),
            reg("chr1:10000-15000"),
            reg("chr1:20000-30000"),
            reg("chr1:600000000-600000000"),
            reg("chrMissing:1-100"),
        ])
        .unwrap()
        .map(|r| r.unwrap().ids().next().unwrap().to_owned())
        .collect();
    // `v2` spans 5000..=25000, overlaps chr1:10000-15000 and chr1:20000-30000, and is returned
    // once.
    assert_eq!(multi, vec!["v2", "v3", "v4"]);

    // CSI index with empty `aux`: contig names resolved from VCF header `##contig` lines.
    let mut no_aux = csi_idx;
    no_aux.aux.clear();
    let mut no_aux_reader = IndexedReader::with_csi(Cursor::new(&bgzf_vcf), no_aux).unwrap();
    // Querying without explicit `read_header()` automatically resolves contigs from the header.
    let hits: Vec<u64> = no_aux_reader
        .query(&reg("chr2:700000000-700000000"))
        .unwrap()
        .map(|r| r.unwrap().position().unwrap())
        .collect();
    assert_eq!(hits, vec![700_000_000]);
}

#[test]
fn vcf_writer_builds_tabix_index_matching_index_build() {
    let dir = TempDir::new("vcf-writer-tbi");
    let header = Header::parse(
        concat!(
            "##fileformat=VCFv4.3\n",
            "##contig=<ID=chr1,length=5000000>\n",
            "##contig=<ID=chr2,length=5000000>\n",
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
            "##INFO=<ID=PAD,Number=1,Type=String,Description=\"Padding\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        )
        .as_bytes(),
    )
    .unwrap();

    // Write enough records across multiple BGZF blocks + intermediate flush() + spanning END +
    // multi-contig.
    let pad = "P".repeat(250);
    let mut records = Vec::new();
    for i in 0..400u64 {
        let pos = 100 + i * 500;
        let info = if i % 40 == 0 {
            format!("END={};PAD={pad}", pos + 25_000)
        } else {
            format!("PAD={pad}")
        };
        records.push(
            Record::parse(&format!("chr1\t{pos}\tid1_{i}\tACGT\tA\t30\tPASS\t{info}")).unwrap(),
        );
    }
    for i in 0..200u64 {
        let pos = 50 + i * 1_000;
        records.push(
            Record::parse(&format!("chr2\t{pos}\tid2_{i}\tG\tT\t40\tPASS\tPAD={pad}")).unwrap(),
        );
    }

    let mut writer = WriterBuilder::new()
        .set_compression(Compression::Bgzf)
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    for (idx, rec) in records.iter().enumerate() {
        writer.write_record(rec).unwrap();
        if idx == 50 || idx == 399 {
            writer.flush().unwrap();
        }
    }
    let (data, built_tbi) = writer.finish_with_index().unwrap();

    let from_file_tbi =
        tabix::Index::build(okazaki_bgzf::Reader::new(data.as_slice()), &Config::VCF).unwrap();
    assert_eq!(built_tbi, from_file_tbi);

    // Verify queries with the writer-built tabix index.
    let mut reader = tabix::IndexedReader::new(Cursor::new(&data), built_tbi).unwrap();
    let hits: Vec<u64> = reader
        .query(&reg("chr1:10000-30000"))
        .unwrap()
        .map(|r| r.unwrap().position().unwrap())
        .collect();
    let expected: Vec<u64> = records
        .iter()
        .filter(|r| {
            if r.chromosome() != "chr1" {
                return false;
            }
            let pos = r.position().unwrap();
            let end = r
                .info()
                .get("END")
                .flatten()
                .and_then(|s| s.parse::<u64>().ok())
                .unwrap_or(pos + r.reference_bases().len() as u64 - 1);
            pos <= 30_000 && end >= 10_000
        })
        .map(|r| r.position().unwrap())
        .collect();
    assert_eq!(hits, expected);

    // Empty-record VCF builds an identical empty tabix index.
    let mut empty_w = WriterBuilder::new()
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    empty_w.write_header(&header).unwrap();
    let (empty_data, empty_tbi) = empty_w.finish_with_index().unwrap();
    assert_eq!(
        empty_tbi,
        tabix::Index::build(
            okazaki_bgzf::Reader::new(empty_data.as_slice()),
            &Config::VCF
        )
        .unwrap()
    );
    assert!(empty_tbi.names.is_empty());

    // Invalid builder combinations on build_from_path fail before creating the file.
    let plain_path = dir.path("plain.vcf");
    assert_eq!(
        WriterBuilder::new()
            .set_index(true)
            .build_from_path(&plain_path)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert!(!plain_path.exists());

    let mt_path = dir.path("mt.vcf.gz");
    assert_eq!(
        WriterBuilder::new()
            .set_index(true)
            .set_worker_count(std::num::NonZeroUsize::new(2).unwrap())
            .build_from_path(&mt_path)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert!(!mt_path.exists());

    // Unsorted record fails with InvalidData and marks index unusable.
    let mut bad_w = WriterBuilder::new()
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    bad_w.write_header(&header).unwrap();
    bad_w
        .write_record(&Record::parse("chr1\t200\t.\tA\tG\t.\tPASS\t.").unwrap())
        .unwrap();
    assert_eq!(
        bad_w
            .write_record(&Record::parse("chr1\t100\t.\tA\tG\t.\tPASS\t.").unwrap())
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );
    assert_eq!(
        bad_w.finish_with_index().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );

    // The index needs single-threaded BGZF output; building the writer reports any other output.
    for builder in [
        WriterBuilder::new()
            .set_index(true)
            .set_compression(Compression::Plain),
        WriterBuilder::new()
            .set_index(true)
            .set_worker_count(std::num::NonZeroUsize::new(2).unwrap()),
    ] {
        assert_eq!(
            builder.build_from_writer(Vec::new()).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
    }

    // After a record fails to index, `finish` returns the output with every record written.
    let mut w = WriterBuilder::new()
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    w.write_header(&header).unwrap();
    w.write_record(&Record::parse("chr1\t200\t.\tA\tG\t.\tPASS\t.").unwrap())
        .unwrap();
    w.write_record(&Record::parse("chr1\t100\t.\tA\tG\t.\tPASS\t.").unwrap())
        .unwrap_err();
    let data = w.finish().unwrap();
    let mut reader = okazaki_vcf::Reader::new(okazaki_bgzf::Reader::new(data.as_slice()));
    reader.read_header().unwrap();
    assert_eq!(reader.records().count(), 2);
}

#[test]
fn multi_region_union_queries_all_indexed_readers_zero_duplicates() {
    let header = Header::parse(
        concat!(
            "##fileformat=VCFv4.3\n",
            "##contig=<ID=chr1,length=500000>\n",
            "##contig=<ID=chr2,length=500000>\n",
            "##contig=<ID=chr3,length=500000>\n",
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        )
        .as_bytes(),
    )
    .unwrap();

    let lines = [
        "chr1\t100\tv1\tA\tG\t.\tPASS\t.",
        "chr1\t150\tv2_span\tA\t<DEL>\t.\tPASS\tEND=500",
        "chr1\t400\tv3\tC\tT\t.\tPASS\t.",
        "chr1\t10000\tv4\tG\tA\t.\tPASS\t.",
        "chr1\t20000\tv5_long_ref\tACGTACGTACGT\tA\t.\tPASS\t.",
        "chr2\t50\tv6\tT\tC\t.\tPASS\t.",
        "chr2\t500\tv7_span\tA\t<DEL>\t.\tPASS\tEND=1500",
        "chr2\t2000\tv8\tG\tC\t.\tPASS\t.",
    ];
    let recs: Vec<Record> = lines.iter().map(|l| Record::parse(l).unwrap()).collect();

    // Build BGZF VCF + .tbi + .csi
    let mut vcf_w = WriterBuilder::new()
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    vcf_w.write_header(&header).unwrap();
    for r in &recs {
        vcf_w.write_record(r).unwrap();
    }
    let (vcf_bgzf, tbi) = vcf_w.finish_with_index().unwrap();
    let vcf_csi = csi::build_from_vcf(okazaki_bgzf::Reader::new(vcf_bgzf.as_slice())).unwrap();

    // Build BGZF BCF + .csi
    let mut bcf_w = bcf::WriterBuilder::new()
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    bcf_w.write_header(&header).unwrap();
    for r in &recs {
        bcf_w.write_record(r).unwrap();
    }
    let (bcf_bgzf, bcf_csi) = bcf_w.finish_with_index().unwrap();

    let mut tbi_reader = tabix::IndexedReader::new(Cursor::new(&vcf_bgzf), tbi.clone()).unwrap();
    let mut gen_reader = GenericIndexedReader::new(Cursor::new(&vcf_bgzf), tbi.clone()).unwrap();
    let mut vcf_tbi_reader = IndexedReader::with_tabix(Cursor::new(&vcf_bgzf), tbi).unwrap();
    let mut vcf_csi_reader = IndexedReader::with_csi(Cursor::new(&vcf_bgzf), vcf_csi).unwrap();
    let mut bcf_reader = bcf::IndexedReader::new(Cursor::new(&bcf_bgzf), bcf_csi).unwrap();
    bcf_reader.read_header().unwrap();

    // 1. Empty regions -> 0 records on every reader.
    assert_eq!(tbi_reader.query_regions(&[]).unwrap().count(), 0);
    assert_eq!(gen_reader.query_regions(&[]).unwrap().count(), 0);
    assert_eq!(vcf_tbi_reader.query_regions(&[]).unwrap().count(), 0);
    assert_eq!(vcf_csi_reader.query_regions(&[]).unwrap().count(), 0);
    assert_eq!(bcf_reader.query_regions(&[]).unwrap().count(), 0);

    // 2. Overlapping, duplicate, adjacent, out-of-order regions + spanning variants + empty contig
    //    chr3.
    let regions = [
        reg("chr2:1000-1200"),   // overlaps v7_span
        reg("chr1:450-600"),     // overlaps v2_span (150..=500)
        reg("chr1:200-300"),     // overlaps v2_span (150..=500)
        reg("chr1:200-300"),     // duplicate
        reg("chr1:301-410"),     // adjacent to 200-300, overlaps v2_span and v3
        reg("chr2:600-1100"),    // overlaps chr2:1000-1200 and v7_span
        reg("chr1:20005-20010"), // overlaps v5_long_ref (20000..=20011)
        reg("chr3:1-1000"),      // in header, 0 records
    ];
    let expected_ids = vec!["v2_span", "v3", "v5_long_ref", "v7_span"];

    let ids_from = |iter: Box<dyn Iterator<Item = io::Result<Record>> + '_>| -> Vec<String> {
        iter.map(|r| r.unwrap().ids().next().unwrap().to_owned())
            .collect()
    };

    assert_eq!(
        ids_from(Box::new(tbi_reader.query_regions(&regions).unwrap())),
        expected_ids
    );
    assert_eq!(
        ids_from(Box::new(vcf_tbi_reader.query_regions(&regions).unwrap())),
        expected_ids
    );
    assert_eq!(
        ids_from(Box::new(vcf_csi_reader.query_regions(&regions).unwrap())),
        expected_ids
    );
    assert_eq!(
        ids_from(Box::new(bcf_reader.query_regions(&regions).unwrap())),
        expected_ids
    );
    let gen_ids: Vec<String> = gen_reader
        .query_regions(&regions)
        .unwrap()
        .map(|l| {
            let rec = Record::parse(&l.unwrap()).unwrap();
            rec.ids().next().unwrap().to_owned()
        })
        .collect();
    assert_eq!(gen_ids, expected_ids);

    // 3. Non-existent contig: tabix/VCF yield 0 records, BCF rejects with InvalidInput.
    let missing = [reg("chrNope:1-100")];
    assert_eq!(tbi_reader.query_regions(&missing).unwrap().count(), 0);
    assert_eq!(gen_reader.query_regions(&missing).unwrap().count(), 0);
    assert_eq!(vcf_tbi_reader.query_regions(&missing).unwrap().count(), 0);
    assert_eq!(vcf_csi_reader.query_regions(&missing).unwrap().count(), 0);
    assert_eq!(
        bcf_reader.query_regions(&missing).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
}
