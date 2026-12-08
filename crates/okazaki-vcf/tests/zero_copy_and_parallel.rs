//! Integration tests for zero-copy `bcf::RecordRef` and parallel BCF / VCF scanning.

mod common;

use std::io;
#[cfg(feature = "rayon")]
use std::io::{Cursor, Write};
#[cfg(feature = "rayon")]
use std::sync::Mutex;

#[cfg(feature = "rayon")]
use common::TempDir;
use common::generated_vcf;
use okazaki_vcf::bcf::{self, BcfAllele, BcfDicts, BcfType};
use okazaki_vcf::{Genotype, Header, Phasing, Reader, Record};

const RICH_HEADER: &str = concat!(
    "##fileformat=VCFv4.4\n",
    "##contig=<ID=chr1,length=1000000>\n",
    "##contig=<ID=chr2,length=500000>\n",
    "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
    "##FILTER=<ID=LowQual,Description=\"Low quality\">\n",
    "##FILTER=<ID=LowDP,Description=\"Low depth\">\n",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
    "##INFO=<ID=BIG,Number=1,Type=Integer,Description=\"Large int\">\n",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n",
    "##INFO=<ID=NOTE,Number=1,Type=String,Description=\"Annotation\">\n",
    "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP\">\n",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Sample depth\">\n",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n",
    "##FORMAT=<ID=GQ,Number=1,Type=Float,Description=\"Genotype quality\">\n",
    "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Sample filter\">\n",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\ts4\n",
);

fn encode_bcf(header: &Header, lines: &[&str], bgzf: bool) -> Vec<u8> {
    if bgzf {
        let mut w = bcf::Writer::new(Vec::new());
        w.write_header(header).unwrap();
        for line in lines {
            w.write_record(&Record::parse(line).unwrap()).unwrap();
        }
        w.finish().unwrap()
    } else {
        let mut w = bcf::Writer::from_uncompressed(Vec::new());
        w.write_header(header).unwrap();
        for line in lines {
            w.write_record(&Record::parse(line).unwrap()).unwrap();
        }
        w.into_inner()
    }
}

#[test]
fn bcf_record_ref_zero_copy_accessors_and_genotypes() {
    let header = Header::parse(RICH_HEADER.as_bytes()).unwrap();
    let lines = [
        "chr1\t100\trs123\tA\tG,T\t42.5\tLowQual;LowDP\tDP=25;BIG=70000;AF=0.25,0.5;NOTE=hello;DB\tGT:DP:AD:GQ:FT\t0|1:10:6,4,0:99.5:PASS\t./.:.:.,.,.:.:.\t|0/2:300:10,.,20:12.25:FAIL\t1:5:0,5,0:40:OK",
        "chr2\t0\t.\tN\t.\t.\t.\t.\tGT\t0|1/2\t.\t1|0\t0/0",
        "chr2\t500\trs9\tACGT\tA\t100\tPASS\tEND=520\tGT:DP\t0/1:15\t1/1:20\t0/0:.\t./1:8",
    ];
    let bcf_bytes = encode_bcf(&header, &lines, true);

    let mut reader = bcf::Reader::new(bcf_bytes.as_slice());
    let read_header = reader.read_header().unwrap();
    let dicts = BcfDicts::new(&read_header).unwrap();
    assert_eq!(dicts.contig_id("chr1"), Some(0));
    assert_eq!(dicts.contig_id("chr2"), Some(1));
    assert_eq!(dicts.contig_name(0), Some("chr1"));
    assert_eq!(
        dicts.string_name(dicts.string_id("DP").unwrap()),
        Some("DP")
    );

    let dp_id = dicts.string_id("DP").unwrap();
    let big_id = dicts.string_id("BIG").unwrap();
    let af_id = dicts.string_id("AF").unwrap();
    let note_id = dicts.string_id("NOTE").unwrap();
    let db_id = dicts.string_id("DB").unwrap();
    let gt_id = dicts.string_id("GT").unwrap();
    let ad_id = dicts.string_id("AD").unwrap();
    let gq_id = dicts.string_id("GQ").unwrap();
    let ft_id = dicts.string_id("FT").unwrap();

    // Record 0: rich multi-allelic record with all typed fields.
    {
        let rec = reader.read_record_ref().unwrap().unwrap();
        assert_eq!(rec.contig_id(), 0);
        assert_eq!(rec.pos_0based(), 99);
        assert_eq!(rec.pos_1based(), 100);
        assert_eq!(rec.rlen(), 1);
        assert_eq!(rec.qual(), Some(42.5));
        assert_eq!(rec.n_allele(), 3);
        assert_eq!(rec.n_info(), 5);
        assert_eq!(rec.n_fmt(), 5);
        assert_eq!(rec.n_sample(), 4);
        assert!(!rec.shared_bytes().is_empty());
        assert!(!rec.indiv_bytes().is_empty());

        assert_eq!(rec.id_bytes(), b"rs123");
        assert_eq!(rec.id(), "rs123");
        assert_eq!(rec.ref_allele_bytes(), b"A");
        assert_eq!(rec.ref_allele(), "A");
        let alts: Vec<&[u8]> = rec.alt_alleles().collect();
        assert_eq!(alts, vec![&b"G"[..], &b"T"[..]]);

        let filter_names: Vec<&str> = rec
            .filter_ids()
            .map(|id| dicts.string_name(id).unwrap())
            .collect();
        assert_eq!(filter_names, vec!["LowQual", "LowDP"]);

        // INFO checks.
        let dp = rec.info_raw(dp_id).unwrap();
        assert_eq!(dp.bcf_type(), BcfType::Int8);
        assert_eq!(dp.as_i8(), Some(25));
        assert_eq!(dp.as_i16(), Some(25));
        assert_eq!(dp.as_i32(), Some(25));

        let big = rec.info_raw(big_id).unwrap();
        assert_eq!(big.bcf_type(), BcfType::Int32);
        assert_eq!(big.as_i8(), None);
        assert_eq!(big.as_i32(), Some(70_000));

        let af = rec.info_raw(af_id).unwrap();
        assert_eq!(af.bcf_type(), BcfType::Float);
        assert_eq!(af.as_f32(), Some(0.25));
        assert_eq!(af.float_value(1), Some(0.5));
        let af_vals: Vec<Option<f32>> = af.floats().collect();
        assert_eq!(af_vals, vec![Some(0.25), Some(0.5)]);

        let note = rec.info_raw(note_id).unwrap();
        assert_eq!(note.bcf_type(), BcfType::Char);
        assert_eq!(note.as_str(), Some("hello"));

        let db = rec.info_raw(db_id).unwrap();
        assert_eq!(db.bcf_type(), BcfType::Missing);
        assert_eq!(rec.info_iter().count(), 5);

        // FORMAT checks.
        assert_eq!(rec.format_iter().count(), 5);

        let gt = rec.format_raw(gt_id).unwrap();
        assert_eq!(gt.n_sample(), 4);
        assert_eq!(gt.as_genotypes().len(), 4);

        // s1: 0|1
        let g0 = gt.genotype(0).unwrap();
        assert_eq!(g0.ploidy(), 2);
        assert!(g0.is_phased());
        assert!(!g0.is_all_missing());
        assert_eq!(
            g0.alleles().collect::<Vec<_>>(),
            vec![
                BcfAllele {
                    index: Some(0),
                    phased: true
                },
                BcfAllele {
                    index: Some(1),
                    phased: true
                },
            ]
        );
        assert_eq!(g0.to_genotype().unwrap(), Genotype::parse("0|1").unwrap());

        // s2: ./.
        let g1 = gt.genotype(1).unwrap();
        assert_eq!(g1.ploidy(), 2);
        assert!(g1.is_all_missing());
        assert!(!g1.is_phased());
        assert_eq!(g1.to_genotype().unwrap(), Genotype::parse("./.").unwrap());

        // s3: |0/2 (VCF 4.4 explicit leading `|`)
        let g2 = gt.genotype(2).unwrap();
        assert_eq!(
            g2.alleles().collect::<Vec<_>>(),
            vec![
                BcfAllele {
                    index: Some(0),
                    phased: true
                },
                BcfAllele {
                    index: Some(2),
                    phased: false
                },
            ]
        );
        let parsed_g2 = g2.to_genotype().unwrap();
        assert_eq!(parsed_g2, Genotype::parse("|0/2").unwrap());
        assert_eq!(parsed_g2.alleles()[0].phasing, Phasing::Phased);
        assert_eq!(parsed_g2.alleles()[1].phasing, Phasing::Unphased);

        // s4: haploid `1` (padded with end-of-vector)
        let g3 = gt.genotype(3).unwrap();
        assert_eq!(g3.ploidy(), 1);
        assert_eq!(
            g3.alleles().collect::<Vec<_>>(),
            vec![BcfAllele {
                index: Some(1),
                phased: true
            }]
        );
        assert_eq!(g3.to_genotype().unwrap(), Genotype::parse("1").unwrap());

        // FORMAT DP (int16 because s3 has 300).
        let f_dp = rec.format_raw(dp_id).unwrap();
        assert_eq!(f_dp.as_i32(0), Some(10));
        assert_eq!(f_dp.as_i32(1), None);
        assert_eq!(f_dp.as_i32(2), Some(300));
        assert_eq!(f_dp.as_i16(2), Some(300));
        assert_eq!(f_dp.as_i32(3), Some(5));

        // FORMAT AD (multi-value int per sample).
        let f_ad = rec.format_raw(ad_id).unwrap();
        assert_eq!(f_ad.int_value(0, 0), Some(6));
        assert_eq!(f_ad.int_value(0, 1), Some(4));
        assert_eq!(f_ad.int_value(0, 2), Some(0));
        assert_eq!(
            f_ad.sample_value(2).unwrap().ints().collect::<Vec<_>>(),
            vec![Some(10), None, Some(20)]
        );

        // FORMAT GQ (float).
        let f_gq = rec.format_raw(gq_id).unwrap();
        assert_eq!(f_gq.as_f32(0), Some(99.5));
        assert_eq!(f_gq.as_f32(1), None);
        assert_eq!(f_gq.float_value(2, 0), Some(12.25));
        assert_eq!(f_gq.as_f32(3), Some(40.0));

        // FORMAT FT (string).
        let f_ft = rec.format_raw(ft_id).unwrap();
        assert_eq!(f_ft.as_str(0), Some("PASS"));
        assert_eq!(f_ft.as_str(2), Some("FAIL"));
        assert_eq!(f_ft.as_str(3), Some("OK"));

        // Conversion to text VCF Record matches original line verbatim.
        let mut vcf_rec = Record::default();
        rec.to_vcf_record_into(&dicts, &mut vcf_rec).unwrap();
        assert_eq!(vcf_rec.as_str(), lines[0]);
    }

    // Record 1: telomere POS 0, missing QUAL/FILTER/INFO/ALT, triploid mixed phasing `0|1/2`.
    {
        let rec = reader.read_record_ref().unwrap().unwrap();
        assert_eq!(rec.contig_id(), 1);
        assert_eq!(rec.pos_0based(), -1);
        assert_eq!(rec.pos_1based(), 0);
        assert_eq!(rec.qual(), None);
        assert_eq!(rec.id(), "");
        assert_eq!(rec.alt_alleles().count(), 0);
        assert_eq!(rec.filter_ids().count(), 0);
        assert_eq!(rec.n_info(), 0);

        let gt = rec.format_raw(gt_id).unwrap();
        assert_eq!(
            gt.genotype(0).unwrap().to_genotype().unwrap(),
            Genotype::parse("0|1/2").unwrap()
        );
        assert_eq!(
            gt.genotype(1).unwrap().to_genotype().unwrap(),
            Genotype::parse(".").unwrap()
        );

        let mut vcf_rec = Record::default();
        rec.to_vcf_record_into(&dicts, &mut vcf_rec).unwrap();
        assert_eq!(vcf_rec.as_str(), lines[1]);
    }

    // Record 2: rlen derived from INFO END.
    {
        let rec = reader.read_record_ref().unwrap().unwrap();
        assert_eq!(rec.pos_1based(), 500);
        assert_eq!(rec.rlen(), 21);
        let mut vcf_rec = Record::default();
        rec.to_vcf_record_into(&dicts, &mut vcf_rec).unwrap();
        assert_eq!(vcf_rec.as_str(), lines[2]);
    }

    assert!(reader.read_record_ref().unwrap().is_none());
}

#[test]
fn bcf_for_each_record_ref_matches_sequential_read_record() {
    let vcf = generated_vcf(42, 400);
    let mut vcf_reader = Reader::new(vcf.as_slice());
    let header = vcf_reader.read_header().unwrap();
    let expected: Vec<Record> = vcf_reader.records().collect::<io::Result<_>>().unwrap();

    let mut writer = bcf::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    for r in &expected {
        writer.write_record(r).unwrap();
    }
    let bcf_data = writer.finish().unwrap();

    let mut seq = bcf::Reader::new(bcf_data.as_slice());
    let h = seq.read_header().unwrap();
    let seq_records: Vec<Record> = seq.records().collect::<io::Result<_>>().unwrap();

    let mut zc = bcf::Reader::new(bcf_data.as_slice());
    zc.read_header().unwrap();
    let dicts = BcfDicts::new(&h).unwrap();
    let mut converted = Vec::new();
    let mut reusable = Record::default();
    zc.for_each_record_ref(|rec| {
        rec.to_vcf_record_into(&dicts, &mut reusable)?;
        converted.push(reusable.clone());
        Ok(())
    })
    .unwrap();

    assert_eq!(converted, seq_records);
}

#[cfg(feature = "rayon")]
#[test]
fn bcf_parallel_reader_matches_sequential_including_multi_block_records() {
    let dir = TempDir::new("bcf-parallel");
    let header = Header::parse(
        concat!(
            "##fileformat=VCFv4.3\n",
            "##contig=<ID=chr1,length=10000000>\n",
            "##contig=<ID=chr2,length=10000000>\n",
            "##INFO=<ID=PAYLOAD,Number=1,Type=String,Description=\"Large string\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n",
        )
        .as_bytes(),
    )
    .unwrap();

    // Include records larger than 64 KiB so BCF records span multiple BGZF blocks.
    let big_str = "X".repeat(140_000);
    let mut lines = Vec::new();
    for i in 0..600u64 {
        let chrom = if i < 300 { "chr1" } else { "chr2" };
        let pos = (i % 300) * 10 + 1;
        if i == 10 || i == 250 || i == 450 {
            lines.push(format!(
                "{chrom}\t{pos}\tid{i}\tA\tG\t50\tPASS\tPAYLOAD={big_str}\tGT\t0|1\t1/1"
            ));
        } else {
            lines.push(format!(
                "{chrom}\t{pos}\tid{i}\tA\tC\t30\tPASS\tPAYLOAD=small_{i}\tGT\t0/0\t0|1"
            ));
        }
    }
    let line_refs: Vec<&str> = lines.iter().map(String::as_str).collect();
    let bgzf_bcf = encode_bcf(&header, &line_refs, true);
    let plain_bcf = encode_bcf(&header, &line_refs, false);

    let bgzf_path = dir.path("multi.bcf");
    let plain_path = dir.path("plain.bcf");
    std::fs::write(&bgzf_path, &bgzf_bcf).unwrap();
    std::fs::write(&plain_path, &plain_bcf).unwrap();

    let mut seq_reader = bcf::Reader::new(bgzf_bcf.as_slice());
    seq_reader.read_header().unwrap();
    let mut expected: Vec<(i32, u64, String)> = seq_reader
        .records()
        .map(|r| {
            let r = r.unwrap();
            let cid = if r.chromosome() == "chr1" { 0 } else { 1 };
            (cid, r.position().unwrap(), r.as_str().to_owned())
        })
        .collect();
    expected.sort();

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();

    let run_check = |reader: bcf::ParallelReader, use_custom_pool: bool| {
        let dicts = BcfDicts::new(reader.header()).unwrap();
        let collected = Mutex::new(Vec::new());
        let f = |batch: &bcf::BcfBatch| -> io::Result<()> {
            let mut local = Vec::with_capacity(batch.len());
            let mut vcf_rec = Record::default();
            for rec in batch.iter() {
                rec.to_vcf_record_into(&dicts, &mut vcf_rec)?;
                local.push((
                    rec.contig_id(),
                    rec.pos_1based(),
                    vcf_rec.as_str().to_owned(),
                ));
            }
            collected.lock().unwrap().extend(local);
            Ok(())
        };
        if use_custom_pool {
            reader.par_for_each_batch_on_pool(&pool, f).unwrap();
        } else {
            reader.par_for_each_batch(f).unwrap();
        }
        let mut got = collected.into_inner().unwrap();
        got.sort();
        assert_eq!(got, expected);
    };

    // Test all four combinations: BGZF file, BGZF stream, plain file, plain stream.
    let mut r1 = bcf::ParallelReader::from_path(&bgzf_path).unwrap();
    r1.set_batch_bytes(64 * 1024);
    run_check(r1, true);

    let mut r2 = bcf::ParallelReader::from_reader(Cursor::new(bgzf_bcf.clone())).unwrap();
    r2.set_batch_bytes(64 * 1024);
    run_check(r2, false);

    let r3 = bcf::ParallelReader::from_path(&plain_path).unwrap();
    run_check(r3, true);

    let r4 = bcf::ParallelReader::from_reader(Cursor::new(plain_bcf)).unwrap();
    run_check(r4, true);

    // Empty BCF (0 records).
    let empty_bcf = encode_bcf(&header, &[], true);
    let empty_reader = bcf::ParallelReader::from_reader(Cursor::new(empty_bcf)).unwrap();
    let count = std::sync::atomic::AtomicUsize::new(0);
    empty_reader
        .par_for_each_batch_on_pool(&pool, |batch| {
            count.fetch_add(batch.len(), std::sync::atomic::Ordering::Relaxed);
            Ok(())
        })
        .unwrap();
    assert_eq!(count.load(std::sync::atomic::Ordering::Relaxed), 0);

    // Truncated uncompressed BCF returns UnexpectedEof.
    let mut trunc = encode_bcf(&header, &line_refs[..2], false);
    trunc.truncate(trunc.len() - 5);
    let trunc_reader = bcf::ParallelReader::from_reader(Cursor::new(trunc)).unwrap();
    let err = trunc_reader
        .par_for_each_batch_on_pool(&pool, |_| Ok(()))
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
}

#[cfg(feature = "rayon")]
#[test]
fn vcf_parallel_reader_matches_sequential_plain_bgzf_and_gzip() {
    let dir = TempDir::new("vcf-parallel");
    let mut vcf = generated_vcf(99, 2_000);
    // Append a very long line spanning BGZF blocks and omit trailing newline on the final line.
    let long_info = format!("NOTE={}", "Z".repeat(90_000));
    vcf.extend_from_slice(
        format!("chr2\t9999999\tlong1\tA\tG\t60\tPASS\t{long_info}\tGT\t0|1\t1/1\t0/0\t./.\n")
            .as_bytes(),
    );
    vcf.extend_from_slice(b"chr2\t9999999\tlast\tC\tT\t.\tPASS\t.\tGT\t0/1\t0/0\t1/1\t0|1");

    let mut bgzf_w = okazaki_bgzf::Writer::new(Vec::new());
    bgzf_w.write_all(&vcf).unwrap();
    let bgzf_vcf = bgzf_w.finish().unwrap();

    let mut gz_w = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    gz_w.write_all(&vcf).unwrap();
    let gz_vcf = gz_w.finish().unwrap();

    let plain_path = dir.path("test.vcf");
    let bgzf_path = dir.path("test.vcf.gz");
    let gz_path = dir.path("plain_gz.vcf.gz");
    std::fs::write(&plain_path, &vcf).unwrap();
    std::fs::write(&bgzf_path, &bgzf_vcf).unwrap();
    std::fs::write(&gz_path, &gz_vcf).unwrap();

    let mut seq = Reader::new(vcf.as_slice());
    let expected_header = seq.read_header().unwrap();
    let mut expected: Vec<String> = seq
        .records()
        .map(|r| r.unwrap().as_str().to_owned())
        .collect();
    expected.sort();

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();

    let run_check = |reader: okazaki_vcf::ParallelReader, use_pool: bool| {
        assert_eq!(reader.header().samples(), expected_header.samples());
        let collected = Mutex::new(Vec::new());
        let f = |batch: &okazaki_vcf::RecordBatch| -> io::Result<()> {
            let local: Vec<String> = batch.iter().map(|r| r.as_str().to_owned()).collect();
            collected.lock().unwrap().extend(local);
            Ok(())
        };
        if use_pool {
            reader.par_for_each_batch_on_pool(&pool, f).unwrap();
        } else {
            reader.par_for_each_batch(f).unwrap();
        }
        let mut got = collected.into_inner().unwrap();
        got.sort();
        assert_eq!(got, expected);
    };

    let mut r1 = okazaki_vcf::ParallelReader::from_path(&plain_path).unwrap();
    r1.set_batch_bytes(64 * 1024);
    run_check(r1, true);

    let mut r2 = okazaki_vcf::ParallelReader::from_path(&bgzf_path).unwrap();
    r2.set_batch_bytes(64 * 1024);
    run_check(r2, false);

    let mut r3 = okazaki_vcf::ParallelReader::from_reader(Cursor::new(bgzf_vcf)).unwrap();
    r3.set_batch_bytes(64 * 1024);
    run_check(r3, true);

    let r4 = okazaki_vcf::ParallelReader::from_path(&gz_path).unwrap();
    run_check(r4, true);

    let r5 = okazaki_vcf::ParallelReader::from_reader(Cursor::new(vcf)).unwrap();
    run_check(r5, true);

    // Malformed VCF line returns InvalidData.
    let bad =
        b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t10\tonly3\n";
    let bad_reader = okazaki_vcf::ParallelReader::from_reader(Cursor::new(bad.to_vec())).unwrap();
    let err = bad_reader
        .par_for_each_batch_on_pool(&pool, |_| Ok(()))
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

/// Batches carry their position in the stream, and a scan reports the error of the earliest
/// failing batch whichever thread finishes first.
#[cfg(feature = "rayon")]
#[test]
fn parallel_batches_carry_stream_order_and_report_the_earliest_error() {
    let vcf = generated_vcf(17, 6_000);
    let mut reader = Reader::new(vcf.as_slice());
    let header = reader.read_header().unwrap();
    let expected: Vec<String> = reader
        .records()
        .map(|r| r.unwrap().as_str().to_owned())
        .collect();
    let mut bcf_writer = bcf::Writer::new(Vec::new());
    bcf_writer.write_header(&header).unwrap();
    for line in &expected {
        bcf_writer
            .write_record(&Record::parse(line).unwrap())
            .unwrap();
    }
    let bcf_data = bcf_writer.finish().unwrap();
    let dicts = BcfDicts::new(&header).unwrap();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();

    // Sorting the batches by sequence restores the records in stream order.
    let in_order = |mut batches: Vec<(u64, Vec<String>)>| {
        batches.sort_by_key(|b| b.0);
        assert!(batches.len() > 3, "{} batches", batches.len());
        let sequences: Vec<u64> = batches.iter().map(|b| b.0).collect();
        assert_eq!(sequences, (0..batches.len() as u64).collect::<Vec<_>>());
        let lines: Vec<String> = batches.into_iter().flat_map(|b| b.1).collect();
        assert_eq!(lines, expected);
    };
    let vcf_reader = || {
        let mut r = okazaki_vcf::ParallelReader::from_reader(Cursor::new(vcf.clone())).unwrap();
        r.set_batch_bytes(64 * 1024);
        r
    };
    let bcf_reader = || {
        let mut r = bcf::ParallelReader::from_reader(Cursor::new(bcf_data.clone())).unwrap();
        r.set_batch_bytes(64 * 1024);
        r
    };

    let batches = Mutex::new(Vec::new());
    vcf_reader()
        .par_for_each_batch_on_pool(&pool, |b| {
            let lines = b.iter().map(|r| r.as_str().to_owned()).collect();
            batches.lock().unwrap().push((b.sequence(), lines));
            Ok(())
        })
        .unwrap();
    in_order(batches.into_inner().unwrap());

    let batches = Mutex::new(Vec::new());
    bcf_reader()
        .par_for_each_batch_on_pool(&pool, |b| {
            let mut record = Record::default();
            let mut lines = Vec::new();
            for rec in b.iter() {
                rec.to_vcf_record_into(&dicts, &mut record)?;
                lines.push(record.as_str().to_owned());
            }
            batches.lock().unwrap().push((b.sequence(), lines));
            Ok(())
        })
        .unwrap();
    in_order(batches.into_inner().unwrap());

    // Every batch from the second on fails; the error of batch 1 is reported.
    let fail = |sequence: u64| -> io::Result<()> {
        if sequence >= 1 {
            // Later batches fail sooner, so they often finish before batch 1.
            if sequence == 1 {
                std::thread::sleep(std::time::Duration::from_millis(20));
            }
            Err(io::Error::other(format!("batch {sequence}")))
        } else {
            Ok(())
        }
    };
    for _ in 0..5 {
        let err = vcf_reader()
            .par_for_each_batch_on_pool(&pool, |b| fail(b.sequence()))
            .unwrap_err();
        assert_eq!(err.to_string(), "batch 1");
        let err = bcf_reader()
            .par_for_each_batch_on_pool(&pool, |b| fail(b.sequence()))
            .unwrap_err();
        assert_eq!(err.to_string(), "batch 1");
    }
}
