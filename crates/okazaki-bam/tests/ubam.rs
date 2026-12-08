//! uBAM workflows checked against samtools 1.24. The expected outputs were produced by running
//! samtools on the same inputs (see the comment of each test).

use std::fs;
use std::io::{self, Cursor};
use std::path::{Path, PathBuf};

#[cfg(feature = "fastq")]
use okazaki_bam::ubam::FastqToUbam;
use okazaki_bam::ubam::{BamToFastq, CopyTags, ReadNameSuffix, SplitBy, SplitFileNames};
use okazaki_bam::{Record, RecordBuilder, Writer};
use okazaki_sam::{AuxArrayBuf, AuxValueBuf, Flags, FormatSam, Header, Tag};

/// The `t.sam` used for the samtools runs: two mates, two READ_OTHER reads (one reverse, one
/// without qualities) and an unpaired READ1, with read group IDs `B/x` and `B_x`.
const T_SAM: &str = "@HD\tVN:1.6\tSO:unsorted\n@RG\tID:A\n@RG\tID:B/x\n@RG\tID:B_x\n\
p1\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRG:Z:A\tXa:i:1\tBC:Z:AAA\n\
p1\t141\t*\t0\t0\t*\t*\t0\t0\tGGCC\t5555\tRG:Z:A\tBC:Z:CCC\tXa:i:2\n\
u1\t4\t*\t0\t0\t*\t*\t0\t0\tAACC\t*\tRG:Z:B/x\n\
u2\t20\t*\t0\t0\t*\t*\t0\t0\tAACG\tABCD\tRG:Z:B_x\tXa:i:3\n\
p3\t77\t*\t0\t0\t*\t*\t0\t0\tTTTT\tIIII\n";

/// The `s.sam` used for the `samtools split` runs.
const S_SAM: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:100\n@RG\tID:A\tSM:s1\n\
@RG\tID:B\tSM:s2\n@PG\tID:x\tPN:x\n@CO\thello\n\
a\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRG:Z:A\n\
b\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRG:Z:B\n\
c\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n";

/// The `in.fq` used for the `samtools import` runs.
#[cfg(feature = "fastq")]
const IN_FQ: &str = "@r1\tRG:Z:rgA\trq:f:0.995\nACGTacgt\n+\nIIIIIIII\n\
@r2/1 1:N:0:ATCACG\nGGGG\n+\n5555\n@r3 BC:Z:AAA\tXa:i:300\nGG\n+\n55\n";

struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let dir =
            std::env::temp_dir().join(format!("okazaki-ubam-test-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn write_bam(sam: &str, path: &Path) {
    let mut reader = okazaki_sam::Reader::new(Cursor::new(sam.as_bytes()));
    let header = reader.read_header().unwrap();
    let mut writer = Writer::from_path(path).unwrap();
    writer.write_header(&header).unwrap();
    let mut rec = okazaki_sam::Record::new();
    while reader.read_record(&mut rec).unwrap() {
        let bam = RecordBuilder::from_sam_record(&rec, &header)
            .unwrap()
            .build()
            .unwrap();
        writer.write_record(bam.as_ref()).unwrap();
    }
    writer.finish().unwrap();
}

/// Reads a BAM file as SAM text: the header lines and the record lines.
fn read_sam(path: &Path) -> (String, Vec<String>) {
    let (mut reader, header) = okazaki_bam::open(path).unwrap();
    let mut rec = Record::default();
    let mut lines = Vec::new();
    while reader.read_record(&mut rec).unwrap() {
        let mut line = Vec::new();
        rec.as_ref().format_sam_into(&header, &mut line).unwrap();
        line.pop();
        lines.push(String::from_utf8(line).unwrap());
    }
    (String::from_utf8(header.to_sam_text()).unwrap(), lines)
}

fn read(path: &Path) -> String {
    fs::read_to_string(path).unwrap()
}

#[test]
fn fastq_single_output_matches_samtools_fastq() {
    // samtools fastq -T RG,Xa,BC t.bam
    let dir = TempDir::new("fq-single");
    let bam = dir.path("t.bam");
    write_bam(T_SAM, &bam);
    let out = dir.path("out.fq");
    let counts = BamToFastq::new()
        .tags(["RG", "Xa", "BC"])
        .run(&bam, &out)
        .unwrap();
    assert_eq!(
        read(&out),
        "@p1/1\tRG:Z:A\tXa:i:1\tBC:Z:AAA\nACGT\n+\nIIII\n\
         @p1/2\tRG:Z:A\tBC:Z:CCC\tXa:i:2\nGGCC\n+\n5555\n\
         @u1\tRG:Z:B/x\nAACC\n+\nBBBB\n\
         @u2\tRG:Z:B_x\tXa:i:3\nCGTT\n+\nDCBA\n\
         @p3/1\nTTTT\n+\nIIII\n"
    );
    assert_eq!(
        (
            counts.written,
            counts.pairs,
            counts.singletons,
            counts.other
        ),
        (5, 1, 1, 2)
    );

    // samtools fastq -n / -N
    let never = BamToFastq::new()
        .read_name_suffix(ReadNameSuffix::Never)
        .run(&bam, &out)
        .unwrap();
    assert_eq!(never.written, 5);
    assert!(read(&out).starts_with("@p1\nACGT\n"));
}

#[test]
fn fastq_paired_outputs_match_samtools_fastq() {
    // samtools fastq -1 o1 -2 o2 -s os -0 o0 t.bam
    let dir = TempDir::new("fq-paired");
    let bam = dir.path("t.bam");
    write_bam(T_SAM, &bam);
    let (r1, r2, s, o) = (
        dir.path("o1.fq"),
        dir.path("o2.fq"),
        dir.path("os.fq"),
        dir.path("o0.fq"),
    );
    let counts = BamToFastq::new()
        .singletons_path(&s)
        .other_path(&o)
        .run_paired(&bam, &r1, &r2)
        .unwrap();
    assert_eq!(read(&r1), "@p1\nACGT\n+\nIIII\n");
    assert_eq!(read(&r2), "@p1\nGGCC\n+\n5555\n");
    assert_eq!(read(&s), "@p3\nTTTT\n+\nIIII\n");
    assert_eq!(read(&o), "@u1\nAACC\n+\nBBBB\n@u2\nCGTT\n+\nDCBA\n");
    assert_eq!((counts.pairs, counts.singletons, counts.other), (1, 1, 2));

    // samtools fastq -1 o1 -2 o2 t.bam: singletons go to R1/R2, other reads are not written.
    let counts = BamToFastq::new().run_paired(&bam, &r1, &r2).unwrap();
    assert_eq!(read(&r1), "@p1\nACGT\n+\nIIII\n@p3\nTTTT\n+\nIIII\n");
    assert_eq!(read(&r2), "@p1\nGGCC\n+\n5555\n");
    assert_eq!((counts.written, counts.other), (3, 2));
}

#[test]
fn fastq_gz_output_is_bgzf() {
    let dir = TempDir::new("fq-gz");
    let bam = dir.path("t.bam");
    write_bam(T_SAM, &bam);
    let out = dir.path("out.fq.gz");
    BamToFastq::new().run(&bam, &out).unwrap();
    let bytes = fs::read(&out).unwrap();
    assert!(okazaki_bgzf::is_bgzf(&bytes));
}

#[test]
fn in_memory_collation_pairs_distant_mates_in_input_order() {
    let sam = "@HD\tVN:1.6\n\
a\t65\t*\t0\t0\t*\t*\t0\t0\tAC\tII\n\
b\t65\t*\t0\t0\t*\t*\t0\t0\tGG\tII\n\
c\t129\t*\t0\t0\t*\t*\t0\t0\tTT\tII\n\
a\t129\t*\t0\t0\t*\t*\t0\t0\tCC\tII\n\
d\t129\t*\t0\t0\t*\t*\t0\t0\tAA\tII\n";
    let dir = TempDir::new("fq-collate");
    let bam = dir.path("c.bam");
    write_bam(sam, &bam);
    let (r1, r2, s) = (dir.path("1.fq"), dir.path("2.fq"), dir.path("s.fq"));
    for _ in 0..3 {
        let counts = BamToFastq::new()
            .collate_in_memory(true)
            .singletons_path(&s)
            .run_paired(&bam, &r1, &r2)
            .unwrap();
        assert_eq!((counts.pairs, counts.singletons), (1, 3));
        assert_eq!(read(&r1), "@a\nAC\n+\nII\n");
        assert_eq!(read(&r2), "@a\nCC\n+\nII\n");
        assert_eq!(read(&s), "@b\nGG\n+\nII\n@c\nTT\n+\nII\n@d\nAA\n+\nII\n");
    }
    // Without in-memory collation the mates of `a` are not adjacent and are not paired.
    let counts = BamToFastq::new()
        .singletons_path(&s)
        .run_paired(&bam, &r1, &r2)
        .unwrap();
    assert_eq!((counts.pairs, counts.singletons), (0, 5));
}

#[cfg(feature = "fastq")]
#[test]
fn import_matches_samtools_import() {
    // samtools import -T '*' -0 in.fq
    let dir = TempDir::new("import");
    let fq = dir.path("in.fq");
    fs::write(&fq, IN_FQ).unwrap();
    let bam = dir.path("in.bam");
    assert_eq!(FastqToUbam::new().run(&fq, &bam).unwrap().records, 3);
    let (header, lines) = read_sam(&bam);
    assert_eq!(header, "@HD\tVN:1.6\tSO:unsorted\tGO:query\n");
    assert_eq!(
        lines,
        [
            "r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGT\tIIIIIIII\tRG:Z:rgA\trq:f:0.995",
            "r2\t77\t*\t0\t0\t*\t*\t0\t0\tGGGG\t5555",
            "r3\t4\t*\t0\t0\t*\t*\t0\t0\tGG\t55\tBC:Z:AAA\tXa:i:300",
        ]
    );

    // samtools import -i -T '*' -0 in.fq
    FastqToUbam::new().casava(true).run(&fq, &bam).unwrap();
    assert_eq!(
        read_sam(&bam).1[1],
        "r2\t77\t*\t0\t0\t*\t*\t0\t0\tGGGG\t5555\tBC:Z:ATCACG"
    );

    // samtools import -0 in.fq
    FastqToUbam::new().no_comment_tags().run(&fq, &bam).unwrap();
    assert_eq!(
        read_sam(&bam).1[0],
        "r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGT\tIIIIIIII"
    );
}

#[cfg(feature = "fastq")]
#[test]
fn import_reads_plain_gzip_and_wrapped_records() {
    // `gzip -n` of IN_FQ.
    const IN_FQ_GZ: [u8; 107] = [
        0x1f, 0x8b, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03, 0x73, 0x28, 0x32, 0xe4, 0x0c,
        0x72, 0xb7, 0x8a, 0xb2, 0x2a, 0x4a, 0x77, 0xe4, 0x2c, 0x2a, 0xb4, 0x4a, 0xb3, 0x32, 0xd0,
        0xb3, 0xb4, 0x34, 0xe5, 0x72, 0x74, 0x76, 0x0f, 0x49, 0x4c, 0x4e, 0x2f, 0xe1, 0xd2, 0xe6,
        0xf2, 0x84, 0x02, 0x2e, 0x87, 0x22, 0x23, 0x7d, 0x43, 0x05, 0x43, 0x2b, 0x3f, 0x2b, 0x03,
        0x2b, 0xc7, 0x10, 0x67, 0xa0, 0x12, 0x2e, 0x77, 0x20, 0x00, 0x2a, 0x31, 0x05, 0x02, 0xa0,
        0xb4, 0xb1, 0x82, 0x93, 0x33, 0xd0, 0x28, 0x47, 0x47, 0x47, 0xce, 0x88, 0x44, 0xab, 0x4c,
        0x2b, 0x63, 0x03, 0x03, 0x2e, 0xa8, 0x3c, 0x17, 0x00, 0x05, 0x17, 0x7d, 0x6b, 0x69, 0x00,
        0x00, 0x00,
    ];
    let dir = TempDir::new("import-gz");
    let gz = dir.path("in.fq.gz");
    fs::write(&gz, IN_FQ_GZ).unwrap();
    let bam = dir.path("in.bam");
    assert_eq!(FastqToUbam::new().run(&gz, &bam).unwrap().records, 3);
    assert_eq!(
        read_sam(&bam).1[2],
        "r3\t4\t*\t0\t0\t*\t*\t0\t0\tGG\t55\tBC:Z:AAA\tXa:i:300"
    );

    let wrapped = dir.path("wrapped.fq");
    fs::write(&wrapped, "@w\nACG\nT\n+\nII\nII\n").unwrap();
    FastqToUbam::new().run(&wrapped, &bam).unwrap();
    assert_eq!(read_sam(&bam).1, ["w\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII"]);

    let bad = dir.path("bad.fq");
    fs::write(&bad, "@b\nAC\n+\nI\x1f\n").unwrap();
    let err = FastqToUbam::new().run(&bad, &bam).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

#[cfg(feature = "fastq")]
#[test]
fn import_paired_files_matches_samtools_import() {
    // samtools import -T '*' -1 r1.fq -2 r2.fq
    let dir = TempDir::new("import-paired");
    let (r1, r2) = (dir.path("r1.fq"), dir.path("r2.fq"));
    fs::write(&r1, "@p1\tBC:Z:AAA\nACGT\n+\nIIII\n").unwrap();
    fs::write(&r2, "@p1\tBC:Z:CCC\nGGCC\n+\n5555\n").unwrap();
    let bam = dir.path("p.bam");
    let n = FastqToUbam::new()
        .read_group("rg1", [(*b"SM", b"s1".to_vec())])
        .run_paired(&r1, &r2, &bam)
        .unwrap();
    assert_eq!(n.records, 2);
    let (header, lines) = read_sam(&bam);
    assert_eq!(
        header,
        "@HD\tVN:1.6\tSO:unsorted\tGO:query\n@RG\tID:rg1\tSM:s1\n"
    );
    assert_eq!(
        lines,
        [
            "p1\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tBC:Z:AAA\tRG:Z:rg1",
            "p1\t141\t*\t0\t0\t*\t*\t0\t0\tGGCC\t5555\tBC:Z:CCC\tRG:Z:rg1",
        ]
    );

    fs::write(&r2, "").unwrap();
    let err = FastqToUbam::new().run_paired(&r1, &r2, &bam).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

/// A paired uBAM with per-mate tags and its aligned records: R1 forward, R2 reverse and a
/// hard-clipped supplementary alignment of R2.
fn paired_inputs(dir: &TempDir) -> (PathBuf, PathBuf) {
    let ubam = dir.path("u.bam");
    let mut header = Header::new();
    header
        .add_read_group("ubamRG", [(*b"SM", b"s".to_vec())])
        .unwrap();
    let mut writer = Writer::from_path(&ubam).unwrap();
    writer.write_header(&header).unwrap();
    for (flags, xa, oq) in [(77, 1, "ABCD"), (141, 2, "EFGH")] {
        let rec = RecordBuilder::new()
            .set_name("q1")
            .set_flags(Flags::from_bits(flags))
            .set_sequence("ACGT")
            .set_quality_scores([30; 4])
            .set_tag("XA", xa)
            .set_tag("OQ", oq)
            .set_tag("RG", "ubamRG")
            .set_tag("MM", "C+m?,0;")
            .set_tag("ML", vec![200u8])
            .build()
            .unwrap();
        writer.write_record(rec.as_ref()).unwrap();
    }
    writer.finish().unwrap();

    let aligned = dir.path("a.bam");
    let mut header = Header::new();
    header.add_reference("chr1", 1000).unwrap();
    let mut writer = Writer::from_path(&aligned).unwrap();
    writer.write_header(&header).unwrap();
    let cigar = |s: &str| {
        let mut ops = Vec::new();
        okazaki_sam::parse_cigar_into(s.as_bytes(), &mut ops).unwrap();
        ops
    };
    for (flags, seq, cig) in [
        (65, "ACGT", "4M"),
        (145, "ACGT", "4M"),
        (2193, "CG", "1H2M1H"),
    ] {
        let rec = RecordBuilder::new()
            .set_name("q1")
            .set_flags(Flags::from_bits(flags))
            .set_reference_id(Some(0))
            .set_alignment_start(Some(10))
            .set_mapping_quality(Some(60))
            .set_cigar(cigar(cig))
            .set_sequence(seq)
            .set_quality_scores(vec![30; seq.len()])
            .build()
            .unwrap();
        writer.write_record(rec.as_ref()).unwrap();
    }
    writer.finish().unwrap();
    (ubam, aligned)
}

#[test]
fn copy_tags_keeps_each_mates_tags_and_fixes_orientation() {
    let dir = TempDir::new("copy");
    let (ubam, aligned) = paired_inputs(&dir);
    let out = dir.path("out.bam");
    for same_order in [false, true] {
        let counts = CopyTags::new()
            .same_order(same_order)
            .run(&ubam, &aligned, &out)
            .unwrap();
        assert_eq!((counts.records, counts.tagged, counts.unmatched), (3, 3, 0));
        let (header, lines) = read_sam(&out);
        assert!(header.contains("@RG\tID:ubamRG\tSM:s\n"), "{header}");
        assert_eq!(
            lines,
            [
                "q1\t65\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\t????\tXA:i:1\tOQ:Z:ABCD\tRG:Z:ubamRG\t\
                 MM:Z:C+m?,0;\tML:B:C,200\tMN:i:4",
                "q1\t145\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\t????\tXA:i:2\tOQ:Z:HGFE\tRG:Z:ubamRG\t\
                 MM:Z:C+m?,0;\tML:B:C,200\tMN:i:4",
                "q1\t2193\tchr1\t10\t60\t1H2M1H\t*\t0\t0\tCG\t??\tXA:i:2\tRG:Z:ubamRG\t\
                 MM:Z:C+m?,0;\tML:B:C,200\tMN:i:4",
            ],
            "same_order {same_order}"
        );
    }
}

#[test]
fn copy_tags_rejects_ambiguous_and_out_of_order_inputs() {
    let dir = TempDir::new("copy-errors");
    let (ubam, aligned) = paired_inputs(&dir);
    let out = dir.path("out.bam");

    // Two uBAM records with the same name and mate flags.
    let dup = dir.path("dup.bam");
    let mut writer = Writer::from_path(&dup).unwrap();
    writer.write_header(&Header::new()).unwrap();
    for _ in 0..2 {
        let rec = RecordBuilder::new().set_name("q1").build().unwrap();
        writer.write_record(rec.as_ref()).unwrap();
    }
    writer.finish().unwrap();
    for same_order in [false, true] {
        let err = CopyTags::new()
            .same_order(same_order)
            .run(&dup, &aligned, &out)
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    // An aligned read missing from the uBAM in step mode.
    let other = dir.path("other.bam");
    let mut writer = Writer::from_path(&other).unwrap();
    writer.write_header(&Header::new()).unwrap();
    let rec = RecordBuilder::new().set_name("zz").build().unwrap();
    writer.write_record(rec.as_ref()).unwrap();
    writer.finish().unwrap();
    let err = CopyTags::new()
        .same_order(true)
        .run(&ubam, &other, &out)
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    let counts = CopyTags::new().run(&ubam, &other, &out).unwrap();
    assert_eq!(counts.unmatched, 1);

    // Only selected tags, overwriting.
    let counts = CopyTags::new()
        .tags(["XA"])
        .run(&ubam, &aligned, &out)
        .unwrap();
    assert_eq!(counts.tagged, 3);
    assert_eq!(
        read_sam(&out).1[0],
        "q1\t65\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\t????\tXA:i:1"
    );
}

#[test]
fn split_by_read_group_matches_samtools_split() {
    // samtools split --no-PG -u un.bam s.bam
    let dir = TempDir::new("split-rg");
    let bam = dir.path("s.bam");
    write_bam(S_SAM, &bam);
    let out = dir.path("out");
    let summary = okazaki_bam::split_by_read_group(&bam, &out).unwrap();
    let a = &summary.outputs[&b"A"[..]];
    assert_eq!(
        (a.path.clone(), a.records, a.index),
        (out.join("s_0.bam"), 1, 0)
    );
    assert_eq!(summary.outputs[&b"B"[..]].path, out.join("s_1.bam"));
    let (header, lines) = read_sam(&a.path);
    assert_eq!(
        header,
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:100\n@RG\tID:A\tSM:s1\n@PG\tID:x\tPN:x\n\
         @CO\thello\n"
    );
    assert_eq!(lines, ["a\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRG:Z:A"]);
    let un = summary.unaccounted.unwrap();
    assert_eq!(un.path, out.join("s_unaccounted.bam"));
    let (header, lines) = read_sam(&un.path);
    assert!(
        header.contains("@RG\tID:A\tSM:s1\n@RG\tID:B\tSM:s2\n"),
        "{header}"
    );
    assert_eq!(lines, ["c\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII"]);
}

#[test]
fn split_by_tag_names_files_safely() {
    // samtools split --no-PG -u un.bam -d Xa -f '%!.%.' t.bam gives 1.bam, 2.bam, 3.bam with
    // the whole header; `-d RG` fails on the value `B/x`.
    let dir = TempDir::new("split-tag");
    let bam = dir.path("t.bam");
    write_bam(T_SAM, &bam);
    let out = dir.path("out");
    let summary = okazaki_bam::split_by_tag(&bam, &out, "Xa").unwrap();
    let names: Vec<_> = summary.outputs.values().map(|o| o.path.clone()).collect();
    assert_eq!(
        names,
        [
            out.join("t_1.bam"),
            out.join("t_2.bam"),
            out.join("t_3.bam")
        ]
    );
    let (header, _) = read_sam(&names[0]);
    assert_eq!(header.matches("@RG").count(), 3);
    assert_eq!(summary.unaccounted.unwrap().records, 2);

    // RG values `B/x` and `B_x` get distinct files; values in the header keep their @RG line.
    let summary = SplitBy::tag(Tag::READ_GROUP).run(&bam, &out).unwrap();
    let bx = &summary.outputs[&b"B/x"[..]];
    let b_x = &summary.outputs[&b"B_x"[..]];
    assert_ne!(bx.path, b_x.path);
    assert_eq!(bx.path, out.join("t_B_x.bam"));
    assert_eq!(b_x.path, out.join("t_B_x_2.bam"));
    assert_eq!((bx.records, b_x.records), (1, 1));
    let (header, _) = read_sam(&bx.path);
    assert_eq!(header.matches("@RG").count(), 1);

    // Values beyond `max_outputs` go to the unaccounted file.
    let summary = SplitBy::tag("Xa")
        .prefix("x")
        .file_names(SplitFileNames::Value)
        .max_outputs(1)
        .run(&bam, &out)
        .unwrap();
    assert_eq!(summary.outputs.len(), 1);
    assert_eq!(summary.unaccounted.unwrap().records, 4);
}

#[cfg(feature = "fastq")]
#[test]
fn stream_forms_work_on_memory() {
    let (n, bam) = FastqToUbam::new()
        .write(Cursor::new(IN_FQ.as_bytes().to_vec()), Vec::new())
        .unwrap();
    assert_eq!(n.records, 3);
    let mut fastq = Vec::new();
    let counts = BamToFastq::new()
        .all_tags()
        .write(Cursor::new(bam.clone()), &mut fastq)
        .unwrap();
    assert_eq!(counts.written, 3);
    assert_eq!(
        String::from_utf8(fastq).unwrap(),
        "@r1\tRG:Z:rgA\trq:f:0.995\nACGTACGT\n+\nIIIIIIII\n@r2/1\nGGGG\n+\n5555\n\
         @r3\tBC:Z:AAA\tXa:i:300\nGG\n+\n55\n"
    );

    let (counts, merged) = CopyTags::new()
        .write(Cursor::new(bam.clone()), Cursor::new(bam), Vec::new())
        .unwrap();
    assert_eq!(counts.records, 3);
    assert!(okazaki_bgzf::is_bgzf(&merged));
}

#[test]
fn per_base_array_tags_are_reversed_on_reverse_records() {
    let dir = TempDir::new("copy-array");
    let ubam = dir.path("u.bam");
    let mut writer = Writer::from_path(&ubam).unwrap();
    writer.write_header(&Header::new()).unwrap();
    let rec = RecordBuilder::new()
        .set_name("r")
        .set_sequence("ACG")
        .set_tag("XQ", vec![1u8, 2, 3])
        .build()
        .unwrap();
    writer.write_record(rec.as_ref()).unwrap();
    writer.finish().unwrap();
    let aligned = dir.path("a.bam");
    let mut writer = Writer::from_path(&aligned).unwrap();
    writer.write_header(&Header::new()).unwrap();
    let rec = RecordBuilder::new()
        .set_name("r")
        .set_flags(Flags::UNMAPPED | Flags::REVERSE_COMPLEMENTED)
        .set_sequence("CGT")
        .build()
        .unwrap();
    writer.write_record(rec.as_ref()).unwrap();
    writer.finish().unwrap();
    let out = dir.path("o.bam");
    CopyTags::new()
        .reverse_tags(["XQ"])
        .run(&ubam, &aligned, &out)
        .unwrap();
    let (mut reader, _) = okazaki_bam::open(&out).unwrap();
    let mut rec = Record::default();
    assert!(reader.read_record(&mut rec).unwrap());
    assert_eq!(
        rec.as_ref()
            .tag_raw("XQ")
            .unwrap()
            .map(|v| v.to_owned_buf()),
        Some(AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![3, 2, 1])))
    );
}

#[cfg(feature = "fastq")]
#[test]
fn barcode_tag_takes_any_tag_key() {
    let dir = TempDir::new("barcode-key");
    let fq = dir.path("in.fq");
    fs::write(&fq, "@r1 1:N:0:ACGT\nGGGG\n+\n5555\n").unwrap();
    let bam = dir.path("out.bam");
    FastqToUbam::new()
        .casava(true)
        .barcode_tag("BX")
        .run(&fq, &bam)
        .unwrap();
    let (mut reader, _) = okazaki_bam::open(&bam).unwrap();
    let mut rec = Record::default();
    assert!(reader.read_record(&mut rec).unwrap());
    assert!(
        rec.as_ref()
            .aux_get(Tag::new(b'B', b'X'))
            .unwrap()
            .is_some()
    );

    let err = FastqToUbam::new()
        .barcode_tag("BXX")
        .run(&fq, &bam)
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
}
