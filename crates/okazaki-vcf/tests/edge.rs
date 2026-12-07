//! Edge cases of VCF header and record parsing, typed values, the record builder, and BCF
//! decoding of hand-encoded records.

use std::io::{self, Write};

use okazaki_vcf::{
    Array, Header, HeaderRecord, Number, Reader, Record, RecordBuilder, Type, Value, bcf,
};

const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";

fn header(meta: &str, samples: &[&str]) -> Header {
    let mut text = format!("##fileformat=VCFv4.3\n{meta}{COLUMNS}");
    if !samples.is_empty() {
        text.push_str("\tFORMAT");
        for s in samples {
            text.push('\t');
            text.push_str(s);
        }
    }
    text.push('\n');
    Header::parse(text.as_bytes()).unwrap()
}

fn kind<T: std::fmt::Debug>(r: io::Result<T>) -> io::ErrorKind {
    r.unwrap_err().kind()
}

#[test]
fn rejects_malformed_headers() {
    let bad: [&[u8]; 7] = [
        b"",
        b"##source=x\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        b"##fileformat=VCFv4.3\n",
        b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\n",
        b"##fileformat=VCFv4.3\n##INFO=<ID=DP,Type=Integer>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        b"##fileformat=VCFv4.3\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"open>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        b"##fileformat=VCFv4.3\n##FILTER=<Description=\"x\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    ];
    for text in bad {
        assert_eq!(
            kind(Header::parse(text)),
            io::ErrorKind::InvalidData,
            "{text:?}"
        );
    }
    assert_eq!(
        kind(Header::parse(b"##fileformat=VCFv4.3\n\xff\n")),
        io::ErrorKind::InvalidData
    );
    let mut reader = Reader::new(&b"chr1\t1\t.\tA\tC\t.\t.\t.\n"[..]);
    assert_eq!(kind(reader.read_header()), io::ErrorKind::InvalidData);
}

#[test]
fn builds_and_reparses_a_header() {
    let mut h = Header::new();
    h.push_record(HeaderRecord::text("source", "okazaki test"))
        .unwrap();
    h.push_record(HeaderRecord::map(
        "contig",
        [("ID", "chr1"), ("length", "1000")],
    ))
    .unwrap();
    h.push_record(HeaderRecord::map(
        "INFO",
        [
            ("ID", "AF"),
            ("Number", "A"),
            ("Type", "Float"),
            ("Description", "Allele \"frequency\", with a \\ backslash"),
        ],
    ))
    .unwrap();
    h.push_record(HeaderRecord::map(
        "FORMAT",
        [
            ("ID", "GT"),
            ("Number", "1"),
            ("Type", "String"),
            ("Description", "Genotype"),
        ],
    ))
    .unwrap();
    h.set_samples(vec!["a".into(), "b".into()]);

    let text = h.to_text();
    assert!(text.contains(r#"Description="Allele \"frequency\", with a \\ backslash""#));
    let parsed = Header::parse(text.as_bytes()).unwrap();
    assert_eq!(parsed.infos(), h.infos());
    assert_eq!(parsed.formats(), h.formats());
    assert_eq!(parsed.contigs()[0].length, Some(1000));
    assert_eq!(parsed.samples(), ["a", "b"]);
    assert_eq!(parsed.info("AF").unwrap().number, Number::AlternateBases);
    assert_eq!(parsed.to_text(), text);
}

/// The `Number` codes added in VCF 4.4 (`P`) and 4.5 (`LA`, `LR`, `LG`, `M`) are accepted,
/// typed as lists and written back unchanged.
#[test]
fn accepts_vcf_4_4_and_4_5_number_codes() {
    let text = "##fileformat=VCFv4.5\n\
                ##INFO=<ID=MM,Number=M,Type=Integer,Description=\"m\">\n\
                ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
                ##FORMAT=<ID=PSL,Number=P,Type=String,Description=\"p\">\n\
                ##FORMAT=<ID=LAA,Number=LA,Type=Integer,Description=\"la\">\n\
                ##FORMAT=<ID=LAD,Number=LR,Type=Integer,Description=\"lr\">\n\
                ##FORMAT=<ID=LPL,Number=LG,Type=Integer,Description=\"lg\">\n\
                #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n";
    let h = Header::parse(text.as_bytes()).unwrap();
    assert_eq!(h.to_text(), text);
    let numbers: Vec<_> = h.formats().iter().map(|f| f.number).collect();
    assert_eq!(
        numbers,
        [
            Number::Count(1),
            Number::Ploidy,
            Number::LocalAlternateBases,
            Number::LocalReferenceAlternateBases,
            Number::LocalSamples,
        ]
    );
    assert_eq!(h.info("MM").unwrap().number, Number::BaseModifications);
    for n in &numbers {
        assert_eq!(n.to_string().parse::<Number>().unwrap(), *n);
    }

    let r = Record::parse("1\t5\t.\tA\tC\t.\t.\tMM=3\tGT:PSL:LAD\t0|1:5,5:2,3").unwrap();
    assert_eq!(
        r.info_value(&h, "MM").unwrap(),
        Some(Value::Array(Array::Integer(vec![Some(3)])))
    );
    let sample = r.samples().get(0).unwrap();
    assert_eq!(
        sample.value(&h, "PSL").unwrap(),
        Some(Value::Array(Array::String(vec![
            Some("5".into()),
            Some("5".into())
        ])))
    );
    assert_eq!(
        sample.value(&h, "LAD").unwrap(),
        Some(Value::Array(Array::Integer(vec![Some(2), Some(3)])))
    );
}

#[test]
fn parses_record_fields_lazily() {
    let h = header(
        "##INFO=<ID=N,Number=2,Type=Integer,Description=\"n\">\n\
         ##INFO=<ID=C,Number=.,Type=Character,Description=\"c\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=X,Number=1,Type=Integer,Description=\"x\">\n",
        &["s1", "s2"],
    );
    let r = Record::parse("1\t5\ta;b\tAC\tA,<DEL>\t1e3\tf1;f2\tN=1,.;C=a,b;U;V=w\tGT:X\t0/1\t.:7")
        .unwrap();
    assert_eq!(r.ids().collect::<Vec<_>>(), ["a", "b"]);
    assert_eq!(r.quality_score().unwrap(), Some(1000.0));
    assert_eq!(r.filters().unwrap().collect::<Vec<_>>(), ["f1", "f2"]);
    assert_eq!(
        r.info_value(&h, "N").unwrap(),
        Some(Value::Array(Array::Integer(vec![Some(1), None])))
    );
    assert_eq!(
        r.info_value(&h, "C").unwrap(),
        Some(Value::Array(Array::Character(vec![Some('a'), Some('b')])))
    );
    assert_eq!(r.info_value(&h, "U").unwrap(), Some(Value::Flag));
    assert_eq!(
        r.info_value(&h, "V").unwrap(),
        Some(Value::String("w".into()))
    );
    assert_eq!(r.info_value(&h, "absent").unwrap(), None);

    let samples = r.samples();
    assert_eq!(samples.len(), 2);
    let s1 = samples.get(0).unwrap();
    assert_eq!(s1.get("GT"), Some("0/1"));
    assert_eq!(s1.get("X"), None);
    assert_eq!(s1.value(&h, "X").unwrap(), None);
    let s2 = samples.get(1).unwrap();
    assert_eq!(s2.value(&h, "GT").unwrap(), None);
    assert_eq!(s2.value(&h, "X").unwrap(), Some(Value::Integer(7)));
    assert!(samples.get(2).is_none());

    let sites_only = Record::parse("1\t5\t.\tA\t.\t.\t.\t.").unwrap();
    assert!(sites_only.samples().is_empty());
    assert_eq!(sites_only.format().count(), 0);
    assert_eq!(sites_only.alternate_bases().count(), 0);
    assert!(sites_only.filters().is_none());
    assert_eq!(sites_only.info().iter().count(), 0);
}

#[test]
fn reports_malformed_records() {
    assert_eq!(
        kind(Record::parse("1\t5\t.\tA\tC\t.\t.")),
        io::ErrorKind::InvalidData
    );
    let h = header(
        "##INFO=<ID=I,Number=1,Type=Integer,Description=\"i\">\n\
         ##INFO=<ID=C,Number=1,Type=Character,Description=\"c\">\n",
        &[],
    );
    let r = Record::parse("1\tx\t.\tA\tC\tq\t.\tI=1.5;C=ab").unwrap();
    assert_eq!(kind(r.position()), io::ErrorKind::InvalidData);
    assert_eq!(kind(r.quality_score()), io::ErrorKind::InvalidData);
    assert_eq!(kind(r.info_value(&h, "I")), io::ErrorKind::InvalidData);
    assert_eq!(kind(r.info_value(&h, "C")), io::ErrorKind::InvalidData);
    assert_eq!(
        kind(Value::parse(None, Number::Count(1), Type::Integer)),
        io::ErrorKind::InvalidData
    );

    let text = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\n\
                1\t1\t.\tA\tC\t.\t.\t.\r\n\n1\t2\t.\tA\n";
    let mut reader = Reader::new(text.as_bytes());
    reader.read_header().unwrap();
    let mut record = Record::default();
    assert!(reader.read_record(&mut record).unwrap());
    assert_eq!(record.as_str(), "1\t1\t.\tA\tC\t.\t.\t.");
    assert_eq!(
        kind(reader.read_record(&mut record)),
        io::ErrorKind::InvalidData
    );
}

#[test]
fn builder_formats_values_and_rejects_bad_input() {
    let r = RecordBuilder::new()
        .set_chromosome("2")
        .set_position(7)
        .set_reference_bases("A")
        .push_info(
            "F",
            Some(Value::Array(Array::Float(vec![
                Some(0.1),
                None,
                Some(f32::NAN),
            ]))),
        )
        .push_info("M", None)
        .set_format(["GT", "AD"])
        .push_sample([Some(Value::String("0/0".into()))])
        .push_sample([
            None,
            Some(Value::Array(Array::Integer(vec![Some(-3), None]))),
        ])
        .build()
        .unwrap();
    assert_eq!(
        r.as_str(),
        "2\t7\t.\tA\t.\t.\t.\tF=0.1,.,NaN;M=.\tGT:AD\t0/0\t.:-3,."
    );

    let tab = RecordBuilder::new().set_chromosome("a\tb").build();
    assert_eq!(kind(tab), io::ErrorKind::InvalidInput);
    let extra = RecordBuilder::new()
        .set_format(["GT"])
        .push_sample([None, None])
        .build();
    assert_eq!(kind(extra), io::ErrorKind::InvalidInput);
    let no_format = RecordBuilder::new().push_sample([None]).build();
    assert_eq!(kind(no_format), io::ErrorKind::InvalidInput);
}

/// Encodes BCF typed values for hand-built records.
struct Enc(Vec<u8>);

impl Enc {
    fn int8(&mut self, values: &[u8]) {
        self.descriptor(1, values.len());
        self.0.extend_from_slice(values);
    }

    fn key(&mut self, idx: u8) {
        self.int8(&[idx]);
    }

    fn str(&mut self, s: &str) {
        self.descriptor(7, s.len());
        self.0.extend_from_slice(s.as_bytes());
    }

    fn descriptor(&mut self, ty: u8, count: usize) {
        if count < 15 {
            self.0.push((count as u8) << 4 | ty);
        } else {
            self.0.push(0xf0 | ty);
            self.int8(&[count as u8]);
        }
    }
}

const BCF_HEADER: &str = "##fileformat=VCFv4.3
##FILTER=<ID=PASS,Description=\"All filters passed\",IDX=0>
##FILTER=<ID=lowq,Description=\"low\",IDX=3>
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\",IDX=1>
##INFO=<ID=XS,Number=.,Type=Integer,Description=\"x\",IDX=4>
##INFO=<ID=FL,Number=0,Type=Flag,Description=\"f\",IDX=6>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\",IDX=2>
##FORMAT=<ID=NM,Number=1,Type=String,Description=\"n\",IDX=5>
##contig=<ID=c1,length=100,IDX=1>
##contig=<ID=c0,length=100,IDX=0>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb
";

/// A BGZF-compressed BCF file with one hand-encoded record.
fn hand_built_bcf(chrom: u8) -> Vec<u8> {
    let mut shared = Enc(Vec::new());
    for v in [
        u32::from(chrom),
        9,
        1,
        0x7f80_0001,
        2 << 16 | 3,
        2 << 24 | 2,
    ] {
        shared.0.extend_from_slice(&v.to_le_bytes());
    }
    shared.str("");
    shared.str("A");
    shared.str("T");
    shared.int8(&[3]);
    shared.key(1);
    shared.descriptor(2, 1);
    shared.0.extend_from_slice(&300i16.to_le_bytes());
    shared.key(4);
    let mut xs: Vec<u8> = (1..=14).collect();
    xs.extend_from_slice(&[0x80, 0x81]);
    shared.int8(&xs);
    shared.key(6);
    shared.descriptor(0, 0);

    let mut indiv = Enc(Vec::new());
    indiv.key(2);
    indiv.descriptor(1, 2);
    indiv.0.extend_from_slice(&[2, 5, 4, 0x81]);
    indiv.key(5);
    indiv.descriptor(7, 3);
    indiv.0.extend_from_slice(b"ab\0\0\0\0");

    let mut raw = b"BCF\x02\x02".to_vec();
    let text = format!("{BCF_HEADER}\0");
    raw.extend_from_slice(&(text.len() as u32).to_le_bytes());
    raw.extend_from_slice(text.as_bytes());
    raw.extend_from_slice(&(shared.0.len() as u32).to_le_bytes());
    raw.extend_from_slice(&(indiv.0.len() as u32).to_le_bytes());
    raw.extend_from_slice(&shared.0);
    raw.extend_from_slice(&indiv.0);

    let mut writer = okazaki_bgzf::Writer::new(Vec::new());
    writer.write_all(&raw).unwrap();
    writer.finish().unwrap()
}

#[test]
fn decodes_hand_built_bcf_with_idx_dictionaries() {
    let data = hand_built_bcf(1);
    let mut reader = bcf::Reader::new(data.as_slice());
    let header = reader.read_header().unwrap();
    let mut record = Record::default();
    assert!(reader.read_record(&mut record).unwrap());
    // Sample `b` holds an empty NM string, which bcftools prints empty.
    assert_eq!(
        record.as_str(),
        "c1\t10\t.\tA\tT\t.\tlowq\tDP=300;XS=1,2,3,4,5,6,7,8,9,10,11,12,13,14,.;FL\tGT:NM\t0|1:ab\t1:"
    );
    assert_eq!(record.info_value(&header, "FL").unwrap(), Some(Value::Flag));
    assert!(!reader.read_record(&mut record).unwrap());
}

#[test]
fn bcf_errors_do_not_panic() {
    let data = hand_built_bcf(7);
    let mut reader = bcf::Reader::new(data.as_slice());
    reader.read_header().unwrap();
    let err = reader.read_record(&mut Record::default()).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let mut reader = bcf::Reader::from_decompressed(&b"BCF\x02\x03\0\0\0\0"[..]);
    assert_eq!(kind(reader.read_header()), io::ErrorKind::InvalidData);

    let mut raw = Vec::new();
    io::Read::read_to_end(
        &mut okazaki_bgzf::Reader::new(hand_built_bcf(1).as_slice()),
        &mut raw,
    )
    .unwrap();
    for cut in 0..raw.len() {
        let mut reader = bcf::Reader::from_decompressed(&raw[..cut]);
        let res = reader
            .read_header()
            .and_then(|_| reader.read_record(&mut Record::default()));
        assert!(matches!(res, Err(_) | Ok(false)), "cut at {cut}");
    }
    for at in 0..raw.len() {
        let mut corrupt = raw.clone();
        corrupt[at] ^= 0xa5;
        let mut reader = bcf::Reader::from_decompressed(corrupt.as_slice());
        if reader.read_header().is_ok() {
            let mut record = Record::default();
            while let Ok(true) = reader.read_record(&mut record) {}
        }
    }
}

/// Reads every field of `record`, as a caller might after a failed read.
fn touch_every_field(record: &Record) {
    let h = header("", &["s1"]);
    let _ = record.as_str();
    let _ = record.chromosome();
    let _ = record.position();
    let _ = record.ids().count();
    let _ = record.reference_bases();
    let _ = record.alternate_bases().count();
    let _ = record.quality_score();
    let _ = record.filters().map(Iterator::count);
    let _ = record.info().iter().count();
    let _ = record.info_value(&h, "DP");
    let _ = record.format().count();
    let samples = record.samples();
    let _ = samples.iter().count();
    let _ = samples.get(0).map(|s| s.value(&h, "GT"));
}

/// Field accessors do not panic on a default record, or after a read fails.
#[test]
fn accessors_after_failed_reads_do_not_panic() {
    touch_every_field(&Record::default());
    assert_eq!(Record::default().chromosome(), "");
    assert!(Record::default().position().is_err());

    // A BCF record naming a contig the header lacks, read into a record holding a line.
    let mut record = Record::parse("1\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1").unwrap();
    let data = hand_built_bcf(7);
    let mut reader = bcf::Reader::new(data.as_slice());
    reader.read_header().unwrap();
    assert!(reader.read_record(&mut record).is_err());
    touch_every_field(&record);

    // A VCF line that is not UTF-8, read into a record holding a longer line.
    let text = format!("##fileformat=VCFv4.3\n{COLUMNS}\n").into_bytes();
    let data = [text, b"1\t5\t.\tA\tC\t.\t.\t\xff\n".to_vec()].concat();
    let mut reader = Reader::new(data.as_slice());
    reader.read_header().unwrap();
    let mut record = Record::parse("chr1\t123456\trs1\tACGT\tA\t50\tPASS\tDP=5\tGT\t0/1").unwrap();
    assert!(reader.read_record(&mut record).is_err());
    touch_every_field(&record);
}

#[test]
fn records_iterators_yield_owned_vcf_and_bcf_records() {
    let text = concat!(
        "##fileformat=VCFv4.3\n",
        "##contig=<ID=chr1>\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        "chr1\t5\t.\tA\tC\t.\t.\t.\n",
        "chr1\t9\t.\tG\tT\t.\t.\t.\n",
    );
    let mut reader = Reader::new(text.as_bytes());
    let header = reader.read_header().unwrap();
    let records: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
    let positions: Vec<u64> = records.iter().map(|r| r.position().unwrap()).collect();
    assert_eq!(positions, [5, 9]);

    let mut writer = bcf::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    for r in &records {
        writer.write_record(r).unwrap();
    }
    let data = writer.finish().unwrap();
    let mut reader = bcf::Reader::new(data.as_slice());
    reader.read_header().unwrap();
    let decoded: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
    assert_eq!(decoded, records);
}

#[test]
fn bcf_reader_get_ref_returns_inner_stream() {
    let text = b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\0";
    let mut raw = b"BCF\x02\x02".to_vec();
    raw.extend_from_slice(&(text.len() as u32).to_le_bytes());
    raw.extend_from_slice(text);

    let mut reader = bcf::Reader::from_decompressed(io::Cursor::new(raw.clone()));
    assert_eq!(reader.get_ref().position(), 0);
    reader.read_header().unwrap();
    assert_eq!(reader.get_ref().position(), raw.len() as u64);
}

fn wrap_bcf_record(header: &str, shared: &[u8], indiv: &[u8]) -> Vec<u8> {
    let mut raw = b"BCF\x02\x02".to_vec();
    let text = format!("{header}\0");
    raw.extend_from_slice(&(text.len() as u32).to_le_bytes());
    raw.extend_from_slice(text.as_bytes());
    raw.extend_from_slice(&(shared.len() as u32).to_le_bytes());
    raw.extend_from_slice(&(indiv.len() as u32).to_le_bytes());
    raw.extend_from_slice(shared);
    raw.extend_from_slice(indiv);
    raw
}

#[test]
fn bcf_rejects_nonzero_missing_type_and_non_integer_filter() {
    let hdr = "##fileformat=VCFv4.3\n\
               ##contig=<ID=c0,IDX=0>\n\
               ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\",IDX=1>\n\
               ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\",IDX=1>\n\
               #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n";

    // TYPE_MISSING with count > 0 in FILTER.
    let mut shared = Enc(Vec::new());
    for v in [0u32, 0, 1, 0x7f80_0001, 2 << 16, 0] {
        shared.0.extend_from_slice(&v.to_le_bytes());
    }
    shared.str("");
    shared.str("A");
    shared.str("C");
    shared.0.push(0x50); // count=5, ty=TYPE_MISSING
    let raw = wrap_bcf_record(hdr, &shared.0, &[]);
    let mut reader = bcf::Reader::from_decompressed(raw.as_slice());
    reader.read_header().unwrap();
    assert_eq!(
        kind(reader.read_record(&mut Record::default())),
        io::ErrorKind::InvalidData
    );

    // TYPE_MISSING with overflow count (0xf0 + large int32) in INFO.
    let mut shared = Enc(Vec::new());
    for v in [0u32, 0, 1, 0x7f80_0001, 2 << 16 | 1, 0] {
        shared.0.extend_from_slice(&v.to_le_bytes());
    }
    shared.str("");
    shared.str("A");
    shared.str("C");
    shared.descriptor(0, 0);
    shared.key(1);
    shared.0.push(0xf0); // overflow count, ty=TYPE_MISSING
    shared.0.push(0x13); // 1 x int32
    shared.0.extend_from_slice(&1_000_000_000i32.to_le_bytes());
    let raw = wrap_bcf_record(hdr, &shared.0, &[]);
    let mut reader = bcf::Reader::from_decompressed(raw.as_slice());
    reader.read_header().unwrap();
    assert_eq!(
        kind(reader.read_record(&mut Record::default())),
        io::ErrorKind::InvalidData
    );

    // Non-integer FILTER type (TYPE_FLOAT) is rejected.
    let mut shared = Enc(Vec::new());
    for v in [0u32, 0, 1, 0x7f80_0001, 2 << 16, 0] {
        shared.0.extend_from_slice(&v.to_le_bytes());
    }
    shared.str("");
    shared.str("A");
    shared.str("C");
    shared.descriptor(5, 1);
    shared.0.extend_from_slice(&1.0f32.to_bits().to_le_bytes());
    let raw = wrap_bcf_record(hdr, &shared.0, &[]);
    let mut reader = bcf::Reader::from_decompressed(raw.as_slice());
    reader.read_header().unwrap();
    assert_eq!(
        kind(reader.read_record(&mut Record::default())),
        io::ErrorKind::InvalidData
    );

    // TYPE_MISSING with count 0 in FORMAT decodes as absent (`.`).
    let mut shared = Enc(Vec::new());
    for v in [0u32, 0, 1, 0x7f80_0001, 2 << 16, 1 << 24 | 1] {
        shared.0.extend_from_slice(&v.to_le_bytes());
    }
    shared.str("");
    shared.str("A");
    shared.str("C");
    shared.descriptor(0, 0);
    let mut indiv = Enc(Vec::new());
    indiv.key(1);
    indiv.descriptor(0, 0);
    let raw = wrap_bcf_record(hdr, &shared.0, &indiv.0);
    let mut reader = bcf::Reader::from_decompressed(raw.as_slice());
    reader.read_header().unwrap();
    let mut rec = Record::default();
    assert!(reader.read_record(&mut rec).unwrap());
    assert_eq!(rec.as_str(), "c0\t1\t.\tA\tC\t.\t.\t.\tDP\t.");

    // TYPE_MISSING with count > 0 in FORMAT is rejected.
    let mut indiv_bad = Enc(Vec::new());
    indiv_bad.key(1);
    indiv_bad.0.push(0x20); // count=2, ty=TYPE_MISSING
    let raw = wrap_bcf_record(hdr, &shared.0, &indiv_bad.0);
    let mut reader = bcf::Reader::from_decompressed(raw.as_slice());
    reader.read_header().unwrap();
    assert_eq!(
        kind(reader.read_record(&mut Record::default())),
        io::ErrorKind::InvalidData
    );
}

#[test]
fn bcf_dictionaries_handle_sparse_and_mixed_idx_without_overwriting() {
    // Large sparse IDX uses O(1) memory and round-trips cleanly.
    let sparse_hdr = Header::parse(
        b"##fileformat=VCFv4.3\n\
          ##contig=<ID=c0,IDX=16000000>\n\
          ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\",IDX=16000000>\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    .unwrap();
    let rec = Record::parse("c0\t5\t.\tA\tC\t.\tPASS\tDP=7").unwrap();
    let mut w = bcf::Writer::from_uncompressed(Vec::new());
    w.write_header(&sparse_hdr).unwrap();
    w.write_record(&rec).unwrap();
    let bytes = w.into_inner();
    let mut r = bcf::Reader::from_decompressed(bytes.as_slice());
    r.read_header().unwrap();
    let mut decoded = Record::default();
    assert!(r.read_record(&mut decoded).unwrap());
    assert_eq!(decoded, rec);

    // Mixed unindexed and explicit IDX, numbered in header order as htslib does: bcftools 1.24
    // gives unindexed_c=1, DP=5 (shared by INFO and FORMAT) and GT=6.
    let mixed_hdr = Header::parse(
        b"##fileformat=VCFv4.3\n\
          ##contig=<ID=explicit_c,IDX=0>\n\
          ##contig=<ID=unindexed_c>\n\
          ##INFO=<ID=AF,Number=1,Type=Float,Description=\"a\",IDX=1>\n\
          ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\",IDX=5>\n\
          ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
          ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n",
    )
    .unwrap();
    let r1 = Record::parse("explicit_c\t1\t.\tA\tC\t.\tPASS\tDP=9;AF=0.5\tGT:DP\t0/1:9").unwrap();
    let r2 = Record::parse("unindexed_c\t2\t.\tG\tT\t.\tPASS\tDP=3\tGT:DP\t1/1:3").unwrap();
    let mut w = bcf::Writer::from_uncompressed(Vec::new());
    w.write_header(&mixed_hdr).unwrap();
    w.write_record(&r1).unwrap();
    w.write_record(&r2).unwrap();
    let bytes = w.into_inner();
    let mut r = bcf::Reader::from_decompressed(bytes.as_slice());
    r.read_header().unwrap();
    let got: Vec<Record> = r.records().collect::<io::Result<_>>().unwrap();
    assert_eq!(got, [r1, r2]);

    // Invalid, colliding, or reserved IDX values are rejected.
    let bad_headers = [
        // An ID without IDX takes index 0, which a later contig then claims explicitly; htslib
        // rejects this header too.
        "##fileformat=VCFv4.3\n##contig=<ID=a>\n##contig=<ID=b,IDX=0>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        // Non-numeric IDX.
        "##fileformat=VCFv4.3\n##contig=<ID=c0,IDX=abc>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        // Negative IDX.
        "##fileformat=VCFv4.3\n##contig=<ID=c0,IDX=-1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        // Out-of-range IDX (> i32::MAX).
        "##fileformat=VCFv4.3\n##contig=<ID=c0,IDX=2147483648>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        // Collision between two contigs.
        "##fileformat=VCFv4.3\n##contig=<ID=c0,IDX=2>\n##contig=<ID=c1,IDX=2>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        // Collision between two string IDs.
        "##fileformat=VCFv4.3\n##INFO=<ID=A,Number=1,Type=Integer,Description=\"a\",IDX=2>\n##FORMAT=<ID=B,Number=1,Type=Integer,Description=\"b\",IDX=2>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        // Non-PASS claiming IDX=0.
        "##fileformat=VCFv4.3\n##INFO=<ID=A,Number=1,Type=Integer,Description=\"a\",IDX=0>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        // PASS claiming non-zero IDX.
        "##fileformat=VCFv4.3\n##FILTER=<ID=PASS,Description=\"p\",IDX=1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        // Same ID with conflicting IDX across INFO and FORMAT.
        "##fileformat=VCFv4.3\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\",IDX=1>\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\",IDX=2>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    ];
    for text in bad_headers {
        let h = Header::parse(text.as_bytes()).unwrap();
        let mut w = bcf::Writer::from_uncompressed(Vec::new());
        assert_eq!(
            kind(w.write_header(&h)),
            io::ErrorKind::InvalidData,
            "{text}"
        );

        let raw = wrap_bcf_record(text, &[], &[]);
        let mut r = bcf::Reader::from_decompressed(raw.as_slice());
        assert_eq!(kind(r.read_header()), io::ErrorKind::InvalidData, "{text}");
    }
}

#[test]
fn bcf_decodes_htslib_missing_char_sentinel() {
    let hdr = "##fileformat=VCFv4.3\n\
               ##contig=<ID=c0,IDX=0>\n\
               ##INFO=<ID=ST,Number=1,Type=String,Description=\"s\",IDX=1>\n\
               ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\",IDX=2>\n\
               ##FORMAT=<ID=FT,Number=1,Type=String,Description=\"f\",IDX=3>\n\
               #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n";
    let mut shared = Enc(Vec::new());
    for v in [0u32, 0, 1, 0x7f80_0001, 2 << 16 | 1, 2 << 24 | 2] {
        shared.0.extend_from_slice(&v.to_le_bytes());
    }
    shared.str("");
    shared.str("A");
    shared.str("C");
    shared.descriptor(0, 0);
    shared.key(1);
    shared.descriptor(7, 1);
    shared.0.push(0x07); // bcf_str_missing in INFO

    let mut indiv = Enc(Vec::new());
    indiv.key(2);
    indiv.descriptor(1, 2);
    indiv.0.extend_from_slice(&[2, 5, 2, 4]);
    indiv.key(3);
    indiv.descriptor(7, 4);
    indiv.0.extend_from_slice(b"\x07\0\0\0PASS");

    let raw = wrap_bcf_record(hdr, &shared.0, &indiv.0);
    let mut r = bcf::Reader::from_decompressed(raw.as_slice());
    r.read_header().unwrap();
    let mut rec = Record::default();
    assert!(r.read_record(&mut rec).unwrap());
    assert_eq!(
        rec.as_str(),
        "c0\t1\t.\tA\tC\t.\t.\tST=.\tGT:FT\t0|1:.\t0/1:PASS"
    );
}

#[test]
fn bcf_header_truncates_at_first_nul_and_rejects_control_chars_in_strings() {
    // Trailing non-UTF-8 garbage after first NUL in BCF header is ignored.
    let valid_hdr = b"##fileformat=VCFv4.3\n##contig=<ID=c0>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\0\xff\xfejunk";
    let mut raw = b"BCF\x02\x02".to_vec();
    raw.extend_from_slice(&(valid_hdr.len() as u32).to_le_bytes());
    raw.extend_from_slice(valid_hdr);
    let mut r = bcf::Reader::from_decompressed(raw.as_slice());
    let h = r.read_header().unwrap();
    assert_eq!(h.contigs()[0].id, "c0");

    // Tab/newline in contig header dictionary name is rejected by BCF reader.
    let bad_contig = "##fileformat=VCFv4.3\n##contig=<ID=\"c0\tbad\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let raw = wrap_bcf_record(bad_contig, &[], &[]);
    let mut r = bcf::Reader::from_decompressed(raw.as_slice());
    assert_eq!(kind(r.read_header()), io::ErrorKind::InvalidData);

    // Tab/newline in decoded BCF ID, INFO string, and FORMAT string is rejected.
    let hdr = "##fileformat=VCFv4.3\n\
               ##contig=<ID=c0,IDX=0>\n\
               ##INFO=<ID=ST,Number=1,Type=String,Description=\"s\",IDX=1>\n\
               ##FORMAT=<ID=FT,Number=1,Type=String,Description=\"f\",IDX=2>\n\
               #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n";
    for bad in ["a\tb", "a\nb", "a\rb"] {
        // Bad ID.
        let mut shared = Enc(Vec::new());
        for v in [0u32, 0, 1, 0x7f80_0001, 2 << 16, 0] {
            shared.0.extend_from_slice(&v.to_le_bytes());
        }
        shared.str(bad);
        shared.str("A");
        shared.str("C");
        shared.descriptor(0, 0);
        let raw = wrap_bcf_record(hdr, &shared.0, &[]);
        let mut r = bcf::Reader::from_decompressed(raw.as_slice());
        r.read_header().unwrap();
        assert_eq!(
            kind(r.read_record(&mut Record::default())),
            io::ErrorKind::InvalidData
        );

        // Bad INFO string.
        let mut shared = Enc(Vec::new());
        for v in [0u32, 0, 1, 0x7f80_0001, 2 << 16 | 1, 0] {
            shared.0.extend_from_slice(&v.to_le_bytes());
        }
        shared.str("");
        shared.str("A");
        shared.str("C");
        shared.descriptor(0, 0);
        shared.key(1);
        shared.str(bad);
        let raw = wrap_bcf_record(hdr, &shared.0, &[]);
        let mut r = bcf::Reader::from_decompressed(raw.as_slice());
        r.read_header().unwrap();
        assert_eq!(
            kind(r.read_record(&mut Record::default())),
            io::ErrorKind::InvalidData
        );

        // Bad FORMAT string.
        let mut shared = Enc(Vec::new());
        for v in [0u32, 0, 1, 0x7f80_0001, 2 << 16, 1 << 24 | 1] {
            shared.0.extend_from_slice(&v.to_le_bytes());
        }
        shared.str("");
        shared.str("A");
        shared.str("C");
        shared.descriptor(0, 0);
        let mut indiv = Enc(Vec::new());
        indiv.key(2);
        indiv.str(bad);
        let raw = wrap_bcf_record(hdr, &shared.0, &indiv.0);
        let mut r = bcf::Reader::from_decompressed(raw.as_slice());
        r.read_header().unwrap();
        assert_eq!(
            kind(r.read_record(&mut Record::default())),
            io::ErrorKind::InvalidData
        );
    }
}

#[test]
fn header_push_record_updates_in_place_and_validates_meta_lines() {
    let mut h = Header::new();
    h.push_record(HeaderRecord::map(
        "INFO",
        [
            ("ID", "DP"),
            ("Number", "1"),
            ("Type", "Integer"),
            ("Description", "Old"),
        ],
    ))
    .unwrap();
    h.push_record(HeaderRecord::map(
        "contig",
        [("ID", "chr1"), ("length", "100")],
    ))
    .unwrap();
    h.push_record(HeaderRecord::map(
        "INFO",
        [
            ("ID", "DP"),
            ("Number", "1"),
            ("Type", "Integer"),
            ("Description", "New"),
        ],
    ))
    .unwrap();
    h.push_record(HeaderRecord::map(
        "contig",
        [("ID", "chr1"), ("length", "200")],
    ))
    .unwrap();
    assert_eq!(h.records().len(), 2);
    assert_eq!(h.records()[0].get("Description"), Some("New"));
    assert_eq!(h.records()[1].get("length"), Some("200"));
    assert_eq!(h.infos().len(), 1);
    assert_eq!(h.contigs()[0].length, Some(200));

    // Type=Flag is accepted on ##FORMAT, as in htslib; only BCF records that use it fail.
    let flag_fmt = HeaderRecord::map(
        "FORMAT",
        [
            ("ID", "FL"),
            ("Number", "0"),
            ("Type", "Flag"),
            ("Description", "Flag"),
        ],
    );
    h.push_record(flag_fmt).unwrap();
    assert_eq!(h.formats().len(), 1);

    // Malformed structured meta-lines without '=' or with ',' in key are rejected.
    for line in ["INFO=<ID=DP,NOVAL>", "INFO=<NOVAL,ID=DP>", "INFO=<,ID=DP>"] {
        assert_eq!(
            kind(HeaderRecord::parse(line)),
            io::ErrorKind::InvalidData,
            "{line}"
        );
    }
}

#[test]
fn record_samples_builder_and_value_edge_cases() {
    // Single empty sample column.
    let rec = Record::parse("chr1\t1\t.\tA\tC\t.\t.\t.\tGT\t").unwrap();
    assert_eq!(rec.samples().len(), 1);
    assert!(!rec.samples().is_empty());
    assert_eq!(rec.samples().get(0).unwrap().as_str(), "");
    assert_eq!(rec.samples().iter().count(), 1);

    // RecordBuilder::select_samples(&[]) drops FORMAT to produce an 8-column sites-only record.
    let with_samples = Record::parse("chr1\t1\t.\tA\tC\t.\t.\t.\tGT\t0/1\t1/1").unwrap();
    let sites_only = RecordBuilder::from_record(&with_samples)
        .unwrap()
        .select_samples(&[])
        .unwrap()
        .build()
        .unwrap();
    assert_eq!(sites_only.as_str(), "chr1\t1\t.\tA\tC\t.\t.\t.");

    // RecordBuilder::build rejects FORMAT without samples and rejects NUL bytes.
    let fmt_no_samples = RecordBuilder::new().set_format(["GT"]).build();
    assert_eq!(kind(fmt_no_samples), io::ErrorKind::InvalidInput);
    let nul_field = RecordBuilder::new().set_chromosome("chr1\0").build();
    assert_eq!(kind(nul_field), io::ErrorKind::InvalidInput);

    // A value on Type::Flag is accepted and ignored, as htslib accepts `DB=1`.
    assert_eq!(
        Value::parse(Some("1"), Number::Count(0), Type::Flag).unwrap(),
        Some(Value::Flag)
    );
    assert_eq!(
        Value::parse(None, Number::Count(0), Type::Flag).unwrap(),
        Some(Value::Flag)
    );

    // Empty Value::Array formats as `.`.
    assert_eq!(Value::Array(Array::Integer(vec![])).to_string(), ".");
    assert_eq!(Value::Array(Array::Float(vec![])).to_string(), ".");
    assert_eq!(Value::Array(Array::Character(vec![])).to_string(), ".");
    assert_eq!(Value::Array(Array::String(vec![])).to_string(), ".");
}
