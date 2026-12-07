//! Round trips through the CRAM writer.
//!
//! Synthetic alignments (the fixtures of the reader tests plus hand-made edge cases) are written
//! by [`Writer`] in every reference mode, with both format versions and with several slice
//! layouts, and decoded by the reader. Every field of every record must match the input after
//! the normalisations that CRAM applies (see the `writer` module documentation), and the decoded
//! records must convert back to the lines of the source SAM text. The CRAI index built while
//! writing is checked against the file layout and by region queries.
//!
//! With `OKAZAKI_TEST_CRAM_SPECS` set, the SAM files of the hts-specs CRAM conformance suite are
//! written and decoded the same way. With `OKAZAKI_TEST_CRAM_BAM` set (and optionally
//! `OKAZAKI_TEST_CRAM_REF`), a real BAM file is written as CRAM 3.0 and 3.1 and decoded, and the
//! file sizes are reported next to that of the BAM file.

mod common;

use std::io::{self, Cursor};
use std::path::PathBuf;

use common::*;
use okazaki_cram::codecs::{Encoder, rans_nx16, rans4x8};
use okazaki_cram::{
    IndexedReader as CramIndexedReader, Reader, Record, ReferenceMode, Region, Version, Writer,
    WriterBuilder, crai,
};
use okazaki_fasta::IndexedReader;
use okazaki_sam as sam;
use okazaki_sam::{AuxArrayBuf, AuxValueBuf, CigarKind, CigarOp, Flags, Header, Tag};

/// Parses SAM text into a header and records.
fn sam_records(sam_text: &str) -> (Header, Vec<Record>) {
    let mut reader = sam::Reader::new(Cursor::new(sam_text.as_bytes()));
    let header = reader.read_header().unwrap();
    let mut out = Vec::new();
    let mut r = sam::Record::new();
    while reader.read_record(&mut r).unwrap() {
        out.push(Record::from_sam_record(&r, &header).unwrap());
    }
    (header, out)
}

fn write(
    header: &Header,
    records: &[Record],
    refs: &[Reference],
    builder: WriterBuilder,
    mode: ReferenceMode,
) -> (Vec<u8>, crai::Index) {
    let builder = match mode {
        ReferenceMode::None => builder.set_reference_mode(ReferenceMode::None),
        mode => builder
            .set_reference(fasta_reader(refs))
            .set_reference_mode(mode),
    };
    let mut writer = builder.build_from_writer(Vec::new()).unwrap();
    writer.write_header(header).unwrap();
    for r in records {
        writer.write_record(r).unwrap();
    }
    writer.finish_with_index().unwrap()
}

/// The record as CRAM decodes it; see the `writer` module documentation.
fn expected(r: &Record) -> Record {
    let mut e = r.clone();
    let mapped = !r.flags.is_unmapped();
    if !mapped {
        e.cigar.clear();
        e.mapping_quality = Some(0);
    } else {
        if e.cigar.is_empty() && !e.sequence.is_empty() {
            e.cigar = vec![CigarOp::new(CigarKind::Match, e.sequence.len() as u32)];
        }
        let mut cigar: Vec<CigarOp> = Vec::new();
        for op in &e.cigar {
            let kind = match op.kind() {
                CigarKind::SequenceMatch | CigarKind::SequenceMismatch => CigarKind::Match,
                k => k,
            };
            if op.is_empty() {
                continue;
            }
            match cigar.last_mut() {
                Some(last) if last.kind() == kind => {
                    *last = CigarOp::new(kind, last.len() + op.len());
                },
                _ => cigar.push(CigarOp::new(kind, op.len())),
            }
        }
        e.cigar = cigar;
        e.sequence.make_ascii_uppercase();
    }
    if !r.flags.is_segmented() {
        e.mate_reference_id = None;
    }
    if e.sequence.is_empty() {
        e.quality_scores.clear();
    }
    e
}

/// Decodes the stored records, without computing MD and NM.
fn read_ours(cram: &[u8], refs: &[Reference], with_reference: bool) -> Vec<Record> {
    read_with(cram, refs, with_reference, false)
}

fn read_with(
    cram: &[u8],
    refs: &[Reference],
    with_reference: bool,
    generate_md_nm: bool,
) -> Vec<Record> {
    let mut reader = Reader::new(cram);
    reader.read_header().unwrap();
    if with_reference {
        reader.set_reference(fasta_reader(refs));
    }
    reader.set_generate_md_nm(generate_md_nm);
    reader.records().collect::<io::Result<Vec<_>>>().unwrap()
}

/// Compares decoded records with the input. Without stored names, only the names of records
/// stored with their mate fields survive; the others are generated and not compared.
fn assert_records(label: &str, actual: &[Record], input: &[Record], names: bool) {
    assert_eq!(actual.len(), input.len(), "{label}: record count");
    for (i, (a, r)) in actual.iter().zip(input).enumerate() {
        let mut e = expected(r);
        // Records without a name, and without stored names all but the detached ones, are
        // named by the decoder.
        if !names || r.name.is_empty() {
            e.name.clone_from(&a.name);
        }
        assert!(
            *a == e,
            "{label}: record {i} differs\n decoded: {a:?}\nexpected: {e:?}"
        );
    }
}

/// Writes, decodes and compares.
fn check(
    label: &str,
    header: &Header,
    input: &[Record],
    refs: &[Reference],
    builder: WriterBuilder,
    mode: ReferenceMode,
    names: bool,
) -> Vec<u8> {
    let (cram, _) = write(
        header,
        input,
        refs,
        builder.set_preserve_read_names(names),
        mode,
    );
    let decoded = read_ours(&cram, refs, mode == ReferenceMode::External);
    assert_records(label, &decoded, input, names);
    cram
}

fn fixture_records(seed: u64, templates: usize) -> (Vec<Reference>, Header, Vec<Record>) {
    let (refs, sam) = fixture(seed, templates);
    let (header, records) = sam_records(&sam);
    (refs, header, records)
}

#[test]
fn every_reference_mode() {
    let (refs, header, input) = fixture_records(0x5eed_1001, 1_000);
    for mode in [
        ReferenceMode::External,
        ReferenceMode::Embedded,
        ReferenceMode::None,
    ] {
        for names in [true, false] {
            let label = format!("{mode:?}, names {names}");
            check(
                &label,
                &header,
                &input,
                &refs,
                WriterBuilder::default(),
                mode,
                names,
            );
        }
    }
}

/// Decoded records, converted to SAM, match the lines of the source SAM text in every field.
#[test]
fn decoded_records_match_the_source_sam() {
    let (refs, sam) = fixture(0x5eed_0001, 1_500);
    let (header, input) = sam_records(&sam);
    let original = truth(&sam);
    for version in [Version::V3_0, Version::V3_1] {
        for names in [true, false] {
            let label = format!("{version:?}, names {names}");
            let builder = WriterBuilder::default()
                .set_version(version)
                .set_preserve_read_names(names);
            let (cram, _) = write(&header, &input, &refs, builder, ReferenceMode::External);
            let (decoded_header, records) = read_okazaki(&cram, &refs);
            assert_eq!(records.len(), original.len(), "{label}: record count");
            for (i, (r, o)) in records.iter().zip(&original).enumerate() {
                let mut s = r.to_sam_record(&decoded_header).unwrap();
                if !names {
                    s.name.clone_from(&o.name);
                }
                assert_eq!(s.name, o.name, "{label}: record {i} name");
                assert_eq!(s.flags, o.flags, "{label}: record {i} flags");
                assert_eq!(
                    s.reference_name, o.reference_name,
                    "{label}: record {i} rname"
                );
                assert_eq!(
                    s.alignment_start, o.alignment_start,
                    "{label}: record {i} pos"
                );
                assert_eq!(
                    s.mapping_quality, o.mapping_quality,
                    "{label}: record {i} mapq"
                );
                assert_eq!(s.cigar, o.cigar, "{label}: record {i} cigar");
                assert_eq!(
                    s.mate_reference_name, o.mate_reference_name,
                    "{label}: record {i} rnext"
                );
                assert_eq!(
                    s.mate_alignment_start, o.mate_alignment_start,
                    "{label}: record {i} pnext"
                );
                assert_eq!(
                    s.template_length, o.template_length,
                    "{label}: record {i} tlen"
                );
                assert_eq!(s.sequence, o.sequence, "{label}: record {i} seq");
                assert_eq!(
                    s.quality_scores, o.quality_scores,
                    "{label}: record {i} qual"
                );
                assert_eq!(
                    normalized(&s.aux),
                    normalized(&o.aux),
                    "{label}: record {i} aux"
                );
            }
        }
    }
}

#[test]
fn many_slices_and_containers() {
    let (refs, header, input) = fixture_records(0x5eed_1002, 1_200);
    for (per_slice, per_container) in [(1, 1), (7, 3), (100, 1), (250, 4), (10_000, 1)] {
        for mode in [ReferenceMode::External, ReferenceMode::Embedded] {
            let builder = WriterBuilder::default()
                .set_records_per_slice(per_slice)
                .set_slices_per_container(per_container);
            let label = format!("{per_slice} per slice, {per_container} per container, {mode:?}");
            check(&label, &header, &input, &refs, builder, mode, true);
        }
    }
    // Slices that end at a base count.
    let builder = WriterBuilder::default().set_bases_per_slice(5_000);
    check(
        "5000 bases per slice",
        &header,
        &input,
        &refs,
        builder,
        ReferenceMode::External,
        true,
    );
}

#[test]
fn unsorted_input_uses_multi_reference_slices() {
    let (refs, header, mut input) = fixture_records(0x5eed_1003, 1_000);
    // Interleave records of different references, as in name-sorted files.
    let mut rng = Rng(7);
    for i in (1..input.len()).rev() {
        let j = rng.below(i as u64 + 1) as usize;
        input.swap(i, j);
    }
    for names in [true, false] {
        let cram = check(
            "shuffled",
            &header,
            &input,
            &refs,
            WriterBuilder::default(),
            ReferenceMode::External,
            names,
        );
        // The first slice holds records of several references: the index has one line per
        // reference for it.
        let index = crai::Index::build(&cram[..], Some(Box::new(fasta_reader(&refs)))).unwrap();
        let first = index.records()[0];
        let lines = index
            .records()
            .iter()
            .filter(|r| {
                (r.container_offset, r.slice_offset) == (first.container_offset, first.slice_offset)
            })
            .count();
        assert!(lines > 1, "{lines}");
    }
}

#[test]
fn block_codecs() {
    let (refs, header, input) = fixture_records(0x5eed_1004, 800);
    let v30: Vec<(&str, Vec<Encoder>)> = vec![
        ("raw", vec![Encoder::Raw]),
        ("gzip", vec![Encoder::Gzip(6)]),
        ("bzip2", vec![Encoder::Bzip2(9)]),
        ("lzma", vec![Encoder::Lzma(6)]),
        ("rans4x8 o0", vec![Encoder::Rans4x8(rans4x8::Order::Zero)]),
        ("rans4x8 o1", vec![Encoder::Rans4x8(rans4x8::Order::One)]),
    ];
    for (label, encoders) in v30 {
        let builder = WriterBuilder::default().set_block_encoders(encoders);
        check(
            label,
            &header,
            &input,
            &refs,
            builder,
            ReferenceMode::External,
            true,
        );
    }
    use rans_nx16::{CAT, ORDER, PACK, RLE, STRIPE, X32};
    for flags in [
        0,
        ORDER,
        X32,
        ORDER | X32,
        PACK,
        RLE,
        PACK | RLE | ORDER,
        STRIPE,
        STRIPE | ORDER,
        CAT,
    ] {
        let builder = WriterBuilder::default()
            .set_version(Version::V3_1)
            .set_block_encoders([Encoder::RansNx16(flags)]);
        let label = format!("rANS Nx16 {flags:#04x}");
        check(
            &label,
            &header,
            &input,
            &refs,
            builder,
            ReferenceMode::External,
            true,
        );
    }
    let builder = WriterBuilder::default().set_version(Version::V3_1);
    let cram = check(
        "3.1 defaults",
        &header,
        &input,
        &refs,
        builder,
        ReferenceMode::External,
        true,
    );
    let mut reader = Reader::new(&cram[..]);
    reader.read_header().unwrap();
    assert_eq!(reader.file_definition().unwrap().minor, 1);

    let err = WriterBuilder::default()
        .set_block_encoders([Encoder::RansNx16(0)])
        .build_from_writer(Vec::new())
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
}

fn op(kind: CigarKind, n: u32) -> CigarOp {
    CigarOp::new(kind, n)
}

/// Records that the fixtures do not cover.
fn edge_cases(refs: &[Reference]) -> (Header, Vec<Record>) {
    let sam_header = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:60000\n@SQ\tSN:chr2\tLN:12000\n\
                      @SQ\tSN:chrM\tLN:4000\n@RG\tID:rg1\tSM:a\n@RG\tID:rg2\tSM:b\n";
    let header = Header::parse_sam_text(sam_header.as_bytes()).unwrap();
    let chr1 = &refs[0].seq;
    let chr_m = &refs[2].seq;
    let base = Record {
        name: b"edge".to_vec(),
        flags: Flags::from(0),
        reference_id: Some(0),
        alignment_start: Some(1001),
        mapping_quality: Some(37),
        cigar: vec![op(CigarKind::Match, 10)],
        sequence: chr1[1000..1010].to_vec(),
        quality_scores: vec![20; 10],
        ..Record::default()
    };
    let named = |name: &str, f: &dyn Fn(&mut Record)| {
        let mut r = base.clone();
        r.name = name.as_bytes().to_vec();
        f(&mut r);
        r
    };
    let mut iupac = chr1[1000..1010].to_vec();
    iupac[2] = b'R';
    iupac[5] = b'N';
    iupac[7] = b'Y';
    let mut lower = chr1[1000..1010].to_ascii_lowercase();
    lower[3] = b'n';
    let mut equals = chr1[1000..1010].to_vec();
    equals[1] = b'=';
    equals[4] = b'=';
    let records = vec![
        named("no-quality", &|r| r.quality_scores.clear()),
        named("no-sequence", &|r| {
            r.cigar = vec![
                op(CigarKind::SoftClip, 3),
                op(CigarKind::Match, 5),
                op(CigarKind::Insertion, 2),
                op(CigarKind::Deletion, 4),
                op(CigarKind::Match, 5),
            ];
            r.sequence.clear();
            r.quality_scores.clear();
        }),
        named("iupac", &|r| r.sequence.clone_from(&iupac)),
        named("lower-case", &|r| r.sequence.clone_from(&lower)),
        named("equals", &|r| r.sequence.clone_from(&equals)),
        named("eq-x-ops", &|r| {
            r.cigar = vec![
                op(CigarKind::SequenceMatch, 4),
                op(CigarKind::SequenceMismatch, 1),
                op(CigarKind::SequenceMatch, 5),
            ];
            r.sequence[4] = if r.sequence[4] == b'A' { b'C' } else { b'A' };
        }),
        named("padding", &|r| {
            r.cigar = vec![
                op(CigarKind::HardClip, 5),
                op(CigarKind::Match, 4),
                op(CigarKind::Pad, 2),
                op(CigarKind::Insertion, 2),
                op(CigarKind::Match, 4),
                op(CigarKind::HardClip, 3),
            ];
        }),
        named("zero-length-op", &|r| {
            r.cigar = vec![
                op(CigarKind::Match, 4),
                op(CigarKind::Deletion, 0),
                op(CigarKind::Match, 6),
            ];
        }),
        named("adjacent-ops", &|r| {
            r.cigar = vec![op(CigarKind::Match, 4), op(CigarKind::Match, 6)];
        }),
        named("no-cigar", &|r| r.cigar.clear()),
        named("all-soft-clipped", &|r| {
            r.cigar = vec![op(CigarKind::SoftClip, 10)];
        }),
        named("no-mapq", &|r| r.mapping_quality = None),
        named("rg-middle", &|r| {
            r.aux = vec![
                (Tag::from(*b"RG"), AuxValueBuf::String(b"rg2".to_vec())),
                (Tag::from(*b"NM"), AuxValueBuf::UInt8(0)),
            ];
        }),
        named("rg-last", &|r| {
            r.aux = vec![
                (Tag::from(*b"NM"), AuxValueBuf::UInt8(0)),
                (Tag::from(*b"RG"), AuxValueBuf::String(b"rg1".to_vec())),
            ];
        }),
        named("rg-unknown", &|r| {
            r.aux = vec![(Tag::from(*b"RG"), AuxValueBuf::String(b"other".to_vec()))];
        }),
        named("every-tag-type", &|r| {
            r.aux = vec![
                (Tag::from(*b"XA"), AuxValueBuf::Character(b'z')),
                (Tag::from(*b"XB"), AuxValueBuf::Int8(-5)),
                (Tag::from(*b"XC"), AuxValueBuf::UInt8(200)),
                (Tag::from(*b"XD"), AuxValueBuf::Int16(-30_000)),
                (Tag::from(*b"XE"), AuxValueBuf::UInt16(60_000)),
                (Tag::from(*b"XF"), AuxValueBuf::Int32(-2_000_000_000)),
                (Tag::from(*b"XG"), AuxValueBuf::UInt32(4_000_000_000)),
                (Tag::from(*b"XH"), AuxValueBuf::Float(1.5)),
                (
                    Tag::from(*b"XI"),
                    AuxValueBuf::String(b"text with spaces".to_vec()),
                ),
                (Tag::from(*b"XJ"), AuxValueBuf::Hex(b"DEADBEEF".to_vec())),
                (Tag::from(*b"XK"), AuxValueBuf::String(Vec::new())),
                (
                    Tag::from(*b"XL"),
                    AuxValueBuf::Array(AuxArrayBuf::Int8(vec![-1, 2])),
                ),
                (
                    Tag::from(*b"XM"),
                    AuxValueBuf::Array(AuxArrayBuf::UInt8(Vec::new())),
                ),
                (
                    Tag::from(*b"XN"),
                    AuxValueBuf::Array(AuxArrayBuf::Int16(vec![-300])),
                ),
                (
                    Tag::from(*b"XO"),
                    AuxValueBuf::Array(AuxArrayBuf::UInt16(vec![1, 65_535])),
                ),
                (
                    Tag::from(*b"XP"),
                    AuxValueBuf::Array(AuxArrayBuf::Int32(vec![i32::MIN])),
                ),
                (
                    Tag::from(*b"XQ"),
                    AuxValueBuf::Array(AuxArrayBuf::UInt32(vec![u32::MAX])),
                ),
                (
                    Tag::from(*b"XR"),
                    AuxValueBuf::Array(AuxArrayBuf::Float(vec![0.25, -8.0])),
                ),
            ];
        }),
        named("same-tag-other-type", &|r| {
            r.aux = vec![(Tag::from(*b"XC"), AuxValueBuf::Int32(70_000))];
        }),
        named("tab-in-string", &|r| {
            r.aux = vec![(Tag::from(*b"XI"), AuxValueBuf::String(b"a\tb".to_vec()))];
        }),
        named("past-reference-end", &|r| {
            r.reference_id = Some(2);
            r.alignment_start = Some(3_995);
            r.sequence = chr_m[3_994..].to_vec();
            r.sequence.extend_from_slice(b"ACGTA");
            r.cigar = vec![op(CigarKind::Match, 11)];
            r.quality_scores = vec![25; 11];
        }),
        named("unmapped-placed", &|r| {
            r.flags = Flags::from(0x4);
            r.mapping_quality = Some(0);
            r.cigar.clear();
            r.sequence = b"acgtNNRYacgt".to_vec();
            r.quality_scores = vec![10; 12];
        }),
        named("unmapped-no-sequence", &|r| {
            r.flags = Flags::from(0x4);
            r.reference_id = None;
            r.alignment_start = None;
            r.cigar.clear();
            r.sequence.clear();
            r.quality_scores.clear();
        }),
        named("unmapped-no-quality", &|r| {
            r.flags = Flags::from(0x4);
            r.reference_id = None;
            r.alignment_start = None;
            r.cigar.clear();
            r.quality_scores.clear();
        }),
        named("unpaired-with-mate-fields", &|r| {
            r.mate_reference_id = Some(1);
            r.mate_alignment_start = Some(77);
            r.template_length = 12;
        }),
        named("", &|_| {}),
    ];
    let mut records = records;
    // Pairs: one that attaches, one with equal coordinates and the same first-segment flag
    // (where htslib and this crate would compute different template length signs), and one
    // whose template length is not the computed one.
    let pair = |name: &str, start2: u32, tlen: (i32, i32), flags: (u16, u16)| {
        let mut a = base.clone();
        a.name = name.as_bytes().to_vec();
        a.flags = Flags::from(flags.0);
        let mut b = a.clone();
        b.flags = Flags::from(flags.1);
        b.alignment_start = Some(start2);
        b.sequence = chr1[start2 as usize - 1..start2 as usize + 9].to_vec();
        a.mate_reference_id = Some(0);
        a.mate_alignment_start = b.alignment_start;
        b.mate_reference_id = Some(0);
        b.mate_alignment_start = a.alignment_start;
        a.template_length = tlen.0;
        b.template_length = tlen.1;
        [a, b]
    };
    records.extend(pair(
        "pair-ok",
        1101,
        (110, -110),
        (0x1 | 0x20 | 0x40, 0x1 | 0x10 | 0x80),
    ));
    records.extend(pair("pair-tie", 1001, (10, 10), (0x1 | 0x40, 0x1 | 0x40)));
    records.extend(pair(
        "pair-odd-tlen",
        1101,
        (5, -5),
        (0x1 | 0x20 | 0x40, 0x1 | 0x10 | 0x80),
    ));
    (header, records)
}

#[test]
fn edge_case_records() {
    let (refs, _) = fixture(0x5eed_1005, 1);
    let (header, input) = edge_cases(&refs);
    for mode in [
        ReferenceMode::External,
        ReferenceMode::Embedded,
        ReferenceMode::None,
    ] {
        for version in [Version::V3_0, Version::V3_1] {
            let label = format!("edge cases, {mode:?}, {version:?}");
            let builder = WriterBuilder::default().set_version(version);
            let (cram, _) = write(
                &header,
                &input,
                &refs,
                builder.set_preserve_read_names(true),
                mode,
            );
            let decoded = read_ours(&cram, &refs, mode == ReferenceMode::External);
            assert_records(&label, &decoded, &input, true);
        }
    }
}

/// A container of unmapped reads without a sequence uses neither the BA nor the QS data
/// series, so the writer declares no encoding for them.
#[test]
fn unmapped_reads_without_sequence() {
    let mut header = Header::new();
    header.add_reference("chr1", 1000).unwrap();
    let record = Record {
        name: b"u".to_vec(),
        flags: Flags::from(0x4),
        ..Record::default()
    };
    let input = std::slice::from_ref(&record);
    for version in [Version::V3_0, Version::V3_1] {
        let builder = WriterBuilder::default().set_version(version);
        let (cram, _) = write(&header, input, &[], builder, ReferenceMode::None);
        let decoded = read_ours(&cram, &[], false);
        assert_records(&format!("{version:?}"), &decoded, input, true);
    }
}

/// An embedded reference covers the whole slice span, as htslib requires, also for reads that
/// extend past the end of the reference; the missing bases are `N`.
#[test]
fn embedded_reference_covers_reads_past_the_reference_end() {
    let refs = vec![Reference {
        name: "chr1".to_owned(),
        seq: b"ACGTACGTAC".repeat(40),
    }];
    let mut header = Header::new();
    header.add_reference("chr1", 400).unwrap();
    let record = Record {
        name: b"r".to_vec(),
        flags: Flags::from(0),
        reference_id: Some(0),
        alignment_start: Some(390),
        mapping_quality: Some(60),
        cigar: vec![op(CigarKind::Match, 20)],
        sequence: b"ACGTACGTACGTACGTACGT".to_vec(),
        quality_scores: vec![30; 20],
        ..Record::default()
    };
    let input = std::slice::from_ref(&record);
    let (cram, _) = write(
        &header,
        input,
        &refs,
        WriterBuilder::default(),
        ReferenceMode::Embedded,
    );
    // The bases past the end of the reference decode from the embedded reference alone.
    assert_records("embedded", &read_ours(&cram, &refs, false), input, true);
}

/// MD and NM are computed when decoding mapped reads that do not store them, as htslib does for
/// the CRAM files it writes without them.
#[test]
fn md_and_nm_are_computed() {
    let seq = b"ACGTACGTACGTNNACGTACGTACGTACGTACGTACGTAC".to_vec();
    let refs = vec![Reference {
        name: "chr1".to_owned(),
        seq,
    }];
    let header =
        Header::parse_sam_text(b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:40\n@RG\tID:grp\n").unwrap();
    let record = |name: &str, pos: u32, cigar: &[(CigarKind, u32)], seq: &[u8]| Record {
        name: name.as_bytes().to_vec(),
        flags: Flags::from(0),
        reference_id: Some(0),
        alignment_start: Some(pos),
        mapping_quality: Some(60),
        cigar: cigar.iter().map(|&(k, n)| op(k, n)).collect(),
        sequence: seq.to_vec(),
        quality_scores: vec![30; seq.len()],
        ..Record::default()
    };
    use CigarKind::{Deletion as D, Insertion as I, Match as M, SoftClip as S};
    let string = |s: &str| AuxValueBuf::String(s.as_bytes().to_vec());
    let tag = |t: &[u8; 2]| Tag::from(*t);

    // A substitution, an insertion, a deletion and read bases where the reference is N.
    let edits = record(
        "edits",
        2,
        &[(S, 2), (M, 6), (I, 1), (M, 3), (D, 2), (M, 4)],
        b"TTCGGACGATACCCAC",
    );
    // Matching bases where the reference is N count as mismatches.
    let mut n_bases = record("n", 11, &[(M, 6)], b"GTNNAC");
    n_bases.aux = vec![(tag(b"XA"), AuxValueBuf::Int32(5))];
    // A stored MD is kept as it is; NM is added after the stored fields and before the read
    // group.
    let mut stored = record("stored", 1, &[(M, 4)], b"ACGA");
    stored.aux = vec![
        (tag(b"MD"), string("99")),
        (tag(b"XA"), AuxValueBuf::Int32(1)),
        (tag(b"RG"), string("grp")),
    ];
    // htslib's cF tag marks MD and NM as absent, and is not part of the decoded record.
    let mut flagged = record("flagged", 1, &[(M, 4)], b"ACGA");
    flagged.aux = vec![(tag(b"cF"), AuxValueBuf::UInt8(3))];
    let mut no_md = record("no-md", 1, &[(M, 4)], b"ACGA");
    no_md.aux = vec![(tag(b"cF"), AuxValueBuf::UInt8(1))];
    // Reads without a sequence and unmapped reads get neither field.
    let mut no_seq = record("no-seq", 5, &[(M, 4)], b"");
    no_seq.quality_scores.clear();
    let mut unmapped = record("unmapped", 5, &[], b"ACGT");
    unmapped.flags = Flags::from(0x4);
    let input = [edits, n_bases, stored, flagged, no_md, no_seq, unmapped];

    let expected_aux = [
        vec![
            (tag(b"MD"), string("2T6^GT0N0N2")),
            (tag(b"NM"), AuxValueBuf::UInt8(6)),
        ],
        vec![
            (tag(b"XA"), AuxValueBuf::Int32(5)),
            (tag(b"MD"), string("2N0N2")),
            (tag(b"NM"), AuxValueBuf::UInt8(2)),
        ],
        vec![
            (tag(b"MD"), string("99")),
            (tag(b"XA"), AuxValueBuf::Int32(1)),
            (tag(b"NM"), AuxValueBuf::UInt8(1)),
            (tag(b"RG"), string("grp")),
        ],
        vec![],
        vec![(tag(b"NM"), AuxValueBuf::UInt8(1))],
        vec![],
        vec![],
    ];
    for mode in [ReferenceMode::External, ReferenceMode::Embedded] {
        let (cram, _) = write(&header, &input, &refs, WriterBuilder::default(), mode);
        let external = mode == ReferenceMode::External;
        let decoded = read_with(&cram, &refs, external, true);
        assert_eq!(decoded.len(), input.len());
        for (r, aux) in decoded.iter().zip(&expected_aux) {
            assert_eq!(&r.aux, aux, "{mode:?} {}", String::from_utf8_lossy(&r.name));
        }
        assert_stored_aux(&read_with(&cram, &refs, external, false), &input);
    }

    // Without reference bases there is nothing to compute them from.
    let (cram, _) = write(
        &header,
        &input,
        &refs,
        WriterBuilder::default(),
        ReferenceMode::None,
    );
    assert_stored_aux(&read_with(&cram, &refs, false, true), &input);
}

/// Checks that the decoded records hold the stored auxiliary fields only, without `cF`.
fn assert_stored_aux(decoded: &[Record], input: &[Record]) {
    assert_eq!(decoded.len(), input.len());
    for (r, i) in decoded.iter().zip(input) {
        let stored: Vec<_> = i
            .aux
            .iter()
            .filter(|(t, _)| *t != Tag::from(*b"cF"))
            .collect();
        assert_eq!(r.aux.iter().collect::<Vec<_>>(), stored, "{r:?}");
    }
}

#[test]
fn reference_errors() {
    let (refs, header, input) = fixture_records(0x5eed_1006, 50);
    for mode in [ReferenceMode::Embedded, ReferenceMode::External] {
        let err = WriterBuilder::default()
            .set_reference_mode(mode)
            .build_from_writer(Vec::new())
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{mode:?}");
    }

    // A reference that lacks a sequence the records need.
    let short: Vec<Reference> = refs
        .iter()
        .filter(|r| r.name != "chr1")
        .map(|r| Reference {
            name: r.name.clone(),
            seq: r.seq.clone(),
        })
        .collect();
    let mut writer = WriterBuilder::default()
        .set_reference(fasta_reader(&short))
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    let result = input
        .iter()
        .try_for_each(|r| writer.write_record(r))
        .and_then(|()| writer.finish().map(drop));
    assert_eq!(result.unwrap_err().kind(), io::ErrorKind::NotFound);

    // A reference id outside the header.
    let mut writer = Writer::new(Vec::new());
    assert_eq!(
        writer.write_record(&input[0]).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    writer.write_header(&header).unwrap();
    assert_eq!(
        writer.write_header(&header).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    let mut r = input[0].clone();
    r.reference_id = Some(99);
    assert_eq!(
        writer.write_record(&r).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
}

#[test]
fn writer_rejects_embedded_nul_and_out_of_range_coordinates() {
    let mut header = Header::new();
    header.add_reference("chr1", 1000).unwrap();
    let valid = Record {
        name: b"r1".to_vec(),
        flags: Flags::empty(),
        reference_id: Some(0),
        alignment_start: Some(10),
        mapping_quality: Some(60),
        cigar: vec![op(CigarKind::SoftClip, 4)],
        sequence: b"ACGT".to_vec(),
        quality_scores: vec![30; 4],
        ..Record::default()
    };

    // Embedded NUL in read name.
    let mut bad_name = valid.clone();
    bad_name.name = b"r\x001".to_vec();
    let mut writer = Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    let res = writer
        .write_record(&bad_name)
        .and_then(|()| writer.finish().map(drop));
    assert_eq!(res.unwrap_err().kind(), io::ErrorKind::InvalidInput);

    // Embedded NUL in sequence.
    let mut bad_seq = valid.clone();
    bad_seq.sequence = b"AC\0T".to_vec();
    let mut writer = Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    let res = writer
        .write_record(&bad_seq)
        .and_then(|()| writer.finish().map(drop));
    assert_eq!(res.unwrap_err().kind(), io::ErrorKind::InvalidInput);

    // Coordinate exceeding i32::MAX.
    let mut bad_pos = valid;
    bad_pos.alignment_start = Some(i32::MAX as u32 + 1);
    let mut writer = Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    let res = writer
        .write_record(&bad_pos)
        .and_then(|()| writer.finish().map(drop));
    assert_eq!(res.unwrap_err().kind(), io::ErrorKind::InvalidInput);
}

#[test]
fn index_matches_layout_and_queries() {
    let (refs, header, input) = fixture_records(0x5eed_1007, 6_000);
    for per_container in [1, 2] {
        check_index(&refs, &header, &input, per_container);
    }
}

fn check_index(refs: &[Reference], header: &Header, input: &[Record], per_container: usize) {
    let builder = WriterBuilder::default()
        .set_records_per_slice(500)
        .set_slices_per_container(per_container);
    let (cram, index) = write(header, input, refs, builder, ReferenceMode::External);
    assert!(index.records().len() > 10);

    // The written index lists every slice of the file, located by its container and landmark.
    let layout = build_crai(&cram, refs);
    // Lines of unplaced reads have a span of 0 in the written index.
    let key = |r: &crai::Record| {
        let span = if r.reference_id < 0 {
            0
        } else {
            r.alignment_span
        };
        (
            r.reference_id,
            r.alignment_start,
            span,
            r.container_offset,
            r.slice_offset,
        )
    };
    let mut ours: Vec<_> = index.records().iter().map(key).collect();
    let mut theirs: Vec<_> = layout.records().iter().map(key).collect();
    ours.sort_unstable();
    theirs.sort_unstable();
    assert_eq!(ours, theirs);

    let mut gz = Vec::new();
    index.write(&mut gz).unwrap();
    assert_eq!(crai::Index::read(&gz[..]).unwrap(), index);

    let all = read_ours(&cram, refs, true);
    let mut reader = CramIndexedReader::new(Cursor::new(cram), index.clone());
    reader.set_reference(fasta_reader(refs));
    reader.get_mut().set_generate_md_nm(false);
    assert_eq!(
        reader.query(&"chr1".parse().unwrap()).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    reader.read_header().unwrap();
    let regions = [
        (0, 1, 60_000),
        (0, 30_000, 30_100),
        (1, 5_000, 7_000),
        (2, 100, 300),
    ];
    for (ref_id, start, end) in regions {
        let expected: Vec<&Record> = all
            .iter()
            .filter(|r| {
                r.reference_id == Some(ref_id)
                    && r.alignment_start
                        .is_some_and(|s| s <= end && r.alignment_end().unwrap_or(s) >= start)
            })
            .collect();
        assert!(!expected.is_empty());
        let name = String::from_utf8(header.references()[ref_id].name.clone()).unwrap();
        let region = Region::new(name, u64::from(start)..=u64::from(end)).unwrap();
        let actual: Vec<Record> = reader
            .query(&region)
            .unwrap()
            .collect::<io::Result<_>>()
            .unwrap();
        assert!(
            actual.iter().eq(expected.iter().copied()),
            "{ref_id}:{start}-{end}"
        );
    }
    let unmapped = reader.query_unmapped().unwrap().count();
    let expected = all
        .iter()
        .filter(|r| r.reference_id.is_none() && r.alignment_start.is_none())
        .count();
    assert_eq!(unmapped, expected);
}

#[test]
fn index_built_from_a_file() {
    let (refs, header, input) = fixture_records(0x5eed_1008, 2_000);
    for mode in [ReferenceMode::External, ReferenceMode::None] {
        let builder = WriterBuilder::default().set_records_per_slice(300);
        let (cram, index) = write(&header, &input, &refs, builder, mode);
        let reference: Option<Box<dyn okazaki_cram::ReferenceSource>> =
            (mode == ReferenceMode::External).then(|| Box::new(fasta_reader(&refs)) as _);
        let built = crai::Index::build(&cram[..], reference).unwrap();
        assert_eq!(built, index, "{mode:?}");
    }
}

/// Every SAM file of the CRAM conformance suite, written and decoded against `ce.fa`.
#[test]
fn conformance_suite_sam_files() {
    let Some(root) = std::env::var_os("OKAZAKI_TEST_CRAM_SPECS").map(PathBuf::from) else {
        return;
    };
    let fasta = std::fs::read(root.join("ce.fa")).unwrap();
    let index = okazaki_fasta::fai::Index::build(&fasta[..]).unwrap();
    let refs: Vec<Reference> = index
        .records()
        .iter()
        .map(|r| {
            let mut reader = IndexedReader::from_path(root.join("ce.fa")).unwrap();
            let mut seq = Vec::new();
            reader.fetch_into(&r.name, 0, r.length, &mut seq).unwrap();
            Reference {
                name: String::from_utf8(r.name.clone()).unwrap(),
                seq,
            }
        })
        .collect();
    let mut entries: Vec<PathBuf> = std::fs::read_dir(root.join("3.0/passed"))
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "sam"))
        .collect();
    entries.sort();
    let mut checked = 0;
    for path in entries {
        let text = std::fs::read_to_string(&path).unwrap();
        let label = path.file_name().unwrap().to_string_lossy().into_owned();
        let Ok((header, input)) = std::panic::catch_unwind(|| sam_records(&text)) else {
            eprintln!("{label}: not parsed as SAM, skipped");
            continue;
        };
        // References named in the header but absent from ce.fa cannot be written against it.
        let known = header
            .references()
            .iter()
            .all(|r| refs.iter().any(|f| f.name.as_bytes() == r.name.as_slice()));
        let modes: &[ReferenceMode] = if known {
            &[
                ReferenceMode::External,
                ReferenceMode::Embedded,
                ReferenceMode::None,
            ]
        } else {
            &[ReferenceMode::None]
        };
        let file_refs: Vec<Reference> = header
            .references()
            .iter()
            .map(|r| {
                refs.iter()
                    .find(|f| f.name.as_bytes() == r.name.as_slice())
                    .map_or_else(
                        || Reference {
                            name: String::from_utf8_lossy(&r.name).into_owned(),
                            seq: Vec::new(),
                        },
                        |f| Reference {
                            name: f.name.clone(),
                            seq: f.seq.clone(),
                        },
                    )
            })
            .collect();
        for &mode in modes {
            let (cram, _) = write(&header, &input, &file_refs, WriterBuilder::default(), mode);
            let decoded = read_ours(&cram, &file_refs, mode == ReferenceMode::External);
            assert_records(&format!("{label} {mode:?}"), &decoded, &input, true);
        }
        checked += 1;
    }
    assert!(checked > 20);
    eprintln!("{checked} conformance SAM files round-trip");
}

/// A real BAM file written as CRAM, with the file sizes. Without `OKAZAKI_TEST_CRAM_REF`, or
/// when the FASTA file lacks a sequence of the header, the file is written without a reference.
#[test]
fn real_bam() {
    let Some(bam) = std::env::var_os("OKAZAKI_TEST_CRAM_BAM").map(PathBuf::from) else {
        return;
    };
    let fasta = std::env::var_os("OKAZAKI_TEST_CRAM_REF");
    let bam_size = std::fs::metadata(&bam).unwrap().len();
    let mut reader = okazaki_bam::Reader::from_path(&bam).unwrap();
    let header = reader.read_header().unwrap();
    let mut input = Vec::new();
    let mut raw = okazaki_bam::Record::default();
    while reader.read_record(&mut raw).unwrap() {
        input.push(Record::from_bam_record(raw.as_ref()).unwrap());
    }
    eprintln!("{} records, BAM {bam_size} bytes", input.len());

    let fasta = fasta.filter(|fasta| {
        let names: Vec<Vec<u8>> = IndexedReader::from_path(fasta)
            .unwrap()
            .index()
            .records()
            .iter()
            .map(|r| r.name.clone())
            .collect();
        header.references().iter().all(|r| names.contains(&r.name))
    });
    let open_fasta = || fasta.as_ref().map(|f| IndexedReader::from_path(f).unwrap());

    for version in [Version::V3_0, Version::V3_1] {
        let start = std::time::Instant::now();
        let mut builder = WriterBuilder::default().set_version(version);
        if let Some(reference) = open_fasta() {
            builder = builder.set_reference(reference);
        }
        let mut writer = builder.build_from_writer(Vec::new()).unwrap();
        writer.write_header(&header).unwrap();
        for r in &input {
            writer.write_record(r).unwrap();
        }
        let cram = writer.finish().unwrap();
        let elapsed = start.elapsed();

        let mut reader = Reader::new(&cram[..]);
        reader.read_header().unwrap();
        if let Some(reference) = open_fasta() {
            reader.set_reference(reference);
        }
        reader.set_generate_md_nm(false);
        let decoded = reader.records().collect::<io::Result<Vec<_>>>().unwrap();
        assert_records(&format!("{version:?}"), &decoded, &input, true);
        eprintln!(
            "{version:?}: {} bytes ({:.3} of the BAM), written in {elapsed:.2?}",
            cram.len(),
            cram.len() as f64 / bam_size as f64
        );
    }
}
