//! Integration tests for multi-region union queries on `IndexedReader`.

use std::collections::HashSet;
use std::io::{self, Cursor};

use okazaki_bam::{IndexFormat, IndexedReader, Record, RecordBuilder, Region, WriterBuilder};
use okazaki_sam::{CigarKind, CigarOp, Flags, Header};

fn build_indexed_bam(
    format: IndexFormat,
) -> io::Result<(Vec<u8>, okazaki_bam::Index, Vec<Record>)> {
    let mut header = Header::new();
    header.add_reference("chr1", 200_000)?;
    header.add_reference("chr2", 200_000)?;
    header.add_reference("chr3", 200_000)?;

    let mut writer = WriterBuilder::new()
        .set_index_format(format)
        .build_from_writer(Vec::new())?;
    writer.write_header(&header)?;

    let mut all_records = Vec::new();
    // Spread records across multiple BGZF blocks and contigs, including long reads spanning
    // multiple regions.
    let specs: Vec<(usize, u32, u32)> = vec![
        (0, 100, 50),
        (0, 120, 5_000), // long read spanning multiple regions
        (0, 500, 100),
        (0, 1_500, 100),
        (0, 20_000, 200),
        (0, 80_000, 300),
        (1, 50, 100),
        (1, 100, 2_000), // long read on chr2
        (1, 50_000, 100),
        (2, 10_000, 500),
    ];

    let mut id = 0usize;
    for (ref_id, start, len) in specs {
        // Emit several records around each anchor to span multiple BGZF blocks.
        for offset in [0u32, 1, 2] {
            let name = format!("rec_{id:04}");
            id += 1;
            let rec = RecordBuilder::new()
                .set_name(name)
                .set_flags(Flags::empty())
                .set_reference_id(Some(ref_id))
                .set_alignment_start(Some(start + offset))
                .set_cigar(vec![CigarOp::new(CigarKind::Match, len)])
                .set_sequence(vec![b'A'; len as usize])
                .build()?;
            writer.write_record(rec.as_ref())?;
            all_records.push(rec);
        }
    }

    // Add an unplaced unmapped record at the end.
    let unmapped = RecordBuilder::new()
        .set_name("unmapped_end")
        .set_flags(Flags::UNMAPPED)
        .build()?;
    writer.write_record(unmapped.as_ref())?;
    all_records.push(unmapped);

    let (bam, index) = writer.finish_with_index()?;
    Ok((bam, index, all_records))
}

fn oracle_union_names(header: &Header, all_records: &[Record], regions: &[Region]) -> Vec<Vec<u8>> {
    let resolved: Vec<(usize, u64, u64)> = regions
        .iter()
        .map(|reg| {
            let rid = header.reference_id(reg.name().as_bytes()).unwrap();
            let (s, e) = reg.to_zero_based();
            (rid, s, e)
        })
        .collect();

    let mut names = Vec::new();
    for rec in all_records {
        let r = rec.as_ref();
        let (Some(rid), Some(start)) = (r.reference_id(), r.alignment_start()) else {
            continue;
        };
        let start0 = u64::from(start - 1);
        let span = if r.flags().is_unmapped() {
            1
        } else {
            r.cigar().unwrap().lengths().unwrap().0.max(1) as u64
        };
        let end0 = start0 + span;
        if resolved
            .iter()
            .any(|&(rr, rs, re)| rr == rid && start0 < re && end0 > rs)
        {
            names.push(r.raw_name().to_vec());
        }
    }
    names
}

fn verify_multi_query<I: okazaki_bam::BinningIndex>(
    bam: &[u8],
    index: I,
    all_records: &[Record],
) -> io::Result<()> {
    let mut reader = IndexedReader::new(Cursor::new(bam), index);
    let header = reader.read_header()?;

    // Overlapping, duplicated, unsorted, and multi-contig regions.
    let region_strs = [
        "chr3:10,200-10,300",
        "chr1:110-140",
        "chr1:130-600",
        "chr1:1,400-1,600",
        "chr1:110-140", // exact duplicate
        "chr2:80-120",
        "chr2:1,000-1,500",
    ];
    let regions: Vec<Region> = region_strs
        .iter()
        .map(|s| s.parse())
        .collect::<Result<_, _>>()?;

    let expected = oracle_union_names(&header, all_records, &regions);
    assert!(!expected.is_empty());

    // Iterator API: exact file order, zero duplicates.
    let got_iter: Vec<Vec<u8>> = reader
        .query_regions(&regions)?
        .map(|res| res.map(|rec| rec.as_ref().raw_name().to_vec()))
        .collect::<io::Result<_>>()?;
    assert_eq!(got_iter, expected);
    let unique: HashSet<_> = got_iter.iter().collect();
    assert_eq!(unique.len(), got_iter.len());

    // Reusable-buffer read_record API produces identical results.
    let mut mq = reader.query_regions(&regions)?;
    let mut buf = Record::default();
    let mut got_reuse = Vec::new();
    while mq.read_record(&mut buf)? {
        got_reuse.push(buf.as_ref().raw_name().to_vec());
    }
    assert_eq!(got_reuse, expected);

    // Empty region list returns no records.
    assert_eq!(reader.query_regions(&[])?.count(), 0);

    // Unknown contig returns InvalidInput.
    let unknown: Region = "chrUnknown:1-10".parse()?;
    assert_eq!(
        reader.query_regions(&[unknown]).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    Ok(())
}

#[test]
fn multi_region_union_query_bai() -> io::Result<()> {
    let (bam, index, all_records) = build_indexed_bam(IndexFormat::Bai)?;
    let okazaki_bam::Index::Bai(bai) = index else {
        panic!("expected BAI index");
    };
    verify_multi_query(&bam, bai, &all_records)
}

#[test]
fn multi_region_union_query_csi() -> io::Result<()> {
    let (bam, index, all_records) = build_indexed_bam(IndexFormat::Csi)?;
    let okazaki_bam::Index::Csi(csi) = index else {
        panic!("expected CSI index");
    };
    verify_multi_query(&bam, csi, &all_records)
}

#[test]
fn multi_region_query_requires_header_first() -> io::Result<()> {
    let (bam, index, _) = build_indexed_bam(IndexFormat::Bai)?;
    let okazaki_bam::Index::Bai(bai) = index else {
        panic!("expected BAI index");
    };
    let mut reader = IndexedReader::new(Cursor::new(bam), bai);
    let r: Region = "chr1:1-100".parse()?;
    assert_eq!(
        reader.query_regions(&[r]).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    Ok(())
}
