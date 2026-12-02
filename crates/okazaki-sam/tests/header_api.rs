//! Header helpers: `@SQ` lines in sync with the reference dictionary, sort order, read groups,
//! comments and `@PG` chains.

use std::io;

use okazaki_sam::{Header, HeaderRecord, ReferenceSequence, SortOrder};

#[test]
fn set_references_keeps_sq_lines_in_sync() {
    let text =
        b"@HD\tVN:1.6\n@SQ\tSN:a\tLN:10\tM5:abc\tUR:file:a.fa\n@SQ\tSN:b\tLN:20\n@RG\tID:g\n";
    let mut header = Header::parse_sam_text(text).unwrap();
    assert_eq!(header.reference_id(b"b"), Some(1));

    // Same dictionary: nothing changes.
    let same = header.references().to_vec();
    header.set_references(same).unwrap();
    assert_eq!(header.to_sam_text(), text);

    // A length change and a new reference: `a` keeps its other fields.
    header
        .set_references(vec![
            ReferenceSequence::new("c", 5),
            ReferenceSequence::new("a", 11),
        ])
        .unwrap();
    assert_eq!(
        header.to_sam_text(),
        b"@HD\tVN:1.6\n@SQ\tSN:c\tLN:5\n@SQ\tSN:a\tLN:11\tM5:abc\tUR:file:a.fa\n@RG\tID:g\n"
    );
    assert_eq!(header.reference_id(b"a"), Some(1));
    assert_eq!(header.reference_id(b"b"), None);
    assert_eq!(
        header
            .reference_sequence_record(1)
            .and_then(|r| r.get(b"M5")),
        Some(&b"abc"[..])
    );
    assert!(header.reference_sequence_record(2).is_none());

    let err = header
        .set_references(vec![
            ReferenceSequence::new("x", 1),
            ReferenceSequence::new("x", 2),
        ])
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    assert_eq!(header.references().len(), 2);
}

#[test]
fn set_references_on_a_header_without_sq_lines() {
    // A BAM file whose text lacks @SQ lines still gets them, after @HD.
    let mut header = Header::parse_sam_text(b"@HD\tVN:1.6\n@CO\tc\n").unwrap();
    header
        .set_references(vec![ReferenceSequence::new("chr1", 100)])
        .unwrap();
    assert_eq!(
        header.to_sam_text(),
        b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n@CO\tc\n"
    );

    let mut header = Header::new();
    header
        .set_references(vec![ReferenceSequence::new("chr1", 100)])
        .unwrap();
    assert_eq!(header.to_sam_text(), b"@SQ\tSN:chr1\tLN:100\n");
}

#[test]
fn add_reference_and_push_record_reject_duplicates() {
    let mut header = Header::new();
    header.add_reference("chr1", 10).unwrap();
    let err = header.add_reference("chr1", 20).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    let err = header.add_reference("", 20).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    let sq = |name: &str| HeaderRecord::Fields {
        kind: *b"SQ",
        fields: vec![(*b"SN", name.into()), (*b"LN", b"5".to_vec())],
    };
    assert_eq!(
        header.push_record(sq("chr1")).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    header.push_record(sq("chr2")).unwrap();
    assert_eq!(header.references()[1], ReferenceSequence::new("chr2", 5));
    assert_eq!(header.reference_id(b"chr2"), Some(1));
}

#[test]
fn reference_sequence_fields() {
    let mut header = Header::new();
    header.add_reference("chr1", 10).unwrap();
    header
        .set_reference_sequence_field(0, *b"AS", "GRCh38")
        .unwrap();
    assert_eq!(header.to_sam_text(), b"@SQ\tSN:chr1\tLN:10\tAS:GRCh38\n");
    for (i, tag) in [(0, *b"SN"), (0, *b"LN"), (1, *b"M5")] {
        let err = header
            .set_reference_sequence_field(i, tag, "x")
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    }
}

#[test]
fn retain_records_drops_references_with_their_lines() {
    let text = b"@SQ\tSN:a\tLN:1\n@SQ\tSN:b\tLN:2\n@SQ\tSN:c\tLN:3\n@CO\tx\n";
    let mut header = Header::parse_sam_text(text).unwrap();
    header.retain_records(|r| r.get(b"SN") != Some(b"b") && r.kind() != *b"CO");
    let names: Vec<&[u8]> = header.references().iter().map(|r| &r.name[..]).collect();
    assert_eq!(names, [&b"a"[..], b"c"]);
    assert_eq!(header.reference_id(b"c"), Some(1));
    assert_eq!(header.to_sam_text(), b"@SQ\tSN:a\tLN:1\n@SQ\tSN:c\tLN:3\n");
}

#[test]
fn sort_order_helpers() {
    let mut header =
        Header::parse_sam_text(b"@HD\tVN:1.6\tSO:coordinate\tSS:coordinate:x\n").unwrap();
    assert_eq!(header.sort_order(), Some(SortOrder::Coordinate));
    header.set_sort_order(SortOrder::Unsorted);
    assert_eq!(header.to_sam_text(), b"@HD\tVN:1.6\tSO:unsorted\n");

    let mut header = Header::parse_sam_text(b"@CO\tx\n").unwrap();
    assert_eq!(header.sort_order(), None);
    header.set_sort_order(SortOrder::QueryName);
    assert_eq!(header.to_sam_text(), b"@HD\tVN:1.6\tSO:queryname\n@CO\tx\n");

    let header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:custom\n").unwrap();
    assert_eq!(header.sort_order(), None);
    assert_eq!(SortOrder::from_bytes(b"unknown"), Some(SortOrder::Unknown));
}

#[test]
fn read_group_and_comment_helpers() {
    let mut header = Header::new();
    header
        .add_read_group("g1", [(*b"SM", b"s1".to_vec()), (*b"PL", b"ONT".to_vec())])
        .unwrap();
    header.add_read_group("g2", []).unwrap();
    assert_eq!(
        header.add_read_group("g1", []).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        header
            .add_read_group("g3", [(*b"ID", b"g4".to_vec())])
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        header.read_group(b"g1").and_then(|r| r.get(b"SM")),
        Some(&b"s1"[..])
    );
    header
        .read_group_mut(b"g2")
        .unwrap()
        .set(*b"DS", "basecalled");
    header.add_comment("hello");
    assert_eq!(
        header.to_sam_text(),
        b"@RG\tID:g1\tSM:s1\tPL:ONT\n@RG\tID:g2\tDS:basecalled\n@CO\thello\n"
    );
    assert!(header.read_group(b"g3").is_none());
}

#[test]
fn push_program_links_every_leaf() {
    let mut header = Header::new();
    let added = header
        .push_program(b"tool", Some(b"tool"), Some(b"1.0"), Some(b"tool run"))
        .unwrap();
    assert_eq!(added.len(), 1);
    assert_eq!(added[0].id, b"tool");
    assert_eq!(added[0].previous_id, None);
    assert_eq!(
        header.to_sam_text(),
        b"@PG\tID:tool\tPN:tool\tVN:1.0\tCL:tool run\n"
    );

    // A linear chain: the next record follows the leaf and gets a suffixed ID.
    let added = header.push_program(b"tool", None, None, None).unwrap();
    assert_eq!(added[0].id, b"tool.1");
    assert_eq!(added[0].previous_id.as_deref(), Some(&b"tool"[..]));

    // Two chains (as after merging files): one record per leaf, in header order.
    let mut header =
        Header::parse_sam_text(b"@PG\tID:a\n@PG\tID:b\tPP:a\n@PG\tID:c\n@PG\tID:x\n").unwrap();
    let added = header.push_program(b"x", None, None, None).unwrap();
    let links: Vec<_> = added
        .iter()
        .map(|p| (p.id.clone(), p.previous_id.clone().unwrap()))
        .collect();
    assert_eq!(
        links,
        [
            (b"x.1".to_vec(), b"b".to_vec()),
            (b"x.2".to_vec(), b"c".to_vec()),
            (b"x.3".to_vec(), b"x".to_vec()),
        ]
    );
    assert_eq!(header.programs().count(), 7);
}

#[test]
fn push_program_reports_broken_chains_and_keeps_the_header() {
    for text in [
        &b"@PG\tID:pg1\tPP:ghost\n"[..],
        b"@PG\tID:a\tPP:b\n@PG\tID:b\tPP:c\n@PG\tID:c\tPP:b\n",
        b"@PG\tID:a\tPP:a\n",
        b"@PG\tID:a\n@PG\tID:a\n",
    ] {
        let mut header = Header::parse_sam_text(text).unwrap();
        let before = header.clone();
        let err = header.push_program(b"tool", None, None, None).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{err}");
        assert_eq!(header, before);
    }
}
