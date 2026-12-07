//! Integration tests for `.dict` sequence dictionary I/O on `Header`.

use std::io::{self, Cursor};

use okazaki_sam::{Header, HeaderRecord, SortOrder};

#[test]
fn read_dict_preserves_sq_tags_and_populates_references() -> io::Result<()> {
    let raw = b"@HD\tVN:1.6\tSO:unsorted\n\
                @SQ\tSN:chr1\tLN:248956422\tM5:6aef897c3d6ff0c78aff06ac189178dd\tUR:file:///ref.fa\tAS:GRCh38\tSP:Homo sapiens\n\
                @SQ\tSN:chr2\tLN:242193529\tM5:f98db672eb0993dcfdabafe2a882905c\n\
                @CO\tgenerated for testing\n";

    let header = Header::read_dict(Cursor::new(&raw[..]))?;
    assert_eq!(header.sort_order(), Some(SortOrder::Unsorted));
    assert_eq!(header.references().len(), 2);
    assert_eq!(header.references()[0].name, b"chr1");
    assert_eq!(header.references()[0].length, 248_956_422);
    assert_eq!(header.references()[1].name, b"chr2");
    assert_eq!(header.references()[1].length, 242_193_529);
    assert_eq!(header.reference_id(b"chr1"), Some(0));
    assert_eq!(header.reference_id(b"chr2"), Some(1));

    let sq0 = header.reference_sequence_record(0).unwrap();
    assert_eq!(
        sq0.get(b"M5"),
        Some(&b"6aef897c3d6ff0c78aff06ac189178dd"[..])
    );
    assert_eq!(sq0.get(b"UR"), Some(&b"file:///ref.fa"[..]));
    assert_eq!(sq0.get(b"AS"), Some(&b"GRCh38"[..]));
    assert_eq!(sq0.get(b"SP"), Some(&b"Homo sapiens"[..]));

    Ok(())
}

#[test]
fn write_dict_writes_hd_and_sq_only_and_roundtrips() -> io::Result<()> {
    let mut header = Header::parse_sam_text(
        b"@HD\tVN:1.6\tSO:coordinate\n\
          @SQ\tSN:chr1\tLN:1000\tM5:aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa\tUR:file:///a.fa\tAS:hg38\tSP:human\n\
          @RG\tID:rg1\tSM:sample1\n\
          @PG\tID:tool\tPN:tool\n\
          @CO\tsome comment\n",
    )?;

    let mut out = Vec::new();
    header.write_dict(&mut out)?;
    let expected = b"@HD\tVN:1.6\tSO:coordinate\n\
                     @SQ\tSN:chr1\tLN:1000\tM5:aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa\tUR:file:///a.fa\tAS:hg38\tSP:human\n";
    assert_eq!(out, expected);

    let reparsed = Header::read_dict(Cursor::new(&out))?;
    assert_eq!(reparsed.references(), header.references());
    assert_eq!(reparsed.sort_order(), Some(SortOrder::Coordinate));
    assert_eq!(reparsed.read_groups().count(), 0);
    assert_eq!(reparsed.programs().count(), 0);

    // Header without @HD gets default @HD\tVN:1.6.
    header.retain_records(|r| r.kind() == *b"SQ");
    let mut out_no_hd = Vec::new();
    header.write_dict(&mut out_no_hd)?;
    assert!(out_no_hd.starts_with(b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000"));
    Ok(())
}

#[test]
fn dict_path_roundtrip() -> io::Result<()> {
    let path = std::env::temp_dir().join(format!("okazaki-sam-dict-{}.dict", std::process::id()));
    let mut header = Header::new();
    header.add_reference("contigA", 12_345)?;
    header.set_reference_sequence_field(0, *b"M5", b"0123456789abcdef0123456789abcdef")?;
    header.set_reference_sequence_field(0, *b"SP", b"E. coli")?;

    header.write_dict_to_path(&path)?;
    let loaded = Header::read_dict_from_path(&path)?;
    let _ = std::fs::remove_file(&path);

    assert_eq!(loaded.references(), header.references());
    assert_eq!(
        loaded.reference_sequence_record(0).unwrap().get(b"SP"),
        Some(&b"E. coli"[..])
    );
    Ok(())
}

#[test]
fn read_dict_rejects_invalid_records_and_duplicate_hd() {
    let dup_hd = b"@HD\tVN:1.6\n@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n";
    assert_eq!(
        Header::read_dict(Cursor::new(&dup_hd[..]))
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );

    let with_rg = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n@RG\tID:r1\n";
    assert_eq!(
        Header::read_dict(Cursor::new(&with_rg[..]))
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );

    let bad_line = b"not a header line\n";
    assert_eq!(
        Header::read_dict(Cursor::new(&bad_line[..]))
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );
}

#[test]
fn write_dict_rejects_out_of_range_reference_length() -> io::Result<()> {
    let mut header = Header::new();
    header.add_reference("zero", 0)?;
    let mut out = Vec::new();
    assert_eq!(
        header.write_dict(&mut out).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );

    let mut h2 = Header::new();
    h2.push_record(HeaderRecord::Comment(b"c".to_vec()))?;
    h2.add_reference("ok", 10)?;
    out.clear();
    h2.write_dict(&mut out)?;
    assert_eq!(out, b"@HD\tVN:1.6\n@SQ\tSN:ok\tLN:10\n");
    Ok(())
}
