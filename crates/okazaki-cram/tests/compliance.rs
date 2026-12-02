//! Runs the CRAM conformance suite of the hts-specs repository.
//!
//! Set `OKAZAKI_TEST_CRAM_SPECS` to its `test/cram` directory (holding `3.0/`, `3.1/` and
//! `ce.fa`). Every `3.0/passed` file must decode to the records of the SAM file next to it, the
//! `level-*` files of both versions must decode to the same records, and the index queries
//! listed in the suite's README must return the documented number of records. MD and NM stored
//! in the files are kept when the reader computes the missing ones. The tests pass without
//! checking anything when the variable is unset.

use std::fs;
use std::io::{self, Cursor};
use std::path::{Path, PathBuf};

use okazaki_cram::{IndexedReader as CramIndexedReader, Reader, ReaderBuilder, Record, Region};
use okazaki_fasta::IndexedReader;
use okazaki_sam as sam;
use okazaki_sam::{AuxValueBuf, Header};

fn root() -> Option<PathBuf> {
    std::env::var_os("OKAZAKI_TEST_CRAM_SPECS").map(PathBuf::from)
}

fn open(root: &Path, cram: &Path) -> io::Result<Reader<io::BufReader<fs::File>>> {
    let reference = IndexedReader::from_path(root.join("ce.fa"))?;
    ReaderBuilder::new()
        .set_reference(reference)
        .build_from_path(cram)
}

fn open_indexed(
    root: &Path,
    cram: &Path,
) -> io::Result<CramIndexedReader<io::BufReader<fs::File>>> {
    let reference = IndexedReader::from_path(root.join("ce.fa"))?;
    let mut reader = CramIndexedReader::from_path(cram)?;
    reader.set_reference(reference);
    Ok(reader)
}

/// Decodes the stored records. The SAM files of the suite hold the stored fields only, so MD
/// and NM are not computed.
fn decode(root: &Path, cram: &Path) -> io::Result<(Header, Vec<Record>)> {
    let mut reader = open(root, cram)?;
    reader.set_generate_md_nm(false);
    let header = reader.read_header()?;
    let records = reader.records().collect::<io::Result<Vec<_>>>()?;
    Ok((header, records))
}

/// Integer auxiliary values compared by value, as SAM text does not keep the integer width.
fn aux_text(aux: &[(okazaki_sam::Tag, AuxValueBuf)]) -> Vec<String> {
    aux.iter()
        .map(|(t, v)| {
            let mut out = Vec::new();
            let v = match v {
                AuxValueBuf::Int8(n) => AuxValueBuf::Int32(i32::from(*n)),
                AuxValueBuf::UInt8(n) => AuxValueBuf::Int32(i32::from(*n)),
                AuxValueBuf::Int16(n) => AuxValueBuf::Int32(i32::from(*n)),
                AuxValueBuf::UInt16(n) => AuxValueBuf::Int32(i32::from(*n)),
                AuxValueBuf::UInt32(n) => {
                    i32::try_from(*n).map_or(AuxValueBuf::UInt32(*n), AuxValueBuf::Int32)
                },
                other => other.clone(),
            };
            okazaki_sam::format_aux_buf_text(&mut out, *t, &v);
            String::from_utf8(out).unwrap()
        })
        .collect()
}

fn sam_line(r: &sam::Record) -> String {
    let mut out = Vec::new();
    r.format_into(&mut out);
    String::from_utf8_lossy(&out).trim_end().to_owned()
}

#[test]
fn passed_files_match_their_sam() {
    let Some(root) = root() else { return };
    let dir = root.join("3.0/passed");
    let mut files: Vec<PathBuf> = fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "cram") && p.with_extension("sam").exists())
        .collect();
    files.sort();
    assert!(!files.is_empty());
    let mut failures = Vec::new();
    for path in &files {
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        let (header, records) = match decode(&root, path) {
            Ok(r) => r,
            Err(e) => {
                failures.push(format!("{name}: {e}"));
                continue;
            },
        };
        let text = fs::read(path.with_extension("sam")).unwrap();
        let mut sam = sam::Reader::new(Cursor::new(text));
        sam.read_header().unwrap();
        let mut expected = Vec::new();
        let mut r = sam::Record::new();
        while sam.read_record(&mut r).unwrap() {
            expected.push(r.clone());
        }
        if records.len() != expected.len() {
            failures.push(format!(
                "{name}: {} records, expected {}",
                records.len(),
                expected.len()
            ));
            continue;
        }
        for (i, (a, e)) in records.iter().zip(&expected).enumerate() {
            let mut a = a.to_sam_record(&header).unwrap();
            let mut e = e.clone();
            let (a_aux, e_aux) = (aux_text(&a.aux), aux_text(&e.aux));
            a.aux.clear();
            e.aux.clear();
            if a != e || a_aux != e_aux {
                failures.push(format!(
                    "{name}: record {i}\n  got      {}\t{}\n  expected {}\t{}",
                    sam_line(&a),
                    a_aux.join("\t"),
                    sam_line(&e),
                    e_aux.join("\t")
                ));
                break;
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} of {} files differ:\n{}",
        failures.len(),
        files.len(),
        failures.join("\n")
    );
}

/// The files that store MD and NM, valid (`0707`) or not (`0708`), keep the stored values when
/// the reader computes MD and NM.
#[test]
fn stored_md_and_nm_are_kept() {
    let Some(root) = root() else { return };
    for name in ["0707_tag", "0708_tag"] {
        let path = root.join(format!("3.0/passed/{name}.cram"));
        let mut reader = open(&root, &path).unwrap();
        reader.read_header().unwrap();
        let records = reader.records().collect::<io::Result<Vec<_>>>().unwrap();
        let (_, stored) = decode(&root, &path).unwrap();
        assert!(!records.is_empty());
        for (a, b) in records.iter().zip(&stored) {
            assert!(
                a.aux
                    .iter()
                    .any(|(t, _)| *t == okazaki_sam::Tag::from(*b"MD"))
            );
            assert_eq!(a, b, "{name}");
        }
    }
}

#[test]
fn compression_levels_decode_alike() {
    let Some(root) = root() else { return };
    let mut decoded = Vec::new();
    for version in ["3.0", "3.1"] {
        for level in 1..=4 {
            let path = root.join(format!("{version}/passed/level-{level}.cram"));
            if !path.exists() {
                continue;
            }
            let (_, records) =
                decode(&root, &path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
            decoded.push((path, records));
        }
    }
    assert!(decoded.len() >= 7, "level files missing");
    let (first_path, first) = &decoded[0];
    assert!(!first.is_empty());
    for (path, records) in &decoded[1..] {
        assert_eq!(
            records.len(),
            first.len(),
            "{} vs {}",
            path.display(),
            first_path.display()
        );
        for (i, (a, b)) in records.iter().zip(first).enumerate() {
            assert!(
                a == b,
                "{} record {i} differs from {}:\n{a:?}\n{b:?}",
                path.display(),
                first_path.display()
            );
        }
    }
}

/// Reference name, region start and end, and expected number of records.
type Query = (&'static str, u32, u32, usize);

#[test]
fn index_queries_return_documented_counts() {
    let Some(root) = root() else { return };
    let cases: &[(&str, &[Query])] = &[
        ("1400_index_simple", &[("CHROMOSOME_I", 333, 444, 121)]),
        (
            "1402_index_3ref",
            &[
                ("CHROMOSOME_I", 100, 200, 110),
                ("CHROMOSOME_II", 5, 5, 5),
                ("CHROMOSOME_II", 10, 10, 10),
                ("CHROMOSOME_II", 15, 15, 5),
                ("CHROMOSOME_III", 15, 15, 10),
            ],
        ),
        ("1406_index_long", &[("CHROMOSOME_I", 500, 550, 61)]),
    ];
    let multi = [
        "1403_index_multiref",
        "1404_index_multislice",
        "1405_index_multisliceref",
    ];
    let mut all: Vec<(String, &[Query])> =
        cases.iter().map(|(n, q)| ((*n).to_owned(), *q)).collect();
    for m in multi {
        all.push((m.to_owned(), cases[1].1));
    }
    for (name, queries) in all {
        let path = root.join(format!("3.0/passed/{name}.cram"));
        let mut reader = open_indexed(&root, &path).unwrap();
        reader.read_header().unwrap();
        for &(chrom, start, end, count) in queries {
            let region = Region::new(chrom, u64::from(start)..=u64::from(end)).unwrap();
            let records = reader.query(&region).unwrap().count();
            assert_eq!(records, count, "{name} {chrom}:{start}-{end}");
        }
        if name != "1400_index_simple" && name != "1406_index_long" {
            assert_eq!(
                reader.query_unmapped().unwrap().count(),
                300,
                "{name} unmapped"
            );
        }
    }
    let path = root.join("3.0/passed/1401_index_unmapped.cram");
    let mut reader = open_indexed(&root, &path).unwrap();
    reader.read_header().unwrap();
    assert_eq!(reader.query_unmapped().unwrap().count(), 1000);
}
