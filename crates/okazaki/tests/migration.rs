//! Runs the Rust examples of `docs/migration.md` on small test files.
//!
//! Each example is kept in `tests/migration/<function>.rs`, compiled here with `include!`, and
//! checked to be identical to its code block in the guide, so the guide shows code that runs.
#![cfg(all(feature = "bam", feature = "fastx"))]

use std::fs;
use std::path::{Path, PathBuf};

use okazaki::bam::{IndexFormat, RecordBuilder, WriterBuilder};
use okazaki::sam::{CigarKind, CigarOp, Flags, Header};

const GUIDE: &str = include_str!("../../../docs/migration.md");

const SNIPPETS: [(&str, &str); 6] = [
    ("total_bases", include_str!("migration/total_bases.rs")),
    ("count_mapped", include_str!("migration/count_mapped.rs")),
    ("count_region", include_str!("migration/count_region.rs")),
    (
        "scan_any_alignment",
        include_str!("migration/scan_any_alignment.rs"),
    ),
    ("fastq_gc", include_str!("migration/fastq_gc.rs")),
    ("count_pairs", include_str!("migration/count_pairs.rs")),
];

struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "okazaki-migration-test-{}-{name}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn write(&self, name: &str, text: &str) -> PathBuf {
        let path = self.0.join(name);
        fs::write(&path, text).unwrap();
        path
    }

    /// Two FASTQ records: 10 bases, 4 of them G or C.
    fn fastq(&self) -> PathBuf {
        self.write("reads.fq", "@r1\nACGTGG\n+\nIIIIII\n@r2\nATAT\n+\nIIII\n")
    }

    /// The BAM of [`write_bam`], with its index.
    fn bam(&self) -> PathBuf {
        let path = self.0.join("aln.bam");
        write_bam(&path);
        path
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The Rust code blocks of the guide, in order.
fn guide_blocks() -> Vec<&'static str> {
    let mut blocks = Vec::new();
    let mut rest = GUIDE;
    while let Some(start) = rest.find("```rust\n") {
        let body = &rest[start + "```rust\n".len()..];
        let end = body.find("```").expect("closed code block");
        blocks.push(&body[..end]);
        rest = &body[end + 3..];
    }
    blocks
}

#[test]
fn every_guide_example_is_run_here() {
    let blocks = guide_blocks();
    assert_eq!(blocks.len(), SNIPPETS.len(), "a guide example has no test");
    for (block, (name, snippet)) in blocks.iter().zip(SNIPPETS) {
        assert_eq!(
            *block, snippet,
            "docs/migration.md differs from tests/migration/{name}.rs"
        );
    }
}

/// Writes a coordinate-sorted BAM with a `.bai`: `a` (MAPQ 60) at 100, `b` (MAPQ 10) at 200 and
/// `c` (MAPQ 60) at 5000 on `c1`, and the unplaced unmapped `d`.
fn write_bam(path: &Path) {
    let mut header = Header::new();
    header.add_reference("c1", 10_000).unwrap();
    let mut writer = WriterBuilder::new()
        .set_index_format(IndexFormat::Bai)
        .build_from_path(path)
        .unwrap();
    writer.write_header(&header).unwrap();
    for (name, pos, mapq) in [("a", 100, 60), ("b", 200, 10), ("c", 5000, 60)] {
        let record = RecordBuilder::new()
            .set_name(name)
            .set_flags(Flags::empty())
            .set_reference_id(Some(0))
            .set_alignment_start(Some(pos))
            .set_mapping_quality(Some(mapq))
            .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
            .set_sequence("ACGT")
            .build()
            .unwrap();
        writer.write_record(record.as_ref()).unwrap();
    }
    let unmapped = RecordBuilder::new()
        .set_name("d")
        .set_flags(Flags::UNMAPPED)
        .set_sequence("ACGT")
        .build()
        .unwrap();
    writer.write_record(unmapped.as_ref()).unwrap();
    let (_, index) = writer.finish_with_index().unwrap();
    let okazaki::bam::Index::Bai(index) = index else {
        panic!("expected a BAI index");
    };
    let mut bai = path.as_os_str().to_owned();
    bai.push(".bai");
    index.write_to_path(PathBuf::from(bai)).unwrap();
}

mod total_bases {
    include!("migration/total_bases.rs");

    #[test]
    fn runs() {
        let tmp = super::TempDir::new("total-bases");
        assert_eq!(total_bases(&tmp.fastq()).unwrap(), 10);
    }
}

mod fastq_gc {
    include!("migration/fastq_gc.rs");

    #[test]
    fn runs() {
        let tmp = super::TempDir::new("fastq-gc");
        assert_eq!(fastq_gc(&tmp.fastq()).unwrap(), (10, 4));
    }
}

mod count_pairs {
    include!("migration/count_pairs.rs");

    #[test]
    fn runs() {
        let tmp = super::TempDir::new("count-pairs");
        let r1 = tmp.write("r1.fq", "@p1/1\nACGT\n+\nIIII\n@p2/1\nACGT\n+\nIIII\n");
        let r2 = tmp.write("r2.fq", "@p1/2\nTTTT\n+\nIIII\n@p2/2\nTTTT\n+\nIIII\n");
        assert_eq!(count_pairs(&r1, &r2).unwrap(), 2);
    }
}

mod count_mapped {
    include!("migration/count_mapped.rs");

    #[test]
    fn runs() {
        let tmp = super::TempDir::new("count-mapped");
        assert_eq!(count_mapped(&tmp.bam()).unwrap(), 2);
    }
}

mod count_region {
    include!("migration/count_region.rs");

    #[test]
    fn runs() {
        let tmp = super::TempDir::new("count-region");
        assert_eq!(count_region(&tmp.bam(), "c1:1-1000").unwrap(), 2);
    }
}

mod scan_any_alignment {
    include!("migration/scan_any_alignment.rs");

    #[test]
    fn runs() {
        let tmp = super::TempDir::new("scan-any");
        assert_eq!(scan_any_alignment(&tmp.bam()).unwrap(), 4);
        let sam = tmp.write(
            "aln.sam",
            "@SQ\tSN:c1\tLN:10000\nx\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\t*\n",
        );
        assert_eq!(scan_any_alignment(&sam).unwrap(), 1);
    }
}
