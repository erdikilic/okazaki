//! Integration tests for streaming BAM pileup and difference-array per-base depth.

use std::io;

use okazaki_bam::{Pileup, PileupConfig, Record, RecordBuilder, per_base_depth};
use okazaki_sam::{CigarKind, CigarOp, Flags};

#[allow(clippy::too_many_arguments)]
fn make_read(
    name: &str,
    ref_id: usize,
    start_1based: u32,
    cigar: Vec<CigarOp>,
    seq: &[u8],
    qual: &[u8],
    flags: Flags,
    mapq: Option<u8>,
) -> Record {
    RecordBuilder::new()
        .set_name(name)
        .set_flags(flags)
        .set_reference_id(Some(ref_id))
        .set_alignment_start(Some(start_1based))
        .set_mapping_quality(mapq)
        .set_cigar(cigar)
        .set_sequence(seq)
        .set_quality_scores(qual)
        .build()
        .unwrap()
}

#[test]
fn pileup_indels_deletions_refskips_head_tail_and_depth_consistency() -> io::Result<()> {
    // r1: pos 0..6, 2M 2I 2M 2D 2M -> covers ref 0,1,2,3,(del 4,5),6,7 -> ref 0..8
    //   query: 2M(0,1="AC"), 2I(2,3="TT"), 2M(4,5="GT"), 2D, 2M(6,7="AA")
    let r1 = make_read(
        "r1",
        0,
        1,
        vec![
            CigarOp::new(CigarKind::SoftClip, 1),
            CigarOp::new(CigarKind::Match, 2),
            CigarOp::new(CigarKind::Insertion, 2),
            CigarOp::new(CigarKind::Match, 2),
            CigarOp::new(CigarKind::Deletion, 2),
            CigarOp::new(CigarKind::Match, 2),
        ],
        b"NACTTGTAA",
        &[10, 30, 31, 32, 33, 34, 35, 36, 37],
        Flags::empty(),
        Some(60),
    );
    // r2: pos 2..9, 2M 3N 2M -> ref 2,3,(skip 4,5,6),7,8
    let r2 = make_read(
        "r2",
        0,
        3,
        vec![
            CigarOp::new(CigarKind::Match, 2),
            CigarOp::new(CigarKind::Skip, 3),
            CigarOp::new(CigarKind::Match, 2),
        ],
        b"GTCC",
        &[40, 40, 40, 40],
        Flags::REVERSE_COMPLEMENTED,
        Some(50),
    );
    // r3: on contig 1, pos 10..12
    let r3 = make_read(
        "r3",
        1,
        11,
        vec![CigarOp::new(CigarKind::Match, 2)],
        b"GG",
        &[25, 25],
        Flags::empty(),
        Some(40),
    );

    let config = PileupConfig::default();
    let cols: Vec<_> = Pileup::new(
        [Ok(r1.clone()), Ok(r2.clone()), Ok(r3.clone())].into_iter(),
        config.clone(),
    )
    .collect::<io::Result<_>>()?;

    // Contig 0 covers 0..9 (9 cols), contig 1 covers 10..12 (2 cols).
    assert_eq!(cols.len(), 11);

    // Col 0: r1 head, qpos 1 (after 1S), base A, qual 30
    assert_eq!(cols[0].reference_id(), 0);
    assert_eq!(cols[0].position(), 0);
    assert_eq!(cols[0].position_1based(), 1);
    assert_eq!(cols[0].depth(), 1);
    let e0 = cols[0].entries()[0];
    assert_eq!(e0.query_pos, Some(1));
    assert_eq!(e0.base, Some(b'A'));
    assert_eq!(e0.qual, Some(30));
    assert!(e0.is_head);
    assert!(!e0.is_tail);
    assert_eq!(e0.indel, 0);

    // Col 1: r1 before 2I -> indel = +2
    assert_eq!(cols[1].entries()[0].query_pos, Some(2));
    assert_eq!(cols[1].entries()[0].base, Some(b'C'));
    assert_eq!(cols[1].entries()[0].indel, 2);

    // Col 2: r1 (after 2I -> qpos 5 = 'G') and r2 head (qpos 0 = 'G')
    assert_eq!(cols[2].depth(), 2);
    assert_eq!(cols[2].entries()[0].query_pos, Some(5));
    assert_eq!(cols[2].entries()[0].base, Some(b'G'));
    assert_eq!(cols[2].entries()[1].query_pos, Some(0));
    assert!(cols[2].entries()[1].is_head);
    assert_eq!(cols[2].entries()[1].flags, Flags::REVERSE_COMPLEMENTED);
    assert_eq!(cols[2].entries()[1].mapq, 50);

    // Col 3: r1 before 2D -> indel = -2; r2 before 3N -> indel = 0
    assert_eq!(cols[3].entries()[0].indel, -2);
    assert_eq!(cols[3].entries()[1].indel, 0);

    // Col 4: r1 is_del, r2 is_refskip
    assert_eq!(cols[4].depth(), 2);
    assert!(cols[4].entries()[0].is_del);
    assert!(!cols[4].entries()[0].is_refskip);
    assert_eq!(cols[4].entries()[0].base, None);
    assert!(!cols[4].entries()[1].is_del);
    assert!(cols[4].entries()[1].is_refskip);

    // Col 7: r1 tail, r2 resumes at qpos 2 ('C')
    assert!(cols[7].entries()[0].is_tail);
    assert_eq!(cols[7].entries()[0].base, Some(b'A'));
    assert!(!cols[7].entries()[1].is_refskip);
    assert_eq!(cols[7].entries()[1].query_pos, Some(2));
    assert_eq!(cols[7].entries()[1].base, Some(b'C'));

    // Col 8: r2 tail
    assert_eq!(cols[8].depth(), 1);
    assert!(cols[8].entries()[0].is_tail);

    // Contig 1: cols 9 and 10
    assert_eq!(cols[9].reference_id(), 1);
    assert_eq!(cols[9].position(), 10);
    assert_eq!(cols[10].reference_id(), 1);
    assert_eq!(cols[10].position(), 11);

    // Compare per_base_depth on contig 0 (0..10):
    // r1 covers 0,1,2,3,4(del),5(del),6,7; r2 covers 2,3,(skip 4,5,6),7,8
    // With include_deletions = true: [1, 1, 2, 2, 1, 1, 1, 2, 1, 0]
    let depths_with_del = per_base_depth(
        [Ok(r1.clone()), Ok(r2.clone()), Ok(r3.clone())],
        0,
        0,
        10,
        &config,
    )?;
    assert_eq!(depths_with_del, vec![1, 1, 2, 2, 1, 1, 1, 2, 1, 0]);

    // With include_deletions = false: [1, 1, 2, 2, 0, 0, 1, 2, 1, 0]
    let no_del = config.set_include_deletions(false);
    let depths_no_del = per_base_depth([Ok(r1), Ok(r2), Ok(r3)], 0, 0, 10, &no_del)?;
    assert_eq!(depths_no_del, vec![1, 1, 2, 2, 0, 0, 1, 2, 1, 0]);
    Ok(())
}

#[test]
fn pileup_filters_max_depth_mapq_flags_and_base_qual() -> io::Result<()> {
    let records = vec![
        // Filtered by DUPLICATE flag
        make_read(
            "dup",
            0,
            1,
            vec![CigarOp::new(CigarKind::Match, 4)],
            b"AAAA",
            &[30, 30, 30, 30],
            Flags::DUPLICATE,
            Some(60),
        ),
        // Filtered by min_mapq = 20
        make_read(
            "low_mq",
            0,
            1,
            vec![CigarOp::new(CigarKind::Match, 4)],
            b"CCCC",
            &[30, 30, 30, 30],
            Flags::empty(),
            Some(10),
        ),
        // Passes; base 1 has low qual 5
        make_read(
            "ok1",
            0,
            1,
            vec![CigarOp::new(CigarKind::Match, 4)],
            b"ACGT",
            &[30, 5, 30, 30],
            Flags::empty(),
            Some(30),
        ),
        // Passes; all high qual
        make_read(
            "ok2",
            0,
            1,
            vec![CigarOp::new(CigarKind::Match, 4)],
            b"TGCA",
            &[30, 30, 30, 30],
            Flags::empty(),
            Some(60),
        ),
        // Exceeds max_depth = 2
        make_read(
            "ok3",
            0,
            1,
            vec![CigarOp::new(CigarKind::Match, 4)],
            b"TTTT",
            &[30, 30, 30, 30],
            Flags::empty(),
            Some(60),
        ),
    ];

    let cfg = PileupConfig::new()
        .set_max_depth(2)
        .set_min_mapq(20)
        .set_min_base_qual(20);
    let cols: Vec<_> =
        Pileup::new(records.iter().cloned().map(Ok), cfg.clone()).collect::<io::Result<_>>()?;
    assert_eq!(cols.len(), 4);
    assert_eq!(cols[0].depth(), 2);
    assert_eq!(cols[1].depth(), 1); // ok1 base 1 filtered by min_base_qual
    assert_eq!(cols[1].entries()[0].base, Some(b'G'));
    assert_eq!(cols[2].depth(), 2);
    assert_eq!(cols[3].depth(), 2);

    // `per_base_depth` ignores `max_depth`, as `samtools depth` does; ok1 base 1 fails
    // min_base_qual.
    let depths = per_base_depth(records.into_iter().map(Ok), 0, 0, 4, &cfg)?;
    assert_eq!(depths, vec![3, 2, 3, 3]);
    Ok(())
}

#[test]
fn min_mapq_keeps_unavailable_mapq_like_samtools() -> io::Result<()> {
    // `samtools mpileup -q 1` and `samtools depth -Q 1` compare the raw MAPQ byte, so a read with
    // MAPQ 255 passes.
    let read = make_read(
        "na_mq",
        0,
        1,
        vec![CigarOp::new(CigarKind::Match, 4)],
        b"GGGG",
        &[30, 30, 30, 30],
        Flags::empty(),
        None,
    );
    let cfg = PileupConfig::new().set_min_mapq(1);
    let cols: Vec<_> =
        Pileup::new([Ok(read.clone())].into_iter(), cfg.clone()).collect::<io::Result<_>>()?;
    assert_eq!(cols.len(), 4);
    assert!(cols.iter().all(|c| c.depth() == 1));
    assert_eq!(per_base_depth([Ok(read)], 0, 0, 4, &cfg)?, vec![1; 4]);
    Ok(())
}

#[test]
fn pileup_and_per_base_depth_follow_mpileup_and_depth() -> io::Result<()> {
    let m = |n| vec![CigarOp::new(CigarKind::Match, n)];
    let r1 = make_read(
        "r1",
        0,
        1,
        m(4),
        b"ACGT",
        &[30; 4],
        Flags::empty(),
        Some(60),
    );
    let r2 = make_read(
        "r2",
        0,
        1,
        m(8),
        b"ACGTACGT",
        &[30; 8],
        Flags::empty(),
        Some(60),
    );

    // `samtools mpileup -d 1`: r2 is dropped when admitted and never reappears.
    let cfg = PileupConfig::new().set_max_depth(1);
    let cols: Vec<_> = Pileup::new([Ok(r1.clone()), Ok(r2.clone())].into_iter(), cfg.clone())
        .collect::<io::Result<_>>()?;
    assert_eq!(
        cols.iter()
            .map(|c| (c.position(), c.depth()))
            .collect::<Vec<_>>(),
        vec![(0, 1), (1, 1), (2, 1), (3, 1)]
    );
    // `samtools depth` ignores the depth limit.
    assert_eq!(
        per_base_depth([Ok(r1), Ok(r2)], 0, 0, 8, &cfg)?,
        vec![2, 2, 2, 2, 1, 1, 1, 1]
    );

    // A read inside a reference skip is a column entry (mpileup prints it as `>`), but
    // `samtools depth` does not count it.
    let spliced = make_read(
        "spliced",
        0,
        1,
        vec![
            CigarOp::new(CigarKind::Match, 2),
            CigarOp::new(CigarKind::Skip, 2),
            CigarOp::new(CigarKind::Match, 2),
        ],
        b"ACGT",
        &[30; 4],
        Flags::empty(),
        Some(60),
    );
    let full = make_read(
        "full",
        0,
        1,
        m(6),
        b"ACGTAC",
        &[30; 6],
        Flags::empty(),
        Some(60),
    );
    let cfg = PileupConfig::new();
    let cols: Vec<_> = Pileup::new(
        [Ok(spliced.clone()), Ok(full.clone())].into_iter(),
        cfg.clone(),
    )
    .collect::<io::Result<_>>()?;
    assert_eq!(cols[2].depth(), 2);
    assert_eq!(
        per_base_depth([Ok(spliced), Ok(full)], 0, 0, 6, &cfg)?,
        vec![2, 2, 1, 1, 2, 2]
    );
    Ok(())
}

#[test]
fn pileup_rejects_unsorted_input() {
    let r1 = make_read(
        "r1",
        0,
        10,
        vec![CigarOp::new(CigarKind::Match, 4)],
        b"ACGT",
        &[30; 4],
        Flags::empty(),
        Some(60),
    );
    let r2 = make_read(
        "r2",
        0,
        5,
        vec![CigarOp::new(CigarKind::Match, 4)],
        b"ACGT",
        &[30; 4],
        Flags::empty(),
        Some(60),
    );
    let err = Pileup::new(
        [Ok(r1.clone()), Ok(r2)].into_iter(),
        PileupConfig::default(),
    )
    .collect::<io::Result<Vec<_>>>()
    .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    // Backwards across contigs also rejected.
    let c1 = make_read(
        "c1",
        1,
        1,
        vec![CigarOp::new(CigarKind::Match, 4)],
        b"ACGT",
        &[30; 4],
        Flags::empty(),
        Some(60),
    );
    let err2 = Pileup::new([Ok(c1), Ok(r1)].into_iter(), PileupConfig::default())
        .collect::<io::Result<Vec<_>>>()
        .unwrap_err();
    assert_eq!(err2.kind(), io::ErrorKind::InvalidData);
}

#[test]
fn pileup_refskip_reads_do_not_starve_nested_exon_under_max_depth() -> io::Result<()> {
    // Three spliced reads (`2M6N2M`) starting at 1-based pos 1 cover 0-based [0..2), skip [2..8),
    // and cover [8..10). With max_depth = 3, all three are admitted at pos 0.
    let mut records = Vec::new();
    for i in 0..3 {
        records.push(make_read(
            &format!("intron_{i}"),
            0,
            1,
            vec![
                CigarOp::new(CigarKind::Match, 2),
                CigarOp::new(CigarKind::Skip, 6),
                CigarOp::new(CigarKind::Match, 2),
            ],
            b"ACGT",
            &[30; 4],
            Flags::empty(),
            Some(60),
        ));
    }
    // Two aligned reads starting on a nested exon inside the intron at 0-based pos 4..6.
    for i in 0..2 {
        records.push(make_read(
            &format!("exon_{i}"),
            0,
            5, // 1-based 5 -> 0-based 4
            vec![CigarOp::new(CigarKind::Match, 2)],
            b"TT",
            &[30; 2],
            Flags::empty(),
            Some(60),
        ));
    }

    let cfg = PileupConfig::new().set_max_depth(3);
    let cols: Vec<_> = Pileup::new(records.into_iter().map(Ok), cfg).collect::<io::Result<_>>()?;
    assert_eq!(cols.len(), 10);

    // At 0-based pos 4 and 5, all 3 refskip entries and both nested exon base entries are present.
    for pos in [4usize, 5] {
        assert_eq!(cols[pos].position(), pos as u32);
        let refskips = cols[pos].entries().iter().filter(|e| e.is_refskip).count();
        let bases: Vec<_> = cols[pos].entries().iter().filter_map(|e| e.base).collect();
        assert_eq!(refskips, 3);
        assert_eq!(bases, vec![b'T', b'T']);
    }
    Ok(())
}

#[test]
fn per_base_depth_edge_cases() -> io::Result<()> {
    let cfg = PileupConfig::default();
    assert!(per_base_depth(std::iter::empty(), 0, 10, 10, &cfg)?.is_empty());
    assert_eq!(
        per_base_depth(std::iter::empty(), 0, 20, 10, &cfg)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    Ok(())
}
