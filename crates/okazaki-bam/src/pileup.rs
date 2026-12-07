//! Streaming coordinate-sorted pileup and fast difference-array per-base depth calculation.
//!
//! [`Pileup`] sweeps active reads across reference positions using an incremental CIGAR cursor
//! per active read, avoiding re-walking CIGAR operations at every column. When only per-base
//! coverage counts over a region are required, [`per_base_depth`] uses a difference array in
//! `O(records + region_len)` time.
//!
//! The two follow different samtools commands, so their depths can differ:
//! - [`Pileup`] follows `samtools mpileup`: `max_depth` drops reads when they are admitted (a
//!   dropped read never appears in a later column), and a read inside a reference skip (`N`) is an
//!   entry of the column, so [`PileupColumn::depth`] counts it.
//! - [`per_base_depth`] follows `samtools depth`: it ignores `max_depth`, as `samtools depth`
//!   ignores `-d`, and does not count reference skips.
//!
//! # Example
//!
//! ```
//! use okazaki_bam::{Pileup, PileupConfig, RecordBuilder, per_base_depth};
//! use okazaki_sam::{CigarKind, CigarOp, Flags};
//!
//! let r1 = RecordBuilder::new()
//!     .set_name("r1")
//!     .set_flags(Flags::empty())
//!     .set_reference_id(Some(0))
//!     .set_alignment_start(Some(1)) // 0-based 0..4
//!     .set_mapping_quality(Some(60))
//!     .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
//!     .set_sequence("ACGT")
//!     .set_quality_scores([30, 30, 30, 30])
//!     .build()?;
//! let r2 = RecordBuilder::new()
//!     .set_name("r2")
//!     .set_flags(Flags::empty())
//!     .set_reference_id(Some(0))
//!     .set_alignment_start(Some(3)) // 0-based 2..6
//!     .set_mapping_quality(Some(60))
//!     .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
//!     .set_sequence("GTTA")
//!     .set_quality_scores([30, 30, 30, 30])
//!     .build()?;
//!
//! let config = PileupConfig::default();
//! let columns: Vec<_> = Pileup::new([Ok(r1.clone()), Ok(r2.clone())].into_iter(), config.clone())
//!     .collect::<std::io::Result<_>>()?;
//! assert_eq!(columns.len(), 6);
//! assert_eq!(columns[2].position(), 2);
//! assert_eq!(columns[2].depth(), 2);
//!
//! let depths = per_base_depth([Ok(r1), Ok(r2)], 0, 0, 6, &config)?;
//! assert_eq!(depths, vec![1, 1, 2, 2, 1, 1]);
//! # Ok::<(), std::io::Error>(())
//! ```

use std::io;

use okazaki_sam::{CigarKind, CigarOp, Flags};

use crate::record::{Record, RecordRef};

/// Filtering and depth-cap settings for [`Pileup`] and [`per_base_depth`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PileupConfig {
    /// Maximum number of non-refskip active reads retained at a column by [`Pileup`] (default
    /// `8000`). Reads currently inside a reference skip (`N`) do not count toward this cap when
    /// admitting newly arriving reads. [`per_base_depth`] ignores it, as `samtools depth` does.
    pub max_depth: usize,
    /// Minimum mapping quality required to include a read (default `0`). The raw MAPQ byte is
    /// compared, as samtools does, so a read with unavailable mapping quality (`255`) passes any
    /// threshold.
    pub min_mapq: u8,
    /// Reads with any flag in this mask are excluded (default
    /// `UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE`).
    pub exclude_flags: Flags,
    /// Whether deletion (`D`) positions are emitted in pileup columns and counted by
    /// [`per_base_depth`] (default `true`). When `false`, deletion entries (and any `+I`
    /// insertion `indel` attached to a trailing `D` base) are omitted from [`PileupColumn`]s.
    pub include_deletions: bool,
    /// Minimum raw Phred base quality required to emit an aligned base entry (default `0`).
    /// Reads with absent quality scores are excluded at base positions whenever
    /// `min_base_qual > 0`. Deletion (`D`) entries carry no base quality and are retained
    /// whenever `include_deletions` is `true`, regardless of `min_base_qual`.
    pub min_base_qual: u8,
}

impl Default for PileupConfig {
    fn default() -> Self {
        Self {
            max_depth: 8000,
            min_mapq: 0,
            exclude_flags: Flags::UNMAPPED | Flags::SECONDARY | Flags::QC_FAIL | Flags::DUPLICATE,
            include_deletions: true,
            min_base_qual: 0,
        }
    }
}

impl PileupConfig {
    /// Creates a configuration with default settings (`max_depth = 8000`, `min_mapq = 0`,
    /// `exclude_flags = UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE`, `include_deletions = true`,
    /// `min_base_qual = 0`).
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the maximum active read depth per column.
    #[must_use]
    pub fn set_max_depth(mut self, max_depth: usize) -> Self {
        self.max_depth = max_depth;
        self
    }

    /// Sets the minimum mapping quality threshold.
    #[must_use]
    pub fn set_min_mapq(mut self, min_mapq: u8) -> Self {
        self.min_mapq = min_mapq;
        self
    }

    /// Sets the bitmask of flags that cause a read to be excluded.
    #[must_use]
    pub fn set_exclude_flags(mut self, exclude_flags: Flags) -> Self {
        self.exclude_flags = exclude_flags;
        self
    }

    /// Sets whether deletion (`D`) operations are included.
    #[must_use]
    pub fn set_include_deletions(mut self, include_deletions: bool) -> Self {
        self.include_deletions = include_deletions;
        self
    }

    /// Sets the minimum raw Phred base quality threshold.
    #[must_use]
    pub fn set_min_base_qual(mut self, min_base_qual: u8) -> Self {
        self.min_base_qual = min_base_qual;
        self
    }
}

/// One read's contribution to a [`PileupColumn`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PileupEntry {
    /// 0-based query position in the read's `SEQ`, or `None` for deletions (`D`) and reference
    /// skips (`N`).
    pub query_pos: Option<usize>,
    /// Uppercase ASCII base at `query_pos`, or `None` for deletions, reference skips, or empty
    /// `SEQ`.
    pub base: Option<u8>,
    /// Raw Phred quality score at `query_pos`, or `None` for deletions, reference skips, or
    /// absent `QUAL`.
    pub qual: Option<u8>,
    /// `true` if the read has a deletion (`D`) covering this column.
    pub is_del: bool,
    /// `true` if the read has a reference skip (`N`) covering this column.
    pub is_refskip: bool,
    /// `true` if this column is the leftmost reference position covered by the read.
    pub is_head: bool,
    /// `true` if this column is the rightmost reference position covered by the read.
    pub is_tail: bool,
    /// Indel immediately following this reference column: `+n` for an `n`-base insertion, `-n`
    /// for an `n`-base deletion, or `0` for none.
    pub indel: i32,
    /// Alignment bitflags of the contributing read.
    pub flags: Flags,
    /// Raw mapping quality byte of the contributing read (`255` if unavailable).
    pub mapq: u8,
}

/// All read entries aligned at a single reference coordinate.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PileupColumn {
    reference_id: u32,
    position: u32,
    entries: Vec<PileupEntry>,
}

impl PileupColumn {
    /// 0-based reference sequence index.
    #[inline]
    pub const fn reference_id(&self) -> u32 {
        self.reference_id
    }

    /// 0-based reference position of this column.
    #[inline]
    pub const fn position(&self) -> u32 {
        self.position
    }

    /// 1-based reference position of this column.
    #[inline]
    pub const fn position_1based(&self) -> u32 {
        self.position + 1
    }

    /// Number of read entries in this column.
    #[inline]
    pub fn depth(&self) -> usize {
        self.entries.len()
    }

    /// Read entries covering this column, in alignment-start order.
    #[inline]
    pub fn entries(&self) -> &[PileupEntry] {
        &self.entries
    }
}

#[inline]
fn record_passes_filters(r: RecordRef<'_>, config: &PileupConfig) -> bool {
    if r.flags().intersects(config.exclude_flags) {
        return false;
    }
    if r.raw_mapping_quality() < config.min_mapq {
        return false;
    }
    true
}

/// Per-read incremental CIGAR cursor maintained by [`Pileup`].
#[derive(Debug)]
struct ActiveRead {
    record: Record,
    cigar: Vec<CigarOp>,
    ref_start: u32,
    ref_end: u32,
    flags: Flags,
    mapq: u8,
    qual_absent: bool,
    op_idx: usize,
    op_offset: u32,
    ref_pos: u32,
    query_pos: usize,
}

impl ActiveRead {
    /// Initializes an active read cursor, returning `Ok(None)` if the read consumes no reference
    /// bases.
    fn new(record: Record, ref_start: u32) -> io::Result<Option<Self>> {
        let r = record.as_ref();
        let raw_cigar = r.cigar()?;
        let mut cigar = Vec::with_capacity(raw_cigar.len());
        let mut ref_span: u64 = 0;
        for op in raw_cigar.iter() {
            let op = op?;
            if op.kind().consumes_reference() {
                ref_span += u64::from(op.len());
            }
            cigar.push(op);
        }
        if ref_span == 0 {
            return Ok(None);
        }
        let ref_end = u64::from(ref_start)
            .checked_add(ref_span)
            .and_then(|v| u32::try_from(v).ok())
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "pileup read alignment end overflows u32",
                )
            })?;

        let mut op_idx = 0usize;
        let mut query_pos = 0usize;
        while op_idx < cigar.len() {
            let op = cigar[op_idx];
            if op.is_empty() {
                op_idx += 1;
                continue;
            }
            if op.kind().consumes_reference() {
                break;
            }
            if op.kind().consumes_query() {
                query_pos = query_pos.checked_add(op.len() as usize).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "pileup query position overflow")
                })?;
            }
            op_idx += 1;
        }
        if op_idx >= cigar.len() {
            return Ok(None);
        }

        let flags = r.flags();
        let mapq = r.raw_mapping_quality();
        let qual_absent = r.quality_scores_absent();

        Ok(Some(Self {
            record,
            cigar,
            ref_start,
            ref_end,
            flags,
            mapq,
            qual_absent,
            op_idx,
            op_offset: 0,
            ref_pos: ref_start,
            query_pos,
        }))
    }

    /// Returns `true` if this read's cursor is currently inside a reference skip (`N`).
    #[inline]
    fn is_in_refskip(&self) -> bool {
        self.cigar[self.op_idx].kind() == CigarKind::Skip
    }

    /// Computes the indel value immediately following the current reference base.
    fn next_indel(&self, current_op: CigarOp) -> i32 {
        if self.op_offset + 1 < current_op.len() {
            return 0;
        }
        let mut idx = self.op_idx + 1;
        while idx < self.cigar.len() {
            let next = self.cigar[idx];
            if next.is_empty() || next.kind() == CigarKind::Pad {
                idx += 1;
                continue;
            }
            return match next.kind() {
                CigarKind::Insertion => {
                    let mut total = i64::from(next.len());
                    let mut k = idx + 1;
                    while k < self.cigar.len() {
                        let follow = self.cigar[k];
                        if follow.kind() == CigarKind::Insertion {
                            total += i64::from(follow.len());
                            k += 1;
                        } else if follow.is_empty() || follow.kind() == CigarKind::Pad {
                            k += 1;
                        } else {
                            break;
                        }
                    }
                    total.min(i64::from(i32::MAX)) as i32
                },
                CigarKind::Deletion => {
                    let mut total = i64::from(next.len());
                    let mut k = idx + 1;
                    while k < self.cigar.len() {
                        let follow = self.cigar[k];
                        if follow.kind() == CigarKind::Deletion {
                            total += i64::from(follow.len());
                            k += 1;
                        } else if follow.is_empty() || follow.kind() == CigarKind::Pad {
                            k += 1;
                        } else {
                            break;
                        }
                    }
                    -(total.min(i64::from(i32::MAX)) as i32)
                },
                _ => 0,
            };
        }
        0
    }

    /// Produces this read's entry for column `pos` (if not filtered) and advances its cursor to
    /// `pos + 1`. Returns `(entry, still_active)`.
    fn step(&mut self, pos: u32, config: &PileupConfig) -> (Option<PileupEntry>, bool) {
        debug_assert_eq!(self.ref_pos, pos);
        let op = self.cigar[self.op_idx];
        let is_head = pos == self.ref_start;
        let is_tail = pos + 1 == self.ref_end;
        let indel = self.next_indel(op);

        let entry = match op.kind() {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                let qpos = self.query_pos;
                let r = self.record.as_ref();
                let base = r.sequence_base(qpos);
                let qual = if self.qual_absent {
                    None
                } else {
                    r.quality_scores().get(qpos).copied()
                };
                if config.min_base_qual > 0 && qual.is_none_or(|q| q < config.min_base_qual) {
                    None
                } else {
                    Some(PileupEntry {
                        query_pos: Some(qpos),
                        base,
                        qual,
                        is_del: false,
                        is_refskip: false,
                        is_head,
                        is_tail,
                        indel,
                        flags: self.flags,
                        mapq: self.mapq,
                    })
                }
            },
            CigarKind::Deletion => config.include_deletions.then_some(PileupEntry {
                query_pos: None,
                base: None,
                qual: None,
                is_del: true,
                is_refskip: false,
                is_head,
                is_tail,
                indel,
                flags: self.flags,
                mapq: self.mapq,
            }),
            CigarKind::Skip => Some(PileupEntry {
                query_pos: None,
                base: None,
                qual: None,
                is_del: false,
                is_refskip: true,
                is_head,
                is_tail,
                indel,
                flags: self.flags,
                mapq: self.mapq,
            }),
            _ => None,
        };

        // Advance cursor by one reference base.
        self.ref_pos += 1;
        self.op_offset += 1;
        if op.kind().consumes_query() {
            self.query_pos += 1;
        }
        if self.op_offset < op.len() {
            return (entry, true);
        }

        self.op_idx += 1;
        self.op_offset = 0;
        while self.op_idx < self.cigar.len() {
            let next = self.cigar[self.op_idx];
            if next.is_empty() {
                self.op_idx += 1;
                continue;
            }
            if next.kind().consumes_reference() {
                return (entry, true);
            }
            if next.kind().consumes_query() {
                self.query_pos += next.len() as usize;
            }
            self.op_idx += 1;
        }
        (entry, false)
    }
}

/// Streaming coordinate-sorted pileup iterator over BAM [`Record`]s.
///
/// Yields one [`PileupColumn`] per covered reference position (in coordinate order) that has at
/// least one entry after filtering. Verifies that placed input records are coordinate-sorted,
/// yielding [`io::ErrorKind::InvalidData`] if records move backwards on a reference or across
/// references.
#[derive(Debug)]
pub struct Pileup<I> {
    records: I,
    config: PileupConfig,
    pending: Option<(u32, u32, Record)>,
    active: Vec<ActiveRead>,
    current_ref: u32,
    current_pos: u32,
    last_seen: Option<(usize, u32)>,
    finished: bool,
}

impl<I> Pileup<I> {
    /// Creates a pileup iterator over coordinate-sorted BAM records using `config`.
    pub fn new(records: I, config: PileupConfig) -> Self {
        Self {
            records,
            config,
            pending: None,
            active: Vec::new(),
            current_ref: 0,
            current_pos: 0,
            last_seen: None,
            finished: false,
        }
    }
}

impl<I: Iterator<Item = io::Result<Record>>> Pileup<I> {
    /// Pulls the next placed, filter-passing record `(ref_id, start_0based, record)`, validating
    /// coordinate sort order on every placed record seen from the underlying stream.
    fn pull_next(&mut self) -> io::Result<Option<(u32, u32, Record)>> {
        if let Some(item) = self.pending.take() {
            return Ok(Some(item));
        }
        for res in self.records.by_ref() {
            let record = res?;
            let r = record.as_ref();
            let (Some(ref_id), Some(pos)) = (r.reference_id(), r.zero_based_start()) else {
                continue;
            };
            if let Some((prev_ref, prev_pos)) = self.last_seen
                && (ref_id, pos) < (prev_ref, prev_pos)
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BAM records are not coordinate-sorted",
                ));
            }
            self.last_seen = Some((ref_id, pos));

            if !record_passes_filters(r, &self.config) {
                continue;
            }
            let ref_id_u32 = u32::try_from(ref_id).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BAM reference index overflows u32",
                )
            })?;
            return Ok(Some((ref_id_u32, pos, record)));
        }
        Ok(None)
    }

    fn next_column(&mut self) -> io::Result<Option<PileupColumn>> {
        loop {
            if self.finished {
                return Ok(None);
            }

            if self.active.is_empty() {
                loop {
                    let Some((ref_id, pos, record)) = self.pull_next()? else {
                        self.finished = true;
                        return Ok(None);
                    };
                    if self.config.max_depth == 0 {
                        continue;
                    }
                    if let Some(active_read) = ActiveRead::new(record, pos)? {
                        self.current_ref = ref_id;
                        self.current_pos = pos;
                        self.active.push(active_read);
                        break;
                    }
                }
            }

            // Pull all reads on `current_ref` that start at or before `current_pos`.
            // Only active reads outside reference skips (`N`) count toward `max_depth`, so deep
            // intronic spans do not starve aligned reads starting on a nested exon.
            let mut non_refskip_active: Option<usize> = None;
            while let Some((ref_id, pos, record)) = self.pull_next()? {
                if ref_id == self.current_ref && pos <= self.current_pos {
                    let count = non_refskip_active.get_or_insert_with(|| {
                        self.active.iter().filter(|r| !r.is_in_refskip()).count()
                    });
                    if *count < self.config.max_depth
                        && let Some(active_read) = ActiveRead::new(record, pos)?
                    {
                        if !active_read.is_in_refskip() {
                            *count += 1;
                        }
                        self.active.push(active_read);
                    }
                } else {
                    self.pending = Some((ref_id, pos, record));
                    break;
                }
            }

            let pos = self.current_pos;
            let ref_id = self.current_ref;
            let mut entries = Vec::with_capacity(self.active.len());
            self.active.retain_mut(|read| {
                let (entry, keep) = read.step(pos, &self.config);
                if let Some(e) = entry {
                    entries.push(e);
                }
                keep
            });
            self.current_pos = pos.saturating_add(1);

            if !entries.is_empty() {
                return Ok(Some(PileupColumn {
                    reference_id: ref_id,
                    position: pos,
                    entries,
                }));
            }
        }
    }
}

impl<I: Iterator<Item = io::Result<Record>>> Iterator for Pileup<I> {
    type Item = io::Result<PileupColumn>;

    fn next(&mut self) -> Option<Self::Item> {
        match self.next_column() {
            Ok(Some(col)) => Some(Ok(col)),
            Ok(None) => None,
            Err(e) => {
                self.finished = true;
                Some(Err(e))
            },
        }
    }
}

/// Computes per-base read depth over 0-based half-open interval `[start_0based, end_0based)` on
/// `reference_id` using a difference array in `O(records + region_len)` time.
///
/// Applies the filtering options in `config` (`exclude_flags`, `min_mapq`, `include_deletions`
/// and `min_base_qual`). Like `samtools depth`, which ignores its `-d` option, it does not apply
/// `max_depth`, and reference skips (`N`) do not contribute to depth. [`Pileup`] differs on both
/// points; see the [module documentation](self).
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if `start_0based > end_0based`, and propagates any
/// error from `records` or malformed CIGAR data.
pub fn per_base_depth<I>(
    records: I,
    reference_id: u32,
    start_0based: u32,
    end_0based: u32,
    config: &PileupConfig,
) -> io::Result<Vec<u32>>
where
    I: IntoIterator<Item = io::Result<Record>>,
{
    if start_0based > end_0based {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("depth region start {start_0based} exceeds end {end_0based}"),
        ));
    }
    let len = (end_0based - start_0based) as usize;
    if len == 0 {
        return Ok(Vec::new());
    }

    let mut diff = vec![0i64; len + 1];
    let target_ref = reference_id as usize;

    for res in records {
        let record = res?;
        let r = record.as_ref();
        if r.reference_id() != Some(target_ref) {
            continue;
        }
        if !record_passes_filters(r, config) {
            continue;
        }
        let Some(mut rpos) = r.zero_based_start() else {
            continue;
        };
        if rpos >= end_0based {
            continue;
        }

        let cigar = r.cigar()?;
        if config.min_base_qual == 0 {
            for op in cigar.iter() {
                let op = op?;
                let op_len = op.len();
                match op.kind() {
                    CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                        let block_end = rpos.saturating_add(op_len);
                        let s = rpos.max(start_0based);
                        let e = block_end.min(end_0based);
                        if s < e {
                            diff[(s - start_0based) as usize] += 1;
                            diff[(e - start_0based) as usize] -= 1;
                        }
                        rpos = block_end;
                    },
                    CigarKind::Deletion => {
                        let block_end = rpos.saturating_add(op_len);
                        if config.include_deletions {
                            let s = rpos.max(start_0based);
                            let e = block_end.min(end_0based);
                            if s < e {
                                diff[(s - start_0based) as usize] += 1;
                                diff[(e - start_0based) as usize] -= 1;
                            }
                        }
                        rpos = block_end;
                    },
                    CigarKind::Skip => {
                        rpos = rpos.saturating_add(op_len);
                    },
                    CigarKind::Insertion
                    | CigarKind::SoftClip
                    | CigarKind::HardClip
                    | CigarKind::Pad => {},
                }
                if rpos >= end_0based {
                    break;
                }
            }
        } else {
            let quals = r.quality_scores();
            let qual_absent = r.quality_scores_absent();
            let mut qpos = 0usize;
            for op in cigar.iter() {
                let op = op?;
                let op_len = op.len();
                match op.kind() {
                    CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                        let block_end = rpos.saturating_add(op_len);
                        if !qual_absent {
                            let s = rpos.max(start_0based);
                            let e = block_end.min(end_0based);
                            for p in s..e {
                                let qi = qpos + (p - rpos) as usize;
                                if quals.get(qi).is_some_and(|&q| q >= config.min_base_qual) {
                                    let idx = (p - start_0based) as usize;
                                    diff[idx] += 1;
                                    diff[idx + 1] -= 1;
                                }
                            }
                        }
                        rpos = block_end;
                        qpos += op_len as usize;
                    },
                    CigarKind::Deletion => {
                        let block_end = rpos.saturating_add(op_len);
                        if config.include_deletions {
                            let s = rpos.max(start_0based);
                            let e = block_end.min(end_0based);
                            if s < e {
                                diff[(s - start_0based) as usize] += 1;
                                diff[(e - start_0based) as usize] -= 1;
                            }
                        }
                        rpos = block_end;
                    },
                    CigarKind::Skip => {
                        rpos = rpos.saturating_add(op_len);
                    },
                    CigarKind::Insertion | CigarKind::SoftClip => {
                        qpos += op_len as usize;
                    },
                    CigarKind::HardClip | CigarKind::Pad => {},
                }
                if rpos >= end_0based {
                    break;
                }
            }
        }
    }

    let mut depths = Vec::with_capacity(len);
    let mut acc = 0i64;
    for &d in &diff[..len] {
        acc += d;
        depths.push(acc.clamp(0, i64::from(u32::MAX)) as u32);
    }
    Ok(depths)
}
