//! Helpers shared by the BAI and CSI index builders and the indexed readers.

use std::collections::HashMap;
use std::io::{self, Read};

use okazaki_bgzf::{Reader as BgzfReader, VirtualPosition};
use okazaki_core::Region;
use okazaki_csi::Chunk;
use okazaki_sam::Header;

use crate::reader::append_exact;
use crate::record::{Record, RecordRef, validate_record_bytes};

/// One record of a coordinate-sorted BAM stream, as seen by an index builder.
#[derive(Debug, Clone, Copy)]
pub(crate) struct IndexedRecord {
    /// Reference index of the record; always below the header reference count.
    pub(crate) ref_id: usize,
    /// 0-based leftmost position; negative for a record with a reference but no position.
    pub(crate) beg: i32,
    /// Reference span: 1 for unmapped records, otherwise the CIGAR span (at least 1). Zero when
    /// `beg` is negative.
    pub(crate) span: usize,
    /// Whether the record carries the unmapped flag.
    pub(crate) unmapped: bool,
    /// Virtual position of the record's `block_size` field.
    pub(crate) start: VirtualPosition,
    /// Virtual position just past the record.
    pub(crate) end: VirtualPosition,
}

/// Checks that records arrive coordinate-sorted and turns placed records into
/// [`IndexedRecord`]s; records without a reference are counted.
#[derive(Debug)]
pub(crate) struct RecordPlacer {
    n_ref: usize,
    /// Index format named in error messages.
    kind: &'static str,
    last_placed: Option<(usize, i32)>,
    unplaced_unmapped: u64,
}

impl RecordPlacer {
    pub(crate) fn new(n_ref: usize, kind: &'static str) -> Self {
        Self {
            n_ref,
            kind,
            last_placed: None,
            unplaced_unmapped: 0,
        }
    }

    /// Returns the number of references of the header.
    pub(crate) fn reference_count(&self) -> usize {
        self.n_ref
    }

    /// Returns the number of records without a reference seen so far.
    pub(crate) fn unplaced_unmapped(&self) -> u64 {
        self.unplaced_unmapped
    }

    /// Places the record stored at virtual positions `start..end`; returns `None` for a record
    /// without a reference.
    ///
    /// # Errors
    ///
    /// Fails with [`io::ErrorKind::InvalidData`] if the records are not coordinate-sorted
    /// (placed records ordered by `(ref_id, pos)`, followed only by records without a
    /// reference), if the `ref_id` is not below the reference count, or if the CIGAR is
    /// malformed.
    pub(crate) fn place(
        &mut self,
        rref: RecordRef<'_>,
        start: VirtualPosition,
        end: VirtualPosition,
    ) -> io::Result<Option<IndexedRecord>> {
        let Some(ref_id) = rref.reference_id() else {
            self.unplaced_unmapped += 1;
            return Ok(None);
        };
        if ref_id >= self.n_ref {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record ref_id exceeds header reference count",
            ));
        }
        let beg = rref.raw_alignment_start();
        let key = (ref_id, beg);
        if self.unplaced_unmapped > 0 || self.last_placed.is_some_and(|last| key < last) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BAM records are not coordinate-sorted; cannot build {} index",
                    self.kind
                ),
            ));
        }
        self.last_placed = Some(key);

        let unmapped = rref.flags().is_unmapped();
        let span = if beg < 0 {
            0
        } else if unmapped {
            1
        } else {
            let (span, _) = rref.cigar()?.lengths()?;
            span.max(1)
        };
        Ok(Some(IndexedRecord {
            ref_id,
            beg,
            span,
            unmapped,
            start,
            end,
        }))
    }
}

/// Reads every record after the header from `reader` and passes the placed ones to `on_record`.
///
/// Records without a reference are counted and the count is returned. `kind` names the index
/// format in error messages.
///
/// # Errors
///
/// Fails as [`RecordPlacer::place`] does, with [`io::ErrorKind::InvalidData`] for a malformed
/// record, and with [`io::ErrorKind::UnexpectedEof`] if the stream ends inside a record. Errors
/// returned by `on_record` are passed through.
pub(crate) fn walk_sorted_records<R: Read>(
    reader: &mut BgzfReader<R>,
    n_ref: usize,
    kind: &'static str,
    mut on_record: impl FnMut(IndexedRecord) -> io::Result<()>,
) -> io::Result<u64> {
    let mut placer = RecordPlacer::new(n_ref, kind);
    let mut rec = Record::default();
    loop {
        let start = reader.virtual_position();
        let mut len_buf = [0u8; 4];
        let mut got = 0;
        while got < 4 {
            let n = match reader.read(&mut len_buf[got..]) {
                Ok(n) => n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            };
            match n {
                0 if got == 0 => return Ok(placer.unplaced_unmapped()),
                0 => {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BAM block_size while indexing",
                    ));
                },
                k => got += k,
            }
        }
        let block_size = u32::from_le_bytes(len_buf) as usize;
        rec.0.clear();
        append_exact(reader, &mut rec.0, block_size)?;
        validate_record_bytes(&rec.0)?;
        let end = reader.virtual_position();
        if let Some(placed) = placer.place(rec.as_ref(), start, end)? {
            on_record(placed)?;
        }
    }
}

/// Appends the chunk `[start, end)` to `chunks`, extending the last chunk when it ends exactly
/// at `start`.
pub(crate) fn push_chunk(chunks: &mut Vec<Chunk>, start: VirtualPosition, end: VirtualPosition) {
    if let Some(last) = chunks.last_mut()
        && last.end == start
    {
        last.end = end;
    } else {
        chunks.push(Chunk::new(start, end));
    }
}

/// Reference sequence IDs by name, taken from a header for resolving query regions.
#[derive(Debug, Clone, Default)]
pub(crate) struct ReferenceIds(HashMap<Vec<u8>, usize>);

impl ReferenceIds {
    pub(crate) fn new(header: &Header) -> Self {
        Self(
            header
                .references()
                .iter()
                .enumerate()
                .map(|(i, r)| (r.name.clone(), i))
                .collect(),
        )
    }
}

/// Resolves `region` to a reference ID and 0-based half-open bounds.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if the header has not been read (`ids` is `None`) or
/// the region names a sequence missing from the header.
pub(crate) fn resolve_region(
    ids: Option<&ReferenceIds>,
    region: &Region,
) -> io::Result<(usize, u64, u64)> {
    let ids = ids.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "the BAM header has not been read (call IndexedReader::read_header first)",
        )
    })?;
    let id = ids
        .0
        .get(region.name().as_bytes())
        .copied()
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "reference sequence {} is not in the BAM header",
                    region.name()
                ),
            )
        })?;
    let (start, end) = region.to_zero_based();
    Ok((id, start, end))
}

/// Returns whether `rec` lies on `ref_id` and overlaps 0-based half-open `[start, end)`.
///
/// The record covers its position plus its CIGAR reference span (at least 1), or one base for
/// records with the unmapped flag.
pub(crate) fn record_overlaps(
    rec: RecordRef<'_>,
    ref_id: usize,
    start: u64,
    end: u64,
) -> io::Result<bool> {
    if rec.reference_id() != Some(ref_id) {
        return Ok(false);
    }
    let Some(pos) = rec.zero_based_start().map(u64::from) else {
        return Ok(false);
    };
    if pos >= end {
        return Ok(false);
    }
    let span = if rec.flags().is_unmapped() {
        1
    } else {
        let (s, _) = rec.cigar()?.lengths()?;
        s.max(1) as u64
    };
    Ok(pos + span > start)
}
