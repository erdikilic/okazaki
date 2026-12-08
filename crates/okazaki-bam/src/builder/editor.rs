//! [`RecordEditor`]: copying of a borrowed record with replaced core fields, sliced or clipped
//! SEQ/QUAL and per-tag auxiliary edits.

use std::borrow::Cow;
use std::collections::HashSet;
use std::io;

use okazaki_sam::aux::scan_field_bounds;
use okazaki_sam::{AsTag, AuxValueBuf, CigarOp, Flags, IntoAuxValue, Tag};

use super::clip::ClipMode;
use super::{bam_i32, reference_index};
use crate::record::{Record, RecordRef, UNMAPPED_BIN, lookup_tag, reg2bin, write_tag};
use crate::simd;

/// An auxiliary field edit of [`RecordEditor`], stored with the tag it names.
#[derive(Debug, Clone)]
enum EditOp {
    /// Remove every field with this tag.
    Remove,
    /// Replace the first field with this tag in place, or append it if absent.
    Set(AuxValueBuf),
    /// Rename the first field with this tag in place, without decoding its payload, and remove
    /// any other field with the new tag.
    Rename(Tag),
    /// Keep elements `[elem_start, elem_end)` of a `B` array field, copied from the source
    /// bytes without decoding.
    SliceArray {
        /// Index of the first element kept (inclusive).
        elem_start: usize,
        /// Index one past the last element kept (exclusive).
        elem_end: usize,
    },
    /// Keep only the fields whose tag is in the list; the tag stored with this edit is unused.
    Retain(Box<[Tag]>),
}

/// Placeholder tag stored with [`EditOp::Retain`], which names no single tag.
const RETAIN_TAG: Tag = Tag::new(0, 0);

/// Inline storage for up to 4 auxiliary tag edits, spilling additional edits to the heap.
#[derive(Debug)]
struct SmallEdits {
    inline: [Option<(Tag, EditOp)>; 4],
    inline_len: u8,
    overflow: Vec<(Tag, EditOp)>,
}

impl SmallEdits {
    #[inline]
    const fn new() -> Self {
        Self {
            inline: [None, None, None, None],
            inline_len: 0,
            overflow: Vec::new(),
        }
    }

    #[inline]
    fn len(&self) -> usize {
        usize::from(self.inline_len) + self.overflow.len()
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.inline_len == 0
    }

    #[inline]
    fn push(&mut self, item: (Tag, EditOp)) {
        let idx = usize::from(self.inline_len);
        if idx < self.inline.len() {
            self.inline[idx] = Some(item);
            self.inline_len += 1;
        } else {
            self.overflow.push(item);
        }
    }

    #[inline]
    fn get(&self, idx: usize) -> &(Tag, EditOp) {
        let inline_len = usize::from(self.inline_len);
        if idx < inline_len {
            self.inline[idx].as_ref().unwrap()
        } else {
            &self.overflow[idx - inline_len]
        }
    }

    #[inline]
    fn iter(&self) -> impl Iterator<Item = &(Tag, EditOp)> {
        self.inline[..usize::from(self.inline_len)]
            .iter()
            .map(|slot| slot.as_ref().unwrap())
            .chain(&self.overflow)
    }

    #[inline]
    fn position_tag(&self, tag: Tag) -> Option<usize> {
        self.iter().position(|(t, _)| *t == tag)
    }

    /// Returns `true` if every edit is a set, removal or array slice and no two edits name the
    /// same tag. Applying such edits field by field gives the same result as applying them in
    /// order, so the source fields can be copied in one pass without a plan.
    fn is_independent(&self) -> bool {
        let n = self.len();
        for i in 0..n {
            let (tag, op) = self.get(i);
            if matches!(op, EditOp::Rename(_) | EditOp::Retain(_)) {
                return false;
            }
            if (i + 1..n).any(|j| self.get(j).0 == *tag) {
                return false;
            }
        }
        true
    }
}

/// Copies a borrowed [`RecordRef`] into an output buffer with selected changes, without
/// decoding auxiliary fields that are not edited.
///
/// Supported changes are a base range `[start, end)` of SEQ and QUAL, soft or hard clipping of
/// either end of an alignment ([`RecordEditor::clip_alignment_start`],
/// [`RecordEditor::clip_alignment_end`]), replacement core fields (name, flags, reference,
/// position, mapping quality, CIGAR, mate fields, template length, SEQ and QUAL), and per-tag
/// auxiliary edits. Per-base tags such as `MM`, `ML` or `qs` can be replaced in the same edit to
/// match a new base range. Unedited auxiliary fields are copied byte for byte in their original
/// order.
///
/// Core fields that are not replaced are copied unchanged, and so is `bin` unless the position,
/// the CIGAR, a clip, or the unmapped flag on a placed record changes, in which case it is
/// recomputed with [`reg2bin`]. Without
/// clipping or a new CIGAR, the CIGAR is copied verbatim, so SEQ/QUAL slicing is only accepted
/// for records without CIGAR operations (or when the range covers the full read). Clipping
/// rewrites the CIGAR, the alignment start and `bin`, and for hard clips SEQ and QUAL; it leaves
/// the mate fields, template length and auxiliary fields (including `MD`, `NM` and per-base
/// tags) unchanged. When a new CIGAR or SEQ is set, a non-empty CIGAR must consume as many read
/// bases as SEQ has.
///
/// Auxiliary edits apply in the order they are called, as the same calls on an
/// `okazaki_sam::Record` would: [`set_tag`](Self::set_tag) replaces the first field with its tag
/// in place or appends the field, [`rename_tag`](Self::rename_tag) renames the first field with
/// its tag in place and removes any other field with the new name (and does nothing if the
/// field is absent), [`remove_tag`](Self::remove_tag) and [`strip_tags`](Self::strip_tags)
/// remove fields, and [`retain_tags`](Self::retain_tags) keeps only the listed tags of the fields
/// present at that point. The typed tag methods are chainable: a key or value that cannot be
/// written is reported by [`build`](Self::build), [`encode_body_into`](Self::encode_body_into) or
/// [`write_framed_into`](Self::write_framed_into).
#[derive(Debug)]
pub struct RecordEditor<'a> {
    pub(super) src: RecordRef<'a>,
    pub(super) seq_range: Option<(usize, usize)>,
    new_name: Option<Cow<'a, [u8]>>,
    new_flags: Option<Flags>,
    pub(super) clip_start: Option<(u32, ClipMode)>,
    pub(super) clip_end: Option<(u32, ClipMode)>,
    core: CoreEdits<'a>,
    edits: SmallEdits,
    /// First error from a typed tag method, returned when encoding.
    error: Option<io::Error>,
    strict: bool,
    recomputed_md_nm: bool,
}

/// Replacement core fields of a [`RecordEditor`]; `None` keeps the source value.
#[derive(Debug, Default)]
struct CoreEdits<'a> {
    reference_id: Option<Option<usize>>,
    alignment_start: Option<Option<u32>>,
    mapping_quality: Option<Option<u8>>,
    cigar: Option<Cow<'a, [CigarOp]>>,
    mate_reference_id: Option<Option<usize>>,
    mate_alignment_start: Option<Option<u32>>,
    template_length: Option<i32>,
    sequence: Option<SequenceEdit<'a>>,
}

/// Replacement SEQ (ASCII bases) and QUAL (raw Phred scores) of a [`RecordEditor`].
type SequenceEdit<'a> = (Cow<'a, [u8]>, Cow<'a, [u8]>);

impl<'a> RecordEditor<'a> {
    /// Starts editing `src`.
    #[must_use]
    pub fn new(src: RecordRef<'a>) -> Self {
        Self {
            src,
            seq_range: None,
            new_name: None,
            new_flags: None,
            clip_start: None,
            clip_end: None,
            core: CoreEdits::default(),
            edits: SmallEdits::new(),
            error: None,
            strict: false,
            recomputed_md_nm: false,
        }
    }

    fn has_alignment_edits(&self) -> bool {
        self.seq_range.is_some()
            || self.clip_start.is_some()
            || self.clip_end.is_some()
            || self.core.alignment_start.is_some()
            || self.core.cigar.is_some()
            || self.core.sequence.is_some()
    }

    /// Enables or disables strict output validation (default `false`).
    ///
    /// When `strict` is `true`, [`encode_body_into`](Self::encode_body_into),
    /// [`write_framed_into`](Self::write_framed_into), and [`build`](Self::build) validate the
    /// resulting record before returning:
    /// - No duplicate auxiliary tags (whether from the source record or edits), and all auxiliary
    ///   bytes are well-formed.
    /// - If `l_seq > 0` and QUAL is present (not all `0xFF`), every quality score is `<= 93`.
    /// - For mapped reads with `l_seq > 0`, the resolved CIGAR query-consuming length equals
    ///   `l_seq`.
    /// - Core reference/position fields satisfy `ref_id >= -1`, `pos >= -1`, `next_ref_id >= -1`,
    ///   and `next_pos >= -1`.
    #[must_use]
    pub fn set_strict(mut self, strict: bool) -> Self {
        self.strict = strict;
        self
    }

    /// Slices SEQ and QUAL to base interval `[start, end)`.
    ///
    /// The CIGAR is not clipped, so encoding fails with [`io::ErrorKind::InvalidInput`] if the
    /// record has CIGAR operations and `[start, end)` is not the full read.
    #[must_use]
    pub fn slice_sequence(mut self, start: usize, end: usize) -> Self {
        self.seq_range = Some((start, end));
        self
    }

    /// Replaces the read name, borrowed or owned (for example `&[u8]`, `&[u8; N]` or
    /// `Vec<u8>`); it must be 1 to 254 bytes when encoding.
    #[must_use]
    pub fn set_name(mut self, name: impl Into<Cow<'a, [u8]>>) -> Self {
        self.new_name = Some(name.into());
        self
    }

    /// Replaces alignment flags. If [`Flags::UNMAPPED`] changes on a placed record, `bin` is
    /// recomputed.
    #[must_use]
    pub fn set_flags(mut self, flags: Flags) -> Self {
        self.new_flags = Some(flags);
        self
    }

    /// Replaces the 0-based reference sequence index (`None` stores `-1`).
    #[must_use]
    pub fn set_reference_id(mut self, reference_id: Option<usize>) -> Self {
        self.core.reference_id = Some(reference_id);
        self
    }

    /// Replaces the 1-based alignment start (SAM POS); `None` and `Some(0)` store `-1`. `bin`
    /// is recomputed.
    #[must_use]
    pub fn set_alignment_start(mut self, alignment_start: Option<u32>) -> Self {
        self.core.alignment_start = Some(alignment_start);
        self
    }

    /// Replaces the mapping quality (`None` stores `255`, meaning unavailable).
    #[must_use]
    pub fn set_mapping_quality(mut self, mapping_quality: Option<u8>) -> Self {
        self.core.mapping_quality = Some(mapping_quality);
        self
    }

    /// Replaces the CIGAR (borrowed or owned); `bin` is recomputed. An empty CIGAR stores no
    /// operations (`*`).
    ///
    /// Encoding fails with [`io::ErrorKind::InvalidInput`] for more than 65,535 operations, for
    /// a record whose CIGAR is stored in a `CG` field, or when combined with clipping; use
    /// [`RecordBuilder::from_record`] for those.
    ///
    /// [`RecordBuilder::from_record`]: crate::RecordBuilder::from_record
    #[must_use]
    pub fn set_cigar(mut self, cigar: impl Into<Cow<'a, [CigarOp]>>) -> Self {
        self.core.cigar = Some(cigar.into());
        self
    }

    /// Replaces the 0-based mate reference sequence index (`None` stores `-1`).
    #[must_use]
    pub fn set_mate_reference_id(mut self, reference_id: Option<usize>) -> Self {
        self.core.mate_reference_id = Some(reference_id);
        self
    }

    /// Replaces the 1-based mate alignment start (SAM PNEXT); `None` and `Some(0)` store `-1`.
    #[must_use]
    pub fn set_mate_alignment_start(mut self, alignment_start: Option<u32>) -> Self {
        self.core.mate_alignment_start = Some(alignment_start);
        self
    }

    /// Replaces the observed template length (`TLEN`).
    #[must_use]
    pub fn set_template_length(mut self, template_length: i32) -> Self {
        self.core.template_length = Some(template_length);
        self
    }

    /// Replaces SEQ, as ASCII bases packed like [`RecordBuilder::set_sequence`], and QUAL, as
    /// raw Phred scores; empty `quality_scores` store absent qualities (`0xFF`).
    ///
    /// Encoding fails with [`io::ErrorKind::InvalidInput`] if `quality_scores` is non-empty
    /// and its length differs from `sequence`, when combined with
    /// [`slice_sequence`](Self::slice_sequence) or clipping, or for a record whose CIGAR is
    /// stored in a `CG` field.
    ///
    /// [`RecordBuilder::set_sequence`]: crate::RecordBuilder::set_sequence
    #[must_use]
    pub fn set_sequence_and_quality_scores(
        mut self,
        sequence: impl Into<Cow<'a, [u8]>>,
        quality_scores: impl Into<Cow<'a, [u8]>>,
    ) -> Self {
        self.core.sequence = Some((sequence.into(), quality_scores.into()));
        self
    }

    /// Clips `n` read bases from the start of the alignment: its leftmost end in reference
    /// coordinates, whatever the strand.
    ///
    /// Bases are counted from the first aligned base, after any existing soft clip, over
    /// `M`, `=`, `X` and `I` operations; an operation is split when the clip point falls inside
    /// it. Following samtools and htslib conventions, an insertion that overlaps or directly
    /// follows the clip point is clipped whole (so more than `n` bases may be clipped), and
    /// deletions, reference skips and padding at the new boundary are removed, so the
    /// alignment starts with `M`, `=` or `X`. The alignment start advances by the reference bases
    /// the clip removes, and `bin` is recomputed.
    ///
    /// With [`ClipMode::Soft`] the clipped bases join any existing soft clip. With
    /// [`ClipMode::Hard`] they, and any existing soft clip at this end, become a hard clip
    /// (merged with an existing one) and are removed from SEQ and QUAL; a record without SEQ
    /// (`*`) keeps an empty SEQ. `n = 0` only applies these boundary rules.
    ///
    /// A later call replaces an earlier one. Encoding fails with [`io::ErrorKind::InvalidInput`]
    /// if the record is unmapped or has no CIGAR, if its CIGAR is stored in a `CG` tag, if no
    /// aligned base would remain, or when combined with [`RecordEditor::slice_sequence`].
    #[must_use]
    pub fn clip_alignment_start(mut self, n: u32, mode: ClipMode) -> Self {
        self.clip_start = Some((n, mode));
        self
    }

    /// Clips `n` read bases from the end of the alignment: its rightmost end in reference
    /// coordinates, whatever the strand. The alignment start is unchanged; otherwise behaves like
    /// [`RecordEditor::clip_alignment_start`]. When both ends are clipped, the start is clipped
    /// first.
    #[must_use]
    pub fn clip_alignment_end(mut self, n: u32, mode: ClipMode) -> Self {
        self.clip_end = Some((n, mode));
        self
    }

    /// Replaces the first field with `tag` in place and removes any later copy (or appends the
    /// field if absent), without checking the tag or the value; [`set_tag`](Self::set_tag)
    /// checks both.
    #[must_use]
    pub fn set_aux(mut self, tag: Tag, value: AuxValueBuf) -> Self {
        self.edits.push((tag, EditOp::Set(value)));
        self
    }

    /// Removes every field with `tag`.
    #[must_use]
    pub fn remove_aux(mut self, tag: Tag) -> Self {
        self.edits.push((tag, EditOp::Remove));
        self
    }

    /// Records the first error of a typed tag method.
    fn fail(mut self, error: io::Error) -> Self {
        self.error.get_or_insert(error);
        self
    }

    /// Sets auxiliary `tag` to a typed value (e.g. `.set_tag("rq", 0.995)`), replacing the first
    /// field with `tag` in place and removing any later copy, or appending the field. See
    /// [`IntoAuxValue`] for the SAM type each Rust type is written as.
    ///
    /// A `tag` that does not match `[A-Za-z][A-Za-z0-9]` or a value that cannot be stored (see
    /// [`IntoAuxValue::into_aux_value`]) makes encoding fail with
    /// [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn set_tag(self, tag: impl AsTag, value: impl IntoAuxValue) -> Self {
        match write_tag(tag).and_then(|tag| Ok((tag, value.into_aux_value()?))) {
            Ok((tag, value)) => self.set_aux(tag, value),
            Err(e) => self.fail(e),
        }
    }

    /// Removes every field with `tag`. A key that is not 2 bytes long makes encoding fail with
    /// [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn remove_tag(self, tag: impl AsTag) -> Self {
        match lookup_tag(tag) {
            Ok(tag) => self.remove_aux(tag),
            Err(e) => self.fail(e),
        }
    }

    /// Removes every field whose tag is in `drop` (for example `Tag::PB_KINETICS`). A key that
    /// is not 2 bytes long makes encoding fail with [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn strip_tags<K: AsTag>(mut self, drop: impl IntoIterator<Item = K>) -> Self {
        for key in drop {
            self = self.remove_tag(key);
        }
        self
    }

    /// Keeps only the fields whose tag is in `keep`, among the fields present after the edits
    /// made before this call; fields set by later edits are kept. A key that is not 2 bytes
    /// long makes encoding fail with [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn retain_tags<K: AsTag>(mut self, keep: impl IntoIterator<Item = K>) -> Self {
        let mut tags = Vec::new();
        for key in keep {
            match lookup_tag(key) {
                Ok(tag) => tags.push(tag),
                Err(e) => return self.fail(e),
            }
        }
        self.edits
            .push((RETAIN_TAG, EditOp::Retain(tags.into_boxed_slice())));
        self
    }

    /// Renames the first field with tag `from` to `to` without decoding its payload, removing any
    /// other field with tag `to`. Does nothing if `from` is absent at that point.
    ///
    /// A `from` key that is not 2 bytes long or a `to` that does not match
    /// `[A-Za-z][A-Za-z0-9]` makes encoding fail with [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn rename_tag(mut self, from: impl AsTag, to: impl AsTag) -> Self {
        match lookup_tag(from).and_then(|from| Ok((from, write_tag(to)?))) {
            Ok((from, to)) => {
                self.edits.push((from, EditOp::Rename(to)));
                self
            },
            Err(e) => self.fail(e),
        }
    }

    /// Keeps elements `[elem_start, elem_end)` of the `B` array field `tag`, copying them from the
    /// source bytes without decoding. Has no effect if the tag is absent; only the first copy of
    /// a repeated tag is sliced.
    #[must_use]
    pub fn slice_aux_array(mut self, tag: Tag, elem_start: usize, elem_end: usize) -> Self {
        self.edits.push((
            tag,
            EditOp::SliceArray {
                elem_start,
                elem_end,
            },
        ));
        self
    }

    /// Sets the `MD` (`Z` string) and `NM` (narrowest BAM integer) auxiliary tags.
    #[must_use]
    pub fn set_md_nm(self, md: impl Into<Vec<u8>>, nm: u32) -> Self {
        let nm_val = AuxValueBuf::from_narrow_int(i64::from(nm))
            .expect("u32 always fits in BAM integer aux value");
        self.set_aux(Tag::new(b'M', b'D'), AuxValueBuf::String(md.into()))
            .set_aux(Tag::EDIT_DISTANCE, nm_val)
    }

    /// Computes `MD` and `NM` for the source record against `reference` (starting at 0-based
    /// `reference_start`) and stages them as `MD` and `NM` auxiliary edits.
    ///
    /// Because `MD` and `NM` are derived directly from the unedited source alignment, this method
    /// cannot be combined in the same [`RecordEditor`] with alignment-mutating edits
    /// ([`clip_alignment_start`](Self::clip_alignment_start),
    /// [`clip_alignment_end`](Self::clip_alignment_end),
    /// [`set_alignment_start`](Self::set_alignment_start), [`set_cigar`](Self::set_cigar),
    /// [`set_sequence_and_quality_scores`](Self::set_sequence_and_quality_scores), or
    /// [`slice_sequence`](Self::slice_sequence)). To update `MD`/`NM` after such edits, encode the
    /// edited record first and call `recompute_md_nm` on the result, or pass precomputed values
    /// via [`set_md_nm`](Self::set_md_nm).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if alignment-mutating edits have already been
    /// staged, or under any error condition of [`crate::compute_md_nm`].
    pub fn recompute_md_nm(mut self, reference: &[u8], reference_start: u32) -> io::Result<Self> {
        if self.has_alignment_edits() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "recompute_md_nm cannot be combined with alignment-mutating edits; encode first or \
                 use set_md_nm",
            ));
        }
        let (md, nm) = crate::md_nm::compute_md_nm(self.src, reference, reference_start)?;
        self.recomputed_md_nm = true;
        Ok(self.set_md_nm(md, nm))
    }

    /// Encodes the edited record into a newly allocated owned [`Record`].
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`RecordEditor::encode_body_into`].
    pub fn build(self) -> io::Result<Record> {
        let mut buf = Vec::with_capacity(self.src.as_bytes().len());
        self.encode_body_into(&mut buf)?;
        Ok(Record(buf))
    }

    /// Appends the edited BAM record to `dst`, including its leading 4-byte `block_size`
    /// prefix, so the output can be passed to [`Writer::write_framed_bytes`] or a BGZF writer as
    /// is.
    ///
    /// Returns the length of the record body (the value written as `block_size`).
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`RecordEditor::encode_body_into`], or
    /// [`io::ErrorKind::InvalidInput`] if the body exceeds `u32::MAX` bytes. On error `dst` is
    /// left exactly as it was before the call.
    ///
    /// [`Writer::write_framed_bytes`]: crate::Writer::write_framed_bytes
    pub fn write_framed_into(self, dst: &mut Vec<u8>) -> io::Result<usize> {
        let len_slot = dst.len();
        dst.extend_from_slice(&[0u8; 4]);
        let body_start = dst.len();
        let block_size = self.encode_body_into(dst).and_then(|()| {
            u32::try_from(dst.len() - body_start)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))
        });
        match block_size {
            Ok(block_size) => {
                dst[len_slot..len_slot + 4].copy_from_slice(&block_size.to_le_bytes());
                Ok(dst.len() - body_start)
            },
            Err(e) => {
                dst.truncate(len_slot);
                Err(e)
            },
        }
    }

    /// Appends the edited BAM record body (without the `block_size` prefix) to `dst`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the SEQ range is reversed or exceeds the read
    /// length, if a partial SEQ range is requested for a record with CIGAR operations, if the
    /// read name is empty or longer than 254 bytes, if a
    /// [`slice_aux_array`](Self::slice_aux_array) targets a non-array field or exceeds the array
    /// length, if an auxiliary value cannot be encoded, if a replaced core field is out of the BAM
    /// range, or if the core-field edits conflict as described on their setters (a CIGAR whose
    /// query length differs from SEQ, clipping combined with a new position, CIGAR or sequence, a
    /// new sequence combined with slicing, a new CIGAR or sequence for a record whose CIGAR is
    /// stored in a `CG` field, more than 65,535 CIGAR operations, or
    /// [`recompute_md_nm`](Self::recompute_md_nm) combined with alignment-mutating edits). Returns
    /// [`io::ErrorKind::InvalidData`] if the source CIGAR or auxiliary data is malformed. On
    /// error `dst` is left exactly as it was before the call.
    pub fn encode_body_into(self, dst: &mut Vec<u8>) -> io::Result<()> {
        let strict = self.strict;
        let start = dst.len();
        let res = self.encode_body_inner(dst).and_then(|()| {
            if strict {
                let record = RecordRef::from_bytes(&dst[start..])?;
                validate_strict(record)?;
            }
            Ok(())
        });
        if res.is_err() {
            dst.truncate(start);
        }
        res
    }

    fn encode_body_inner(mut self, dst: &mut Vec<u8>) -> io::Result<()> {
        if let Some(e) = self.error.take() {
            return Err(e);
        }
        let invalid = |msg: &str| io::Error::new(io::ErrorKind::InvalidInput, msg.to_owned());
        if self.recomputed_md_nm && self.has_alignment_edits() {
            return Err(invalid(
                "recompute_md_nm cannot be combined with alignment-mutating edits; encode first or \
                 use set_md_nm",
            ));
        }
        let src = self.src;
        let core = &self.core;
        let orig_len = src.sequence_len();
        let clipping = self.clip_start.is_some() || self.clip_end.is_some();
        if clipping
            && (core.alignment_start.is_some() || core.cigar.is_some() || core.sequence.is_some())
        {
            return Err(invalid(
                "clipping cannot be combined with a new alignment start, CIGAR or sequence",
            ));
        }
        if core.sequence.is_some() && self.seq_range.is_some() {
            return Err(invalid(
                "a new sequence cannot be combined with slicing SEQ/QUAL",
            ));
        }
        if (core.cigar.is_some() || core.sequence.is_some()) && src.resolve_cigar()?.1 {
            return Err(invalid(
                "cannot replace the CIGAR or sequence of a record whose CIGAR is stored in a CG \
                 tag",
            ));
        }
        let clip = if clipping {
            Some(self.plan_clip()?)
        } else {
            None
        };
        let (start, end) = match &clip {
            Some(plan) => (plan.seq_start, plan.seq_end),
            None => self.seq_range.unwrap_or((0, orig_len)),
        };
        if start > end || end > orig_len {
            return Err(invalid("edited sequence range exceeds source length"));
        }
        if clip.is_none()
            && core.cigar.is_none()
            && src.n_cigar_op() > 0
            && (start, end) != (0, orig_len)
        {
            return Err(invalid(
                "cannot slice SEQ/QUAL of a record with a CIGAR; the CIGAR would no longer \
                 match the sequence length",
            ));
        }
        if let Some((seq, qual)) = &core.sequence
            && !qual.is_empty()
            && qual.len() != seq.len()
        {
            return Err(invalid(
                "BAM QUAL length must equal SEQ length (or be empty)",
            ));
        }
        let new_len = match &core.sequence {
            Some((seq, _)) => seq.len(),
            None => end - start,
        };
        let new_len_u32 = u32::try_from(new_len).map_err(|e| invalid(&e.to_string()))?;
        if let Some(cigar) = &core.cigar {
            if cigar.len() > usize::from(u16::MAX) {
                return Err(invalid(
                    "a CIGAR with more than 65535 operations needs RecordBuilder",
                ));
            }
            let query_len: u64 = cigar
                .iter()
                .filter(|op| op.kind().consumes_query())
                .map(|op| u64::from(op.len()))
                .sum();
            if !cigar.is_empty() && new_len != 0 && query_len != new_len as u64 {
                return Err(invalid("CIGAR query length does not match the SEQ length"));
            }
        } else if core.sequence.is_some() && src.n_cigar_op() > 0 && new_len != 0 {
            let (_, query_len) = src.cigar()?.lengths()?;
            if query_len != new_len {
                return Err(invalid("CIGAR query length does not match the SEQ length"));
            }
        }
        let name: &[u8] = self.new_name.as_deref().unwrap_or_else(|| src.raw_name());
        if name.is_empty() || name.len() > 254 {
            return Err(invalid("BAM read name must be 1..=254 bytes"));
        }
        let to_i32 = |value: i64, what: &str| bam_i32(value, what);
        let position = |p: Option<u32>| p.map_or(-1, |p| i64::from(p) - 1);
        let index = |i: Option<usize>| i.map_or(-1, reference_index);

        // Header fields that change, computed before anything is written.
        let reference_id = core
            .reference_id
            .map(|id| to_i32(index(id), "reference index"))
            .transpose()?;
        let mate_reference_id = core
            .mate_reference_id
            .map(|id| to_i32(index(id), "mate reference index"))
            .transpose()?;
        let mate_pos = core
            .mate_alignment_start
            .map(|p| to_i32(position(p), "mate alignment start"))
            .transpose()?;
        let effective_flags = self.new_flags.unwrap_or_else(|| src.flags());
        let unmapped_changed = self
            .new_flags
            .is_some_and(|f| f.is_unmapped() != src.flags().is_unmapped());
        let (pos, bin, n_cigar_op) = match &clip {
            // `plan_clip` bounds the operation count by `u16::MAX`.
            Some(plan) => {
                let bin = if effective_flags.is_unmapped() {
                    reg2bin(plan.pos, plan.pos + 1)
                } else {
                    plan.bin
                };
                (Some(plan.pos), Some(bin), Some(plan.cigar.len() as u16))
            },
            None if core.alignment_start.is_some()
                || core.cigar.is_some()
                || (unmapped_changed && src.raw_alignment_start() >= 0) =>
            {
                let pos = match core.alignment_start {
                    Some(p) => to_i32(position(p), "alignment start")?,
                    None => src.raw_alignment_start(),
                };
                let bin = if pos < 0 {
                    UNMAPPED_BIN
                } else {
                    let effective_span = if effective_flags.is_unmapped() {
                        1u64
                    } else {
                        let ref_span: u64 = match &core.cigar {
                            Some(cigar) => cigar
                                .iter()
                                .filter(|op| op.kind().consumes_reference())
                                .map(|op| u64::from(op.len()))
                                .sum(),
                            // The inline CIGAR, including a `CG` placeholder, spans the full
                            // alignment.
                            None => src
                                .raw_cigar()
                                .as_chunks::<4>()
                                .0
                                .iter()
                                .map(|&w| CigarOp::from_bam_u32(u32::from_le_bytes(w)))
                                .filter(|op| {
                                    op.as_ref()
                                        .map_or(true, |op| op.kind().consumes_reference())
                                })
                                .map(|op| op.map(|op| u64::from(op.len())))
                                .sum::<io::Result<u64>>()?,
                        };
                        ref_span.max(1)
                    };
                    let end = i64::from(pos)
                        .checked_add(i64::try_from(effective_span).unwrap_or(i64::MAX))
                        .and_then(|v| i32::try_from(v).ok())
                        .ok_or_else(|| {
                            invalid("alignment end exceeds the BAM coordinate limit (i32::MAX)")
                        })?;
                    reg2bin(pos, end)
                };
                // The operation count is checked against `u16::MAX` above.
                let n = core.cigar.as_ref().map(|c| c.len() as u16);
                (Some(pos), Some(bin), n)
            },
            None => (None, None, None),
        };

        let cigar = src.raw_cigar();
        let aux = src.raw_aux();
        dst.reserve(32 + name.len() + 1 + cigar.len() + new_len.div_ceil(2) + new_len + aux.len());

        // Copy the 32-byte core header verbatim, then patch mutated fields in place.
        let h = dst.len();
        dst.extend_from_slice(&src.as_bytes()[..32]);
        dst[h + 8] = (name.len() + 1) as u8;
        if let Some(flags) = self.new_flags {
            dst[h + 14..h + 16].copy_from_slice(&flags.bits().to_le_bytes());
        }
        dst[h + 16..h + 20].copy_from_slice(&new_len_u32.to_le_bytes());
        if let Some(id) = reference_id {
            dst[h..h + 4].copy_from_slice(&id.to_le_bytes());
        }
        if let Some(pos) = pos {
            dst[h + 4..h + 8].copy_from_slice(&pos.to_le_bytes());
        }
        if let Some(mapq) = core.mapping_quality {
            dst[h + 9] = mapq.unwrap_or(255);
        }
        if let Some(bin) = bin {
            dst[h + 10..h + 12].copy_from_slice(&bin.to_le_bytes());
        }
        if let Some(n) = n_cigar_op {
            dst[h + 12..h + 14].copy_from_slice(&n.to_le_bytes());
        }
        if let Some(id) = mate_reference_id {
            dst[h + 20..h + 24].copy_from_slice(&id.to_le_bytes());
        }
        if let Some(pos) = mate_pos {
            dst[h + 24..h + 28].copy_from_slice(&pos.to_le_bytes());
        }
        if let Some(tlen) = core.template_length {
            dst[h + 28..h + 32].copy_from_slice(&tlen.to_le_bytes());
        }

        // Read name, its NUL, then the CIGAR.
        dst.extend_from_slice(name);
        dst.push(0);
        match (&clip, &core.cigar) {
            (Some(plan), _) => {
                for &op in plan.cigar.as_slice() {
                    dst.extend_from_slice(&op.to_bam_u32()?.to_le_bytes());
                }
            },
            (None, Some(ops)) => {
                for op in ops.iter() {
                    dst.extend_from_slice(&op.to_bam_u32()?.to_le_bytes());
                }
            },
            (None, None) => dst.extend_from_slice(cigar),
        }

        match &core.sequence {
            Some((seq, qual)) => {
                simd::pack_seq(seq, dst);
                if qual.is_empty() {
                    dst.resize(dst.len() + seq.len(), 0xff);
                } else {
                    dst.extend_from_slice(qual);
                }
            },
            None => {
                // SEQ (a nibble shift for an odd start, a byte copy otherwise), then QUAL.
                simd::slice_packed_seq(src.raw_sequence(), start, end, dst);
                dst.extend_from_slice(&src.quality_scores()[start..end]);
            },
        }

        // Without tag edits, the auxiliary data is copied verbatim.
        if self.edits.is_empty() {
            dst.extend_from_slice(aux);
            return Ok(());
        }
        if self.edits.is_independent() {
            self.encode_independent_aux_edits(aux, dst)
        } else {
            self.encode_planned_aux_edits(aux, dst)
        }
    }

    /// Applies edits that name distinct tags and neither rename nor retain fields, copying the
    /// unedited fields in runs.
    fn encode_independent_aux_edits(&self, aux: &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
        // Edits applied in place: a bitmask for the first 64 edits, a vector for the rest.
        let mut consumed_mask: u64 = 0;
        let mut consumed_extra: Vec<bool> = if self.edits.len() > 64 {
            vec![false; self.edits.len()]
        } else {
            Vec::new()
        };
        // Unedited fields are copied in runs: `run_start..pos` is the run not yet copied.
        let mut run_start = 0usize;
        let mut pos = 0usize;
        while pos < aux.len() {
            let (tag_bytes, field_end, ty) = scan_field_bounds(aux, pos)?;
            let tag = Tag::from(tag_bytes);
            if let Some(idx) = self.edits.position_tag(tag) {
                dst.extend_from_slice(&aux[run_start..pos]);
                run_start = field_end;
                let later_copy = if idx < 64 {
                    let seen = consumed_mask & (1u64 << idx) != 0;
                    consumed_mask |= 1u64 << idx;
                    seen
                } else {
                    std::mem::replace(&mut consumed_extra[idx], true)
                };
                match &self.edits.get(idx).1 {
                    // A later copy of a tag keeps its value under a slice and is dropped under a
                    // set, as the planned path does.
                    EditOp::SliceArray { .. } if later_copy => {
                        dst.extend_from_slice(&aux[pos..field_end]);
                    },
                    EditOp::Set(_) if later_copy => {},
                    EditOp::Remove => {},
                    EditOp::Set(val) => val.encode_bam(tag, dst)?,
                    EditOp::SliceArray {
                        elem_start,
                        elem_end,
                    } => {
                        if ty != b'B' {
                            return Err(slice_non_array());
                        }
                        let (data_start, data_end) =
                            source_slice_bounds(aux, pos, *elem_start, *elem_end)?;
                        write_source_slice(
                            tag,
                            aux,
                            pos,
                            data_start,
                            data_end,
                            *elem_end - *elem_start,
                            dst,
                        );
                    },
                    EditOp::Rename(_) | EditOp::Retain(_) => {
                        unreachable!("independent edits neither rename nor retain")
                    },
                }
            }
            pos = field_end;
        }
        dst.extend_from_slice(&aux[run_start..]);

        // Append the `Set` edits for tags that were not in the record.
        for (idx, (tag, op)) in self.edits.iter().enumerate() {
            let was_consumed = if idx < 64 {
                (consumed_mask & (1u64 << idx)) != 0
            } else {
                consumed_extra[idx]
            };
            if !was_consumed && let EditOp::Set(val) = op {
                val.encode_bam(*tag, dst)?;
            }
        }
        Ok(())
    }

    /// Applies the edits in order to a list of the source fields, then encodes the list.
    fn encode_planned_aux_edits(&self, aux: &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
        /// Payload of one output field.
        enum Payload<'v> {
            /// The source field at `aux[start..end]`, written under the entry's tag.
            Source { start: usize, end: usize },
            /// Elements of the source `B` field at `aux[field..]`, whose data bytes are
            /// `aux[data_start..data_end]`.
            SourceSlice {
                field: usize,
                data_start: usize,
                data_end: usize,
                count: usize,
            },
            /// A value set by an edit.
            Set(&'v AuxValueBuf),
            /// A sliced copy of a value set by an edit.
            Owned(AuxValueBuf),
        }

        let mut fields: Vec<(Tag, Payload<'_>)> = Vec::new();
        let mut pos = 0usize;
        while pos < aux.len() {
            let (tag_bytes, field_end, _) = scan_field_bounds(aux, pos)?;
            fields.push((
                Tag::from(tag_bytes),
                Payload::Source {
                    start: pos,
                    end: field_end,
                },
            ));
            pos = field_end;
        }

        for (tag, op) in self.edits.iter() {
            let tag = *tag;
            let first = fields.iter().position(|(t, _)| *t == tag);
            match op {
                EditOp::Remove => fields.retain(|(t, _)| *t != tag),
                EditOp::Set(val) => match first {
                    Some(i) => {
                        fields[i].1 = Payload::Set(val);
                        let mut idx = 0;
                        fields.retain(|(t, _)| {
                            let keep = idx <= i || *t != tag;
                            idx += 1;
                            keep
                        });
                    },
                    None => fields.push((tag, Payload::Set(val))),
                },
                EditOp::Rename(to) => {
                    if let Some(i) = first
                        && tag != *to
                    {
                        fields[i].0 = *to;
                        let mut idx = 0;
                        fields.retain(|(t, _)| {
                            let keep = idx == i || *t != *to;
                            idx += 1;
                            keep
                        });
                    }
                },
                EditOp::Retain(keep) => fields.retain(|(t, _)| keep.contains(t)),
                EditOp::SliceArray {
                    elem_start,
                    elem_end,
                } => {
                    let Some(i) = first else { continue };
                    let (elem_start, elem_end) = (*elem_start, *elem_end);
                    let sliced = match &fields[i].1 {
                        Payload::Source { start, .. } => {
                            if aux[start + 2] != b'B' {
                                return Err(slice_non_array());
                            }
                            let (data_start, data_end) =
                                source_slice_bounds(aux, *start, elem_start, elem_end)?;
                            Payload::SourceSlice {
                                field: *start,
                                data_start,
                                data_end,
                                count: elem_end - elem_start,
                            }
                        },
                        Payload::SourceSlice {
                            field,
                            data_start,
                            count,
                            ..
                        } => {
                            if elem_start > elem_end || elem_end > *count {
                                return Err(slice_out_of_range());
                            }
                            let size = okazaki_sam::ArraySubtype::from_byte(aux[field + 3])
                                .map_or(1, okazaki_sam::ArraySubtype::elem_size);
                            Payload::SourceSlice {
                                field: *field,
                                data_start: data_start + elem_start * size,
                                data_end: data_start + elem_end * size,
                                count: elem_end - elem_start,
                            }
                        },
                        Payload::Set(val) => {
                            Payload::Owned(slice_value(val, elem_start, elem_end)?)
                        },
                        Payload::Owned(val) => {
                            Payload::Owned(slice_value(val, elem_start, elem_end)?)
                        },
                    };
                    fields[i].1 = sliced;
                },
            }
        }

        for (tag, payload) in &fields {
            match payload {
                Payload::Source { start, end } => {
                    dst.extend_from_slice(tag.as_bytes());
                    dst.extend_from_slice(&aux[start + 2..*end]);
                },
                Payload::SourceSlice {
                    field,
                    data_start,
                    data_end,
                    count,
                } => write_source_slice(*tag, aux, *field, *data_start, *data_end, *count, dst),
                Payload::Set(val) => val.encode_bam(*tag, dst)?,
                Payload::Owned(val) => val.encode_bam(*tag, dst)?,
            }
        }
        Ok(())
    }
}

fn slice_non_array() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        "SliceArray applied to non-array aux tag",
    )
}

fn slice_out_of_range() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        "SliceArray bounds exceed source array length",
    )
}

/// Returns the byte range of elements `[elem_start, elem_end)` of the `B` field at `aux[pos..]`.
fn source_slice_bounds(
    aux: &[u8],
    pos: usize,
    elem_start: usize,
    elem_end: usize,
) -> io::Result<(usize, usize)> {
    let sub = okazaki_sam::ArraySubtype::from_byte(aux[pos + 3])
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid BAM B array subtype"))?;
    let count =
        u32::from_le_bytes([aux[pos + 4], aux[pos + 5], aux[pos + 6], aux[pos + 7]]) as usize;
    if elem_start > elem_end || elem_end > count {
        return Err(slice_out_of_range());
    }
    let size = sub.elem_size();
    Ok((pos + 8 + elem_start * size, pos + 8 + elem_end * size))
}

/// Writes a `B` field named `tag` holding `count` elements copied from `aux[data_start..data_end]`
/// of the source field at `aux[field..]`.
fn write_source_slice(
    tag: Tag,
    aux: &[u8],
    field: usize,
    data_start: usize,
    data_end: usize,
    count: usize,
    dst: &mut Vec<u8>,
) {
    dst.extend_from_slice(tag.as_bytes());
    dst.extend_from_slice(&aux[field + 2..field + 4]);
    dst.extend_from_slice(&(count as u32).to_le_bytes());
    dst.extend_from_slice(&aux[data_start..data_end]);
}

/// Slices an owned `B` array value set by an earlier edit.
fn slice_value(val: &AuxValueBuf, elem_start: usize, elem_end: usize) -> io::Result<AuxValueBuf> {
    let arr = val.as_array().ok_or_else(slice_non_array)?;
    arr.slice(elem_start..elem_end)
        .map(AuxValueBuf::Array)
        .ok_or_else(slice_out_of_range)
}

/// Validates strict SAM/BAM invariants on the encoded record produced by [`RecordEditor`].
fn validate_strict(record: RecordRef<'_>) -> io::Result<()> {
    let invalid = |msg: String| io::Error::new(io::ErrorKind::InvalidData, msg);

    if record.raw_reference_id() < -1 {
        return Err(invalid(format!(
            "BAM ref_id {} is less than -1",
            record.raw_reference_id()
        )));
    }
    if record.raw_alignment_start() < -1 {
        return Err(invalid(format!(
            "BAM pos {} is less than -1",
            record.raw_alignment_start()
        )));
    }
    if record.raw_mate_reference_id() < -1 {
        return Err(invalid(format!(
            "BAM next_ref_id {} is less than -1",
            record.raw_mate_reference_id()
        )));
    }
    if record.raw_mate_alignment_start() < -1 {
        return Err(invalid(format!(
            "BAM next_pos {} is less than -1",
            record.raw_mate_alignment_start()
        )));
    }

    let l_seq = record.sequence_len();
    if l_seq > 0
        && !record.quality_scores_absent()
        && let Some(&bad_q) = record.quality_scores().iter().find(|&&q| q > 93)
    {
        return Err(invalid(format!(
            "BAM base quality score {bad_q} exceeds 93"
        )));
    }

    let cigar = record.cigar()?;
    let (_, query_len) = cigar.lengths()?;
    if !record.flags().is_unmapped() && l_seq > 0 && query_len != l_seq {
        return Err(invalid(format!(
            "CIGAR query length {query_len} does not match sequence length {l_seq}"
        )));
    }

    let mut seen_inline: Vec<Tag> = Vec::new();
    let mut seen_set: Option<HashSet<Tag>> = None;
    for field in record.aux_iter() {
        let field = field?;
        if let Some(set) = &mut seen_set {
            if !set.insert(field.tag) {
                return Err(invalid(format!("duplicate BAM aux tag {}", field.tag)));
            }
        } else if seen_inline.contains(&field.tag) {
            return Err(invalid(format!("duplicate BAM aux tag {}", field.tag)));
        } else if seen_inline.len() >= 32 {
            let mut set: HashSet<Tag> = seen_inline.iter().copied().collect();
            set.insert(field.tag);
            seen_set = Some(set);
        } else {
            seen_inline.push(field.tag);
        }
    }

    Ok(())
}
