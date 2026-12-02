//! Borrowed and owned FASTQ record types.
//!
//! FASTQ headers may carry tab-delimited SAM auxiliary fields (`@id\tMM:Z:...`), which
//! [`RecordRef`] exposes through [`has_sam_tags`](RecordRef::has_sam_tags),
//! [`raw_sam_tags`](RecordRef::raw_sam_tags) and
//! [`parse_sam_tags`](RecordRef::parse_sam_tags).

use std::io;

use okazaki_sam::{AuxValueBuf, Tag, parse_aux_text_fields};

use crate::simd;

/// Byte offsets of one 4-line FASTQ record inside a contiguous buffer.
///
/// All ranges are half-open (`start..end`) byte offsets into the buffer the record was scanned
/// from. The ranges exclude the leading `@`, the line terminators (`\n` or `\r\n`) and the `+`
/// line. Offsets are `u32`, so a span can only address the first 4 GiB of a buffer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct FastqSpan {
    /// Offset of the first header byte, just after the leading `@`.
    pub(crate) head_start: u32,
    /// Offset one past the last header byte.
    pub(crate) head_end: u32,
    /// Offset of the first sequence byte.
    pub(crate) seq_start: u32,
    /// Offset one past the last sequence byte.
    pub(crate) seq_end: u32,
    /// Offset of the first quality byte.
    pub(crate) qual_start: u32,
    /// Offset one past the last quality byte.
    pub(crate) qual_end: u32,
}

impl FastqSpan {
    /// Returns a borrowed record view of the bytes this span describes in `buf`.
    ///
    /// # Panics
    ///
    /// Panics if any of the ranges is out of bounds for `buf` or has `start > end`.
    #[inline]
    pub(crate) fn slice<'a>(self, buf: &'a [u8]) -> RecordRef<'a> {
        RecordRef {
            head: &buf[self.head_start as usize..self.head_end as usize],
            sequence: &buf[self.seq_start as usize..self.seq_end as usize],
            quality_scores: &buf[self.qual_start as usize..self.qual_end as usize],
        }
    }
}

/// Borrowed view of one FASTQ record (line endings stripped, leading `@` stripped).
///
/// The view does not own its data; all accessors return slices with the lifetime `'a` of the
/// underlying buffer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RecordRef<'a> {
    head: &'a [u8],
    sequence: &'a [u8],
    quality_scores: &'a [u8],
}

impl<'a> RecordRef<'a> {
    /// Creates a view from a header (without the leading `@`), a sequence and an ASCII Phred+33
    /// quality string.
    ///
    /// No validation is performed; in particular, `sequence` and `quality_scores` are not required
    /// to have the same length.
    #[inline]
    pub const fn new(head: &'a [u8], sequence: &'a [u8], quality_scores: &'a [u8]) -> Self {
        Self {
            head,
            sequence,
            quality_scores,
        }
    }

    /// Full header line after `@` (without trailing `\r` or `\n`).
    #[inline]
    pub fn head(&self) -> &'a [u8] {
        self.head
    }

    /// Read identifier (prefix of [`head`](Self::head) before the first ASCII space or tab).
    #[inline]
    pub fn id(&self) -> &'a [u8] {
        match self.head.iter().position(|&b| b == b' ' || b == b'\t') {
            Some(i) => &self.head[..i],
            None => self.head,
        }
    }

    /// Optional description / trailing fields after the first space or tab in [`head`](Self::head).
    #[inline]
    pub fn description(&self) -> Option<&'a [u8]> {
        self.head
            .iter()
            .position(|&b| b == b' ' || b == b'\t')
            .map(|i| &self.head[i + 1..])
    }

    /// Returns `true` if the header carries tab-delimited SAM aux fields (`\tXX:T:VALUE`).
    #[inline]
    pub fn has_sam_tags(&self) -> bool {
        let Some(tab) = memchr::memchr(b'\t', self.head) else {
            return false;
        };
        let f = &self.head[tab + 1..];
        f.len() >= 5
            && f[0].is_ascii_alphabetic()
            && f[1].is_ascii_alphanumeric()
            && f[2] == b':'
            && matches!(f[3], b'A' | b'i' | b'f' | b'Z' | b'H' | b'B')
            && f[4] == b':'
    }

    /// Returns the raw tab-delimited SAM aux tail after the first `\t` when
    /// [`has_sam_tags`](Self::has_sam_tags) is true.
    #[inline]
    pub fn raw_sam_tags(&self) -> Option<&'a [u8]> {
        if !self.has_sam_tags() {
            return None;
        }
        let tab = memchr::memchr(b'\t', self.head)?;
        Some(&self.head[tab + 1..])
    }

    /// Parses any SAM aux fields (`TAG:TYPE:VALUE`) carried after the first `\t` in the header.
    ///
    /// Returns an empty vector when [`has_sam_tags`](Self::has_sam_tags) is `false`.
    ///
    /// # Errors
    ///
    /// Returns an [`io::Error`] if the tag tail is not valid SAM aux text, as reported by
    /// [`parse_aux_text_fields`].
    pub fn parse_sam_tags(&self) -> io::Result<Vec<(Tag, AuxValueBuf)>> {
        match self.raw_sam_tags() {
            Some(raw) => parse_aux_text_fields(raw),
            None => Ok(Vec::new()),
        }
    }

    /// ASCII nucleotide sequence.
    #[inline]
    pub fn sequence(&self) -> &'a [u8] {
        self.sequence
    }

    /// ASCII Phred+33 quality string.
    ///
    /// For records produced by the readers in this crate it has the same length as
    /// [`sequence`](Self::sequence); the readers reject records where the lengths differ.
    #[inline]
    pub fn quality_scores(&self) -> &'a [u8] {
        self.quality_scores
    }

    /// Sequence length in bases.
    #[inline]
    pub fn len(&self) -> usize {
        self.sequence.len()
    }

    /// Returns `true` if the sequence is empty.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }

    /// Number of `G`, `C`, `g` and `c` bases in the sequence (see [`simd::count_gc_ascii`]).
    #[inline]
    pub fn gc_count(&self) -> usize {
        simd::count_gc_ascii(self.sequence)
    }

    /// Checks that every quality byte is in the Phred+33 range `33..=126` (see
    /// [`simd::validate_phred33`]).
    ///
    /// # Errors
    ///
    /// Returns `Err(offset)` with the 0-based offset of the first byte outside the range.
    #[inline]
    pub fn validate_quality_scores(&self) -> Result<(), usize> {
        simd::validate_phred33(self.quality_scores)
    }

    /// Validates the Phred+33 quality string and writes the raw Phred scores (`0..=93`, i.e. the
    /// ASCII value minus 33) into `dst` in one pass.
    ///
    /// `dst` is resized to the quality length; its previous contents are overwritten.
    ///
    /// # Errors
    ///
    /// Returns `Err(offset)` with the 0-based offset of the first byte outside `33..=126`. The
    /// contents of `dst` are unspecified in that case.
    #[inline]
    pub fn decode_quality_scores_into(&self, dst: &mut Vec<u8>) -> Result<(), usize> {
        dst.resize(self.quality_scores.len(), 0);
        simd::phred33_to_raw_validate(self.quality_scores, dst)
    }

    /// Copies the header, sequence and qualities into an owned [`Record`].
    pub fn to_owned(&self) -> Record {
        Record {
            head: self.head.to_vec(),
            sequence: self.sequence.to_vec(),
            quality_scores: self.quality_scores.to_vec(),
        }
    }
}

/// Owned FASTQ record.
///
/// [`Reader::read_record`](crate::Reader::read_record) clears and refills the buffers of
/// an existing record, so one instance can be reused across calls to avoid per-record allocation.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Record {
    /// Header line without the leading `@` and line terminator.
    pub head: Vec<u8>,
    /// ASCII nucleotide sequence.
    pub sequence: Vec<u8>,
    /// ASCII Phred+33 quality string.
    pub quality_scores: Vec<u8>,
}

impl Record {
    /// Returns a borrowed view of this record.
    #[inline]
    pub fn as_ref(&self) -> RecordRef<'_> {
        RecordRef {
            head: &self.head,
            sequence: &self.sequence,
            quality_scores: &self.quality_scores,
        }
    }

    /// Clears all three buffers, keeping their allocated capacity.
    #[inline]
    pub fn clear(&mut self) {
        self.head.clear();
        self.sequence.clear();
        self.quality_scores.clear();
    }
}
