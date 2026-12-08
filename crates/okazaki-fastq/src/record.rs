//! Borrowed and owned FASTQ record types.
//!
//! FASTQ headers may carry tab-delimited SAM auxiliary fields (`@id\tMM:Z:...`), which
//! [`RecordRef`] exposes through [`has_sam_tags`](RecordRef::has_sam_tags),
//! [`raw_sam_tags`](RecordRef::raw_sam_tags) and
//! [`parse_sam_tags`](RecordRef::parse_sam_tags).

use std::io;

use okazaki_sam::{AuxValueBuf, Tag, parse_aux_text_fields};

use crate::simd;

/// Compact byte offsets of one 4-line FASTQ record inside a contiguous buffer.
///
/// The record starts at `head_start - 1` (the leading `@`), followed by header bytes up to `\n`
/// or `\r\n` immediately before `seq_start`, a `seq_len`-byte sequence at `seq_start`, a `+`
/// separator line, and a `seq_len`-byte quality string at `qual_start`. Offsets are `u32`, so a
/// span can address the first 4 GiB of a buffer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct FastqSpan {
    /// Offset of the first header byte, just after the leading `@`.
    pub(crate) head_start: u32,
    /// Offset of the first sequence byte.
    pub(crate) seq_start: u32,
    /// Offset of the first quality byte.
    pub(crate) qual_start: u32,
    /// Length in bytes of both the sequence and quality strings.
    pub(crate) seq_len: u32,
}

const _: () = assert!(size_of::<FastqSpan>() == 16);

impl FastqSpan {
    /// Byte offset one past the last quality byte.
    #[inline]
    pub(crate) fn qual_end(self) -> usize {
        self.qual_start as usize + self.seq_len as usize
    }

    /// Returns a borrowed record view of the bytes this span describes in `buf` without bounds
    /// checks.
    ///
    /// # Safety
    ///
    /// `self` must have been returned by the record scanner (`next_record` or
    /// `scan_fastq_chunk`) over exactly `buf`, or over a buffer holding the same bytes up to
    /// `qual_end()`. Such a span has `seq_start >= 2`, `head_start` at most the end of the header
    /// without its `\r`, and its sequence and quality within `buf`, which is what the unchecked
    /// slicing relies on.
    #[inline(always)]
    pub(crate) unsafe fn slice_unchecked<'a>(self, buf: &'a [u8]) -> RecordRef<'a> {
        let seq_start = self.seq_start as usize;
        let seq_len = self.seq_len as usize;
        let qual_start = self.qual_start as usize;
        let head_start = self.head_start as usize;
        debug_assert!(seq_start >= 2);
        debug_assert!(seq_start + seq_len <= buf.len());
        debug_assert!(qual_start + seq_len <= buf.len());
        // SAFETY: Caller guarantees `seq_start >= 2` and all span ranges lie within `buf`.
        unsafe {
            let head_end = seq_start - 1 - usize::from(*buf.get_unchecked(seq_start - 2) == b'\r');
            debug_assert!(head_start <= head_end);
            RecordRef {
                head: buf.get_unchecked(head_start..head_end),
                sequence: buf.get_unchecked(seq_start..seq_start + seq_len),
                quality_scores: buf.get_unchecked(qual_start..qual_start + seq_len),
            }
        }
    }

    /// Returns a borrowed record view of the bytes this span describes in `buf`.
    ///
    /// # Panics
    ///
    /// Panics if any offset is out of bounds for `buf` or `seq_start < 2`.
    #[inline]
    pub(crate) fn slice<'a>(self, buf: &'a [u8]) -> RecordRef<'a> {
        let seq_start = self.seq_start as usize;
        // `buf[seq_start - 1]` is the `\n` ending the header line; because `buf[0] == b'@'` when
        // a record starts at offset 0, `buf[seq_start - 2]` is always in bounds and equals `b'\r'`
        // only when the header line ends with `\r\n`.
        let head_end = seq_start - 1 - usize::from(buf[seq_start - 2] == b'\r');
        let seq_len = self.seq_len as usize;
        let qual_start = self.qual_start as usize;
        RecordRef {
            head: &buf[self.head_start as usize..head_end],
            sequence: &buf[seq_start..seq_start + seq_len],
            quality_scores: &buf[qual_start..qual_start + seq_len],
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
        match memchr::memchr2(b' ', b'\t', self.head) {
            Some(i) => &self.head[..i],
            None => self.head,
        }
    }

    /// Optional description / trailing fields after the first space or tab in [`head`](Self::head).
    #[inline]
    pub fn description(&self) -> Option<&'a [u8]> {
        memchr::memchr2(b' ', b'\t', self.head).map(|i| &self.head[i + 1..])
    }

    /// Returns `true` if the header carries tab-delimited SAM aux fields (`\tXX:T:VALUE`).
    #[inline]
    pub fn has_sam_tags(&self) -> bool {
        self.raw_sam_tags().is_some()
    }

    /// Returns the raw tab-delimited SAM aux tail after the first `\t` when
    /// [`has_sam_tags`](Self::has_sam_tags) is true.
    #[inline]
    pub fn raw_sam_tags(&self) -> Option<&'a [u8]> {
        let tab = memchr::memchr(b'\t', self.head)?;
        let f = &self.head[tab + 1..];
        if f.len() >= 5
            && f[0].is_ascii_alphabetic()
            && f[1].is_ascii_alphanumeric()
            && f[2] == b':'
            && matches!(f[3], b'A' | b'i' | b'f' | b'Z' | b'H' | b'B')
            && f[4] == b':'
        {
            Some(f)
        } else {
            None
        }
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
        let len = self.quality_scores.len();
        dst.clear();
        dst.reserve(len);
        simd::phred33_to_raw_validate_uninit(
            self.quality_scores,
            &mut dst.spare_capacity_mut()[..len],
        )?;
        // SAFETY: `phred33_to_raw_validate_uninit` initialized all `len` elements on `Ok(())`.
        unsafe {
            dst.set_len(len);
        }
        Ok(())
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scan::{QualityLines, next_record};

    #[test]
    fn compact_span_slices_empty_and_crlf_headers() {
        for (buf, want_head, want_seq, want_qual) in [
            (&b"@\nAC\n+\nII\n"[..], &b""[..], &b"AC"[..], &b"II"[..]),
            (b"@\r\nAC\r\n+\r\nII\r\n", b"", b"AC", b"II"),
            (b"@\n\n+\n\n", b"", b"", b""),
            (b"@\r\n\r\n+\r\n\r\n", b"", b"", b""),
            (b"@r1 d\r\nACG\r\n+\r\n!~I\r\n", b"r1 d", b"ACG", b"!~I"),
        ] {
            for qual in [QualityLines::Scan, QualityLines::Skip] {
                let (span, end) = next_record(buf, 0, true, qual).unwrap().unwrap();
                assert_eq!(end, buf.len());
                let rec = span.slice(buf);
                assert_eq!(rec.head(), want_head);
                assert_eq!(rec.sequence(), want_seq);
                assert_eq!(rec.quality_scores(), want_qual);
            }
        }
    }

    #[test]
    fn decode_quality_scores_into_validates_without_zero_fill() {
        let rec = RecordRef::new(b"r1", b"ACGT", b"!I~#");
        let mut dst = vec![0xff; 16];
        rec.decode_quality_scores_into(&mut dst).unwrap();
        assert_eq!(dst, [0, 40, 93, 2]);

        let bad = RecordRef::new(b"r1", b"ACGT", b"!I\x7f#");
        assert_eq!(bad.decode_quality_scores_into(&mut dst), Err(2));
    }
}
