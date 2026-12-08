//! Owned and borrowed FASTX records and their sequence helpers.

use std::borrow::Cow;
use std::fmt;
use std::ops::{Bound, Range, RangeBounds};

use okazaki_seq::GeneticCode;
use okazaki_seq::umi::{ReadStructure, UmiError, UmiExtractor, UmiRead, UmiRecord, UmiStyle};

use super::adapters::TrimSpec;

/// Borrowed view of one FASTA, FASTQ or uBAM record.
///
/// Returned by [`FastxReader::next_ref`](super::FastxReader::next_ref),
/// [`FastxReader::for_each_record`](super::FastxReader::for_each_record) and
/// [`FastxBatch::iter`](super::FastxBatch::iter), and passed to
/// [`ParallelProcessor::process_record`](super::ParallelProcessor::process_record). The slices
/// borrow the reader's buffers; [`to_owned`](Self::to_owned) copies them into a
/// [`FastxRecord`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct FastxRef<'a> {
    name: &'a [u8],
    seq: &'a [u8],
    qual: Option<&'a [u8]>,
}

impl<'a> FastxRef<'a> {
    /// Creates a view from a header (without the leading `>` or `@`), a sequence and optional
    /// Phred+33 ASCII qualities. Nothing is validated.
    #[inline]
    #[must_use]
    pub const fn new(name: &'a [u8], seq: &'a [u8], qual: Option<&'a [u8]>) -> Self {
        Self { name, seq, qual }
    }

    /// Full header line (without the leading `>` or `@`).
    #[inline]
    #[must_use]
    pub fn name(&self) -> &'a [u8] {
        self.name
    }

    /// Record identifier: the header up to the first space or tab.
    #[inline]
    #[must_use]
    pub fn id(&self) -> &'a [u8] {
        split_id_desc(self.name).0
    }

    /// Header description after the first space or tab, if any.
    #[inline]
    #[must_use]
    pub fn desc(&self) -> Option<&'a [u8]> {
        split_id_desc(self.name).1
    }

    /// Header as text, with invalid UTF-8 replaced by `U+FFFD`. Borrows when the header is valid
    /// UTF-8.
    #[inline]
    #[must_use]
    pub fn name_str(&self) -> Cow<'a, str> {
        String::from_utf8_lossy(self.name)
    }

    /// Identifier as text, with invalid UTF-8 replaced by `U+FFFD`. Borrows when the identifier
    /// is valid UTF-8.
    #[inline]
    #[must_use]
    pub fn id_str(&self) -> Cow<'a, str> {
        String::from_utf8_lossy(self.id())
    }

    /// Sequence bytes.
    #[inline]
    #[must_use]
    pub fn seq(&self) -> &'a [u8] {
        self.seq
    }

    /// Phred+33 ASCII quality bytes, or `None` for a record without qualities (FASTA, or a BAM
    /// record whose qualities are absent).
    #[inline]
    #[must_use]
    pub fn qual(&self) -> Option<&'a [u8]> {
        self.qual
    }

    /// Raw Phred scores (each quality byte minus 33, saturating at 0), or `None` without
    /// qualities.
    #[must_use]
    pub fn qual_phred(&self) -> Option<Vec<u8>> {
        self.qual
            .map(|q| q.iter().map(|&b| b.saturating_sub(33)).collect())
    }

    /// Sequence length in bases.
    #[inline]
    #[must_use]
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    /// Returns `true` if the sequence is empty.
    #[inline]
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    /// Fraction of `G` and `C` bases (either case) in the sequence; see
    /// [`okazaki_seq::gc_content`].
    #[inline]
    #[must_use]
    pub fn gc_content(&self) -> f64 {
        okazaki_seq::gc_content(self.seq)
    }

    /// Mean Phred quality computed from the mean error probability, or `None` without
    /// qualities; see [`okazaki_seq::mean_quality`].
    ///
    /// FASTA records have no qualities, so a length-and-quality filter reads:
    ///
    /// ```
    /// use okazaki::fastx::FastxRecord;
    ///
    /// let rec = FastxRecord::new_fastq("r1", "ACGT", "IIII");
    /// let keep = rec.len() >= 4 && rec.mean_quality().unwrap_or(0.0) >= 10.0;
    /// assert!(keep);
    /// ```
    #[inline]
    #[must_use]
    pub fn mean_quality(&self) -> Option<f64> {
        self.qual.map(okazaki_seq::mean_quality)
    }

    /// Expected number of base errors, `sum(10^(-q/10))`, or `None` without qualities; see
    /// [`okazaki_seq::expected_errors`].
    #[inline]
    #[must_use]
    pub fn expected_errors(&self) -> Option<f64> {
        self.qual.map(okazaki_seq::expected_errors)
    }

    /// Returns the reverse complement as an owned record, with the qualities reversed.
    #[must_use]
    pub fn reverse_complement(&self) -> FastxRecord {
        let mut rec = self.to_owned();
        rec.reverse_complement_in_place();
        rec
    }

    /// Translates the sequence in frame 0 with `code`; see [`okazaki_seq::translate`].
    #[must_use]
    pub fn translate(&self, code: &GeneticCode) -> Vec<u8> {
        okazaki_seq::translate(self.seq, code)
    }

    /// Returns `true` if both records have the same identifier after removing a trailing `/1`
    /// or `/2` (see [`normalize_read_id`]).
    #[inline]
    #[must_use]
    pub fn is_mate<'b>(&self, other: impl Into<FastxRef<'b>>) -> bool {
        normalize_read_id(self.name) == normalize_read_id(other.into().name)
    }

    /// Moves the UMI and barcodes laid out by `structure` into the read name in `style`,
    /// returning a record with only the template bases and qualities; see
    /// [`UmiExtractor::extract`].
    ///
    /// [`UmiStyle::UmiTools`] gives the name `umi_tools extract` writes (`r1_ACGT 1:N:0:x`),
    /// [`UmiStyle::Fastp`] the one fastp `--umi` writes (`r1:ACGT 1:N:0:x`), and
    /// [`UmiStyle::SamTags`] replaces the comment with `RX`/`QX` tags for
    /// `samtools import -T` and `bwa mem -C`.
    ///
    /// ```
    /// use okazaki::fastx::{FastxRecord, ReadStructure, UmiStyle};
    ///
    /// let rec = FastxRecord::new_fastq("r1 1:N:0:ACGT", "ACGTTTGGCCAA", "ABCDEFGHIJKL");
    /// let structure: ReadStructure = "4M+T".parse()?;
    /// let out = rec.extract_umi(&structure, UmiStyle::UmiTools)?;
    /// assert_eq!(out.name(), b"r1_ACGT 1:N:0:ACGT");
    /// assert_eq!(out.seq(), b"TTGGCCAA");
    /// assert_eq!(out.qual(), Some(&b"EFGHIJKL"[..]));
    /// # Ok::<(), okazaki::fastx::UmiError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`UmiError::ReadLength`] if the read does not fit `structure` and
    /// [`UmiError::QualityLength`] if the qualities differ in length from the sequence.
    pub fn extract_umi(
        &self,
        structure: &ReadStructure,
        style: UmiStyle,
    ) -> Result<FastxRecord, UmiError> {
        self.extract_umi_with(&UmiExtractor::new(structure.clone()).style(style))
    }

    /// [`extract_umi`](Self::extract_umi) with a prepared [`UmiExtractor`], which saves copying
    /// the read structure for every record.
    ///
    /// # Errors
    ///
    /// As for [`extract_umi`](Self::extract_umi).
    pub fn extract_umi_with(&self, extractor: &UmiExtractor) -> Result<FastxRecord, UmiError> {
        extractor
            .extract(self.name, self.seq, self.qual)
            .map(from_umi_record)
    }

    /// Moves the UMIs and barcodes of a read pair into both names, with `self` as read 1 and
    /// `mate` as read 2; see [`UmiExtractor::extract_pair`]. The extractor holds the structure
    /// of each mate (read 2 is template only unless [`UmiExtractor::read2`] sets one) and the
    /// style. The UMIs of both mates are concatenated in the [`UmiStyle::UmiTools`] style, as
    /// `umi_tools extract --bc-pattern2` does, and joined with `_` in the [`UmiStyle::Fastp`]
    /// style, as fastp `--umi_loc per_read` does.
    ///
    /// ```
    /// use okazaki::fastx::{FastxRecord, UmiExtractor};
    ///
    /// let r1 = FastxRecord::new_fastq("p 1:N:0:1", "AACCGGTT", "12345678");
    /// let r2 = FastxRecord::new_fastq("p 2:N:0:1", "TTGGCCAA", "abcdefgh");
    /// let extractor = UmiExtractor::new("3M+T".parse()?).read2("2M+T".parse()?);
    /// let (a, b) = r1.extract_umi_pair(&r2, &extractor)?;
    /// assert_eq!(a.name(), b"p_AACTT 1:N:0:1");
    /// assert_eq!(b.name(), b"p_AACTT 2:N:0:1");
    /// assert_eq!((a.seq(), b.seq()), (&b"CGGTT"[..], &b"GGCCAA"[..]));
    /// # Ok::<(), okazaki::fastx::UmiError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As for [`extract_umi`](Self::extract_umi), for either mate.
    pub fn extract_umi_pair<'b>(
        &self,
        mate: impl Into<FastxRef<'b>>,
        extractor: &UmiExtractor,
    ) -> Result<(FastxRecord, FastxRecord), UmiError> {
        let mate = mate.into();
        extractor
            .extract_pair(
                UmiRead::new(self.name, self.seq, self.qual),
                UmiRead::new(mate.name, mate.seq, mate.qual),
            )
            .map(|(a, b)| (from_umi_record(a), from_umi_record(b)))
    }

    /// Returns the view of the bases (and qualities) that `spec` keeps, without copying; see
    /// [`TrimSpec`].
    #[must_use]
    pub fn trim(&self, spec: &TrimSpec) -> Self {
        let r = spec.range(self.seq, self.qual);
        Self {
            name: self.name,
            seq: &self.seq[r.clone()],
            qual: self.qual.map(|q| &q[clamp(&r, q.len())]),
        }
    }

    /// Copies the record into an owned [`FastxRecord`].
    #[must_use]
    pub fn to_owned(&self) -> FastxRecord {
        FastxRecord {
            name: self.name.to_vec(),
            seq: self.seq.to_vec(),
            qual: self.qual.map(<[u8]>::to_vec),
        }
    }
}

impl<'a> From<&FastxRef<'a>> for FastxRef<'a> {
    fn from(rec: &FastxRef<'a>) -> Self {
        *rec
    }
}

impl<'a> From<&'a FastxRecord> for FastxRef<'a> {
    #[inline]
    fn from(rec: &'a FastxRecord) -> Self {
        rec.as_ref()
    }
}

impl fmt::Display for FastxRef<'_> {
    /// Formats the record as FASTQ when it has qualities and as single-line FASTA otherwise.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let name = String::from_utf8_lossy(self.name);
        let seq = String::from_utf8_lossy(self.seq);
        match self.qual {
            Some(q) => write!(f, "@{name}\n{seq}\n+\n{}\n", String::from_utf8_lossy(q)),
            None => write!(f, ">{name}\n{seq}\n"),
        }
    }
}

/// Owned sequence record yielded by [`FastxReader`](super::FastxReader) and written by
/// [`FastxWriter`](super::FastxWriter).
///
/// FASTA records have no qualities (`qual()` is `None`). The helpers are those of
/// [`FastxRef`]; the in-place mutators keep the sequence and qualities aligned.
///
/// With the `serde` feature a record is `{"name": "r1", "seq": "ACGT", "qual": "IIII"}`, with
/// `qual` `null` for FASTA. Serializing only requires UTF-8 fields. Deserializing also rejects
/// line breaks, qualities whose length differs from the sequence, and quality bytes outside
/// Phred+33 ASCII (33..=126). The readers do not check quality bytes, so a record read with a
/// space or DEL in its qualities serializes but does not deserialize.
#[derive(Debug, Clone, Default, PartialEq, Eq, Hash)]
pub struct FastxRecord {
    name: Vec<u8>,
    seq: Vec<u8>,
    qual: Option<Vec<u8>>,
}

impl FastxRecord {
    /// Creates a record from a header (without the leading `>` or `@`), a sequence and optional
    /// Phred+33 ASCII qualities. Nothing is validated; [`FastxWriter`](super::FastxWriter)
    /// checks records as it writes them.
    #[must_use]
    pub fn new(name: impl Into<Vec<u8>>, seq: impl Into<Vec<u8>>, qual: Option<Vec<u8>>) -> Self {
        Self {
            name: name.into(),
            seq: seq.into(),
            qual,
        }
    }

    /// Creates a record without qualities.
    #[must_use]
    pub fn new_fasta(name: impl Into<Vec<u8>>, seq: impl Into<Vec<u8>>) -> Self {
        Self::new(name, seq, None)
    }

    /// Creates a record with Phred+33 ASCII qualities.
    #[must_use]
    pub fn new_fastq(
        name: impl Into<Vec<u8>>,
        seq: impl Into<Vec<u8>>,
        qual: impl Into<Vec<u8>>,
    ) -> Self {
        Self::new(name, seq, Some(qual.into()))
    }

    /// Returns a borrowed view of the record.
    #[inline]
    #[must_use]
    pub fn as_ref(&self) -> FastxRef<'_> {
        FastxRef {
            name: &self.name,
            seq: &self.seq,
            qual: self.qual.as_deref(),
        }
    }

    /// Full header line (without the leading `>` or `@`).
    #[inline]
    #[must_use]
    pub fn name(&self) -> &[u8] {
        &self.name
    }

    /// Record identifier: the header up to the first space or tab.
    #[inline]
    #[must_use]
    pub fn id(&self) -> &[u8] {
        self.as_ref().id()
    }

    /// Header description after the first space or tab, if any.
    #[inline]
    #[must_use]
    pub fn desc(&self) -> Option<&[u8]> {
        self.as_ref().desc()
    }

    /// Header as text; see [`FastxRef::name_str`].
    #[inline]
    #[must_use]
    pub fn name_str(&self) -> Cow<'_, str> {
        self.as_ref().name_str()
    }

    /// Identifier as text; see [`FastxRef::id_str`].
    #[inline]
    #[must_use]
    pub fn id_str(&self) -> Cow<'_, str> {
        self.as_ref().id_str()
    }

    /// Sequence bytes.
    #[inline]
    #[must_use]
    pub fn seq(&self) -> &[u8] {
        &self.seq
    }

    /// Phred+33 ASCII quality bytes, or `None` without qualities.
    #[inline]
    #[must_use]
    pub fn qual(&self) -> Option<&[u8]> {
        self.qual.as_deref()
    }

    /// Raw Phred scores; see [`FastxRef::qual_phred`].
    #[must_use]
    pub fn qual_phred(&self) -> Option<Vec<u8>> {
        self.as_ref().qual_phred()
    }

    /// Sequence length in bases.
    #[inline]
    #[must_use]
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    /// Returns `true` if the sequence is empty.
    #[inline]
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    /// Fraction of `G` and `C` bases; see [`FastxRef::gc_content`].
    #[inline]
    #[must_use]
    pub fn gc_content(&self) -> f64 {
        self.as_ref().gc_content()
    }

    /// Mean Phred quality from the mean error probability; see [`FastxRef::mean_quality`].
    #[inline]
    #[must_use]
    pub fn mean_quality(&self) -> Option<f64> {
        self.as_ref().mean_quality()
    }

    /// Expected number of base errors; see [`FastxRef::expected_errors`].
    #[inline]
    #[must_use]
    pub fn expected_errors(&self) -> Option<f64> {
        self.as_ref().expected_errors()
    }

    /// Translates the sequence in frame 0; see [`FastxRef::translate`].
    #[must_use]
    pub fn translate(&self, code: &GeneticCode) -> Vec<u8> {
        self.as_ref().translate(code)
    }

    /// Returns `true` if both records are mates; see [`FastxRef::is_mate`].
    #[inline]
    #[must_use]
    pub fn is_mate<'b>(&self, other: impl Into<FastxRef<'b>>) -> bool {
        self.as_ref().is_mate(other)
    }

    /// Moves the UMI and barcodes into the read name; see [`FastxRef::extract_umi`].
    ///
    /// # Errors
    ///
    /// As for [`FastxRef::extract_umi`].
    pub fn extract_umi(
        &self,
        structure: &ReadStructure,
        style: UmiStyle,
    ) -> Result<Self, UmiError> {
        self.as_ref().extract_umi(structure, style)
    }

    /// Moves the UMI and barcodes into the read name with a prepared extractor; see
    /// [`FastxRef::extract_umi_with`].
    ///
    /// # Errors
    ///
    /// As for [`FastxRef::extract_umi`].
    pub fn extract_umi_with(&self, extractor: &UmiExtractor) -> Result<Self, UmiError> {
        self.as_ref().extract_umi_with(extractor)
    }

    /// Moves the UMIs and barcodes of a read pair into both names, with `self` as read 1; see
    /// [`FastxRef::extract_umi_pair`].
    ///
    /// # Errors
    ///
    /// As for [`FastxRef::extract_umi`], for either mate.
    pub fn extract_umi_pair<'b>(
        &self,
        mate: impl Into<FastxRef<'b>>,
        extractor: &UmiExtractor,
    ) -> Result<(Self, Self), UmiError> {
        self.as_ref().extract_umi_pair(mate, extractor)
    }

    /// Replaces the header.
    pub fn set_name(&mut self, name: impl Into<Vec<u8>>) {
        self.name = name.into();
    }

    /// Mutable access to the header bytes.
    #[inline]
    pub fn name_mut(&mut self) -> &mut Vec<u8> {
        &mut self.name
    }

    /// Mutable access to the sequence bytes. Keep the qualities the same length.
    #[inline]
    pub fn seq_mut(&mut self) -> &mut Vec<u8> {
        &mut self.seq
    }

    /// Mutable access to the quality bytes, if any.
    #[inline]
    pub fn qual_mut(&mut self) -> Option<&mut Vec<u8>> {
        self.qual.as_mut()
    }

    /// Replaces the qualities (`None` makes the record FASTA-shaped).
    pub fn set_qual(&mut self, qual: Option<Vec<u8>>) {
        self.qual = qual;
    }

    /// Splits the record into its header, sequence and qualities.
    #[must_use]
    pub fn into_parts(self) -> (Vec<u8>, Vec<u8>, Option<Vec<u8>>) {
        (self.name, self.seq, self.qual)
    }

    /// Empties the header, sequence and qualities, keeping the header and sequence buffers.
    pub fn clear(&mut self) {
        self.name.clear();
        self.seq.clear();
        self.qual = None;
    }

    /// Returns the reverse complement, with the qualities reversed.
    #[must_use]
    pub fn reverse_complement(&self) -> Self {
        self.as_ref().reverse_complement()
    }

    /// Reverse-complements the sequence and reverses the qualities in place; see
    /// [`okazaki_seq::reverse_complement_with_qual_in_place`].
    pub fn reverse_complement_in_place(&mut self) {
        match &mut self.qual {
            Some(q) if q.len() == self.seq.len() => {
                okazaki_seq::reverse_complement_with_qual_in_place(&mut self.seq, q);
            },
            Some(q) => {
                okazaki_seq::reverse_complement_in_place(&mut self.seq);
                q.reverse();
            },
            None => okazaki_seq::reverse_complement_in_place(&mut self.seq),
        }
    }

    /// Returns the bases (and qualities) in `range`, clamped to the sequence. Accepts any range
    /// form: `rec.slice(10..)`, `rec.slice(..50)`, `rec.slice(2..=7)`.
    #[must_use]
    pub fn slice(&self, range: impl RangeBounds<usize>) -> Self {
        let r = clamp_range(&range, self.seq.len());
        Self {
            name: self.name.clone(),
            seq: self.seq[r.clone()].to_vec(),
            qual: self.qual.as_ref().map(|q| q[clamp(&r, q.len())].to_vec()),
        }
    }

    /// Keeps only the bases (and qualities) in `range`, clamped to the sequence.
    pub fn truncate_to(&mut self, range: impl RangeBounds<usize>) {
        let r = clamp_range(&range, self.seq.len());
        keep_range(&mut self.seq, r.clone());
        if let Some(q) = &mut self.qual {
            let qr = clamp(&r, q.len());
            keep_range(q, qr);
        }
    }

    /// Trims low-quality bases from the 5' end with `cutoff_front` and from the 3' end with
    /// `cutoff_back` (`0` disables an end), as `cutadapt -q front,back` does; see
    /// [`okazaki_seq::trim_quality_mott`]. Records without qualities are unchanged.
    pub fn trim_quality_mott(&mut self, cutoff_front: u8, cutoff_back: u8) {
        if let Some(q) = &self.qual {
            let r = okazaki_seq::trim_quality_mott(q, cutoff_front, cutoff_back);
            self.truncate_to(r);
        }
    }

    /// Trims the 3' end at the first window of `window` bases whose mean quality is below
    /// `min_mean`, keeping the range returned by [`okazaki_seq::trim_quality_window`]. Records
    /// without qualities are unchanged.
    pub fn trim_quality_window(&mut self, window: usize, min_mean: f64) {
        if let Some(q) = &self.qual {
            let r = okazaki_seq::trim_quality_window(q, window, min_mean);
            self.truncate_to(r);
        }
    }

    /// Keeps the bases (and qualities) that `spec` keeps; see [`TrimSpec`].
    pub fn trim(&mut self, spec: &TrimSpec) {
        let r = spec.range(&self.seq, self.qual.as_deref());
        self.truncate_to(r);
    }

    /// Trims a 3' poly-G tail of at least `min_len` bases; see [`okazaki_seq::trim_poly_g`].
    pub fn trim_poly_g(&mut self, min_len: usize) {
        let r = okazaki_seq::trim_poly_g(&self.seq, min_len);
        self.truncate_to(r);
    }

    /// Trims a 3' homopolymer tail of at least `min_len` bases; see
    /// [`okazaki_seq::trim_poly_x`].
    pub fn trim_poly_x(&mut self, min_len: usize) {
        let r = okazaki_seq::trim_poly_x(&self.seq, min_len);
        self.truncate_to(r);
    }

    /// Returns a copy without qualities.
    #[must_use]
    pub fn to_fasta(&self) -> Self {
        Self {
            name: self.name.clone(),
            seq: self.seq.clone(),
            qual: None,
        }
    }

    /// Mutable access to all three buffers, for readers that refill a record in place.
    /// Bytes allocated by the buffers of the record.
    pub(super) fn capacity(&self) -> usize {
        self.name.capacity() + self.seq.capacity() + self.qual.as_ref().map_or(0, Vec::capacity)
    }

    pub(super) fn buffers_mut(&mut self) -> (&mut Vec<u8>, &mut Vec<u8>, &mut Option<Vec<u8>>) {
        (&mut self.name, &mut self.seq, &mut self.qual)
    }
}

impl fmt::Display for FastxRecord {
    /// Formats the record as FASTQ when it has qualities and as single-line FASTA otherwise.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.as_ref(), f)
    }
}

#[cfg(feature = "serde")]
mod serde_impl {
    use std::borrow::Cow;

    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    use super::FastxRecord;

    /// Wire form: `{"name": "r1", "seq": "ACGT", "qual": "IIII"}`, with `qual` `null` for
    /// FASTA.
    #[derive(Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Wire<'a> {
        name: Cow<'a, str>,
        seq: Cow<'a, str>,
        #[serde(default)]
        qual: Option<Cow<'a, str>>,
    }

    impl Serialize for FastxRecord {
        fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
            use serde::ser::Error;
            fn text<'a, E: Error>(b: &'a [u8], what: &str) -> Result<Cow<'a, str>, E> {
                std::str::from_utf8(b)
                    .map(Cow::Borrowed)
                    .map_err(|_| E::custom(format!("FASTX {what} is not valid UTF-8")))
            }
            Wire {
                name: text::<S::Error>(&self.name, "name")?,
                seq: text::<S::Error>(&self.seq, "sequence")?,
                qual: self
                    .qual
                    .as_deref()
                    .map(|q| text::<S::Error>(q, "quality"))
                    .transpose()?,
            }
            .serialize(s)
        }
    }

    impl<'de> Deserialize<'de> for FastxRecord {
        fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
            use serde::de::Error;
            let w = Wire::deserialize(d)?;
            let has_newline = |s: &str| s.bytes().any(|b| b == b'\n' || b == b'\r');
            if has_newline(&w.name)
                || has_newline(&w.seq)
                || w.qual.as_deref().is_some_and(has_newline)
            {
                return Err(D::Error::custom(
                    "FASTX record fields must not contain line breaks",
                ));
            }
            if let Some(q) = &w.qual {
                if q.len() != w.seq.len() {
                    return Err(D::Error::custom(format!(
                        "FASTX quality length {} differs from sequence length {}",
                        q.len(),
                        w.seq.len()
                    )));
                }
                if let Err(pos) = okazaki_fastq::simd::validate_phred33(q.as_bytes()) {
                    return Err(D::Error::custom(format!(
                        "FASTX quality byte at offset {pos} is outside Phred+33 ASCII (33..=126)"
                    )));
                }
            }
            Ok(FastxRecord {
                name: w.name.into_owned().into_bytes(),
                seq: w.seq.into_owned().into_bytes(),
                qual: w.qual.map(|q| q.into_owned().into_bytes()),
            })
        }
    }
}

/// Converts the output of [`UmiExtractor`] into a record.
fn from_umi_record(rec: UmiRecord) -> FastxRecord {
    let UmiRecord {
        name, seq, qual, ..
    } = rec;
    FastxRecord { name, seq, qual }
}

/// Splits a header into `(id, desc)` at the first space or tab.
#[inline]
fn split_id_desc(name: &[u8]) -> (&[u8], Option<&[u8]>) {
    match memchr::memchr2(b' ', b'\t', name) {
        Some(pos) => (&name[..pos], Some(&name[pos + 1..])),
        None => (name, None),
    }
}

/// Returns the identifier of `name` (up to the first space or tab) without a trailing `/1` or
/// `/2` mate suffix, the rule `okazaki_fastq::PairedReader` uses to match mates.
#[inline]
#[must_use]
pub fn normalize_read_id(name: &[u8]) -> &[u8] {
    okazaki_core::seq::strip_mate_suffix(split_id_desc(name).0)
}

/// Returns the identifier of `name` without a trailing `/1` to `/9` segment suffix, for
/// matching the reads of R1, R2 and index files.
#[inline]
pub(super) fn normalize_segment_id(name: &[u8]) -> &[u8] {
    match split_id_desc(name).0 {
        [rest @ .., b'/', b'1'..=b'9'] => rest,
        id => id,
    }
}

/// Resolves `range` against a sequence of `len` bases, clamping both ends.
fn clamp_range(range: &impl RangeBounds<usize>, len: usize) -> Range<usize> {
    let start = match range.start_bound() {
        Bound::Included(&s) => s,
        Bound::Excluded(&s) => s.saturating_add(1),
        Bound::Unbounded => 0,
    };
    let end = match range.end_bound() {
        Bound::Included(&e) => e.saturating_add(1),
        Bound::Excluded(&e) => e,
        Bound::Unbounded => len,
    };
    clamp(&(start..end), len)
}

/// Clamps `r` to `0..len`, keeping `start <= end`.
fn clamp(r: &Range<usize>, len: usize) -> Range<usize> {
    let start = r.start.min(len);
    start..r.end.min(len).max(start)
}

/// Keeps `buf[r]`, moving it to the front without reallocating.
fn keep_range(buf: &mut Vec<u8>, r: Range<usize>) {
    buf.truncate(r.end);
    buf.drain(..r.start);
}

#[cfg(all(test, feature = "serde"))]
mod serde_tests {
    use serde::Deserialize;
    use serde::de::value::{Error, MapDeserializer};
    use serde::de::{Deserializer, IntoDeserializer, Visitor};

    use super::FastxRecord;

    enum Val<'a> {
        Str(&'a str),
        Opt(Option<&'a str>),
    }

    impl<'de> Deserializer<'de> for Val<'de> {
        type Error = Error;

        serde::forward_to_deserialize_any! {
            bool i8 i16 i32 i64 i128 u8 u16 u32 u64 u128 f32 f64 char str string
            bytes byte_buf option unit unit_struct newtype_struct seq tuple
            tuple_struct map struct enum identifier ignored_any
        }

        fn deserialize_any<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
            match self {
                Self::Str(s) => visitor.visit_borrowed_str(s),
                Self::Opt(Some(s)) => visitor.visit_some(s.into_deserializer()),
                Self::Opt(None) => visitor.visit_none(),
            }
        }
    }

    impl<'de> IntoDeserializer<'de, Error> for Val<'de> {
        type Deserializer = Self;

        fn into_deserializer(self) -> Self::Deserializer {
            self
        }
    }

    fn deserialize_record(name: &str, seq: &str, qual: Option<&str>) -> Result<FastxRecord, Error> {
        let map = [
            ("name", Val::Str(name)),
            ("seq", Val::Str(seq)),
            ("qual", Val::Opt(qual)),
        ];
        FastxRecord::deserialize(MapDeserializer::new(map.into_iter()))
    }

    #[test]
    fn fastx_record_deserialize_rejects_non_phred33_qualities() {
        let ok = deserialize_record("r1", "ACGT", Some("!~II")).unwrap();
        assert_eq!(ok.qual(), Some(&b"!~II"[..]));
        let fasta = deserialize_record("r1", "ACGT", None).unwrap();
        assert_eq!(fasta.qual(), None);

        for bad in ["éé", "II I", "II\x7fI", "II\x00I"] {
            assert!(
                deserialize_record("r1", "ACGT", Some(bad)).is_err(),
                "{bad:?}"
            );
        }
    }
}
