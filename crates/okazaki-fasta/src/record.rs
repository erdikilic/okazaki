//! Borrowed and owned FASTA records.

/// Borrowed view of one FASTA record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RecordRef<'a> {
    head: &'a [u8],
    sequence: &'a [u8],
}

impl<'a> RecordRef<'a> {
    /// Creates a view from a header (without the leading `>`) and a sequence.
    #[inline]
    pub const fn new(head: &'a [u8], sequence: &'a [u8]) -> Self {
        Self { head, sequence }
    }

    /// Full header line after `>`.
    #[inline]
    pub fn head(&self) -> &'a [u8] {
        self.head
    }

    /// Record identifier (prefix of [`head`](Self::head) before the first ASCII space or tab).
    #[inline]
    pub fn id(&self) -> &'a [u8] {
        match self.head.iter().position(|&b| b == b' ' || b == b'\t') {
            Some(i) => &self.head[..i],
            None => self.head,
        }
    }

    /// Description after the identifier and the separating space or tab, if any.
    #[inline]
    pub fn description(&self) -> Option<&'a [u8]> {
        let i = self.head.iter().position(|&b| b == b' ' || b == b'\t')?;
        Some(&self.head[i + 1..])
    }

    /// Sequence bytes.
    #[inline]
    pub fn sequence(&self) -> &'a [u8] {
        self.sequence
    }

    /// Number of `G`, `C`, `g` and `c` bases in the sequence.
    #[inline]
    pub fn gc_count(&self) -> usize {
        self.sequence
            .iter()
            .filter(|&&b| matches!(b | 0x20, b'g' | b'c'))
            .count()
    }
}

/// Owned FASTA record (multi-line sequences concatenated without newlines).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Record {
    /// Header line without the leading `>` and line terminator.
    pub head: Vec<u8>,
    /// Sequence with all line terminators removed.
    pub sequence: Vec<u8>,
}

impl Record {
    /// Returns a borrowed view of this record.
    #[inline]
    pub fn as_ref(&self) -> RecordRef<'_> {
        RecordRef {
            head: &self.head,
            sequence: &self.sequence,
        }
    }

    /// Clears both buffers, keeping their allocated capacity.
    #[inline]
    pub fn clear(&mut self) {
        self.head.clear();
        self.sequence.clear();
    }
}
