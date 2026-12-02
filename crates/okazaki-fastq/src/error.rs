//! The FASTQ parse error carried inside [`io::Error`]s.

use std::{error, fmt, io};

/// What is wrong with a FASTQ record. See [`ParseError`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ParseErrorKind {
    /// The record does not start with `@`; `found` is the byte found instead.
    InvalidRecordStart {
        /// The first byte of the line.
        found: u8,
    },
    /// The third line of the record does not start with `+`; `found` is the byte found instead.
    InvalidSeparator {
        /// The first byte of the line.
        found: u8,
    },
    /// The sequence and quality lines differ in length.
    LengthMismatch {
        /// Length of the sequence line.
        sequence: usize,
        /// Length of the quality line.
        quality: usize,
    },
    /// The input ends inside the record.
    Truncated,
    /// Blank lines are followed by more data; blank lines are accepted only at the end of the
    /// input.
    BlankLine,
    /// The record is larger than 4 GiB.
    RecordTooLarge,
}

impl ParseErrorKind {
    /// The [`io::ErrorKind`] of an [`io::Error`] carrying this kind:
    /// [`io::ErrorKind::UnexpectedEof`] for [`Truncated`](Self::Truncated) and
    /// [`io::ErrorKind::InvalidData`] otherwise.
    pub fn io_kind(self) -> io::ErrorKind {
        match self {
            Self::Truncated => io::ErrorKind::UnexpectedEof,
            _ => io::ErrorKind::InvalidData,
        }
    }
}

impl fmt::Display for ParseErrorKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidRecordStart { found } => {
                write!(
                    f,
                    "expected '@' at the start of the record, found 0x{found:02x}"
                )
            },
            Self::InvalidSeparator { found } => {
                write!(f, "expected the '+' separator line, found 0x{found:02x}")
            },
            Self::LengthMismatch { sequence, quality } => write!(
                f,
                "sequence length ({sequence}) differs from quality length ({quality})"
            ),
            Self::Truncated => f.write_str("the input ends inside the record"),
            Self::BlankLine => f.write_str("blank line followed by more data"),
            Self::RecordTooLarge => f.write_str("record larger than 4 GiB"),
        }
    }
}

/// A malformed FASTQ record, with its position in the input.
///
/// The FASTQ readers report parse errors as [`io::Error`]s of kind
/// [`ParseErrorKind::io_kind`] whose payload is a `ParseError`; the message names the record
/// number, line number and read name where they are known. The payload can be recovered with
/// [`ParseError::from_io_error`] or by downcasting [`io::Error::get_ref`].
///
/// Record and line numbers are 1-based and count from the start of the input. They are known for
/// every reader except while plain gzip input is inflated in parallel by
/// [`ParallelReader`](crate::ParallelReader), where records are parsed in independent chunks;
/// the read name is known once the header line of the record has been read.
///
/// ```
/// use okazaki_fastq::{ParseError, ParseErrorKind, Reader, Record};
///
/// let input = b"@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIII\n";
/// let mut reader = Reader::new(&input[..]);
/// let mut record = Record::default();
/// assert!(reader.read_record(&mut record)?);
/// let err = reader.read_record(&mut record).unwrap_err();
/// assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
///
/// let parse = ParseError::from_io_error(&err).expect("a FASTQ parse error");
/// assert_eq!(
///     parse.kind(),
///     ParseErrorKind::LengthMismatch {
///         sequence: 4,
///         quality: 3
///     }
/// );
/// assert_eq!(parse.record(), Some(2));
/// assert_eq!(parse.line(), Some(8));
/// assert_eq!(parse.name(), Some(&b"r2"[..]));
/// assert_eq!(
///     err.to_string(),
///     "FASTQ record 2 (line 8, read r2): sequence length (4) differs from quality length (3)"
/// );
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseError {
    kind: ParseErrorKind,
    record: Option<u64>,
    line: Option<u64>,
    name: Option<Vec<u8>>,
}

impl ParseError {
    pub(crate) fn new(
        kind: ParseErrorKind,
        record: Option<u64>,
        line: Option<u64>,
        name: Option<Vec<u8>>,
    ) -> Self {
        Self {
            kind,
            record,
            line,
            name,
        }
    }

    /// Returns what is wrong with the record.
    pub fn kind(&self) -> ParseErrorKind {
        self.kind
    }

    /// Returns the 1-based number of the malformed record in the input, if known.
    pub fn record(&self) -> Option<u64> {
        self.record
    }

    /// Returns the 1-based number of the line where the defect was found, if known.
    pub fn line(&self) -> Option<u64> {
        self.line
    }

    /// Returns the name of the malformed read (its header up to the first space or tab), if its
    /// header line was read.
    pub fn name(&self) -> Option<&[u8]> {
        self.name.as_deref()
    }

    /// Returns the `ParseError` carried by `error`, or `None` if `error` is not a FASTQ parse
    /// error (an I/O or decompression error, for example).
    pub fn from_io_error(error: &io::Error) -> Option<&Self> {
        error.get_ref()?.downcast_ref()
    }
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("FASTQ record")?;
        if let Some(record) = self.record {
            write!(f, " {record}")?;
        }
        let name = self.name.as_deref().map(String::from_utf8_lossy);
        match (self.line, name) {
            (Some(line), Some(name)) => write!(f, " (line {line}, read {name})")?,
            (Some(line), None) => write!(f, " (line {line})")?,
            (None, Some(name)) => write!(f, " (read {name})")?,
            (None, None) => {},
        }
        write!(f, ": {}", self.kind)
    }
}

impl error::Error for ParseError {}

impl From<ParseError> for io::Error {
    fn from(e: ParseError) -> Self {
        io::Error::new(e.kind.io_kind(), e)
    }
}
