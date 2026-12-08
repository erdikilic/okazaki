//! Composable tag filter predicates (e.g. `TagPredicate::tag("rq").ge(0.99)`).

use std::io;

use super::{AsTag, AuxIter, AuxValue, AuxValueBuf, Tag};
use crate::Record;

#[derive(Debug, Clone, PartialEq)]
enum Op {
    Exists,
    Absent,
    NumGe(f64),
    NumGt(f64),
    NumLe(f64),
    NumLt(f64),
    IntEq(i64),
    StrEq(Vec<u8>),
    StrPrefix(Vec<u8>),
}

#[derive(Debug, Clone, PartialEq)]
enum Kind {
    Leaf { tag: Option<Tag>, op: Op },
    And(Box<Kind>, Box<Kind>),
    Or(Box<Kind>, Box<Kind>),
    Not(Box<Kind>),
}

/// Composable filter predicate over SAM/BAM auxiliary tags.
///
/// Numeric comparisons convert the stored value to `f64`. A `f` value is a 32-bit float, so
/// `rq:f:0.9` is `0.899999976...` and does not satisfy `.ge(0.9)`; samtools
/// `view -e '[rq]>=0.9'` gives the same result. Compare against a slightly lower threshold, or
/// against `f64::from(0.9_f32)`, to include such values.
///
/// ```
/// use okazaki_sam::{Record, TagPredicate};
///
/// let mut rec = Record::new();
/// rec.set_tag("rq", 0.995)?;
/// rec.set_tag("np", 12)?;
///
/// let pred = TagPredicate::tag("rq")
///     .ge(0.99)
///     .and(TagPredicate::tag("np").ge(5.0));
/// assert!(pred.matches_sam(&rec)?);
///
/// // A key that is not 2 bytes long is reported when the predicate is evaluated.
/// assert!(TagPredicate::tag("rqx").exists().matches_sam(&rec).is_err());
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct TagPredicate {
    kind: Kind,
    /// Whether any key is not 2 bytes long; evaluation then always fails.
    bad_key: bool,
}

/// Builder for a single-tag [`TagPredicate`].
#[derive(Debug, Clone, Copy)]
pub struct TagPredicateBuilder {
    tag: Option<Tag>,
}

impl TagPredicateBuilder {
    /// Matches records where the tag is present (with any value).
    #[must_use]
    pub const fn exists(self) -> TagPredicate {
        TagPredicate {
            bad_key: self.tag.is_none(),
            kind: Kind::Leaf {
                tag: self.tag,
                op: Op::Exists,
            },
        }
    }

    /// Matches records where the tag is absent.
    #[must_use]
    pub const fn is_absent(self) -> TagPredicate {
        TagPredicate {
            bad_key: self.tag.is_none(),
            kind: Kind::Leaf {
                tag: self.tag,
                op: Op::Absent,
            },
        }
    }

    /// Matches records whose numeric tag value is `>= threshold`.
    #[must_use]
    pub const fn ge(self, threshold: f64) -> TagPredicate {
        TagPredicate {
            bad_key: self.tag.is_none(),
            kind: Kind::Leaf {
                tag: self.tag,
                op: Op::NumGe(threshold),
            },
        }
    }

    /// Matches records whose numeric tag value is `> threshold`.
    #[must_use]
    pub const fn gt(self, threshold: f64) -> TagPredicate {
        TagPredicate {
            bad_key: self.tag.is_none(),
            kind: Kind::Leaf {
                tag: self.tag,
                op: Op::NumGt(threshold),
            },
        }
    }

    /// Matches records whose numeric tag value is `<= threshold`.
    #[must_use]
    pub const fn le(self, threshold: f64) -> TagPredicate {
        TagPredicate {
            bad_key: self.tag.is_none(),
            kind: Kind::Leaf {
                tag: self.tag,
                op: Op::NumLe(threshold),
            },
        }
    }

    /// Matches records whose numeric tag value is `< threshold`.
    #[must_use]
    pub const fn lt(self, threshold: f64) -> TagPredicate {
        TagPredicate {
            bad_key: self.tag.is_none(),
            kind: Kind::Leaf {
                tag: self.tag,
                op: Op::NumLt(threshold),
            },
        }
    }

    /// Matches records whose integer tag value equals `value`.
    #[must_use]
    pub const fn eq_int(self, value: i64) -> TagPredicate {
        TagPredicate {
            bad_key: self.tag.is_none(),
            kind: Kind::Leaf {
                tag: self.tag,
                op: Op::IntEq(value),
            },
        }
    }

    /// Matches records whose string (`Z`) tag value equals `value`.
    #[must_use]
    pub fn eq_str(self, value: impl AsRef<[u8]>) -> TagPredicate {
        TagPredicate {
            bad_key: self.tag.is_none(),
            kind: Kind::Leaf {
                tag: self.tag,
                op: Op::StrEq(value.as_ref().to_vec()),
            },
        }
    }

    /// Matches records whose string (`Z`) tag value starts with `prefix`.
    #[must_use]
    pub fn starts_with(self, prefix: impl AsRef<[u8]>) -> TagPredicate {
        TagPredicate {
            bad_key: self.tag.is_none(),
            kind: Kind::Leaf {
                tag: self.tag,
                op: Op::StrPrefix(prefix.as_ref().to_vec()),
            },
        }
    }
}

impl TagPredicate {
    /// Starts building a predicate targeting `tag` (e.g. `TagPredicate::tag("rq").ge(0.99)`).
    ///
    /// A key that is not 2 bytes long makes every evaluation of the predicate, and of every
    /// predicate combined with it, fail with [`io::ErrorKind::InvalidInput`], whatever the
    /// record.
    #[must_use]
    pub fn tag(tag: impl AsTag) -> TagPredicateBuilder {
        TagPredicateBuilder { tag: tag.to_tag() }
    }

    /// Combines `self` and `other` with logical AND.
    #[must_use]
    pub fn and(self, other: Self) -> Self {
        Self {
            bad_key: self.bad_key || other.bad_key,
            kind: Kind::And(Box::new(self.kind), Box::new(other.kind)),
        }
    }

    /// Combines `self` and `other` with logical OR.
    #[must_use]
    pub fn or(self, other: Self) -> Self {
        Self {
            bad_key: self.bad_key || other.bad_key,
            kind: Kind::Or(Box::new(self.kind), Box::new(other.kind)),
        }
    }

    /// Negates this predicate.
    #[must_use]
    pub fn negate(self) -> Self {
        Self {
            bad_key: self.bad_key,
            kind: Kind::Not(Box::new(self.kind)),
        }
    }

    /// Evaluates this predicate against an owned SAM [`Record`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the predicate names a key that is not 2 bytes
    /// long.
    pub fn matches_sam(&self, record: &Record) -> io::Result<bool> {
        if self.bad_key {
            return Err(invalid_key());
        }
        eval_kind_sam(&self.kind, record)
    }

    /// Evaluates this predicate directly over raw BAM binary auxiliary bytes without allocating.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the predicate names a key that is not 2 bytes
    /// long, and [`io::ErrorKind::InvalidData`] if the BAM auxiliary block is malformed.
    pub fn matches_raw_bam_aux(&self, raw_aux: &[u8]) -> io::Result<bool> {
        if self.bad_key {
            return Err(invalid_key());
        }
        eval_kind_bam(&self.kind, raw_aux)
    }
}

fn invalid_key() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        "TagPredicate built from a key that is not 2 bytes long",
    )
}

fn eval_kind_sam(kind: &Kind, record: &Record) -> io::Result<bool> {
    match kind {
        Kind::Leaf { tag, op } => {
            let tag = tag.ok_or_else(invalid_key)?;
            Ok(eval_buf(record.aux_get(tag), op))
        },
        Kind::And(a, b) => Ok(eval_kind_sam(a, record)? && eval_kind_sam(b, record)?),
        Kind::Or(a, b) => Ok(eval_kind_sam(a, record)? || eval_kind_sam(b, record)?),
        Kind::Not(inner) => Ok(!eval_kind_sam(inner, record)?),
    }
}

fn eval_kind_bam(kind: &Kind, raw_aux: &[u8]) -> io::Result<bool> {
    match kind {
        Kind::Leaf { tag, op } => {
            let tag = tag.ok_or_else(invalid_key)?;
            let found = AuxIter::find_tag(raw_aux, tag)?.map(|f| f.value);
            Ok(eval_val(found, op))
        },
        Kind::And(a, b) => {
            if !eval_kind_bam(a, raw_aux)? {
                return Ok(false);
            }
            eval_kind_bam(b, raw_aux)
        },
        Kind::Or(a, b) => {
            if eval_kind_bam(a, raw_aux)? {
                return Ok(true);
            }
            eval_kind_bam(b, raw_aux)
        },
        Kind::Not(inner) => Ok(!eval_kind_bam(inner, raw_aux)?),
    }
}

fn eval_buf(val: Option<&AuxValueBuf>, op: &Op) -> bool {
    match op {
        Op::Exists => val.is_some(),
        Op::Absent => val.is_none(),
        Op::NumGe(t) => val.and_then(AuxValueBuf::as_f64).is_some_and(|x| x >= *t),
        Op::NumGt(t) => val.and_then(AuxValueBuf::as_f64).is_some_and(|x| x > *t),
        Op::NumLe(t) => val.and_then(AuxValueBuf::as_f64).is_some_and(|x| x <= *t),
        Op::NumLt(t) => val.and_then(AuxValueBuf::as_f64).is_some_and(|x| x < *t),
        Op::IntEq(n) => val.and_then(AuxValueBuf::as_int) == Some(*n),
        Op::StrEq(s) => val.and_then(AuxValueBuf::as_str_bytes) == Some(s.as_slice()),
        Op::StrPrefix(p) => val
            .and_then(AuxValueBuf::as_str_bytes)
            .is_some_and(|s| s.starts_with(p)),
    }
}

fn eval_val(val: Option<AuxValue<'_>>, op: &Op) -> bool {
    match op {
        Op::Exists => val.is_some(),
        Op::Absent => val.is_none(),
        Op::NumGe(t) => val.and_then(|v| v.as_f64()).is_some_and(|x| x >= *t),
        Op::NumGt(t) => val.and_then(|v| v.as_f64()).is_some_and(|x| x > *t),
        Op::NumLe(t) => val.and_then(|v| v.as_f64()).is_some_and(|x| x <= *t),
        Op::NumLt(t) => val.and_then(|v| v.as_f64()).is_some_and(|x| x < *t),
        Op::IntEq(n) => val.and_then(|v| v.as_int()) == Some(*n),
        Op::StrEq(s) => val.and_then(|v| v.as_str_bytes()) == Some(s.as_slice()),
        Op::StrPrefix(p) => val
            .and_then(|v| v.as_str_bytes())
            .is_some_and(|s| s.starts_with(p)),
    }
}
