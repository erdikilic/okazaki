//! Genomic regions: a reference sequence name and a 1-based inclusive interval.
//!
//! Region strings follow `samtools`:
//!
//! - `name`: the whole sequence;
//! - `name:start` or `name:start-`: from `start` to the end of the sequence;
//! - `name:start-end`: bases `start` to `end`, both included.
//!
//! Positions are 1-based; commas in them are skipped, as in htslib (`chr1:1,000-2,000`). A name
//! that itself contains `:` (as in `HLA-A*01:01`) is written in braces (`{HLA-A*01:01}:1-100`),
//! or resolved against the known reference names with [`Region::parse_with`].

use std::ops::{Bound, RangeBounds};
use std::str::FromStr;
use std::{fmt, io};

/// A reference sequence name and a 1-based inclusive interval on it.
///
/// The start is at least 1 and the end, when bounded, is at least the start. An unbounded end
/// extends the region to the end of the reference sequence.
///
/// With the `serde` feature, a region serializes as its `samtools` string (`"chr1:100-200"`,
/// see [`Display`](fmt::Display)) and deserializes through [`FromStr`], so invalid regions are
/// rejected.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Region {
    name: String,
    start: u64,
    end: Option<u64>,
}

/// An error building or parsing a [`Region`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// The region string is empty, or its name is.
    Empty,
    /// The interval after the name is not `start`, `start-` or `start-end`, a position is not a
    /// number, or a brace-quoted name is not closed.
    InvalidInterval(String),
    /// The start position is 0; positions are 1-based.
    ZeroStart,
    /// The end position is before the start position.
    EndBeforeStart {
        /// 1-based start.
        start: u64,
        /// 1-based end.
        end: u64,
    },
    /// Both the string and the text before its last `:` are reference sequence names (see
    /// [`Region::parse_with`]).
    Ambiguous(String),
    /// The name is not one of the known reference sequences (see [`Region::parse_with`]).
    UnknownReference(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => f.write_str("empty region"),
            Self::InvalidInterval(s) => write!(f, "invalid region interval: {s}"),
            Self::ZeroStart => f.write_str("region positions are 1-based; the start is 0"),
            Self::EndBeforeStart { start, end } => {
                write!(f, "region end {end} is before its start {start}")
            },
            Self::Ambiguous(s) => write!(
                f,
                "ambiguous region {s}: both it and the text before its last `:` are reference \
                 sequence names; write the name in braces"
            ),
            Self::UnknownReference(s) => write!(f, "unknown reference sequence: {s}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<Error> for io::Error {
    /// Converts to [`io::ErrorKind::NotFound`] for an unknown reference sequence and to
    /// [`io::ErrorKind::InvalidInput`] otherwise.
    fn from(e: Error) -> Self {
        let kind = match e {
            Error::UnknownReference(_) => io::ErrorKind::NotFound,
            _ => io::ErrorKind::InvalidInput,
        };
        Self::new(kind, e)
    }
}

impl Region {
    /// Creates a region on `name` covering the 1-based positions in `interval`.
    ///
    /// Any range of `u64` is accepted: `..` is the whole sequence, `100..` starts at position
    /// 100, `100..=200` and `100..201` both cover positions 100 to 200.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Empty`] for an empty name, [`Error::ZeroStart`] if the interval starts
    /// at 0 or has the exclusive end 0, and [`Error::EndBeforeStart`] if it contains no other
    /// position.
    ///
    /// # Examples
    ///
    /// ```
    /// use okazaki_core::Region;
    ///
    /// let region = Region::new("chr1", 100..=200)?;
    /// assert_eq!((region.start(), region.end()), (100, Some(200)));
    /// assert!(Region::new("chr1", 0..=5).is_err());
    /// # Ok::<(), okazaki_core::region::Error>(())
    /// ```
    pub fn new(name: impl Into<String>, interval: impl RangeBounds<u64>) -> Result<Self, Error> {
        let name = name.into();
        if name.is_empty() {
            return Err(Error::Empty);
        }
        let start = match interval.start_bound() {
            Bound::Unbounded => 1,
            Bound::Included(&s) => s,
            Bound::Excluded(&s) => s
                .checked_add(1)
                .ok_or(Error::EndBeforeStart { start: s, end: s })?,
        };
        if start == 0 {
            return Err(Error::ZeroStart);
        }
        let end = match interval.end_bound() {
            Bound::Unbounded => None,
            Bound::Included(&e) => Some(e),
            Bound::Excluded(&e) => Some(e.checked_sub(1).ok_or(Error::ZeroStart)?),
        };
        if let Some(end) = end
            && end < start
        {
            return Err(Error::EndBeforeStart { start, end });
        }
        Ok(Self { name, start, end })
    }

    /// Creates a region covering the whole sequence `name`.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Empty`] for an empty name.
    pub fn whole(name: impl Into<String>) -> Result<Self, Error> {
        Self::new(name, ..)
    }

    /// Parses a region string, resolving the name against the reference sequences for which
    /// `is_reference` returns `true`, as htslib's `hts_parse_region` does.
    ///
    /// A string that is a whole reference name selects that sequence, so names containing `:`
    /// need no braces. Otherwise the text before the last `:` must be a reference name and the
    /// text after it an interval. Brace-quoted names (`{name}:1-100`) are accepted as well.
    ///
    /// The interval uses the syntax of [`FromStr`]; htslib's number suffixes and exponents
    /// (`10k`, `1e3`) and the `name:-end` form are not accepted.
    ///
    /// # Errors
    ///
    /// Returns [`Error::UnknownReference`] if no reference name matches,
    /// [`Error::Ambiguous`] if both the string and the text before its last `:` are reference
    /// names, whatever follows the `:`, and the errors of [`FromStr`] for a malformed interval.
    ///
    /// # Examples
    ///
    /// ```
    /// use okazaki_core::Region;
    ///
    /// let names = ["chr1", "HLA-A*01:01"];
    /// let known = |name: &str| names.contains(&name);
    ///
    /// let region = Region::parse_with("HLA-A*01:01", known)?;
    /// assert_eq!((region.name(), region.end()), ("HLA-A*01:01", None));
    ///
    /// let region = Region::parse_with("HLA-A*01:01:5-10", known)?;
    /// assert_eq!((region.start(), region.end()), (5, Some(10)));
    ///
    /// assert!(Region::parse_with("chr2:1-10", known).is_err());
    /// # Ok::<(), okazaki_core::region::Error>(())
    /// ```
    pub fn parse_with(s: &str, is_reference: impl Fn(&str) -> bool) -> Result<Self, Error> {
        if s.is_empty() {
            return Err(Error::Empty);
        }
        if s.starts_with('{') {
            let region: Self = s.parse()?;
            return if is_reference(&region.name) {
                Ok(region)
            } else {
                Err(Error::UnknownReference(region.name))
            };
        }
        let split = s
            .rsplit_once(':')
            .filter(|(name, _)| !name.is_empty() && is_reference(name));
        match (is_reference(s), split) {
            (true, Some(_)) => Err(Error::Ambiguous(s.to_owned())),
            (true, None) => Self::whole(s),
            (false, Some((name, interval))) => {
                let (start, end) = parse_interval(interval)?;
                Self::from_parts(name, start, end)
            },
            (false, None) => Err(Error::UnknownReference(s.to_owned())),
        }
    }

    fn from_parts(name: &str, start: u64, end: Option<u64>) -> Result<Self, Error> {
        match end {
            Some(end) => Self::new(name, start..=end),
            None => Self::new(name, start..),
        }
    }

    /// Returns the reference sequence name.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Returns the first position (1-based, at least 1).
    pub fn start(&self) -> u64 {
        self.start
    }

    /// Returns the last position (1-based, inclusive), or `None` if the region extends to the
    /// end of the sequence.
    pub fn end(&self) -> Option<u64> {
        self.end
    }

    /// Returns `true` if the 1-based position `position` lies in the region.
    pub fn contains(&self, position: u64) -> bool {
        position >= self.start && self.end.is_none_or(|end| position <= end)
    }

    /// Returns `true` if the region overlaps the 1-based inclusive interval `start..=end`.
    pub fn overlaps(&self, start: u64, end: u64) -> bool {
        start <= end && end >= self.start && self.end.is_none_or(|e| start <= e)
    }

    /// Returns the region as 0-based half-open bounds `[start, end)`, the coordinates of
    /// binning indexes; an unbounded end is `u64::MAX`.
    pub fn to_zero_based(&self) -> (u64, u64) {
        (self.start - 1, self.end.unwrap_or(u64::MAX))
    }
}

/// Parses a position of decimal digits, skipping commas as htslib's `hts_parse_decimal` does
/// (`1,000`, `1,`, `1,,000`). At least one digit is required.
fn parse_position(s: &str) -> Option<u64> {
    let mut n = 0u64;
    let mut digits = false;
    for b in s.bytes() {
        if b.is_ascii_digit() {
            n = n.checked_mul(10)?.checked_add(u64::from(b - b'0'))?;
            digits = true;
        } else if b != b',' {
            return None;
        }
    }
    digits.then_some(n)
}

/// Parses `start`, `start-` or `start-end`; an empty string is the whole sequence.
fn parse_interval(s: &str) -> Result<(u64, Option<u64>), Error> {
    if s.is_empty() {
        return Ok((1, None));
    }
    let invalid = || Error::InvalidInterval(s.to_owned());
    let (start, end) = match s.split_once('-') {
        None => (s, None),
        Some((start, "")) => (start, None),
        Some((start, end)) => (start, Some(end)),
    };
    let start = parse_position(start).ok_or_else(invalid)?;
    let end = end
        .map(|e| parse_position(e).ok_or_else(invalid))
        .transpose()?;
    Ok((start, end))
}

impl FromStr for Region {
    type Err = Error;

    /// Parses `name`, `name:start`, `name:start-` or `name:start-end`, splitting at the last
    /// `:`; a name in braces (`{name}` or `{name}:start-end`) may contain `:`.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        if s.is_empty() {
            return Err(Error::Empty);
        }
        if let Some(rest) = s.strip_prefix('{') {
            // Split at the last `}`: an interval never contains one, so names that do
            // (`{{chr1}}`) still parse back.
            let (name, after) = rest
                .rsplit_once('}')
                .ok_or_else(|| Error::InvalidInterval(s.to_owned()))?;
            let (start, end) = match after {
                "" => (1, None),
                _ => {
                    let interval = after
                        .strip_prefix(':')
                        .ok_or_else(|| Error::InvalidInterval(s.to_owned()))?;
                    parse_interval(interval)?
                },
            };
            return Self::from_parts(name, start, end);
        }
        match s.rsplit_once(':') {
            Some((name, interval)) => {
                let (start, end) = parse_interval(interval)?;
                Self::from_parts(name, start, end)
            },
            None => Self::whole(s),
        }
    }
}

impl fmt::Display for Region {
    /// Formats the region so that it parses back: `name`, `name:start` or `name:start-end`,
    /// with the name in braces when it contains `:` or starts with `{`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.name.contains(':') || self.name.starts_with('{') {
            write!(f, "{{{}}}", self.name)?;
        } else {
            f.write_str(&self.name)?;
        }
        match self.end {
            Some(end) => write!(f, ":{}-{end}", self.start),
            None if self.start == 1 => Ok(()),
            None => write!(f, ":{}", self.start),
        }
    }
}

mod sealed {
    pub trait Sealed {}
}

/// Types accepted as a region by the region queries of the `okazaki` readers: [`Region`],
/// `&Region`, and region strings (`&str`, `String`, `&String`) such as `"chr1:100-200"`, parsed
/// with [`Region::from_str`](FromStr::from_str).
///
/// The alignment readers take `"*"` as the unplaced unmapped records, as htslib does; elsewhere
/// it is parsed as a reference sequence named `*`.
///
/// The trait is sealed: it is implemented for these types only.
///
/// ```
/// use okazaki_core::{Region, TryIntoRegion};
///
/// let a = "chr1:100-200".try_into_region()?;
/// let b = Region::new("chr1", 100..=200)?.try_into_region()?;
/// assert_eq!(a, b);
/// assert!("chr1:200-100".try_into_region().is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub trait TryIntoRegion: sealed::Sealed {
    /// Converts `self` into a [`Region`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a string cannot be parsed as a [`Region`].
    fn try_into_region(self) -> io::Result<Region>;

    /// Returns `true` for `"*"`, the unplaced unmapped records.
    #[doc(hidden)]
    fn is_unplaced(&self) -> bool {
        false
    }
}

impl sealed::Sealed for Region {}

impl TryIntoRegion for Region {
    #[inline]
    fn try_into_region(self) -> io::Result<Region> {
        Ok(self)
    }
}

impl sealed::Sealed for &Region {}

impl TryIntoRegion for &Region {
    #[inline]
    fn try_into_region(self) -> io::Result<Region> {
        Ok(self.clone())
    }
}

impl sealed::Sealed for &str {}

impl TryIntoRegion for &str {
    fn try_into_region(self) -> io::Result<Region> {
        self.parse().map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid region {self:?}: {e}"),
            )
        })
    }

    fn is_unplaced(&self) -> bool {
        *self == "*"
    }
}

impl sealed::Sealed for String {}

impl TryIntoRegion for String {
    #[inline]
    fn try_into_region(self) -> io::Result<Region> {
        self.as_str().try_into_region()
    }

    fn is_unplaced(&self) -> bool {
        self == "*"
    }
}

impl sealed::Sealed for &String {}

impl TryIntoRegion for &String {
    #[inline]
    fn try_into_region(self) -> io::Result<Region> {
        self.as_str().try_into_region()
    }

    fn is_unplaced(&self) -> bool {
        *self == "*"
    }
}

#[cfg(feature = "serde")]
impl serde::Serialize for Region {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.collect_str(self)
    }
}

#[cfg(feature = "serde")]
impl<'de> serde::Deserialize<'de> for Region {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let s = std::borrow::Cow::<'de, str>::deserialize(deserializer)?;
        s.parse().map_err(serde::de::Error::custom)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn try_into_region_accepts_regions_and_strings() {
        let r: Region = "chr1:10-20".parse().unwrap();
        assert_eq!((&r).try_into_region().unwrap(), r);
        assert_eq!(r.clone().try_into_region().unwrap(), r);
        assert_eq!("chr1:10-20".try_into_region().unwrap(), r);
        assert_eq!(String::from("chr1:10-20").try_into_region().unwrap(), r);
        assert_eq!((&String::from("chr1:10-20")).try_into_region().unwrap(), r);
        let e = "chr1:20-10".try_into_region().unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::InvalidInput);
        assert!("*".is_unplaced() && String::from("*").is_unplaced());
        assert!(!"chr1".is_unplaced() && !r.is_unplaced());
        assert_eq!("*".try_into_region().unwrap().name(), "*");
    }

    fn region(name: &str, start: u64, end: Option<u64>) -> Region {
        Region {
            name: name.to_owned(),
            start,
            end,
        }
    }

    #[test]
    fn parses_samtools_syntax() {
        assert_eq!("chr1".parse(), Ok(region("chr1", 1, None)));
        assert_eq!("chr1:".parse(), Ok(region("chr1", 1, None)));
        assert_eq!("chr1:5".parse(), Ok(region("chr1", 5, None)));
        assert_eq!("chr1:5-".parse(), Ok(region("chr1", 5, None)));
        assert_eq!("chr1:5-8".parse(), Ok(region("chr1", 5, Some(8))));
        assert_eq!(
            "chr1:1,000-2,000".parse(),
            Ok(region("chr1", 1000, Some(2000)))
        );
        assert_eq!("a:b:3-4".parse(), Ok(region("a:b", 3, Some(4))));
        assert_eq!("{a:b}".parse(), Ok(region("a:b", 1, None)));
        assert_eq!("{a:b}:7".parse(), Ok(region("a:b", 7, None)));
    }

    #[test]
    fn rejects_malformed_strings() {
        assert_eq!("".parse::<Region>(), Err(Error::Empty));
        assert_eq!(":1-2".parse::<Region>(), Err(Error::Empty));
        assert_eq!("chr1:0-5".parse::<Region>(), Err(Error::ZeroStart));
        assert_eq!(
            "chr1:9-5".parse::<Region>(),
            Err(Error::EndBeforeStart { start: 9, end: 5 })
        );
        for bad in [
            "chr1:x",
            "chr1:-",
            "chr1:-5",
            "chr1:1-2-3",
            "chr1:,",
            "chr1:,-5",
            "chr1:1-,",
            "{a:b",
            "{a}x",
            "chr1:+5",
        ] {
            assert!(
                matches!(bad.parse::<Region>(), Err(Error::InvalidInterval(_))),
                "{bad}"
            );
        }
        assert!("chr1:99999999999999999999".parse::<Region>().is_err());
    }

    #[test]
    fn skips_commas_in_positions() {
        // samtools 1.24 `view` accepts each of these and selects the same records as the
        // comma-free form.
        for (s, start, end) in [
            ("chr1:1,", 1, None),
            ("chr1:1,,000", 1000, None),
            ("chr1:,5", 5, None),
            ("chr1:5,0", 50, None),
            ("chr1:1-2,", 1, Some(2)),
            ("chr1:1-2,,", 1, Some(2)),
            ("chr1:1-,60", 1, Some(60)),
            ("chr1:1,,0-1,00,", 10, Some(100)),
        ] {
            assert_eq!(s.parse(), Ok(region("chr1", start, end)), "{s}");
            assert_eq!(
                Region::parse_with(s, |n| n == "chr1"),
                Ok(region("chr1", start, end)),
                "{s}"
            );
        }
    }

    #[test]
    fn resolves_names_against_references() {
        let names = ["chr1", "chr1:2", "HLA:01"];
        let known = |n: &str| names.contains(&n);
        assert_eq!(
            Region::parse_with("chr1:5-6", known),
            Ok(region("chr1", 5, Some(6)))
        );
        assert_eq!(
            Region::parse_with("HLA:01", known),
            Ok(region("HLA:01", 1, None))
        );
        assert_eq!(
            Region::parse_with("HLA:01:3", known),
            Ok(region("HLA:01", 3, None))
        );
        assert_eq!(
            Region::parse_with("chr1:2", known),
            Err(Error::Ambiguous("chr1:2".to_owned()))
        );
        assert_eq!(
            Region::parse_with("{chr1:2}", known),
            Ok(region("chr1:2", 1, None))
        );
        assert_eq!(
            Region::parse_with("{chr1}:2", known),
            Ok(region("chr1", 2, None))
        );
        assert!(matches!(
            Region::parse_with("chr2:1-5", known),
            Err(Error::UnknownReference(_))
        ));
        assert!(matches!(
            Region::parse_with("chr1:x", known),
            Err(Error::InvalidInterval(_))
        ));

        // samtools 1.24 with `chr1` and `chr1:0` in the header:
        // `[E::hts_parse_region] Range is ambiguous. Use {chr1:0} or {chr1}:0 instead`.
        let invalid_interval_names = ["chr1", "chr1:0", "chr1:10-5", "chr1:x"];
        let known_invalid = |n: &str| invalid_interval_names.contains(&n);
        for s in ["chr1:0", "chr1:10-5", "chr1:x"] {
            assert_eq!(
                Region::parse_with(s, known_invalid),
                Err(Error::Ambiguous(s.to_owned()))
            );
        }
        assert_eq!(
            Region::parse_with("{chr1:0}", known_invalid),
            Ok(region("chr1:0", 1, None))
        );
        assert_eq!(
            Region::parse_with("chr1:0", |n| n == "chr1"),
            Err(Error::ZeroStart)
        );
        assert_eq!(
            Region::parse_with("chr1:10-5", |n| n == "chr1"),
            Err(Error::EndBeforeStart { start: 10, end: 5 })
        );
    }

    #[test]
    fn ranges_and_overlap() {
        assert_eq!(Region::new("c", 5..10), Ok(region("c", 5, Some(9))));
        assert_eq!(
            Region::new("c", (Bound::Excluded(4), Bound::Unbounded)),
            Ok(region("c", 5, None))
        );
        assert_eq!(Region::new("c", ..0), Err(Error::ZeroStart));
        assert_eq!(Region::new("", ..), Err(Error::Empty));
        let r = region("c", 10, Some(20));
        assert!(r.contains(10) && r.contains(20) && !r.contains(21) && !r.contains(9));
        assert!(r.overlaps(1, 10) && r.overlaps(20, 30) && !r.overlaps(21, 30));
        assert!(!r.overlaps(5, 4));
        assert_eq!(r.to_zero_based(), (9, 20));
        assert_eq!(region("c", 1, None).to_zero_based(), (0, u64::MAX));
    }

    #[test]
    fn display_round_trips() {
        for s in [
            "chr1",
            "chr1:5",
            "chr1:5-8",
            "{a:b}",
            "{a:b}:3-4",
            "{{chr1}",
            "{{chr1}:5-8",
        ] {
            let r: Region = s.parse().unwrap();
            assert_eq!(r.to_string(), s);
            assert_eq!(r.to_string().parse::<Region>().unwrap(), r);
        }
        for name in ["{chr1}", "a}:b", "{x}:1-2}"] {
            for region in [
                Region::whole(name).unwrap(),
                Region::new(name, 3..=9).unwrap(),
            ] {
                assert_eq!(
                    region.to_string().parse::<Region>().unwrap(),
                    region,
                    "{name}"
                );
            }
        }
        assert_eq!(Region::whole("{chr1}").unwrap().to_string(), "{{chr1}}");
    }

    #[test]
    fn converts_to_io_error() {
        let e: io::Error = Error::UnknownReference("x".to_owned()).into();
        assert_eq!(e.kind(), io::ErrorKind::NotFound);
        let e: io::Error = Error::ZeroStart.into();
        assert_eq!(e.kind(), io::ErrorKind::InvalidInput);
    }

    #[cfg(feature = "serde")]
    #[test]
    fn serde_uses_the_region_string_and_validates() {
        for s in ["chr1", "chr1:5", "chr1:5-8", "{a:b}:3-4"] {
            let r: Region = s.parse().unwrap();
            let json = serde_json::to_string(&r).unwrap();
            assert_eq!(json, format!("\"{s}\""));
            assert_eq!(serde_json::from_str::<Region>(&json).unwrap(), r);
        }
        for bad in [r#""""#, r#"":1-2""#, r#""chr1:0-5""#, r#""chr1:9-5""#] {
            assert!(serde_json::from_str::<Region>(bad).is_err(), "{bad}");
        }
        // A struct with name, start and end fields is not a valid wire form.
        assert!(serde_json::from_str::<Region>(r#"{"name":"","start":0,"end":null}"#).is_err());
    }
}
