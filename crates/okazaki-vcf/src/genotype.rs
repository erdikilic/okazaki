//! Typed genotypes: the `GT` field of a sample.

use std::str::FromStr;
use std::{fmt, io};

/// Genotype class for cohort analysis: `HomRef = 0`, `Het = 1`, `HomAlt = 2`, `Missing = 3`.
///
/// A genotype with any missing allele is `Missing`, and the class uses every allele, whatever
/// the ploidy: two or more distinct alleles make `Het`, all `0` make `HomRef`, and one
/// repeated non-zero allele makes `HomAlt`.
///
/// The codes are those of cyvcf2's `gt_types` with `gts012=True`, but the classes are not
/// always cyvcf2's: cyvcf2 by default (`gts012=False`) codes HOM_ALT as 3 and UNKNOWN as 2,
/// with `strict_gt=False` it classifies a partially missing call by its called allele, and it
/// reads only the first two alleles. Codes on the same genotypes (cyvcf2 1.x `as_gts`):
///
/// | GT | okazaki | cyvcf2 default | cyvcf2 `gts012` | cyvcf2 `gts012`, `strict_gt` |
/// |---|---|---|---|---|
/// | `0/0`, haploid `0` | 0 | 0 | 0 | 0 |
/// | `0/1`, `1/2` | 1 | 1 | 1 | 1 |
/// | `1/1`, `2/2`, haploid `1` | 2 | 3 | 2 | 2 |
/// | `./.`, `.` | 3 | 2 | 3 | 3 |
/// | `0/.` | 3 | 0 | 0 | 3 |
/// | `./1` | 3 | 1 | 1 | 3 |
/// | `0/0/1` | 1 | 0 | 0 | 0 |
///
/// Code ported from cyvcf2's default `v.gt_types == 3` (HOM_ALT) therefore compares with
/// [`GenotypeClass::HomAlt`], whose code is 2.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[repr(u8)]
pub enum GenotypeClass {
    /// Homozygous reference (all alleles are `0`, e.g. `0/0`, `0|0`, or haploid `0`).
    HomRef = 0,
    /// Heterozygous (contains at least two distinct called alleles, e.g. `0/1`, `1/2`).
    Het = 1,
    /// Homozygous alternate (all alleles are the same non-zero ALT allele, e.g. `1/1`, `2|2`, or
    /// haploid `1`).
    HomAlt = 2,
    /// No allele, or any allele missing (`./.`, `.`, `0/.`, `./1`).
    Missing = 3,
}

impl GenotypeClass {
    /// Returns the compact `u8` code (`0` = HomRef, `1` = Het, `2` = HomAlt, `3` = Missing).
    #[inline]
    #[must_use]
    pub const fn as_u8(self) -> u8 {
        self as u8
    }

    /// Decodes a `u8` code back into a [`GenotypeClass`] (any value `>= 3` maps to `Missing`).
    #[inline]
    #[must_use]
    pub const fn from_u8(code: u8) -> Self {
        match code {
            0 => Self::HomRef,
            1 => Self::Het,
            2 => Self::HomAlt,
            _ => Self::Missing,
        }
    }
}

/// Whether an allele is phased with the allele before it (`|`) or not (`/`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Phasing {
    /// `|`.
    Phased,
    /// `/`.
    Unphased,
}

/// One allele of a [`Genotype`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Allele {
    /// Allele index: `0` for REF, `n` for the `n`-th ALT; `None` for a missing call (`.`).
    pub index: Option<usize>,
    /// Phasing with the previous allele. For the first allele it is the explicit prefix of VCF
    /// 4.4 (`|0/1`), or else implied: unphased if any other allele is unphased, phased
    /// otherwise, which makes haploid calls phased.
    pub phasing: Phasing,
}

/// A parsed `GT` value, such as `0/1`, `1|0`, `./.`, `2` or `|0/1`.
///
/// ```
/// use okazaki_vcf::{Genotype, Phasing};
///
/// let gt: Genotype = "0|1".parse()?;
/// assert_eq!(gt.ploidy(), 2);
/// assert!(gt.is_phased());
/// assert_eq!(gt.alleles()[1].index, Some(1));
///
/// let gt: Genotype = "./1".parse()?;
/// assert_eq!(gt.alleles()[0].index, None);
/// assert_eq!(gt.alleles()[0].phasing, Phasing::Unphased);
/// assert_eq!(gt.to_string(), "./1");
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Genotype {
    alleles: Vec<Allele>,
}

fn invalid(text: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("invalid VCF genotype: {text}"),
    )
}

impl Genotype {
    /// Creates a genotype from its alleles.
    pub fn new(alleles: Vec<Allele>) -> Self {
        Self { alleles }
    }

    /// Parses a `GT` value.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if `text` is empty, an allele is neither `.`
    /// nor a decimal index, or two separators are adjacent.
    pub fn parse(text: &str) -> io::Result<Self> {
        let bytes = text.as_bytes();
        if bytes.len() == 3 && matches!(bytes[1], b'/' | b'|') {
            let parse_allele = |b: u8| match b {
                b'.' => Some(None),
                b'0'..=b'9' => Some(Some(usize::from(b - b'0'))),
                _ => None,
            };
            if let (Some(a0), Some(a1)) = (parse_allele(bytes[0]), parse_allele(bytes[2])) {
                let phasing = if bytes[1] == b'|' {
                    Phasing::Phased
                } else {
                    Phasing::Unphased
                };
                return Ok(Self {
                    alleles: vec![Allele { index: a0, phasing }, Allele { index: a1, phasing }],
                });
            }
        }
        let (explicit, body) = match bytes.first() {
            Some(b'|') => (Some(Phasing::Phased), &text[1..]),
            Some(b'/') => (Some(Phasing::Unphased), &text[1..]),
            _ => (None, text),
        };
        if body.is_empty() {
            return Err(invalid(text));
        }
        let implied = if body.contains('/') {
            Phasing::Unphased
        } else {
            Phasing::Phased
        };
        let mut alleles = Vec::with_capacity(2);
        let mut phasing = explicit.unwrap_or(implied);
        let mut rest = body;
        loop {
            let end = rest.find(['|', '/']).unwrap_or(rest.len());
            let index = match &rest[..end] {
                "." => None,
                s if !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()) => {
                    Some(s.parse().map_err(|_| invalid(text))?)
                },
                _ => return Err(invalid(text)),
            };
            alleles.push(Allele { index, phasing });
            let Some(sep) = rest[end..].chars().next() else {
                break;
            };
            phasing = if sep == '|' {
                Phasing::Phased
            } else {
                Phasing::Unphased
            };
            rest = &rest[end + 1..];
        }
        Ok(Self { alleles })
    }

    /// Returns the alleles in order.
    pub fn alleles(&self) -> &[Allele] {
        &self.alleles
    }

    /// Returns the number of alleles.
    pub fn ploidy(&self) -> usize {
        self.alleles.len()
    }

    /// Returns `true` if every allele is phased, including a phased first allele.
    pub fn is_phased(&self) -> bool {
        self.alleles.iter().all(|a| a.phasing == Phasing::Phased)
    }

    /// Classifies this genotype as [`GenotypeClass::HomRef`], [`GenotypeClass::Het`],
    /// [`GenotypeClass::HomAlt`], or [`GenotypeClass::Missing`].
    #[inline]
    #[must_use]
    pub fn classify(&self) -> GenotypeClass {
        if self.alleles.is_empty() {
            return GenotypeClass::Missing;
        }
        let mut first: Option<usize> = None;
        let mut het = false;
        for a in &self.alleles {
            let Some(idx) = a.index else {
                return GenotypeClass::Missing;
            };
            match first {
                None => first = Some(idx),
                Some(f) if f != idx => het = true,
                Some(_) => {},
            }
        }
        if het {
            GenotypeClass::Het
        } else if first == Some(0) {
            GenotypeClass::HomRef
        } else {
            GenotypeClass::HomAlt
        }
    }

    /// Returns the number of alternate (non-zero) alleles, or `None` if any allele is missing.
    #[inline]
    #[must_use]
    pub fn alt_allele_count(&self) -> Option<u8> {
        if self.alleles.is_empty() {
            return None;
        }
        let mut alts = 0u8;
        for a in &self.alleles {
            let idx = a.index?;
            if idx > 0 {
                alts = alts.saturating_add(1);
            }
        }
        Some(alts)
    }

    /// Returns `true` if the genotype has no allele or any allele is missing (`.`), as for
    /// `./.`, `0/.` and `./1`; the genotypes that [`classify`](Self::classify) as
    /// [`GenotypeClass::Missing`].
    #[inline]
    #[must_use]
    pub fn is_any_missing(&self) -> bool {
        self.alleles.is_empty() || self.alleles.iter().any(|a| a.index.is_none())
    }

    /// Returns `true` if the genotype has no allele or every allele is missing (`.`), as for
    /// `./.` and `.` but not `0/.`.
    #[inline]
    #[must_use]
    pub fn is_all_missing(&self) -> bool {
        self.alleles.iter().all(|a| a.index.is_none())
    }

    /// Returns `true` if this genotype is classified as [`GenotypeClass::HomRef`].
    #[inline]
    #[must_use]
    pub fn is_hom_ref(&self) -> bool {
        self.classify() == GenotypeClass::HomRef
    }

    /// Returns `true` if this genotype is classified as [`GenotypeClass::Het`].
    #[inline]
    #[must_use]
    pub fn is_het(&self) -> bool {
        self.classify() == GenotypeClass::Het
    }

    /// Returns `true` if this genotype is classified as [`GenotypeClass::HomAlt`].
    #[inline]
    #[must_use]
    pub fn is_hom_alt(&self) -> bool {
        self.classify() == GenotypeClass::HomAlt
    }
}

impl FromStr for Genotype {
    type Err = io::Error;

    fn from_str(s: &str) -> io::Result<Self> {
        Self::parse(s)
    }
}

/// Writes the `GT` text. The first allele's phasing is written as a prefix only when it
/// differs from the phasing the other alleles imply, so `/0/1` is written `0/1` and a haploid
/// `|.` is written `.`.
impl fmt::Display for Genotype {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let sep = |p: Phasing| if p == Phasing::Phased { '|' } else { '/' };
        for (i, allele) in self.alleles.iter().enumerate() {
            if i == 0 {
                let implied = if self.alleles[1..]
                    .iter()
                    .any(|a| a.phasing == Phasing::Unphased)
                {
                    Phasing::Unphased
                } else {
                    Phasing::Phased
                };
                if allele.phasing != implied {
                    write!(f, "{}", sep(allele.phasing))?;
                }
            } else {
                write!(f, "{}", sep(allele.phasing))?;
            }
            match allele.index {
                Some(n) => write!(f, "{n}")?,
                None => f.write_str(".")?,
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn alleles(text: &str) -> Vec<(Option<usize>, Phasing)> {
        Genotype::parse(text)
            .unwrap()
            .alleles()
            .iter()
            .map(|a| (a.index, a.phasing))
            .collect()
    }

    #[test]
    fn parses_like_noodles() {
        use Phasing::{Phased as P, Unphased as U};
        assert_eq!(alleles("0/1"), [(Some(0), U), (Some(1), U)]);
        assert_eq!(alleles("0|1"), [(Some(0), P), (Some(1), P)]);
        assert_eq!(alleles("./."), [(None, U), (None, U)]);
        assert_eq!(alleles("."), [(None, P)]);
        assert_eq!(alleles("2"), [(Some(2), P)]);
        assert_eq!(alleles("0|1/2"), [(Some(0), U), (Some(1), P), (Some(2), U)]);
        assert_eq!(alleles("|0/1"), [(Some(0), P), (Some(1), U)]);
        assert_eq!(alleles("/0|1"), [(Some(0), U), (Some(1), P)]);
        assert_eq!(alleles("10|12"), [(Some(10), P), (Some(12), P)]);
    }

    #[test]
    fn rejects_malformed_text() {
        for text in ["", "|", "0/", "0//1", "a/1", "0|-1", "0 /1"] {
            let err = Genotype::parse(text).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{text}");
        }
    }

    #[test]
    fn display_round_trips() {
        for text in [
            "0/1", "0|1", "./.", ".", "2", "0|1/2", "|0/1", "/0|1", "1/.", "/1",
        ] {
            assert_eq!(Genotype::parse(text).unwrap().to_string(), text);
        }
        // An explicit prefix that matches the implied phasing is not repeated.
        assert_eq!(Genotype::parse("/0/1").unwrap().to_string(), "0/1");
        assert_eq!(
            Genotype::parse("|.").unwrap(),
            Genotype::parse(".").unwrap()
        );
        assert_eq!(Genotype::parse("|.").unwrap().to_string(), ".");
    }
}
