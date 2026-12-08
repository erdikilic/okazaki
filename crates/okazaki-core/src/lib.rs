#![cfg_attr(docsrs, feature(doc_cfg))]
//! Types shared by the `okazaki` crates.
//!
//! - [`Region`]: a reference sequence name and a 1-based inclusive interval, the argument of every
//!   region query (`okazaki-bam`, `okazaki-cram`, `okazaki-vcf`, `okazaki-fasta`). It parses the
//!   `samtools` region syntax (`chr1`, `chr1:1,000`, `chr1:1,000-2,000`, `{HLA-A*01:01}:1-100`) and
//!   converts to the 0-based half-open interval used by indexes ([`Region::to_zero_based`]).
//! - [`intervals`]: sorted genomic interval sets ([`IntervalSet`]) and interval-tree maps
//!   ([`IntervalMap`]) in 0-based half-open BED coordinates.
//! - [`seq`]: SIMD-accelerated DNA sequence utilities (full IUPAC reverse complement,
//!   case-insensitive base counting, and 2-bit DNA/k-mer packing).
//!
//! [`region::Error`] converts into [`std::io::Error`] (kind
//! [`NotFound`](std::io::ErrorKind::NotFound) for an unknown reference sequence,
//! [`InvalidInput`](std::io::ErrorKind::InvalidInput) otherwise), so `?` works on region
//! parsing inside functions returning `io::Result`.
//!
//! # Examples
//!
//! ```
//! use okazaki_core::Region;
//!
//! let region: Region = "chr1:1,000-2,000".parse()?;
//! assert_eq!(region.name(), "chr1");
//! assert_eq!(region.start(), 1_000);
//! assert_eq!(region.end(), Some(2_000));
//! assert_eq!(region.to_zero_based(), (999, 2_000));
//!
//! let whole = Region::new("chrM", ..)?;
//! assert_eq!(whole.to_string(), "chrM");
//!
//! // Names containing `:` are resolved against the reference names.
//! let names = ["chr1", "HLA-A*01:01"];
//! let region = Region::parse_with("HLA-A*01:01:5-10", |name| names.contains(&name))?;
//! assert_eq!((region.name(), region.start()), ("HLA-A*01:01", 5));
//! # Ok::<(), okazaki_core::region::Error>(())
//! ```
//!
//! # Feature flags
//!
//! - `serde`: implements `serde::Serialize` and `serde::Deserialize` for [`Region`] (as its region
//!   string, `"chr1:100-200"`), [`Interval`] (`{"start", "end"}`), [`IntervalSet`] (lists of
//!   `{"contig", "start", "end"}` records), [`IntervalMap`] (lists of `{"contig", "start", "end",
//!   "value"}` records), and [`seq::BaseCounts`]. Deserializing validates every invariant and
//!   rebuilds the sets and maps.

pub mod intervals;
pub mod region;
pub mod seq;

pub use intervals::{Interval, IntervalMap, IntervalSet};
pub use region::{Region, TryIntoRegion};
