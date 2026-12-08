# Changelog

## 0.3.0 - 2026-12-08

### Added

  * `intervals`: `Interval`, `IntervalSet` (overlap, merge, `merge_within`, intersect, subtract,
    complement, closest) and `IntervalMap` (augmented interval tree), 0-based half-open.
  * `TryIntoRegion` for `Region` and region strings.
  * `serde` feature: `Region` as its region string, interval sets and maps as record lists;
    deserialization is validated.

## 0.2.0 - 2026-12-07

### Added

  * `seq` module: `reverse_complement` (and `_into`, `_in_place`; IUPAC, case kept),
    `count_bases`/`BaseCounts`, `encode_2bit_into`, `decode_2bit_into`, `encode_2bit_kmer`.
    SIMD on x86 and AArch64.

### Changed

  * `Region::parse_with` reports `Ambiguous` whenever both readings are reference names, and
    commas in positions are skipped anywhere, as htslib does.

## 0.1.1 - 2026-12-07

### Changed

  * Positions reject trailing and doubled commas (`1,`, `1,,000`).
  * `Region::parse_with` reports `Ambiguous` only when both readings are valid regions.

### Fixed

  * Names that start with `{` or contain `}` round-trip through `Display` and `FromStr`.

## 0.1.0 - 2026-12-02

Initial release.

### Added

  * `Region`: a reference sequence name and a 1-based inclusive interval, built with
    `Region::new` from any `u64` range or `Region::whole`, or parsed from `name`, `name:start`,
    `name:start-` and `name:start-end` (thousands separators allowed, `{name}` for names
    containing `:`).
  * `Region::parse_with` resolves region strings against the known reference names, so names
    containing `:` need no braces.
  * `Region::contains`, `Region::overlaps` and `Region::to_zero_based` (the 0-based half-open
    bounds used by binning indexes); `Display` writes a string that parses back.
  * `region::Error` converts into `io::Error` (`NotFound` for an unknown reference sequence,
    `InvalidInput` otherwise).
