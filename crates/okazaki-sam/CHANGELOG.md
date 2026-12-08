# Changelog

## 0.3.0 - 2026-12-08

### Added

  * Typed tags: `tag::<T>`, `set_tag`, `remove_tag`, `rename_tag`, `retain_tags`; `ZString` and
    `HexBytes`; PacBio, ONT and single-cell/UMI tag accessors (`CB`, `RX`, `QX`, `UB`, …).
  * `TagPredicate` filters; `serde` feature (`Tag` serializes as `"NM"`).

### Changed

  * Typed writes narrow integers like the SAM parser and reject non-printable `Z`, NaN and
    infinity; `Vec<u8>`/`&[u8]` values are `B:C` arrays.

## 0.2.0 - 2026-12-07

### Added

  * `base_mods`: `MM`/`ML` base modification decoding, with htslib's `MN`, code-count and
    tag-pairing rules.
  * `Header::read_dict` and `write_dict` for `.dict` files.
  * `Reader::par_for_each_chunk` (feature `rayon`, default) and async `r#async::Reader`
    (feature `async`).
  * `AuxTextIter`, `RecordRef::aux_get_raw`.

### Changed

  * Breaking: `Writer` buffers records. `into_inner`, `get_mut` and `get_ref` write them first
    and return `io::Result`; `Drop` writes them too.
  * New default feature `rayon`.

## 0.1.1 - 2026-12-07

### Changed

  * Stricter SAM parsing: empty or >254-byte QNAME, bad CIGAR, SEQ/QUAL length mismatch,
    duplicate or incomplete `@SQ`, duplicate aux tags, lowercase or odd-length `H` values,
    empty `B` arrays.

### Fixed

  * Range checks when encoding aux fields to BAM.

## 0.1.0 - 2026-12-02

Initial release.

### Added

  * SAM header with typed header records and reference dictionary.
  * FLAG, CIGAR and auxiliary field types, borrowed and owned, with BAM encoding.
  * SAM text reader and writer (`get_ref`, `get_mut`, `into_inner`, `finish`) with record
    validation; `Reader::records` iterates owned records.
  * Owned aux values: `AuxValueBuf::{as_int, as_f64, as_str_bytes, as_array, as_array_mut,
    as_ref}` and `AuxArrayBuf::{slice, to_i64_vec, as_ref}`; tag editing on owned records
    (`Record::{aux_get, aux_get_mut, aux_insert, aux_remove}`).
  * The header keeps its `@SQ` lines and reference dictionary in sync (`set_references`
    rewrites the `@SQ` lines, keeping their other fields), with `reference_id`,
    `reference_sequence_record`, `set_reference_sequence_field`, `push_record`,
    `retain_records`, `sort_order`/`set_sort_order` (`SortOrder`), `read_group`,
    `read_group_mut`, `add_read_group` and `add_comment`.
  * `Header::push_program` links one `@PG` record to each leaf of the existing chains, as
    htslib does, returns the records added (`AddedProgram`), and reports duplicate IDs,
    dangling `PP` links and cycles as errors without changing the header.
  * `FormatSam` trait and `Writer::write_alignment_record`, so the SAM writer writes BAM and
    CRAM records.
