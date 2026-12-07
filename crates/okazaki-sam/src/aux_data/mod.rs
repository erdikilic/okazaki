//! SAM/BAM auxiliary fields.
//!
//! The module provides borrowed views that decode BAM binary aux data in place ([`AuxValue`],
//! [`AuxArray`], [`AuxIter`]), owned values for building and editing records ([`AuxValueBuf`],
//! [`AuxArrayBuf`]), BAM binary encoding ([`AuxValueBuf::encode_bam`]), and SAM text parsing and
//! formatting of `TAG:TYPE:VALUE` fields.

mod buf;
mod iter;
mod tag;
mod text_format;
mod text_parse;
mod value;

pub use buf::{AuxArrayBuf, AuxValueBuf};
pub use iter::{AuxField, AuxIter, scan_field_bounds};
pub use tag::{ArraySubtype, Tag};
pub(crate) use text_format::DIGIT_PAIRS;
pub use text_format::{format_aux_buf_text, format_aux_text};
pub use text_parse::{parse_aux_text_field, parse_aux_text_fields, parse_aux_text_fields_into};
pub use value::{AuxArray, AuxValue};
