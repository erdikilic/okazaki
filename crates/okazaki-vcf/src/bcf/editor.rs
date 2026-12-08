//! Direct binary editing of BCF 2.2 records (`FILTER`, `QUAL`, `INFO`, and binary sample
//! subsetting) without VCF text round-tripping.

use std::borrow::Cow;
use std::io;

use super::writer::{
    TypedElement, put_descriptor, put_element, put_typed_int, put_typed_ints, put_typed_str,
};
use super::{BcfDicts, Cursor, FLOAT_MISSING, RecordRef, TYPE_FLOAT, TYPE_MISSING, type_size};
use crate::cohort::{ac_an_values, add_allele_copies};
use crate::header::Type;
use crate::indexing::{self, is_reference_block, svlen_on_ref};

/// Smallest integer BCF can store; the eight values below it are reserved markers.
const MIN_BCF_INT: i32 = i32::MIN + 8;

/// An owned, encoded binary BCF 2.2 record (`shared` + `indiv` byte buffers) produced by
/// [`RecordEditor::build`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OwnedBcfRecord {
    shared: Vec<u8>,
    indiv: Vec<u8>,
}

impl OwnedBcfRecord {
    /// Returns the raw binary shared-site bytes.
    #[inline]
    #[must_use]
    pub fn shared(&self) -> &[u8] {
        &self.shared
    }

    /// Returns the raw binary per-sample (individual) bytes.
    #[inline]
    #[must_use]
    pub fn indiv(&self) -> &[u8] {
        &self.indiv
    }

    /// Borrows this record as a validated [`RecordRef`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the binary payload is malformed.
    pub fn record_ref(&self) -> io::Result<RecordRef<'_>> {
        RecordRef::parse(&self.shared, &self.indiv)
    }
}

#[derive(Debug, Clone)]
enum InfoEdit {
    Remove,
    Flag,
    Ints(Vec<Option<i32>>),
    Floats(Vec<Option<f32>>),
    Str(Vec<u8>),
}

impl InfoEdit {
    /// The header types this edit can be written as.
    fn accepts(&self, ty: Type) -> bool {
        match self {
            Self::Remove => true,
            Self::Flag => ty == Type::Flag,
            Self::Ints(_) => ty == Type::Integer,
            Self::Floats(_) => ty == Type::Float,
            Self::Str(_) => matches!(ty, Type::String | Type::Character),
        }
    }

    const fn kind(&self) -> &'static str {
        match self {
            Self::Remove => "removal",
            Self::Flag => "Flag",
            Self::Ints(_) => "Integer",
            Self::Floats(_) => "Float",
            Self::Str(_) => "String",
        }
    }
}

/// Binary BCF 2.2 record editor over a borrowed [`RecordRef`].
///
/// Mutates `QUAL`, `FILTER`, `INFO`, and sample subsets directly on the binary BCF representation
/// while copying untouched alleles, INFO entries, and FORMAT fields byte-for-byte without
/// formatting to VCF text.
///
/// Keys are given by name, or by string dictionary index with the `_by_id` methods, and are
/// checked against the header dictionaries `dicts`: a FILTER must be a FILTER ID of the header
/// (or `PASS`), and an INFO value must match the `Type` of the key's INFO definition. Errors
/// are returned by [`build`](Self::build). The record must use the dictionaries of `dicts`, so
/// `dicts` comes from the header of the reader, or from a header derived from it that keeps its
/// string dictionary, such as one subset with [`Header::subset_samples`] or extended with
/// [`Header::add_ac_an_definitions`].
///
/// As htslib does when INFO `END` or `SVLEN` is updated, editing either recomputes the record's
/// `rlen` (see [`super::Writer`]), so indexes and region queries see the new extent.
/// Subsetting samples recomputes `rlen` from the kept samples' FORMAT `LEN`; htslib 1.24 keeps
/// the `rlen` of all samples in BCF output.
///
/// [`Header::subset_samples`]: crate::Header::subset_samples
/// [`Header::add_ac_an_definitions`]: crate::Header::add_ac_an_definitions
///
/// ```
/// use okazaki_vcf::{Header, Record, bcf};
///
/// let header = Header::parse(
///     concat!(
///         "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n",
///         "##FILTER=<ID=LowQual,Description=\"Low quality\">\n",
///         "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
///         "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
///         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n",
///     )
///     .as_bytes(),
/// )?;
/// let mut writer = bcf::Writer::new(Vec::new());
/// writer.write_header(&header)?;
/// writer.write_record(&Record::parse(
///     "chr1\t10\t.\tA\tC\t.\tPASS\tDP=9\tGT\t0/1\t1/1\t0/0",
/// )?)?;
/// let data = writer.finish()?;
///
/// // Keep samples s3 and s1, and recompute AC and AN from them as `bcftools view -s` does.
/// let mut reader = bcf::Reader::new(data.as_slice());
/// let mut out_header = reader.read_header()?;
/// let samples = out_header.subset_samples(&["s3", "s1"])?;
/// out_header.add_ac_an_definitions()?;
/// let dicts = bcf::BcfDicts::new(&out_header)?;
/// let mut out = bcf::Writer::new(Vec::new());
/// out.write_header(&out_header)?;
/// while let Some(record) = reader.read_record_ref()? {
///     let edited = bcf::RecordEditor::new(record, &dicts)
///         .add_filter("LowQual")
///         .set_info_ints("DP", [Some(4)])
///         .subset_samples(&samples)
///         .set_update_ac_an(true)
///         .build()?;
///     out.write_owned(&edited)?;
/// }
///
/// let data = out.finish()?;
/// let mut reader = bcf::Reader::new(data.as_slice());
/// reader.read_header()?;
/// let mut record = Record::default();
/// reader.read_record(&mut record)?;
/// assert_eq!(
///     record.to_string(),
///     "chr1\t10\t.\tA\tC\t.\tLowQual\tDP=4;AC=1;AN=4\tGT\t0/0\t0/1"
/// );
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct RecordEditor<'a> {
    src: RecordRef<'a>,
    dicts: &'a BcfDicts,
    qual: Option<Option<f32>>,
    filters: Option<Vec<i32>>,
    info_edits: Vec<(i32, InfoEdit)>,
    sample_subset: Option<Vec<usize>>,
    update_ac_an: bool,
    /// The first invalid edit, returned by [`build`](Self::build).
    error: Option<String>,
}

impl<'a> RecordEditor<'a> {
    /// Starts editing `src`, whose keys are those of the header dictionaries `dicts`.
    #[must_use]
    pub fn new(src: RecordRef<'a>, dicts: &'a BcfDicts) -> Self {
        Self {
            src,
            dicts,
            qual: None,
            filters: None,
            info_edits: Vec::new(),
            sample_subset: None,
            update_ac_an: false,
            error: None,
        }
    }

    fn fail(&mut self, msg: impl FnOnce() -> String) {
        if self.error.is_none() {
            self.error = Some(msg());
        }
    }

    fn string_id(&mut self, name: &str, what: &str) -> Option<i32> {
        let id = self.dicts.string_id(name);
        if id.is_none() {
            self.fail(|| format!("{what} {name} is not defined in the header"));
        }
        id
    }

    /// Replaces `QUAL` (`None` encodes the BCF missing float sentinel).
    #[must_use]
    pub fn set_qual(mut self, qual: Option<f32>) -> Self {
        self.qual = Some(qual);
        self
    }

    /// Replaces `FILTER` with the FILTER IDs `names` (`["PASS"]` for a passing record, or none
    /// for `.`).
    #[must_use]
    pub fn set_filters<S: AsRef<str>>(mut self, names: &[S]) -> Self {
        let mut ids = Vec::with_capacity(names.len());
        for name in names {
            match self.string_id(name.as_ref(), "FILTER") {
                Some(id) => ids.push(id),
                None => return self,
            }
        }
        self.set_filter_ids(ids)
    }

    /// Replaces `FILTER` with the string dictionary indices `filter_ids` (`[0]` for `PASS`, or
    /// none for `.`).
    #[must_use]
    pub fn set_filter_ids(mut self, filter_ids: impl Into<Vec<i32>>) -> Self {
        let ids = filter_ids.into();
        if let Some(&bad) = ids.iter().find(|&&id| !self.dicts.is_filter(id)) {
            self.fail(|| format!("string dictionary index {bad} is not a FILTER of the header"));
            return self;
        }
        self.filters = Some(ids);
        self
    }

    /// Adds the FILTER ID `name` as htslib `bcf_add_filter` does: `PASS` replaces every
    /// filter, another filter replaces `PASS`, and a filter already set is kept once.
    #[must_use]
    pub fn add_filter(mut self, name: &str) -> Self {
        match self.string_id(name, "FILTER") {
            Some(id) => self.add_filter_id(id),
            None => self,
        }
    }

    /// [`add_filter`](Self::add_filter) with the string dictionary index of the filter.
    #[must_use]
    pub fn add_filter_id(mut self, filter_id: i32) -> Self {
        if !self.dicts.is_filter(filter_id) {
            self.fail(|| {
                format!("string dictionary index {filter_id} is not a FILTER of the header")
            });
            return self;
        }
        let mut ids = self
            .filters
            .take()
            .unwrap_or_else(|| self.src.filter_ids().collect());
        if !ids.contains(&filter_id) {
            if filter_id == 0 || ids == [0] {
                ids.clear();
            }
            ids.push(filter_id);
        }
        self.filters = Some(ids);
        self
    }

    fn edit_info(mut self, name: &str, edit: InfoEdit) -> Self {
        match self.string_id(name, "INFO key") {
            Some(id) => self.edit_info_by_id(id, edit),
            None => self,
        }
    }

    fn edit_info_by_id(mut self, key_id: i32, edit: InfoEdit) -> Self {
        let name = self.dicts.string_name(key_id).unwrap_or("?").to_owned();
        match self.dicts.info_type(key_id) {
            None => {
                self.fail(|| {
                    format!(
                        "{name} (string dictionary index {key_id}) is not an INFO key of the header"
                    )
                });
            },
            Some(ty) if !edit.accepts(ty) => {
                self.fail(|| {
                    format!(
                        "INFO {name} has Type={ty} in the header, not {}",
                        edit.kind()
                    )
                });
            },
            Some(_) => {
                if let InfoEdit::Ints(values) = &edit
                    && values.iter().flatten().any(|&v| v < MIN_BCF_INT)
                {
                    self.fail(|| {
                        format!("INFO {name} has a value below -2^31 + 8, which BCF reserves")
                    });
                    return self;
                }
                self.info_edits.push((key_id, edit));
            },
        }
        self
    }

    /// Removes the INFO entry `name` if present.
    #[must_use]
    pub fn remove_info(self, name: &str) -> Self {
        self.edit_info(name, InfoEdit::Remove)
    }

    /// Sets the `Type=Flag` INFO entry `name`.
    #[must_use]
    pub fn set_info_flag(self, name: &str) -> Self {
        self.edit_info(name, InfoEdit::Flag)
    }

    /// Sets the `Type=Integer` INFO entry `name`; `None` values are missing (`.`). Values below
    /// `-2^31 + 8`, which BCF reserves, are rejected.
    #[must_use]
    pub fn set_info_ints(self, name: &str, values: impl Into<Vec<Option<i32>>>) -> Self {
        self.edit_info(name, InfoEdit::Ints(values.into()))
    }

    /// Sets the `Type=Float` INFO entry `name`; `None` values are missing (`.`).
    #[must_use]
    pub fn set_info_floats(self, name: &str, values: impl Into<Vec<Option<f32>>>) -> Self {
        self.edit_info(name, InfoEdit::Floats(values.into()))
    }

    /// Sets the `Type=String` or `Type=Character` INFO entry `name`. The value must be UTF-8
    /// without a tab, line break or NUL byte; [`build`](Self::build) rejects any other value.
    #[must_use]
    pub fn set_info_str(self, name: &str, value: impl Into<Vec<u8>>) -> Self {
        self.edit_info(name, InfoEdit::Str(value.into()))
    }

    /// [`remove_info`](Self::remove_info) with the string dictionary index of the key.
    #[must_use]
    pub fn remove_info_by_id(self, key_id: i32) -> Self {
        self.edit_info_by_id(key_id, InfoEdit::Remove)
    }

    /// [`set_info_flag`](Self::set_info_flag) with the string dictionary index of the key.
    #[must_use]
    pub fn set_info_flag_by_id(self, key_id: i32) -> Self {
        self.edit_info_by_id(key_id, InfoEdit::Flag)
    }

    /// [`set_info_ints`](Self::set_info_ints) with the string dictionary index of the key.
    #[must_use]
    pub fn set_info_ints_by_id(self, key_id: i32, values: impl Into<Vec<Option<i32>>>) -> Self {
        self.edit_info_by_id(key_id, InfoEdit::Ints(values.into()))
    }

    /// [`set_info_floats`](Self::set_info_floats) with the string dictionary index of the key.
    #[must_use]
    pub fn set_info_floats_by_id(self, key_id: i32, values: impl Into<Vec<Option<f32>>>) -> Self {
        self.edit_info_by_id(key_id, InfoEdit::Floats(values.into()))
    }

    /// [`set_info_str`](Self::set_info_str) with the string dictionary index of the key.
    #[must_use]
    pub fn set_info_str_by_id(self, key_id: i32, value: impl Into<Vec<u8>>) -> Self {
        self.edit_info_by_id(key_id, InfoEdit::Str(value.into()))
    }

    /// Subsets per-sample FORMAT binary arrays to the 0-based `sample_indices` in order, copying
    /// each sample's raw bytes verbatim without decoding or VCF text round-tripping.
    ///
    /// INFO is not recomputed unless [`set_update_ac_an`](Self::set_update_ac_an) is set, so by
    /// default the result is that of `bcftools view -I -s`, except that `rlen` is recomputed
    /// from the kept samples' FORMAT `LEN` when the record has it, where htslib 1.24 keeps the
    /// `rlen` of all samples in BCF output. The record must then be written under a header
    /// with the same samples, such as one from
    /// [`Header::subset_samples`](crate::Header::subset_samples), which also returns
    /// `sample_indices`.
    #[must_use]
    pub fn subset_samples(mut self, sample_indices: &[usize]) -> Self {
        self.sample_subset = Some(sample_indices.to_vec());
        self
    }

    /// Sets whether INFO `AC` and `AN` are recomputed from the `GT` of the samples kept (default
    /// `false`), as `bcftools view -s` does: AN counts every called allele copy, AC the copies
    /// of each ALT allele, AC is removed from a record without ALT alleles, and a record without
    /// `GT` is left unchanged. With no samples kept, a record that had `GT` gets `AC=0` (per
    /// ALT) and `AN=0`; bcftools 1.24 instead writes the counts of all samples. The header
    /// dictionaries must define INFO `AC` and `AN` as `Type=Integer`;
    /// [`Header::add_ac_an_definitions`](crate::Header::add_ac_an_definitions) adds the
    /// definitions bcftools adds.
    #[must_use]
    pub fn set_update_ac_an(mut self, update: bool) -> Self {
        self.update_ac_an = update;
        self
    }

    /// Encodes the edited record into newly allocated `(shared, indiv)` buffers.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] for an edit that does not fit the header (an
    /// unknown FILTER or INFO key, a value of the wrong type, a reserved integer, an INFO
    /// string that is not UTF-8 or holds a tab, line break or NUL byte), a sample index out of
    /// bounds, or counts beyond BCF limits; and [`io::ErrorKind::InvalidData`] if
    /// source binary fields are malformed or a genotype names an allele the record does not
    /// have.
    pub fn build(&self) -> io::Result<OwnedBcfRecord> {
        let mut shared = Vec::with_capacity(self.src.shared_bytes().len());
        let mut indiv = Vec::with_capacity(self.src.indiv_bytes().len());
        self.encode_into(&mut shared, &mut indiv)?;
        Ok(OwnedBcfRecord { shared, indiv })
    }

    /// Encodes the edited record into `shared_out` and `indiv_out`, clearing both first.
    ///
    /// # Errors
    ///
    /// As for [`build`](Self::build).
    pub fn encode_into(&self, shared_out: &mut Vec<u8>, indiv_out: &mut Vec<u8>) -> io::Result<()> {
        if let Some(msg) = &self.error {
            return Err(io::Error::new(io::ErrorKind::InvalidInput, msg.clone()));
        }
        shared_out.clear();
        indiv_out.clear();

        let src_shared = self.src.shared_bytes();
        let src_indiv = self.src.indiv_bytes();
        let src_n_sample = self.src.n_sample();
        if let Some(indices) = &self.sample_subset {
            if let Some(&idx) = indices.iter().find(|&&i| i >= src_n_sample) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "sample index {idx} out of bounds for BCF record with {src_n_sample} samples"
                    ),
                ));
            }
            if indices.len() >= (1 << 24) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "sample subset exceeds BCF 2^24 - 1 sample limit",
                ));
            }
        }
        let info_edits = self.info_edits_with_ac_an()?;

        // 1. Copy fixed 24-byte header + ID + REF + ALT verbatim up to FILTER descriptor.
        let filter_desc = self.src.filter_descriptor_offset();
        shared_out.extend_from_slice(&src_shared[..filter_desc]);

        // Patch QUAL if edited.
        if let Some(qual_edit) = self.qual {
            let bits = qual_edit.map_or(FLOAT_MISSING, f32::to_bits);
            shared_out[12..16].copy_from_slice(&bits.to_le_bytes());
        }

        // 2. FILTER vector: copy verbatim or re-encode.
        let info_offset = self.src.info_offset();
        match &self.filters {
            None => shared_out.extend_from_slice(&src_shared[filter_desc..info_offset]),
            Some(ids) => {
                if ids.is_empty() {
                    put_descriptor(shared_out, TYPE_MISSING, 0)?;
                } else {
                    let opts: Vec<Option<i32>> = ids.iter().copied().map(Some).collect();
                    put_typed_ints(shared_out, &opts)?;
                }
            },
        }

        // 3. INFO entries: copy verbatim when unedited, else copy unedited entries byte-for-byte
        //    and splice edited/appended entries.
        let new_n_info = if info_edits.is_empty() {
            shared_out.extend_from_slice(&src_shared[info_offset..]);
            self.src.n_info()
        } else {
            encode_edited_info(
                &src_shared[info_offset..],
                self.src.n_info(),
                &info_edits,
                shared_out,
            )?
        };
        if new_n_info > usize::from(u16::MAX) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("BCF record INFO count {new_n_info} exceeds 65535"),
            ));
        }

        // Patch n_allele_info = (n_allele << 16) | n_info.
        let n_allele_info = ((self.src.n_allele() as u32) << 16) | (new_n_info as u32);
        shared_out[16..20].copy_from_slice(&n_allele_info.to_le_bytes());

        // 4. FORMAT / indiv section: copy verbatim or subset samples directly on binary arrays.
        let new_n_sample = match &self.sample_subset {
            None => {
                indiv_out.extend_from_slice(src_indiv);
                src_n_sample
            },
            Some(indices) => {
                if !indices.is_empty() && self.src.n_fmt() > 0 {
                    subset_indiv_binary(
                        src_indiv,
                        self.src.n_fmt(),
                        src_n_sample,
                        indices,
                        indiv_out,
                    )?;
                }
                indices.len()
            },
        };

        let new_n_fmt = if new_n_sample == 0 {
            0
        } else {
            self.src.n_fmt()
        };
        let n_fmt_sample = ((new_n_fmt as u32) << 24) | (new_n_sample as u32);
        shared_out[20..24].copy_from_slice(&n_fmt_sample.to_le_bytes());

        // 5. rlen, when END or SVLEN changed, or when sample subsetting may change FORMAT/LEN.
        let extent_keys = [self.dicts.string_id("END"), self.dicts.string_id("SVLEN")];
        let fmt_len_changed = self.sample_subset.is_some()
            && self
                .dicts
                .string_id("LEN")
                .is_some_and(|id| self.src.format_raw(id).is_some());
        if fmt_len_changed
            || info_edits
                .iter()
                .any(|(k, _)| extent_keys.contains(&Some(*k)))
        {
            let rlen = reference_length(self.dicts, &RecordRef::parse(shared_out, indiv_out)?)?;
            shared_out[8..12].copy_from_slice(&rlen.to_le_bytes());
        }
        Ok(())
    }

    /// Returns the INFO edits, followed by `AC` and `AN` edits when they are recomputed.
    fn info_edits_with_ac_an(&self) -> io::Result<Cow<'_, [(i32, InfoEdit)]>> {
        if !self.update_ac_an {
            return Ok(Cow::Borrowed(&self.info_edits));
        }
        let key = |name: &str| {
            self.dicts
                .string_id(name)
                .filter(|&id| self.dicts.info_type(id) == Some(Type::Integer))
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("recomputing AC and AN needs INFO {name} with Type=Integer in the header"),
                    )
                })
        };
        let (ac_id, an_id) = (key("AC")?, key("AN")?);
        let Some(gt) = self
            .dicts
            .string_id("GT")
            .and_then(|id| self.src.format_raw(id))
        else {
            return Ok(Cow::Borrowed(&self.info_edits));
        };
        if !matches!(
            gt.bcf_type(),
            super::BcfType::Int8 | super::BcfType::Int16 | super::BcfType::Int32
        ) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BCF GT field is not integer-typed",
            ));
        }
        let mut ac = vec![0u64; self.src.n_allele()];
        let all: Vec<usize>;
        let indices = match &self.sample_subset {
            Some(indices) => indices.as_slice(),
            None => {
                all = (0..self.src.n_sample()).collect();
                &all
            },
        };
        for &i in indices {
            if let Some(genotype) = gt.genotype(i) {
                let alleles = genotype.alleles().map(|a| a.index.map(|n| n as usize));
                add_allele_copies(&mut ac, alleles)?;
            }
        }
        let (alt, an) = ac_an_values(&ac)?;
        let mut edits = self.info_edits.clone();
        edits.push((
            ac_id,
            if alt.is_empty() {
                InfoEdit::Remove
            } else {
                InfoEdit::Ints(alt.into_iter().map(Some).collect())
            },
        ));
        edits.push((an_id, InfoEdit::Ints(vec![Some(an)])));
        Ok(Cow::Owned(edits))
    }
}

/// Returns `rlen` of `rec` as htslib 1.24 computes it (`vcf.c` `get_rlen`), from REF, INFO
/// `END`, INFO `SVLEN` of symbolic deletions, duplications, copy-number variants and
/// inversions, and FORMAT `LEN` of reference blocks, each counted only when the header defines
/// it with `Type=Integer`. Missing values count as 0, and `END` must hold a single value.
fn reference_length(dicts: &BcfDicts, rec: &RecordRef<'_>) -> io::Result<i32> {
    let int_key = |name: &str, info: bool| {
        dicts.string_id(name).filter(|&id| {
            let ty = if info {
                dicts.info_type(id)
            } else {
                dicts.format_type(id)
            };
            ty == Some(Type::Integer)
        })
    };
    let pos0 = i64::from(rec.pos_0based());
    let len_ref = rec.ref_allele_bytes().len() as i64;
    let alts: Vec<&[u8]> = rec.alt_alleles().collect();

    let mut end = 0;
    if let Some(value) = int_key("END", true).and_then(|id| rec.info_raw(id))
        && value.len() == 1
    {
        end = value.int_value(0).map_or(0, i64::from);
    }

    let mut svlen = 0;
    if alts.iter().any(|a| svlen_on_ref(a))
        && let Some(value) = int_key("SVLEN", true).and_then(|id| rec.info_raw(id))
    {
        for (i, v) in value.ints().enumerate() {
            if alts.get(i).is_some_and(|a| svlen_on_ref(a)) {
                svlen = svlen.max(v.map_or(0, |v| i64::from(v).abs()));
            }
        }
    }

    let mut fmt_len = 0;
    if alts.iter().any(|a| is_reference_block(a))
        && let Some(field) = int_key("LEN", false).and_then(|id| rec.format_raw(id))
    {
        for i in 0..field.n_sample() {
            if let Some(value) = field.sample_value(i) {
                for v in value.ints() {
                    fmt_len = fmt_len.max(v.map_or(0, i64::from));
                }
            }
        }
    }

    let rlen = indexing::reference_length(pos0, len_ref, end, svlen, fmt_len);
    i32::try_from(rlen).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("edited record length {rlen} exceeds the BCF limit of 2^31"),
        )
    })
}

fn encode_info_value(key_id: i32, edit: &InfoEdit, out: &mut Vec<u8>) -> io::Result<()> {
    put_typed_int(out, key_id);
    match edit {
        InfoEdit::Remove => unreachable!("Remove is not encoded"),
        InfoEdit::Flag => put_descriptor(out, TYPE_MISSING, 0)?,
        InfoEdit::Ints(vals) => put_typed_ints(out, vals)?,
        InfoEdit::Floats(vals) => {
            put_descriptor(out, TYPE_FLOAT, vals.len())?;
            for &v in vals {
                let elem = v.map_or(TypedElement::Missing, TypedElement::Float);
                put_element(out, TYPE_FLOAT, elem);
            }
        },
        InfoEdit::Str(bytes) => {
            if std::str::from_utf8(bytes).is_err() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "BCF INFO string is not valid UTF-8",
                ));
            }
            if bytes
                .iter()
                .any(|&b| matches!(b, b'\t' | b'\n' | b'\r' | 0))
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "BCF INFO string contains a tab, line break or NUL byte",
                ));
            }
            put_typed_str(out, bytes)?;
        },
    }
    Ok(())
}

fn encode_edited_info(
    raw_info: &[u8],
    src_n_info: usize,
    edits: &[(i32, InfoEdit)],
    out: &mut Vec<u8>,
) -> io::Result<usize> {
    let mut consumed = vec![false; edits.len()];
    let mut c = Cursor {
        data: raw_info,
        pos: 0,
    };
    let mut n_written = 0usize;

    for _ in 0..src_n_info {
        let entry_start = c.pos;
        let key_id = c.typed_int()?;
        let _val = c.typed()?;
        let entry_end = c.pos;

        if let Some(idx) = edits.iter().rposition(|(k, _)| *k == key_id) {
            consumed[idx] = true;
            if !matches!(edits[idx].1, InfoEdit::Remove) {
                encode_info_value(key_id, &edits[idx].1, out)?;
                n_written += 1;
            }
        } else {
            out.extend_from_slice(&raw_info[entry_start..entry_end]);
            n_written += 1;
        }
    }

    // Append new INFO entries whose last edit is not Remove and that were not already in source.
    for (idx, (key_id, edit)) in edits.iter().enumerate() {
        if consumed[idx] || matches!(edit, InfoEdit::Remove) {
            continue;
        }
        let has_later = edits[idx + 1..].iter().any(|(k, _)| k == key_id);
        if has_later {
            continue;
        }
        encode_info_value(*key_id, edit, out)?;
        n_written += 1;
    }

    Ok(n_written)
}

fn subset_indiv_binary(
    src_indiv: &[u8],
    n_fmt: usize,
    src_n_sample: usize,
    indices: &[usize],
    out: &mut Vec<u8>,
) -> io::Result<()> {
    let mut c = Cursor {
        data: src_indiv,
        pos: 0,
    };
    for _ in 0..n_fmt {
        let header_start = c.pos;
        let _key = c.typed_int()?;
        let (ty, count) = c.descriptor()?;
        let header_end = c.pos;

        let stride = count.checked_mul(type_size(ty)?).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "BCF FORMAT stride overflow")
        })?;
        let total = stride.checked_mul(src_n_sample).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "BCF FORMAT length overflow")
        })?;
        let payload = c.take(total)?;

        // Copy FORMAT key + descriptor verbatim, then splice only requested sample slices.
        out.extend_from_slice(&src_indiv[header_start..header_end]);
        out.reserve(indices.len() * stride);
        for &idx in indices {
            let start = idx * stride;
            out.extend_from_slice(&payload[start..start + stride]);
        }
    }
    Ok(())
}
