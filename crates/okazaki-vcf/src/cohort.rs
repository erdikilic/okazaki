//! Cohort genotype analysis (`gt_types`, `ref_depths`, `alt_depths`, `allele_counts`, `maf`,
//! `missing_rate`, `het_rate`) and [`GenotypeMatrix`] (flat contiguous row-major `Vec` by
//! default, with optional zero-copy `ndarray::ArrayView2` views under the `ndarray` feature).

use std::io;
use std::num::NonZeroUsize;
use std::path::Path;

use okazaki_core::Region;

use crate::bcf;
use crate::compression::DecoderSettings;
use crate::front_door::{VariantReaderBuilder, detect_bcf};
use crate::genotype::{Genotype, GenotypeClass};
use crate::header::Header;
use crate::record::Record;

/// Per-variant allele counts and the statistics of `bcftools +fill-tags` derived from them.
///
/// The counts follow `bcftools +fill-tags` 1.24 (`process_fmt`): for each sample, the distinct
/// called alleles of its `GT` are found, ignoring missing alleles (`.`) and end-of-vector
/// padding, and then
///
/// - a sample with two or more distinct alleles counts once for each of them as heterozygous (`0/1`
///   adds 1 to REF and 1 to ALT 1; `0/0/1` adds 1 to each, not 2 to REF);
/// - a sample with one distinct allele and no missing allele counts it twice as homozygous when it
///   has two or more alleles (`1/1`, `1/1/1`), or once as hemizygous when it is haploid (`1`);
/// - a sample with one distinct allele and a missing allele counts it once as hemizygous (`0/.`
///   adds 1 to REF);
/// - a sample without a called allele (`./.`, `.`, or no `GT`) adds nothing.
///
/// AC of an allele is its heterozygous, homozygous and hemizygous counts together, and AN is AC
/// summed over all alleles including REF. For haploid and diploid genotypes these are the
/// counts of called allele copies; a genotype of higher ploidy counts at most two copies of an
/// allele, as in bcftools. [`missing_rate`](Self::missing_rate) is `F_MISSING`: the fraction of
/// samples whose `GT` is absent, empty, or has any missing allele.
///
/// A record without a `GT` field counts every sample as missing; bcftools writes no tags for
/// such a record.
///
/// ```
/// use okazaki_vcf::Record;
///
/// let record = Record::parse("chr1\t200\t.\tC\tT,G\t.\t.\t.\tGT\t0/.\t./1\t1/2\t./.")?;
/// let counts = record.allele_counts()?;
/// assert_eq!(counts.an(), 4);
/// assert_eq!(counts.ac(), [2, 1]);
/// assert_eq!(counts.af(0), Some(0.5));
/// assert_eq!(counts.maf(), Some(0.25));
/// assert_eq!(counts.ns(), 3);
/// assert_eq!(counts.missing_rate(), 0.75);
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "serde", serde(try_from = "AlleleCountsRepr"))]
#[non_exhaustive]
pub struct AlleleCounts {
    /// Heterozygous count per allele (REF first).
    het: Vec<u64>,
    /// Homozygous count per allele (two per homozygous sample).
    hom: Vec<u64>,
    /// Hemizygous count per allele.
    hemi: Vec<u64>,
    /// Samples with at least one called allele.
    ns: u64,
    /// Samples whose `GT` is absent, empty, or has a missing allele.
    missing_samples: u64,
    /// Samples inspected.
    total_samples: u64,
}

/// Unvalidated wire form of [`AlleleCounts`].
#[cfg(feature = "serde")]
#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct AlleleCountsRepr {
    het: Vec<u64>,
    hom: Vec<u64>,
    hemi: Vec<u64>,
    ns: u64,
    missing_samples: u64,
    total_samples: u64,
}

#[cfg(feature = "serde")]
impl TryFrom<AlleleCountsRepr> for AlleleCounts {
    type Error = String;

    fn try_from(r: AlleleCountsRepr) -> Result<Self, String> {
        if r.het.len() != r.hom.len() || r.het.len() != r.hemi.len() {
            return Err("het, hom and hemi must have one count per allele".into());
        }
        if r.total_samples > u64::from(u32::MAX) {
            return Err("total_samples exceeds 2^32 - 1".into());
        }
        if r.ns > r.total_samples || r.missing_samples > r.total_samples {
            return Err("ns and missing_samples cannot exceed total_samples".into());
        }
        let per_allele_ok = (0..r.het.len()).all(|i| {
            r.hom[i].is_multiple_of(2)
                && r.het[i]
                    .saturating_add(r.hom[i] / 2)
                    .saturating_add(r.hemi[i])
                    <= r.ns
        });
        if !per_allele_ok {
            return Err("an allele count exceeds what ns allows".into());
        }
        Ok(Self {
            het: r.het,
            hom: r.hom,
            hemi: r.hemi,
            ns: r.ns,
            missing_samples: r.missing_samples,
            total_samples: r.total_samples,
        })
    }
}

impl AlleleCounts {
    /// Creates empty counts for a record with `n_allele` alleles (REF included).
    fn with_alleles(n_allele: usize) -> Self {
        Self {
            het: vec![0; n_allele],
            hom: vec![0; n_allele],
            hemi: vec![0; n_allele],
            ..Self::default()
        }
    }

    /// Number of alleles, REF included.
    #[inline]
    #[must_use]
    pub fn n_allele(&self) -> usize {
        self.het.len()
    }

    /// Count of allele `allele` (`0` for REF), or `0` if the record has no such allele.
    #[inline]
    #[must_use]
    pub fn allele_count(&self, allele: usize) -> u64 {
        match (
            self.het.get(allele),
            self.hom.get(allele),
            self.hemi.get(allele),
        ) {
            (Some(a), Some(b), Some(c)) => a + b + c,
            _ => 0,
        }
    }

    /// Count of the REF allele.
    #[inline]
    #[must_use]
    pub fn ref_count(&self) -> u64 {
        self.allele_count(0)
    }

    /// INFO `AC`: the count of each ALT allele, in ALT order.
    #[must_use]
    pub fn ac(&self) -> Vec<u64> {
        (1..self.n_allele()).map(|i| self.allele_count(i)).collect()
    }

    /// INFO `AN`: the total count of all alleles, REF included.
    #[must_use]
    pub fn an(&self) -> u64 {
        (0..self.n_allele()).map(|i| self.allele_count(i)).sum()
    }

    /// INFO `AF` of ALT allele `alt_idx` (0-based, so `0` is the first ALT allele): its count
    /// divided by AN. `None` if AN is 0 (bcftools writes `.`) or there is no such allele.
    #[must_use]
    pub fn af(&self, alt_idx: usize) -> Option<f64> {
        let an = self.an();
        if an == 0 || alt_idx >= self.n_allele().saturating_sub(1) {
            return None;
        }
        Some(self.allele_count(alt_idx + 1) as f64 / an as f64)
    }

    /// INFO `MAF`: the frequency of the second most common allele, REF included, which is
    /// `min(p, 1 - p)` at a biallelic site. `None` if AN is 0 (bcftools writes `.`) or the
    /// record has no ALT allele (bcftools writes no MAF).
    #[must_use]
    pub fn maf(&self) -> Option<f64> {
        let an = self.an();
        if an == 0 || self.n_allele() < 2 {
            return None;
        }
        let (mut first, mut second) = (0, 0);
        for count in (0..self.n_allele()).map(|i| self.allele_count(i)) {
            if count > first {
                second = first;
                first = count;
            } else if count > second {
                second = count;
            }
        }
        Some(second as f64 / an as f64)
    }

    /// INFO `NS`: the number of samples with at least one called allele.
    #[inline]
    #[must_use]
    pub const fn ns(&self) -> u64 {
        self.ns
    }

    /// Number of samples whose `GT` is absent, empty, or has any missing allele.
    #[inline]
    #[must_use]
    pub const fn missing_samples(&self) -> u64 {
        self.missing_samples
    }

    /// Number of samples inspected.
    #[inline]
    #[must_use]
    pub const fn total_samples(&self) -> u64 {
        self.total_samples
    }

    /// INFO `F_MISSING`: [`missing_samples`](Self::missing_samples) divided by
    /// [`total_samples`](Self::total_samples), or `0.0` without samples.
    #[inline]
    #[must_use]
    pub fn missing_rate(&self) -> f64 {
        if self.total_samples == 0 {
            return 0.0;
        }
        self.missing_samples as f64 / self.total_samples as f64
    }

    /// INFO `AC_Het`: the heterozygous count of each ALT allele.
    #[must_use]
    pub fn ac_het(&self) -> Vec<u64> {
        self.het.iter().skip(1).copied().collect()
    }

    /// INFO `AC_Hom`: the homozygous count of each ALT allele (two per homozygous sample).
    #[must_use]
    pub fn ac_hom(&self) -> Vec<u64> {
        self.hom.iter().skip(1).copied().collect()
    }

    /// INFO `AC_Hemi`: the hemizygous count of each ALT allele.
    #[must_use]
    pub fn ac_hemi(&self) -> Vec<u64> {
        self.hemi.iter().skip(1).copied().collect()
    }

    /// INFO `HWE`: for each ALT allele, the p-value of the exact test of Hardy-Weinberg
    /// equilibrium (Wigginton et al. 2005) that bcftools computes, treating the other alleles as
    /// REF.
    ///
    /// The value is `1.0` when the allele or the rest is not seen in a homozygous or
    /// heterozygous genotype. It is `None` where bcftools stops with an error: when the counts
    /// are not those of diploid genotypes, as happens with some polyploid genotypes.
    #[must_use]
    pub fn hwe(&self) -> Vec<Option<f64>> {
        (1..self.n_allele())
            .map(|j| self.hwe_test(j).map(|(hwe, _)| hwe))
            .collect()
    }

    /// INFO `ExcHet`: for each ALT allele, the p-value of the test of excess heterozygosity
    /// that bcftools computes (1 = good, 0 = bad); `None` as for [`hwe`](Self::hwe).
    #[must_use]
    pub fn exc_het(&self) -> Vec<Option<f64>> {
        (1..self.n_allele())
            .map(|j| self.hwe_test(j).map(|(_, exc)| exc))
            .collect()
    }

    /// Returns `(HWE, ExcHet)` of ALT allele `j` as bcftools `+fill-tags` computes them.
    fn hwe_test(&self, j: usize) -> Option<(f64, f64)> {
        let nref_tot = self.hom[0] + self.het.iter().sum::<u64>();
        let nhet = self.het[j];
        let nref = nref_tot - nhet;
        let nalt = nhet + self.hom[j];
        if nref == 0 || nalt == 0 {
            return Some((1.0, 1.0));
        }
        hwe_exact(nref, nalt, nhet)
    }

    /// Adds one sample from its alleles in order: `Some(index)` for a called allele and `None`
    /// for a missing one (`.`), ending at the end of the vector. `seen` has one entry per
    /// allele and is left all `false`.
    fn add_sample(
        &mut self,
        alleles: impl Iterator<Item = Option<usize>>,
        seen: &mut [bool],
        distinct: &mut Vec<usize>,
    ) -> io::Result<()> {
        self.total_samples += 1;
        distinct.clear();
        let (mut n_called, mut n_total) = (0usize, 0usize);
        for allele in alleles {
            n_total += 1;
            let Some(idx) = allele else {
                continue;
            };
            n_called += 1;
            let slot = seen
                .get_mut(idx)
                .ok_or_else(|| allele_out_of_range(idx, self.n_allele()))?;
            if !*slot {
                *slot = true;
                distinct.push(idx);
            }
        }
        for &idx in distinct.iter() {
            seen[idx] = false;
        }
        if n_total == 0 || n_called != n_total {
            self.missing_samples += 1;
        }
        if n_called == 0 {
            return Ok(());
        }
        self.ns += 1;
        let hom = distinct.len() == 1;
        let hemi = n_called != n_total || n_called == 1;
        for &idx in distinct.iter() {
            if !hom {
                self.het[idx] += 1;
            } else if !hemi {
                self.hom[idx] += 2;
            } else {
                self.hemi[idx] += 1;
            }
        }
        Ok(())
    }
}

/// The exact test of Hardy-Weinberg equilibrium of Wigginton et al. (2005), as bcftools
/// `+fill-tags` 1.24 (`calc_hwe`) computes it from `nref` and `nalt` allele copies and `nhet`
/// heterozygous genotypes. Returns `(HWE, ExcHet)`, or `None` for counts of non-diploid
/// genotypes, where bcftools stops with an error.
///
/// The probabilities of each heterozygote count are visited twice, once for their sum and once
/// for the tail sums, instead of being stored, so memory does not grow with the counts.
fn hwe_exact(nref: u64, nalt: u64, nhet: u64) -> Option<(f64, f64)> {
    let total = nref.checked_add(nalt)?;
    let nrare = nref.min(nalt);
    if (nrare & 1) != (nhet & 1) || nrare < nhet || total & 1 == 1 {
        return None;
    }
    let (nrare, nhet, ngt) = (nrare as i64, nhet as i64, (total / 2) as i64);
    let mut mid = (nrare as f64 * (total as i64 - nrare) as f64 / total as f64) as i64;
    if (nrare & 1) != (mid & 1) {
        mid += 1;
    }
    // Visits every heterozygote count of the parity of `nrare` with its unnormalised
    // probability, starting at `mid`.
    let visit = |f: &mut dyn FnMut(i64, f64)| {
        let mut p = 1.0f64;
        f(mid, p);
        let mut hom_r = (nrare - mid) / 2;
        let mut hom_c = ngt - mid - hom_r;
        let mut het = mid;
        while het > 1 {
            let h = het as f64;
            p = p * h * (h - 1.0) / (4.0 * (hom_r as f64 + 1.0) * (hom_c as f64 + 1.0));
            f(het - 2, p);
            hom_r += 1;
            hom_c += 1;
            het -= 2;
        }
        let mut p = 1.0f64;
        let mut hom_r = (nrare - mid) / 2;
        let mut hom_c = ngt - mid - hom_r;
        let mut het = mid;
        while het <= nrare - 2 {
            let h = het as f64;
            p = p * 4.0 * hom_r as f64 * hom_c as f64 / ((h + 2.0) * (h + 1.0));
            f(het + 2, p);
            hom_r -= 1;
            hom_c -= 1;
            het += 2;
        }
    };
    let (mut sum, mut p_obs) = (0.0f64, 0.0f64);
    visit(&mut |het, p| {
        sum += p;
        if het == nhet {
            p_obs = p;
        }
    });
    let p_obs = p_obs / sum;
    let (mut exc_het, mut hwe) = (0.0f64, 0.0f64);
    visit(&mut |het, p| {
        let p = p / sum;
        if het >= nhet {
            exc_het += p;
        }
        if p <= p_obs {
            hwe += p;
        }
    });
    Some((hwe.min(1.0), exc_het))
}

/// Sentinel stored in [`GenotypeMatrix`] depth arrays when a sample's depth is missing.
pub const MISSING_DEPTH: i32 = -1;

/// A FORMAT field a [`GenotypeMatrix`] can hold, chosen with
/// [`GenotypeMatrixBuilder::set_fields`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum MatrixField {
    /// `GT` as [`GenotypeClass`] codes: [`GenotypeMatrix::gt_types`].
    Gt,
    /// `AD` as reference and summed alternate depths: [`GenotypeMatrix::ref_depths`] and
    /// [`GenotypeMatrix::alt_depths`].
    Ad,
    /// `DP`: [`GenotypeMatrix::depths`].
    Dp,
}

/// Contiguous row-major `(n_variants, n_samples)` cohort genotype and depth matrix, built by a
/// [`GenotypeMatrixBuilder`].
///
/// Backed by flat `Vec` buffers with zero extra dependencies; when the `ndarray` Cargo feature is
/// enabled, zero-copy `ArrayView2` views are exposed via [`gt_types_ndarray`](Self::gt_types_ndarray),
/// [`ref_depths_ndarray`](Self::ref_depths_ndarray), [`alt_depths_ndarray`](Self::alt_depths_ndarray),
/// and [`depths_ndarray`](Self::depths_ndarray). Each matrix is present when its
/// [`MatrixField`] was selected.
#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "serde", serde(try_from = "GenotypeMatrixRepr"))]
pub struct GenotypeMatrix {
    n_variants: usize,
    n_samples: usize,
    sample_names: Vec<String>,
    /// Row-major `(n_variants, n_samples)` encoded as [`GenotypeClass::as_u8`].
    gt_types: Option<Vec<u8>>,
    /// Row-major reference allele depth (`AD[0]`), `-1` if missing.
    ref_depths: Option<Vec<i32>>,
    /// Row-major summed alternate allele depth (`AD[1..]`), `-1` if missing.
    alt_depths: Option<Vec<i32>>,
    /// Row-major total sample depth (`DP`), `-1` if missing.
    depths: Option<Vec<i32>>,
}

/// Unvalidated wire form of [`GenotypeMatrix`].
#[cfg(feature = "serde")]
#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct GenotypeMatrixRepr {
    n_variants: usize,
    n_samples: usize,
    sample_names: Vec<String>,
    gt_types: Option<Vec<u8>>,
    ref_depths: Option<Vec<i32>>,
    alt_depths: Option<Vec<i32>>,
    depths: Option<Vec<i32>>,
}

#[cfg(feature = "serde")]
impl TryFrom<GenotypeMatrixRepr> for GenotypeMatrix {
    type Error = String;

    fn try_from(r: GenotypeMatrixRepr) -> Result<Self, String> {
        if r.sample_names.len() != r.n_samples {
            return Err("sample_names must have n_samples names".into());
        }
        let cells = r
            .n_variants
            .checked_mul(r.n_samples)
            .ok_or("n_variants * n_samples overflows")?;
        let shape_ok = |len: Option<usize>| len.is_none_or(|len| len == cells);
        if !shape_ok(r.gt_types.as_ref().map(Vec::len))
            || !shape_ok(r.ref_depths.as_ref().map(Vec::len))
            || !shape_ok(r.alt_depths.as_ref().map(Vec::len))
            || !shape_ok(r.depths.as_ref().map(Vec::len))
        {
            return Err("every matrix must have n_variants * n_samples values".into());
        }
        if r.ref_depths.is_some() != r.alt_depths.is_some() {
            return Err("ref_depths and alt_depths must be both present or both absent".into());
        }
        if r.gt_types
            .as_ref()
            .is_some_and(|g| g.iter().any(|&c| c > 3))
        {
            return Err("gt_types codes must be 0 to 3".into());
        }
        Ok(Self {
            n_variants: r.n_variants,
            n_samples: r.n_samples,
            sample_names: r.sample_names,
            gt_types: r.gt_types,
            ref_depths: r.ref_depths,
            alt_depths: r.alt_depths,
            depths: r.depths,
        })
    }
}

#[cfg(feature = "ndarray")]
fn view2<T>(rows: usize, cols: usize, values: Option<&[T]>) -> Option<ndarray::ArrayView2<'_, T>> {
    ndarray::ArrayView2::from_shape((rows, cols), values?).ok()
}

impl GenotypeMatrix {
    /// Returns a [`GenotypeMatrixBuilder`] with default settings.
    #[must_use]
    pub fn builder() -> GenotypeMatrixBuilder {
        GenotypeMatrixBuilder::new()
    }

    /// Builds the `GT` matrix of every sample and record of the VCF or BCF file at `path`
    /// (`"-"` for standard input), plain or compressed.
    ///
    /// Shortcut for [`GenotypeMatrixBuilder::build_from_path`] with the default settings.
    ///
    /// # Errors
    ///
    /// As for [`GenotypeMatrixBuilder::build_from_path`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        GenotypeMatrixBuilder::new().build_from_path(path)
    }

    /// Number of variants (rows).
    #[inline]
    #[must_use]
    pub const fn n_variants(&self) -> usize {
        self.n_variants
    }

    /// Number of samples (columns).
    #[inline]
    #[must_use]
    pub const fn n_samples(&self) -> usize {
        self.n_samples
    }

    /// Sample names corresponding to the matrix columns.
    #[inline]
    #[must_use]
    pub fn sample_names(&self) -> &[String] {
        &self.sample_names
    }

    /// Flat row-major [`GenotypeClass`] codes (`n_variants * n_samples`): `0 = HomRef`,
    /// `1 = Het`, `2 = HomAlt`, `3 = Missing`; `None` unless [`MatrixField::Gt`] was selected.
    #[inline]
    #[must_use]
    pub fn gt_types(&self) -> Option<&[u8]> {
        self.gt_types.as_deref()
    }

    /// Returns the [`GenotypeClass`] at `(variant_idx, sample_idx)`, or `None` if out of bounds
    /// or `GT` was not selected.
    #[inline]
    #[must_use]
    pub fn gt_type(&self, variant_idx: usize, sample_idx: usize) -> Option<GenotypeClass> {
        if variant_idx >= self.n_variants || sample_idx >= self.n_samples {
            return None;
        }
        let code = self.gt_types.as_ref()?[variant_idx * self.n_samples + sample_idx];
        Some(GenotypeClass::from_u8(code))
    }

    /// Flat row-major reference allele depths (`AD[0]`, [`MISSING_DEPTH`] when missing).
    #[inline]
    #[must_use]
    pub fn ref_depths(&self) -> Option<&[i32]> {
        self.ref_depths.as_deref()
    }

    /// Flat row-major alternate allele depths (`sum(AD[1..])`, [`MISSING_DEPTH`] when missing).
    #[inline]
    #[must_use]
    pub fn alt_depths(&self) -> Option<&[i32]> {
        self.alt_depths.as_deref()
    }

    /// Flat row-major sample read depths (`DP`, [`MISSING_DEPTH`] when missing).
    #[inline]
    #[must_use]
    pub fn depths(&self) -> Option<&[i32]> {
        self.depths.as_deref()
    }

    /// Zero-copy 2D `ndarray` view `(n_variants, n_samples)` of `gt_types`.
    #[cfg(feature = "ndarray")]
    #[cfg_attr(docsrs, doc(cfg(feature = "ndarray")))]
    #[must_use]
    pub fn gt_types_ndarray(&self) -> Option<ndarray::ArrayView2<'_, u8>> {
        view2(self.n_variants, self.n_samples, self.gt_types())
    }

    /// Zero-copy 2D `ndarray` view `(n_variants, n_samples)` of `ref_depths`.
    #[cfg(feature = "ndarray")]
    #[cfg_attr(docsrs, doc(cfg(feature = "ndarray")))]
    #[must_use]
    pub fn ref_depths_ndarray(&self) -> Option<ndarray::ArrayView2<'_, i32>> {
        view2(self.n_variants, self.n_samples, self.ref_depths())
    }

    /// Zero-copy 2D `ndarray` view `(n_variants, n_samples)` of `alt_depths`.
    #[cfg(feature = "ndarray")]
    #[cfg_attr(docsrs, doc(cfg(feature = "ndarray")))]
    #[must_use]
    pub fn alt_depths_ndarray(&self) -> Option<ndarray::ArrayView2<'_, i32>> {
        view2(self.n_variants, self.n_samples, self.alt_depths())
    }

    /// Zero-copy 2D `ndarray` view `(n_variants, n_samples)` of `DP` depths.
    #[cfg(feature = "ndarray")]
    #[cfg_attr(docsrs, doc(cfg(feature = "ndarray")))]
    #[must_use]
    pub fn depths_ndarray(&self) -> Option<ndarray::ArrayView2<'_, i32>> {
        view2(self.n_variants, self.n_samples, self.depths())
    }
}

/// Builder of a [`GenotypeMatrix`] from a VCF or BCF file, or from records.
///
/// By default every sample is kept, only [`MatrixField::Gt`] is read, the whole file is read,
/// BGZF is inflated on the calling thread, and BGZF input without the end-of-file marker block
/// is read, as htslib reads it with a warning. Records are streamed, not collected. BCF files
/// read without a region are scanned on their binary records, without VCF text decoding.
///
/// ```
/// use okazaki_vcf::{GenotypeClass, GenotypeMatrix, MatrixField, ReaderBuilder, Record};
///
/// let vcf = concat!(
///     "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n",
///     "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
///     "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
///     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n",
///     "chr1\t10\t.\tA\tC\t.\tPASS\t.\tGT:DP\t0/1:7\t1/1:9\t./.:.\n",
/// );
/// let mut reader = okazaki_vcf::Reader::new(vcf.as_bytes());
/// let header = reader.read_header()?;
/// let records = reader.records().collect::<std::io::Result<Vec<Record>>>()?;
/// let matrix = GenotypeMatrix::builder()
///     .set_samples(&["s3", "s1"])
///     .set_fields(&[MatrixField::Gt, MatrixField::Dp])
///     .build_from_records(&records, &header)?;
/// assert_eq!(matrix.sample_names(), ["s3", "s1"]);
/// assert_eq!(matrix.gt_type(0, 1), Some(GenotypeClass::Het));
/// assert_eq!(matrix.depths(), Some(&[-1, 7][..]));
/// assert_eq!(matrix.ref_depths(), None);
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct GenotypeMatrixBuilder {
    samples: Option<Vec<String>>,
    fields: Vec<MatrixField>,
    region: Option<Region>,
    worker_count: Option<NonZeroUsize>,
    require_eof_block: bool,
}

impl Default for GenotypeMatrixBuilder {
    fn default() -> Self {
        Self {
            samples: None,
            fields: vec![MatrixField::Gt],
            region: None,
            worker_count: None,
            require_eof_block: false,
        }
    }
}

impl GenotypeMatrixBuilder {
    /// Creates a builder with default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Keeps only the samples `names`, in that order, as columns. A name not in the header, or
    /// given twice, is an error of the `build` methods.
    #[must_use]
    pub fn set_samples<S: AsRef<str>>(mut self, names: &[S]) -> Self {
        self.samples = Some(names.iter().map(|n| n.as_ref().to_owned()).collect());
        self
    }

    /// Sets the FORMAT fields read (default `[MatrixField::Gt]`).
    #[must_use]
    pub fn set_fields(mut self, fields: &[MatrixField]) -> Self {
        self.fields = fields.to_vec();
        self
    }

    /// Reads only the records overlapping `region`, through the index of the file (see
    /// [`VariantIndexedReader`](crate::VariantIndexedReader)). Applies to
    /// [`build_from_path`](Self::build_from_path).
    #[must_use]
    pub fn set_region(mut self, region: Region) -> Self {
        self.region = Some(region);
        self
    }

    /// Inflates BGZF input on `worker_count` background threads. Applies to
    /// [`build_from_path`](Self::build_from_path) without a region.
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = Some(worker_count);
        self
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default `false`).
    ///
    /// The matrix leaves no reader to ask whether the marker was missing, so set `true` to have
    /// such input fail with [`io::ErrorKind::UnexpectedEof`] instead of being read; see
    /// [`VariantReaderBuilder::set_require_eof_block`]. Applies to
    /// [`build_from_path`](Self::build_from_path) and
    /// [`build_from_reader`](Self::build_from_reader).
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.require_eof_block = require;
        self
    }

    fn accumulator(&self) -> Accumulator {
        let has = |f| self.fields.contains(&f);
        Accumulator {
            gt: has(MatrixField::Gt).then(Vec::new),
            ref_depths: has(MatrixField::Ad).then(Vec::new),
            alt_depths: has(MatrixField::Ad).then(Vec::new),
            depths: has(MatrixField::Dp).then(Vec::new),
            n_variants: 0,
        }
    }

    /// Returns the header with only the selected samples, and the index of each in `header`.
    fn select(&self, header: &Header) -> io::Result<(Vec<String>, Vec<usize>)> {
        let mut projected = header.clone();
        let indices = match &self.samples {
            Some(names) => projected.subset_samples(names)?,
            None => (0..header.samples().len()).collect(),
        };
        Ok((projected.samples().to_vec(), indices))
    }

    /// Builds the matrix from VCF `records` and their `header`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a selected sample is not in `header` or is
    /// selected twice, and [`io::ErrorKind::InvalidData`] if a `GT` value is malformed.
    pub fn build_from_records<'a>(
        self,
        records: impl IntoIterator<Item = &'a Record>,
        header: &Header,
    ) -> io::Result<GenotypeMatrix> {
        let (names, indices) = self.select(header)?;
        let mut acc = self.accumulator();
        for record in records {
            acc.push_vcf(record, &indices)?;
        }
        Ok(acc.finish(names))
    }

    /// Builds the matrix from the VCF or BCF file at `path` (`"-"` for standard input), plain or
    /// compressed, reading the records of [`set_region`](Self::set_region) only when set.
    ///
    /// # Errors
    ///
    /// Returns any I/O, decompression, index or parsing error, the errors of
    /// [`build_from_reader`](Self::build_from_reader), and [`io::ErrorKind::InvalidInput`] for
    /// `"-"` with a region, which needs an indexed file.
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<GenotypeMatrix> {
        let path = path.as_ref();
        if let Some(region) = &self.region {
            if path == Path::new("-") {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "a region query needs an indexed file, not standard input",
                ));
            }
            let mut acc = self.accumulator();
            let mut builder =
                VariantReaderBuilder::new().set_require_eof_block(self.require_eof_block);
            if let Some(names) = &self.samples {
                builder = builder.set_samples(names);
            }
            let mut reader = builder.build_indexed_from_path(path)?;
            let names = reader.header().samples().to_vec();
            let all: Vec<usize> = (0..names.len()).collect();
            for record in reader.query(region)? {
                acc.push_vcf(&record?, &all)?;
            }
            return Ok(acc.finish(names));
        }
        if path == Path::new("-") {
            return self.build_from_reader(io::stdin());
        }
        let stream = self.settings().decoder_from_path(path)?.0;
        self.build_from_stream(stream)
    }

    /// Builds the matrix from the VCF or BCF data of `reader`, plain or compressed, such as a
    /// file, `stdin` or a pipe. The region of [`set_region`](Self::set_region) does not apply.
    ///
    /// # Errors
    ///
    /// Returns any I/O, decompression or parsing error, the sample errors of
    /// [`build_from_records`](Self::build_from_records), and [`io::ErrorKind::InvalidData`] if
    /// a BCF `GT` field is not integer-typed.
    pub fn build_from_reader<R: io::Read + Send + 'static>(
        self,
        reader: R,
    ) -> io::Result<GenotypeMatrix> {
        let stream = self.settings().decoder(reader)?.0;
        self.build_from_stream(stream)
    }

    fn settings(&self) -> DecoderSettings {
        DecoderSettings {
            worker_count: self.worker_count,
            require_eof_block: self.require_eof_block,
            ..DecoderSettings::default()
        }
    }

    fn build_from_stream(self, stream: Box<dyn io::BufRead + Send>) -> io::Result<GenotypeMatrix> {
        let mut acc = self.accumulator();
        let (is_bcf, stream) = detect_bcf(stream)?;
        if is_bcf {
            let mut reader = bcf::Reader::from_decompressed(stream);
            let header = reader.read_header()?;
            let (names, indices) = self.select(&header)?;
            let dicts = bcf::BcfDicts::new(&header)?;
            let keys = [
                dicts.string_id("GT"),
                dicts.string_id("AD"),
                dicts.string_id("DP"),
            ];
            while let Some(record) = reader.read_record_ref()? {
                acc.push_bcf(&record, keys, &indices)?;
            }
            Ok(acc.finish(names))
        } else {
            let mut reader = crate::reader::Reader::new(stream);
            let header = reader.read_header()?;
            let (names, indices) = self.select(&header)?;
            let mut record = Record::default();
            while reader.read_record(&mut record)? {
                acc.push_vcf(&record, &indices)?;
            }
            Ok(acc.finish(names))
        }
    }
}

/// The matrices of a [`GenotypeMatrix`] being built.
struct Accumulator {
    gt: Option<Vec<u8>>,
    ref_depths: Option<Vec<i32>>,
    alt_depths: Option<Vec<i32>>,
    depths: Option<Vec<i32>>,
    n_variants: usize,
}

impl Accumulator {
    /// Appends the row of a VCF record, with the sample columns at `indices`; a sample beyond
    /// the record's columns is missing.
    fn push_vcf(&mut self, record: &Record, indices: &[usize]) -> io::Result<()> {
        let columns = record.samples();
        let gt_i = columns.field_index("GT");
        let ad_i = columns.field_index("AD");
        let dp_i = columns.field_index("DP");
        let samples: Vec<_> = columns.iter().collect();
        for &idx in indices {
            let sample = samples.get(idx);
            let field = |i: Option<usize>| sample.zip(i).and_then(|(s, i)| s.get_at(i));
            if let Some(gt) = &mut self.gt {
                let class = match field(gt_i) {
                    Some(text) => Genotype::parse(text)?.classify(),
                    None => GenotypeClass::Missing,
                };
                gt.push(class.as_u8());
            }
            if let (Some(rd), Some(ad)) = (&mut self.ref_depths, &mut self.alt_depths) {
                let (r, a) = field(ad_i).map_or((MISSING_DEPTH, MISSING_DEPTH), parse_ad_ref_alt);
                rd.push(r);
                ad.push(a);
            }
            if let Some(dp) = &mut self.depths {
                dp.push(
                    field(dp_i)
                        .and_then(|s| s.parse::<i32>().ok())
                        .unwrap_or(MISSING_DEPTH),
                );
            }
        }
        self.n_variants += 1;
        Ok(())
    }

    /// Appends the row of a BCF record, with the samples at `indices` and the string dictionary
    /// indices of `GT`, `AD` and `DP`.
    fn push_bcf(
        &mut self,
        record: &bcf::RecordRef<'_>,
        [gt_key, ad_key, dp_key]: [Option<i32>; 3],
        indices: &[usize],
    ) -> io::Result<()> {
        let format = |key: Option<i32>| key.and_then(|k| record.format_raw(k));
        if let Some(gt) = &mut self.gt {
            let field = match format(gt_key) {
                Some(f) => bcf_genotypes(f)?.map(|_| f),
                None => None,
            };
            for &idx in indices {
                let class = field
                    .and_then(|f| f.genotype(idx))
                    .map_or(GenotypeClass::Missing, |g| g.classify());
                gt.push(class.as_u8());
            }
        }
        if let (Some(rd), Some(ad)) = (&mut self.ref_depths, &mut self.alt_depths) {
            let field = format(ad_key);
            for &idx in indices {
                let (r, a) = match field.and_then(|f| f.sample_value(idx)) {
                    Some(value) => {
                        let mut ints = value.ints();
                        let r = ints.next().flatten().unwrap_or(MISSING_DEPTH);
                        let mut alt_sum = 0i32;
                        let mut any_alt = false;
                        for v in ints.flatten() {
                            alt_sum = alt_sum.saturating_add(v);
                            any_alt = true;
                        }
                        (r, if any_alt { alt_sum } else { MISSING_DEPTH })
                    },
                    None => (MISSING_DEPTH, MISSING_DEPTH),
                };
                rd.push(r);
                ad.push(a);
            }
        }
        if let Some(dp) = &mut self.depths {
            let field = format(dp_key);
            for &idx in indices {
                dp.push(field.and_then(|f| f.as_i32(idx)).unwrap_or(MISSING_DEPTH));
            }
        }
        self.n_variants += 1;
        Ok(())
    }

    fn finish(self, sample_names: Vec<String>) -> GenotypeMatrix {
        GenotypeMatrix {
            n_variants: self.n_variants,
            n_samples: sample_names.len(),
            sample_names,
            gt_types: self.gt,
            ref_depths: self.ref_depths,
            alt_depths: self.alt_depths,
            depths: self.depths,
        }
    }
}

/// Adds the called allele copies of one sample's genotype to `ac` (one count per allele, REF
/// first), as htslib `bcf_calc_ac` counts them for `bcftools view -s`: every allele copy that
/// is not missing counts once, whatever the ploidy.
pub(crate) fn add_allele_copies(
    ac: &mut [u64],
    alleles: impl Iterator<Item = Option<usize>>,
) -> io::Result<()> {
    for idx in alleles.flatten() {
        let n_allele = ac.len();
        *ac.get_mut(idx)
            .ok_or_else(|| allele_out_of_range(idx, n_allele))? += 1;
    }
    Ok(())
}

/// Returns the `AC` (one value per ALT allele) and `AN` values of the allele copy counts `ac`,
/// as `bcftools view` writes them.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if a count exceeds `i32::MAX`.
pub(crate) fn ac_an_values(ac: &[u64]) -> io::Result<(Vec<i32>, i32)> {
    let too_big = || io::Error::new(io::ErrorKind::InvalidData, "allele count exceeds 2^31 - 1");
    let alt = ac
        .iter()
        .skip(1)
        .map(|&c| i32::try_from(c).map_err(|_| too_big()))
        .collect::<io::Result<Vec<_>>>()?;
    let an = i32::try_from(ac.iter().sum::<u64>()).map_err(|_| too_big())?;
    Ok((alt, an))
}

fn allele_out_of_range(idx: usize, n_allele: usize) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("genotype allele {idx} is out of range for a record with {n_allele} alleles"),
    )
}

fn parse_ad_ref_alt_opt(ad_text: &str) -> (Option<i32>, Option<i32>) {
    let mut parts = ad_text.split(',');
    let rd = parts.next().and_then(|s| s.parse::<i32>().ok());
    let mut alt_sum = 0i32;
    let mut any_alt = false;
    for p in parts {
        if let Ok(v) = p.parse::<i32>() {
            alt_sum = alt_sum.saturating_add(v);
            any_alt = true;
        }
    }
    (rd, any_alt.then_some(alt_sum))
}

fn parse_ad_ref_alt(ad_text: &str) -> (i32, i32) {
    let (rd, ad) = parse_ad_ref_alt_opt(ad_text);
    (rd.unwrap_or(MISSING_DEPTH), ad.unwrap_or(MISSING_DEPTH))
}

// --- Cohort helpers on VCF text Record ---

/// Fraction of samples classified [`GenotypeClass::Het`] among those not classified
/// [`GenotypeClass::Missing`], or `0.0` if there are none.
fn het_fraction(types: &[GenotypeClass]) -> f64 {
    let called = types
        .iter()
        .filter(|&&c| c != GenotypeClass::Missing)
        .count();
    if called == 0 {
        return 0.0;
    }
    let hets = types.iter().filter(|&&c| c == GenotypeClass::Het).count();
    hets as f64 / called as f64
}

impl Record {
    /// Classifies every sample's `GT` field into [`GenotypeClass`]; a sample without `GT` is
    /// [`GenotypeClass::Missing`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if any sample has a syntactically invalid `GT`.
    pub fn gt_types(&self) -> io::Result<Vec<GenotypeClass>> {
        let mut out = Vec::new();
        for sample in self.samples().iter() {
            let cls = match sample.get("GT") {
                Some(gt) => Genotype::parse(gt)?.classify(),
                None => GenotypeClass::Missing,
            };
            out.push(cls);
        }
        Ok(out)
    }

    /// Reference allele read depth (`AD[0]`) per sample (`None` if `AD` or its first element is
    /// missing).
    #[must_use]
    pub fn ref_depths(&self) -> Vec<Option<i32>> {
        self.samples()
            .iter()
            .map(|s| {
                s.get("AD")
                    .and_then(|ad| ad.split(',').next())
                    .and_then(|v| v.parse::<i32>().ok())
            })
            .collect()
    }

    /// Summed alternate allele read depth (`sum(AD[1..])`) per sample (`None` if `AD` has no
    /// numeric alternate counts).
    #[must_use]
    pub fn alt_depths(&self) -> Vec<Option<i32>> {
        self.samples()
            .iter()
            .map(|s| s.get("AD").and_then(|ad| parse_ad_ref_alt_opt(ad).1))
            .collect()
    }

    /// Counts the alleles of every sample's `GT` as `bcftools +fill-tags` does; see
    /// [`AlleleCounts`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a sample's `GT` is malformed or names an allele
    /// the record does not have.
    pub fn allele_counts(&self) -> io::Result<AlleleCounts> {
        let n_allele = self.alternate_bases().count() + 1;
        let mut counts = AlleleCounts::with_alleles(n_allele);
        let mut seen = vec![false; n_allele];
        let mut distinct = Vec::new();
        for sample in self.samples().iter() {
            match sample.get("GT") {
                Some(gt) => {
                    let gt = Genotype::parse(gt)?;
                    counts.add_sample(
                        gt.alleles().iter().map(|a| a.index),
                        &mut seen,
                        &mut distinct,
                    )?;
                },
                None => counts.add_sample(std::iter::empty(), &mut seen, &mut distinct)?,
            }
        }
        Ok(counts)
    }

    /// INFO `MAF` as `bcftools +fill-tags` computes it; see [`AlleleCounts::maf`].
    ///
    /// # Errors
    ///
    /// As for [`allele_counts`](Self::allele_counts).
    pub fn maf(&self) -> io::Result<Option<f64>> {
        Ok(self.allele_counts()?.maf())
    }

    /// INFO `F_MISSING`; see [`AlleleCounts::missing_rate`].
    ///
    /// # Errors
    ///
    /// As for [`allele_counts`](Self::allele_counts).
    pub fn missing_rate(&self) -> io::Result<f64> {
        Ok(self.allele_counts()?.missing_rate())
    }

    /// Fraction of samples classified [`GenotypeClass::Het`] among those not classified
    /// [`GenotypeClass::Missing`] (`0.0` if there are none). bcftools has no equivalent tag.
    ///
    /// # Errors
    ///
    /// As for [`gt_types`](Self::gt_types).
    pub fn het_rate(&self) -> io::Result<f64> {
        Ok(het_fraction(&self.gt_types()?))
    }
}

// --- Zero-copy binary cohort helpers on bcf::RecordRef ---

/// Returns the per-sample genotypes of the `GT` field `gt`: `Ok(None)` if the field has no
/// values (BCF type 0), so every sample is missing.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if the field holds floats or characters.
fn bcf_genotypes(gt: bcf::FormatFieldRef<'_>) -> io::Result<Option<bcf::BcfGenotypesIter<'_>>> {
    match gt.bcf_type() {
        bcf::BcfType::Int8 | bcf::BcfType::Int16 | bcf::BcfType::Int32 => {
            Ok(Some(gt.as_genotypes()))
        },
        bcf::BcfType::Missing => Ok(None),
        bcf::BcfType::Float | bcf::BcfType::Char => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BCF GT field is not integer-typed",
        )),
    }
}

impl bcf::RecordRef<'_> {
    /// Classifies every sample's binary `GT` into [`GenotypeClass`]; every sample is
    /// [`GenotypeClass::Missing`] if the record has no `GT` (or the header defines none).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if `GT` is not integer-typed.
    pub fn gt_types(&self, dicts: &bcf::BcfDicts) -> io::Result<Vec<GenotypeClass>> {
        match dicts.string_id("GT") {
            Some(id) => self.gt_types_by_id(id),
            None => Ok(vec![GenotypeClass::Missing; self.n_sample()]),
        }
    }

    /// [`gt_types`](Self::gt_types) with the string dictionary index of `GT`.
    ///
    /// # Errors
    ///
    /// As for [`gt_types`](Self::gt_types).
    pub fn gt_types_by_id(&self, gt_key_id: i32) -> io::Result<Vec<GenotypeClass>> {
        let genotypes = match self.format_raw(gt_key_id) {
            Some(fmt) => bcf_genotypes(fmt)?,
            None => None,
        };
        Ok(match genotypes {
            Some(gts) => gts.map(|g| g.classify()).collect(),
            None => vec![GenotypeClass::Missing; self.n_sample()],
        })
    }

    /// Reference allele read depth (`AD[0]`) per sample, `None` where missing.
    #[must_use]
    pub fn ref_depths(&self, dicts: &bcf::BcfDicts) -> Vec<Option<i32>> {
        match dicts.string_id("AD") {
            Some(id) => self.ref_depths_by_id(id),
            None => vec![None; self.n_sample()],
        }
    }

    /// [`ref_depths`](Self::ref_depths) with the string dictionary index of `AD`.
    #[must_use]
    pub fn ref_depths_by_id(&self, ad_key_id: i32) -> Vec<Option<i32>> {
        let Some(fmt) = self.format_raw(ad_key_id) else {
            return vec![None; self.n_sample()];
        };
        (0..self.n_sample()).map(|i| fmt.int_value(i, 0)).collect()
    }

    /// Summed alternate allele read depth (`sum(AD[1..])`) per sample, `None` where `AD` has no
    /// alternate value.
    #[must_use]
    pub fn alt_depths(&self, dicts: &bcf::BcfDicts) -> Vec<Option<i32>> {
        match dicts.string_id("AD") {
            Some(id) => self.alt_depths_by_id(id),
            None => vec![None; self.n_sample()],
        }
    }

    /// [`alt_depths`](Self::alt_depths) with the string dictionary index of `AD`.
    #[must_use]
    pub fn alt_depths_by_id(&self, ad_key_id: i32) -> Vec<Option<i32>> {
        let Some(fmt) = self.format_raw(ad_key_id) else {
            return vec![None; self.n_sample()];
        };
        (0..self.n_sample())
            .map(|i| {
                let tv = fmt.sample_value(i)?;
                let mut ints = tv.ints();
                let _ = ints.next();
                let mut sum = 0i32;
                let mut any = false;
                for v in ints.flatten() {
                    sum = sum.saturating_add(v);
                    any = true;
                }
                any.then_some(sum)
            })
            .collect()
    }

    /// Counts the alleles of every sample's binary `GT` as `bcftools +fill-tags` does; see
    /// [`AlleleCounts`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if `GT` is not integer-typed or a genotype names
    /// an allele the record does not have.
    pub fn allele_counts(&self, dicts: &bcf::BcfDicts) -> io::Result<AlleleCounts> {
        match dicts.string_id("GT") {
            Some(id) => self.allele_counts_by_id(id),
            None => self.allele_counts_by_id(-1),
        }
    }

    /// [`allele_counts`](Self::allele_counts) with the string dictionary index of `GT`.
    ///
    /// # Errors
    ///
    /// As for [`allele_counts`](Self::allele_counts).
    pub fn allele_counts_by_id(&self, gt_key_id: i32) -> io::Result<AlleleCounts> {
        let n_allele = self.n_allele();
        let mut counts = AlleleCounts::with_alleles(n_allele);
        let mut seen = vec![false; n_allele];
        let mut distinct = Vec::new();
        let genotypes = match self.format_raw(gt_key_id) {
            Some(fmt) => bcf_genotypes(fmt)?,
            None => None,
        };
        match genotypes {
            Some(gts) => {
                for gt in gts {
                    let alleles = gt.alleles().map(|a| a.index.map(|i| i as usize));
                    counts.add_sample(alleles, &mut seen, &mut distinct)?;
                }
            },
            None => {
                for _ in 0..self.n_sample() {
                    counts.add_sample(std::iter::empty(), &mut seen, &mut distinct)?;
                }
            },
        }
        Ok(counts)
    }

    /// INFO `MAF` as `bcftools +fill-tags` computes it; see [`AlleleCounts::maf`].
    ///
    /// # Errors
    ///
    /// As for [`allele_counts`](Self::allele_counts).
    pub fn maf(&self, dicts: &bcf::BcfDicts) -> io::Result<Option<f64>> {
        Ok(self.allele_counts(dicts)?.maf())
    }

    /// INFO `F_MISSING`; see [`AlleleCounts::missing_rate`].
    ///
    /// # Errors
    ///
    /// As for [`allele_counts`](Self::allele_counts).
    pub fn missing_rate(&self, dicts: &bcf::BcfDicts) -> io::Result<f64> {
        Ok(self.allele_counts(dicts)?.missing_rate())
    }

    /// Fraction of samples classified [`GenotypeClass::Het`] among those not classified
    /// [`GenotypeClass::Missing`] (`0.0` if there are none).
    ///
    /// # Errors
    ///
    /// As for [`gt_types`](Self::gt_types).
    pub fn het_rate(&self, dicts: &bcf::BcfDicts) -> io::Result<f64> {
        Ok(het_fraction(&self.gt_types(dicts)?))
    }
}

#[cfg(all(test, feature = "serde"))]
mod serde_tests {
    use super::*;

    #[test]
    fn allele_counts_deserialize_validates() {
        let counts = Record::parse("chr1\t1\t.\tA\tG\t.\t.\t.\tGT\t0/1\t1/1\t./.")
            .unwrap()
            .allele_counts()
            .unwrap();
        let json = serde_json::to_string(&counts).unwrap();
        assert_eq!(serde_json::from_str::<AlleleCounts>(&json).unwrap(), counts);
        for bad in [
            r#"{"het":[1],"hom":[0,2],"hemi":[0,0],"ns":1,"missing_samples":0,"total_samples":1}"#,
            r#"{"het":[0,0],"hom":[0,0],"hemi":[0,0],"ns":2,"missing_samples":0,"total_samples":1}"#,
            r#"{"het":[5,0],"hom":[0,0],"hemi":[0,0],"ns":1,"missing_samples":0,"total_samples":1}"#,
            r#"{"het":[0,0],"hom":[0,3],"hemi":[0,0],"ns":1,"missing_samples":0,"total_samples":2}"#,
            r#"{"het":[0],"hom":[0],"hemi":[0],"ns":0,"missing_samples":0,"total_samples":99999999999}"#,
            r#"{"het":[1,0],"hom":[0,0],"hemi":[0,0],"ns":0,"missing_samples":1,"total_samples":1}"#,
            r#"{"het":[1,0],"hom":[2,0],"hemi":[0,0],"ns":1,"missing_samples":0,"total_samples":1}"#,
            r#"{"het":[0],"hom":[0],"hemi":[0],"ns":0,"missing_samples":0,"total_samples":0,"extra":1}"#,
        ] {
            assert!(serde_json::from_str::<AlleleCounts>(bad).is_err(), "{bad}");
        }
    }
}
