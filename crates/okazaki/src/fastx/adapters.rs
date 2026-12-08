//! Iterator adapters over owned reads and read pairs: length and quality filters, trimming,
//! chunking and seeded subsampling.

use std::io;
use std::iter::FusedIterator;
use std::ops::Range;

use super::record::{FastxRecord, FastxRef, normalize_read_id};

mod sealed {
    use super::{FastxRecord, FastxRef, TrimSpec};

    /// The operations the adapters need from a read or a read pair.
    pub trait Sealed {
        /// Returns `true` if `f` holds for every read.
        fn all_reads(&self, f: impl FnMut(FastxRef<'_>) -> bool) -> bool;
        /// Trims every read with `spec`.
        fn trim_reads(&mut self, spec: &TrimSpec);
        /// The header whose identifier names the template.
        fn template_name(&self) -> &[u8];
    }

    impl Sealed for FastxRecord {
        fn all_reads(&self, mut f: impl FnMut(FastxRef<'_>) -> bool) -> bool {
            f(self.as_ref())
        }

        fn trim_reads(&mut self, spec: &TrimSpec) {
            self.trim(spec);
        }

        fn template_name(&self) -> &[u8] {
            self.name()
        }
    }

    impl Sealed for (FastxRecord, FastxRecord) {
        fn all_reads(&self, mut f: impl FnMut(FastxRef<'_>) -> bool) -> bool {
            f(self.0.as_ref()) && f(self.1.as_ref())
        }

        fn trim_reads(&mut self, spec: &TrimSpec) {
            self.0.trim(spec);
            self.1.trim(spec);
        }

        fn template_name(&self) -> &[u8] {
            self.0.name()
        }
    }
}

/// An item the [`FastxIteratorExt`] adapters work on: a single read ([`FastxRecord`], from
/// [`FastxReader`](super::FastxReader)) or a read pair (`(FastxRecord, FastxRecord)`, from
/// [`PairedFastxReader`](super::PairedFastxReader) and
/// [`InterleavedFastxReader`](super::InterleavedFastxReader)).
///
/// The trait is sealed. A pair passes a filter only if both mates pass, as fastp drops a pair
/// when either read fails; trimming applies to both mates; subsampling keeps or drops both.
pub trait FastxItem: sealed::Sealed {}

impl FastxItem for FastxRecord {}

impl FastxItem for (FastxRecord, FastxRecord) {}

/// Filtering, trimming, chunking and subsampling adapters for iterators of
/// `io::Result<FastxRecord>` and `io::Result<(FastxRecord, FastxRecord)>`.
///
/// Every adapter passes errors through unchanged and ends after the first one, as the readers
/// do, so a `?` or `collect::<io::Result<_>>()` sees the first error.
///
/// ```no_run
/// use okazaki::fastx::{self, FastxIteratorExt, TrimSpec};
///
/// let trim = TrimSpec::new().quality_mott(0, 20).poly_g(10);
/// let mut out = fastx::create("clean.fq.gz")?;
/// for rec in fastx::open("reads.fq.gz")?
///     .trim(trim)
///     .filter_len(50, usize::MAX)
///     .filter_quality(20.0)
///     .subsample(0.1, 42)
/// {
///     out.write_record(&rec?)?;
/// }
/// out.finish()?;
/// # Ok::<(), std::io::Error>(())
/// ```
pub trait FastxIteratorExt<T: FastxItem>: Iterator<Item = io::Result<T>> + Sized {
    /// Keeps reads whose length is within `min..=max` (both inclusive; `usize::MAX` for no
    /// upper bound), as `seqkit seq -m min -M max` and `chopper --minlength --maxlength` do.
    /// A pair is kept only if both mates are.
    fn filter_len(self, min: usize, max: usize) -> FilterLen<Self> {
        FilterLen {
            iter: self,
            min,
            max,
            done: false,
        }
    }

    /// Keeps reads whose mean quality, computed from the mean error probability
    /// ([`okazaki_seq::mean_quality`], as `chopper` and `NanoFilt` compute it), is at least
    /// `min_mean_quality`. An empty read has mean quality 0. Reads without qualities (FASTA)
    /// have nothing to judge and are kept. A pair is kept only if both mates are.
    fn filter_quality(self, min_mean_quality: f64) -> FilterQuality<Self> {
        FilterQuality {
            iter: self,
            min: min_mean_quality,
            done: false,
        }
    }

    /// Trims every read with `spec`; see [`TrimSpec`] for the steps and their order. Reads are
    /// kept even when trimmed to nothing: chain [`filter_len`](Self::filter_len) to drop short
    /// reads, as fastp's `--length_required` does after its trimmers.
    fn trim(self, spec: TrimSpec) -> Trim<Self> {
        Trim {
            iter: self,
            spec,
            done: false,
        }
    }

    /// Groups the items into vectors of `n` (the last may be shorter).
    ///
    /// If an error follows some items, those items come first as a shorter chunk, then the
    /// error, then the end.
    ///
    /// # Panics
    ///
    /// Panics if `n` is 0, as [`slice::chunks`] does.
    fn chunks(self, n: usize) -> Chunks<Self> {
        assert!(n > 0, "chunk size must be greater than 0");
        Chunks {
            iter: self,
            n,
            pending: None,
            done: false,
        }
    }

    /// Keeps about `fraction` of the reads, choosing each template by a hash of its read name
    /// and `seed` exactly as `samtools view --subsample fraction --subsample-seed seed` does;
    /// see [`Subsampler`].
    ///
    /// The decision depends only on the name, so it is the same on every run, in every input
    /// order and on every platform, and mates stay together: a pair is kept or dropped as one,
    /// and R1 and R2 files subsampled separately with the same seed keep the same templates.
    ///
    /// # Panics
    ///
    /// Panics if `fraction` is not within `0.0..=1.0`.
    fn subsample(self, fraction: f64, seed: u32) -> Subsample<Self> {
        Subsample {
            iter: self,
            sampler: Subsampler::new(fraction, seed),
            done: false,
        }
    }
}

impl<I, T> FastxIteratorExt<T> for I
where
    I: Iterator<Item = io::Result<T>>,
    T: FastxItem,
{
}

/// Takes the next item of `iter` and marks the adapter done at the end or after an error.
#[inline]
fn next_item<I, T>(iter: &mut I, done: &mut bool) -> Option<io::Result<T>>
where
    I: Iterator<Item = io::Result<T>>,
{
    if *done {
        return None;
    }
    let item = iter.next();
    if !matches!(item, Some(Ok(_))) {
        *done = true;
    }
    item
}

/// Takes items of `iter` until one passes `keep`, passing an error through.
#[inline]
fn next_kept<I, T>(
    iter: &mut I,
    done: &mut bool,
    mut keep: impl FnMut(&T) -> bool,
) -> Option<io::Result<T>>
where
    I: Iterator<Item = io::Result<T>>,
{
    loop {
        match next_item(iter, done)? {
            Ok(item) if keep(&item) => return Some(Ok(item)),
            Ok(_) => {},
            Err(e) => return Some(Err(e)),
        }
    }
}

/// Iterator returned by [`FastxIteratorExt::filter_len`].
#[derive(Debug, Clone)]
pub struct FilterLen<I> {
    iter: I,
    min: usize,
    max: usize,
    done: bool,
}

impl<I, T> Iterator for FilterLen<I>
where
    I: Iterator<Item = io::Result<T>>,
    T: FastxItem,
{
    type Item = io::Result<T>;

    fn next(&mut self) -> Option<Self::Item> {
        let (min, max) = (self.min, self.max);
        next_kept(&mut self.iter, &mut self.done, |item: &T| {
            item.all_reads(|r| (min..=max).contains(&r.len()))
        })
    }
}

impl<I, T> FusedIterator for FilterLen<I>
where
    I: Iterator<Item = io::Result<T>>,
    T: FastxItem,
{
}

/// Iterator returned by [`FastxIteratorExt::filter_quality`].
#[derive(Debug, Clone)]
pub struct FilterQuality<I> {
    iter: I,
    min: f64,
    done: bool,
}

impl<I, T> Iterator for FilterQuality<I>
where
    I: Iterator<Item = io::Result<T>>,
    T: FastxItem,
{
    type Item = io::Result<T>;

    fn next(&mut self) -> Option<Self::Item> {
        let min = self.min;
        next_kept(&mut self.iter, &mut self.done, |item: &T| {
            item.all_reads(|r| r.qual().is_none_or(|q| okazaki_seq::mean_quality(q) >= min))
        })
    }
}

impl<I, T> FusedIterator for FilterQuality<I>
where
    I: Iterator<Item = io::Result<T>>,
    T: FastxItem,
{
}

/// Iterator returned by [`FastxIteratorExt::trim`].
#[derive(Debug, Clone)]
pub struct Trim<I> {
    iter: I,
    spec: TrimSpec,
    done: bool,
}

impl<I, T> Iterator for Trim<I>
where
    I: Iterator<Item = io::Result<T>>,
    T: FastxItem,
{
    type Item = io::Result<T>;

    fn next(&mut self) -> Option<Self::Item> {
        let mut item = next_item(&mut self.iter, &mut self.done)?;
        if let Ok(t) = &mut item {
            t.trim_reads(&self.spec);
        }
        Some(item)
    }
}

impl<I, T> FusedIterator for Trim<I>
where
    I: Iterator<Item = io::Result<T>>,
    T: FastxItem,
{
}

/// Iterator returned by [`FastxIteratorExt::chunks`].
#[derive(Debug)]
pub struct Chunks<I> {
    iter: I,
    n: usize,
    /// An error met after some items, returned after their chunk.
    pending: Option<io::Error>,
    done: bool,
}

/// Largest capacity reserved up front for one chunk.
const CHUNK_RESERVE: usize = 4096;

impl<I, T> Iterator for Chunks<I>
where
    I: Iterator<Item = io::Result<T>>,
    T: FastxItem,
{
    type Item = io::Result<Vec<T>>;

    fn next(&mut self) -> Option<Self::Item> {
        if let Some(e) = self.pending.take() {
            return Some(Err(e));
        }
        let mut chunk = Vec::with_capacity(self.n.min(CHUNK_RESERVE));
        while chunk.len() < self.n {
            match next_item(&mut self.iter, &mut self.done) {
                Some(Ok(item)) => chunk.push(item),
                Some(Err(e)) if chunk.is_empty() => return Some(Err(e)),
                Some(Err(e)) => {
                    self.pending = Some(e);
                    break;
                },
                None => break,
            }
        }
        (!chunk.is_empty()).then_some(Ok(chunk))
    }
}

impl<I, T> FusedIterator for Chunks<I>
where
    I: Iterator<Item = io::Result<T>>,
    T: FastxItem,
{
}

/// Iterator returned by [`FastxIteratorExt::subsample`].
#[derive(Debug, Clone)]
pub struct Subsample<I> {
    iter: I,
    sampler: Subsampler,
    done: bool,
}

impl<I, T> Iterator for Subsample<I>
where
    I: Iterator<Item = io::Result<T>>,
    T: FastxItem,
{
    type Item = io::Result<T>;

    fn next(&mut self) -> Option<Self::Item> {
        let sampler = &self.sampler;
        next_kept(&mut self.iter, &mut self.done, |item: &T| {
            sampler.keep_name(item.template_name())
        })
    }
}

impl<I, T> FusedIterator for Subsample<I>
where
    I: Iterator<Item = io::Result<T>>,
    T: FastxItem,
{
}

/// Trimming steps applied to a read in a fixed order, by [`FastxIteratorExt::trim`],
/// [`FastxRecord::trim`] and [`FastxRef::trim`].
///
/// The steps run in this order, each on the read the previous step left:
///
/// 1. [`crop`](Self::crop): a fixed number of bases from the 5' and 3' ends (fastp `-f`/`-t`,
///    cutadapt `-u`);
/// 2. [`quality_mott`](Self::quality_mott): cutadapt `-q front,back` quality trimming;
/// 3. [`sliding_window`](Self::sliding_window): Trimmomatic `SLIDINGWINDOW`;
/// 4. [`poly_g`](Self::poly_g): fastp `--trim_poly_g`;
/// 5. [`poly_x`](Self::poly_x): fastp `--trim_poly_x`.
///
/// This is the order fastp applies its trimmers (fixed crop, quality cut, poly-G, adapter,
/// poly-X), and cutadapt's for crop then quality. Steps not set are skipped; the quality steps
/// are also skipped for reads without qualities, or whose qualities differ in length from the
/// sequence. Each step is the `okazaki-seq` trimmer of the same name.
///
/// ```
/// use okazaki::fastx::{FastxRecord, TrimSpec};
///
/// let spec = TrimSpec::new().crop(2, 0).poly_g(10);
/// let mut rec = FastxRecord::new_fasta("r1", "TTACGTACATGGGGGGGGGGGG");
/// rec.trim(&spec);
/// assert_eq!(rec.seq(), b"ACGTACAT");
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct TrimSpec {
    head: usize,
    tail: usize,
    mott: Option<(u8, u8)>,
    window: Option<(usize, f64)>,
    poly_g: Option<usize>,
    poly_x: Option<usize>,
}

impl TrimSpec {
    /// Creates a spec without steps, which keeps every read whole.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            head: 0,
            tail: 0,
            mott: None,
            window: None,
            poly_g: None,
            poly_x: None,
        }
    }

    /// Removes `head` bases from the 5' end and `tail` bases from the 3' end; see
    /// [`okazaki_seq::trim_head_tail`].
    #[must_use]
    pub const fn crop(mut self, head: usize, tail: usize) -> Self {
        self.head = head;
        self.tail = tail;
        self
    }

    /// Quality-trims the 5' end with `cutoff_front` and the 3' end with `cutoff_back` (`0`
    /// disables an end), as `cutadapt -q cutoff_front,cutoff_back` does; see
    /// [`okazaki_seq::trim_quality_mott`].
    #[must_use]
    pub const fn quality_mott(mut self, cutoff_front: u8, cutoff_back: u8) -> Self {
        self.mott = Some((cutoff_front, cutoff_back));
        self
    }

    /// Cuts the read at the first window of `window` bases whose mean Phred score is below
    /// `min_mean_quality`, as Trimmomatic `SLIDINGWINDOW:window:min_mean_quality` does; a read
    /// whose first window fails is trimmed to nothing. See
    /// [`okazaki_seq::trim_quality_window`].
    #[must_use]
    pub const fn sliding_window(mut self, window: usize, min_mean_quality: f64) -> Self {
        self.window = Some((window, min_mean_quality));
        self
    }

    /// Trims a 3' poly-G tail of at least `min_len` bases (fastp's default is 10); see
    /// [`okazaki_seq::trim_poly_g`].
    #[must_use]
    pub const fn poly_g(mut self, min_len: usize) -> Self {
        self.poly_g = Some(min_len);
        self
    }

    /// Trims a 3' homopolymer tail of any base of at least `min_len` bases (fastp's default
    /// is 10); see [`okazaki_seq::trim_poly_x`].
    #[must_use]
    pub const fn poly_x(mut self, min_len: usize) -> Self {
        self.poly_x = Some(min_len);
        self
    }

    /// Returns the half-open range of `seq` (and `qual`) the steps keep.
    #[must_use]
    pub fn range(&self, seq: &[u8], qual: Option<&[u8]>) -> Range<usize> {
        let qual = qual.filter(|q| q.len() == seq.len());
        let mut r = okazaki_seq::trim_head_tail(seq.len(), self.head, self.tail);
        if let (Some((front, back)), Some(q)) = (self.mott, qual) {
            r = narrow(
                &r,
                okazaki_seq::trim_quality_mott(&q[r.clone()], front, back),
            );
        }
        if let (Some((window, min)), Some(q)) = (self.window, qual) {
            r = narrow(
                &r,
                okazaki_seq::trim_quality_window(&q[r.clone()], window, min),
            );
        }
        if let Some(min_len) = self.poly_g {
            r = narrow(&r, okazaki_seq::trim_poly_g(&seq[r.clone()], min_len));
        }
        if let Some(min_len) = self.poly_x {
            r = narrow(&r, okazaki_seq::trim_poly_x(&seq[r.clone()], min_len));
        }
        r
    }
}

/// Maps `inner`, a range within `outer`, back to the coordinates of the whole read.
#[inline]
fn narrow(outer: &Range<usize>, inner: Range<usize>) -> Range<usize> {
    outer.start + inner.start..outer.start + inner.end
}

/// Keeps or drops templates by a hash of their read name, as `samtools view --subsample` does.
///
/// The name is reduced to its identifier without a `/1` or `/2` suffix (see
/// [`normalize_read_id`]), which is the BAM read name `samtools import` gives the read. As in
/// samtools, the name is hashed with htslib's X31 string hash, XORed with the seed, and mixed
/// with the Wang integer hash; the template is kept when the low 24 bits of the hash, divided by
/// 2^24, are below `fraction`. A nonzero seed is first replaced by the first `rand()` after
/// `srand(seed)` in glibc, as samtools on Linux does, so `Subsampler::new(f, s)` keeps exactly
/// the reads `samtools view --subsample f --subsample-seed s` keeps there. One difference:
/// `fraction` 0 keeps nothing, where samtools treats `--subsample 0` as no subsampling.
///
/// `seqtk sample` and `rasusa` choose reads by position with a seeded random stream instead, so
/// their samples differ from this one; they keep mates together only when R1 and R2 are read in
/// step with the same seed.
///
/// Use it directly on the borrowed paths:
///
/// ```no_run
/// use okazaki::fastx::{self, Subsampler};
///
/// let sampler = Subsampler::new(0.1, 42);
/// let mut kept = 0u64;
/// fastx::open("reads.fq.gz")?.for_each_record(|rec| {
///     kept += u64::from(sampler.keep(rec));
///     Ok(())
/// })?;
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Subsampler {
    fraction: f64,
    key: u32,
}

impl Subsampler {
    /// Creates a sampler keeping about `fraction` of the templates for `seed`.
    ///
    /// # Panics
    ///
    /// Panics if `fraction` is not within `0.0..=1.0`.
    #[must_use]
    pub fn new(fraction: f64, seed: u32) -> Self {
        assert!(
            (0.0..=1.0).contains(&fraction),
            "subsample fraction {fraction} is not within 0.0..=1.0"
        );
        Self {
            fraction,
            key: if seed == 0 { 0 } else { glibc_first_rand(seed) },
        }
    }

    /// Returns `true` if the template of `rec` is kept.
    #[inline]
    #[must_use]
    pub fn keep<'a>(&self, rec: impl Into<FastxRef<'a>>) -> bool {
        self.keep_name(rec.into().name())
    }

    /// Returns `true` if the template named `name` (a header, an identifier or a BAM read
    /// name) is kept.
    #[must_use]
    pub fn keep_name(&self, name: &[u8]) -> bool {
        let k = wang_hash(x31_hash(normalize_read_id(name)) ^ self.key);
        f64::from(k & 0x00ff_ffff) / f64::from(0x0100_0000u32) < self.fraction
    }
}

/// htslib `__ac_X31_hash_string`, with `char` signed as on x86-64, so that bytes from `0x80`
/// are sign-extended as samtools built for x86-64 does (on aarch64, where `char` is unsigned,
/// samtools hashes such names differently).
fn x31_hash(s: &[u8]) -> u32 {
    let widen = |b: u8| i32::from(b.cast_signed()).cast_unsigned();
    let Some((&first, rest)) = s.split_first() else {
        return 0;
    };
    rest.iter().fold(widen(first), |h, &b| {
        (h << 5).wrapping_sub(h).wrapping_add(widen(b))
    })
}

/// htslib `__ac_Wang_hash`.
fn wang_hash(mut key: u32) -> u32 {
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^= key >> 16;
    key
}

/// The first value of glibc `rand()` after `srand(seed)`: the additive feedback generator of
/// `random_r` with 31 words of state, seeded by `srandom_r`, after its 310 discarded outputs.
fn glibc_first_rand(seed: u32) -> u32 {
    const DEG: usize = 31;
    const SEP: usize = 3;
    let seed = if seed == 0 { 1 } else { seed };
    let mut state = [0i32; DEG];
    // `srandom_r` keeps the seed and the state words in `int32_t`.
    let mut word = seed as i32;
    state[0] = word;
    for slot in &mut state[1..] {
        let (hi, lo) = (i64::from(word) / 127_773, i64::from(word) % 127_773);
        let mut next = 16_807 * lo - 2_836 * hi;
        if next < 0 {
            next += 2_147_483_647;
        }
        word = next as i32;
        *slot = word;
    }
    let (mut front, mut rear) = (SEP, 0);
    let mut out = 0;
    for _ in 0..=10 * DEG {
        let val = (state[front] as u32).wrapping_add(state[rear] as u32);
        state[front] = val as i32;
        out = val >> 1;
        front = (front + 1) % DEG;
        rear = (rear + 1) % DEG;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn glibc_rand_matches_libc() {
        // `srand(seed); rand()` in glibc 2.x, through Python ctypes.
        for (seed, first) in [
            (1, 1_804_289_383),
            (7, 1_045_618_677),
            (11, 1_989_311_423),
            (42, 71_876_166),
            (2_147_483_647, 1_065_668_062),
            (2_147_483_648, 1_336_741_213),
            (2_147_483_653, 902_410_239),
            (u32::MAX, 254_925_627),
        ] {
            assert_eq!(glibc_first_rand(seed), first, "seed {seed}");
        }
        assert_eq!(glibc_first_rand(0), glibc_first_rand(1));
    }
}
