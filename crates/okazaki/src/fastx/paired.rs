//! Paired, interleaved and multi-file readers that keep records of one read together.

use std::io;
use std::iter::FusedIterator;
use std::path::Path;

use super::reader::{FastxReader, ReaderBuilder};
use super::record::{FastxRecord, normalize_read_id, normalize_segment_id};

impl ReaderBuilder {
    /// Opens two files read in step (R1 and R2) and builds a [`PairedFastxReader`] over them.
    ///
    /// # Errors
    ///
    /// As for [`build_from_path`](Self::build_from_path), for either file.
    pub fn build_paired(
        self,
        r1: impl AsRef<Path>,
        r2: impl AsRef<Path>,
    ) -> io::Result<PairedFastxReader> {
        let (r1, r2) = (r1.as_ref(), r2.as_ref());
        let check_names = self.check_names;
        let readers = [self.clone().build_from_path(r1)?, self.build_from_path(r2)?];
        let labels = [label("R1", r1), label("R2", r2)];
        same_format(&readers, &labels)?;
        Ok(PairedFastxReader {
            check_names,
            readers,
            labels,
            pairs: 0,
            done: false,
        })
    }

    /// Opens one file whose records alternate between R1 and R2 and builds an
    /// [`InterleavedFastxReader`] over it.
    ///
    /// # Errors
    ///
    /// As for [`build_from_path`](Self::build_from_path).
    pub fn build_interleaved(self, path: impl AsRef<Path>) -> io::Result<InterleavedFastxReader> {
        let path = path.as_ref();
        Ok(InterleavedFastxReader {
            check_names: self.check_names,
            inner: self.build_from_path(path)?,
            label: path.display().to_string(),
            pairs: 0,
            done: false,
        })
    }

    /// Opens files read in step (such as R1, R2, I1 and I2) and builds a [`MultiFastxReader`]
    /// over them.
    ///
    /// # Errors
    ///
    /// As for [`build_from_path`](Self::build_from_path), for any file.
    pub fn build_multi<P: AsRef<Path>>(
        self,
        paths: impl IntoIterator<Item = P>,
    ) -> io::Result<MultiFastxReader> {
        let mut readers = Vec::new();
        let mut labels = Vec::new();
        for (i, p) in paths.into_iter().enumerate() {
            let p = p.as_ref();
            readers.push(self.clone().build_from_path(p)?);
            labels.push(label(&format!("input {}", i + 1), p));
        }
        same_format(&readers, &labels)?;
        Ok(MultiFastxReader {
            readers,
            labels,
            check_names: self.check_names,
            records: 0,
            done: false,
        })
    }
}

/// Rejects inputs read in step whose record formats differ, such as FASTQ R1 with FASTA R2.
/// Empty inputs have no format of their own and are left to the record-count check.
fn same_format(readers: &[FastxReader], labels: &[String]) -> io::Result<()> {
    let mut with_records = readers
        .iter()
        .enumerate()
        .filter(|(_, r)| !r.is_empty_input());
    let Some((first_idx, first)) = with_records.next() else {
        return Ok(());
    };
    match with_records.find(|(_, r)| r.format() != first.format()) {
        Some((i, other)) => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "inputs read in step have different formats: {} is {:?}, {} is {:?}",
                labels[first_idx],
                first.format(),
                labels[i],
                other.format()
            ),
        )),
        None => Ok(()),
    }
}

fn label(role: &str, path: &Path) -> String {
    format!("{role} ({})", path.display())
}

fn unequal_counts(ended: &str, longer: &str, complete: u64) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "inputs hold different numbers of records: {ended} ends after {complete} records, \
             {longer} has more"
        ),
    )
}

fn name_mismatch(what: &str, n: u64, a: &FastxRecord, b: &FastxRecord) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "{what} {n} has different read names: {} and {}",
            a.id_str(),
            b.id_str()
        ),
    )
}

/// Reader of two files read in step (R1 and R2), yielding `(r1, r2)` pairs.
///
/// Built by [`open_paired`](super::open_paired) or [`ReaderBuilder::build_paired`]. Unless
/// name checking is turned off with [`ReaderBuilder::set_check_names`], mates must have the same
/// identifier after removing a trailing `/1` or `/2` (see [`normalize_read_id`]). Files with
/// different numbers of records fail when the shorter one ends. The iterator ends after the
/// first error.
#[derive(Debug)]
pub struct PairedFastxReader {
    readers: [FastxReader; 2],
    labels: [String; 2],
    check_names: bool,
    pairs: u64,
    done: bool,
}

impl PairedFastxReader {
    /// Returns `true` if either file is BGZF that ended without the BGZF end-of-file marker
    /// block; see [`FastxReader::eof_block_missing`].
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        self.readers.iter().any(FastxReader::eof_block_missing)
    }

    /// Reads the next pair into `r1` and `r2`, reusing their buffers, and returns `Ok(false)`
    /// at the end of both files or after an error.
    ///
    /// # Errors
    ///
    /// Returns any error from either reader, and [`io::ErrorKind::InvalidData`] if the files
    /// hold different numbers of records or mate names differ.
    pub fn read_pair(&mut self, r1: &mut FastxRecord, r2: &mut FastxRecord) -> io::Result<bool> {
        if self.done {
            return Ok(false);
        }
        let res = self.read_pair_inner(r1, r2);
        if !matches!(res, Ok(true)) {
            self.done = true;
        }
        res
    }

    fn read_pair_inner(&mut self, r1: &mut FastxRecord, r2: &mut FastxRecord) -> io::Result<bool> {
        let [a, b] = &mut self.readers;
        let got1 = a.read_record(r1)?;
        let got2 = b.read_record(r2)?;
        match (got1, got2) {
            (false, false) => Ok(false),
            (true, false) => Err(unequal_counts(&self.labels[1], &self.labels[0], self.pairs)),
            (false, true) => Err(unequal_counts(&self.labels[0], &self.labels[1], self.pairs)),
            (true, true) => {
                self.pairs += 1;
                if self.check_names && normalize_read_id(r1.name()) != normalize_read_id(r2.name())
                {
                    return Err(name_mismatch("read pair", self.pairs, r1, r2));
                }
                Ok(true)
            },
        }
    }
}

impl Iterator for PairedFastxReader {
    type Item = io::Result<(FastxRecord, FastxRecord)>;

    fn next(&mut self) -> Option<Self::Item> {
        let (mut r1, mut r2) = (FastxRecord::default(), FastxRecord::default());
        match self.read_pair(&mut r1, &mut r2) {
            Ok(true) => Some(Ok((r1, r2))),
            Ok(false) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

impl FusedIterator for PairedFastxReader {}

/// Reader of one file whose records alternate between R1 and R2, yielding `(r1, r2)` pairs.
///
/// Built by [`open_interleaved`](super::open_interleaved) or
/// [`ReaderBuilder::build_interleaved`]. Names are checked as for [`PairedFastxReader`]; an odd
/// number of records fails at the last one. The iterator ends after the first error.
#[derive(Debug)]
pub struct InterleavedFastxReader {
    inner: FastxReader,
    label: String,
    check_names: bool,
    pairs: u64,
    done: bool,
}

impl InterleavedFastxReader {
    /// Returns `true` if the input is BGZF that ended without the BGZF end-of-file marker block;
    /// see [`FastxReader::eof_block_missing`].
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        self.inner.eof_block_missing()
    }

    /// Reads the next pair into `r1` and `r2`, reusing their buffers, and returns `Ok(false)`
    /// at the end of the input or after an error.
    ///
    /// # Errors
    ///
    /// Returns any error from the reader, and [`io::ErrorKind::InvalidData`] for an unpaired
    /// last record or mate names that differ.
    pub fn read_pair(&mut self, r1: &mut FastxRecord, r2: &mut FastxRecord) -> io::Result<bool> {
        if self.done {
            return Ok(false);
        }
        let res = self.read_pair_inner(r1, r2);
        if !matches!(res, Ok(true)) {
            self.done = true;
        }
        res
    }

    fn read_pair_inner(&mut self, r1: &mut FastxRecord, r2: &mut FastxRecord) -> io::Result<bool> {
        if !self.inner.read_record(r1)? {
            return Ok(false);
        }
        if !self.inner.read_record(r2)? {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "interleaved input {} ends with an unpaired record after {} pairs",
                    self.label, self.pairs
                ),
            ));
        }
        self.pairs += 1;
        if self.check_names && normalize_read_id(r1.name()) != normalize_read_id(r2.name()) {
            return Err(name_mismatch("read pair", self.pairs, r1, r2));
        }
        Ok(true)
    }
}

impl Iterator for InterleavedFastxReader {
    type Item = io::Result<(FastxRecord, FastxRecord)>;

    fn next(&mut self) -> Option<Self::Item> {
        let (mut r1, mut r2) = (FastxRecord::default(), FastxRecord::default());
        match self.read_pair(&mut r1, &mut r2) {
            Ok(true) => Some(Ok((r1, r2))),
            Ok(false) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

impl FusedIterator for InterleavedFastxReader {}

/// Reader of several files read in step (such as R1, R2, I1 and I2), yielding one record per
/// file.
///
/// Built by [`open_multi`](super::open_multi) or [`ReaderBuilder::build_multi`]. Unless name
/// checking is turned off, every record must have the identifier of the first file's record
/// after removing a trailing `/1` to `/9`. Files with different numbers of records fail when
/// the first one ends. The iterator ends after the first error.
#[derive(Debug)]
pub struct MultiFastxReader {
    readers: Vec<FastxReader>,
    labels: Vec<String>,
    check_names: bool,
    records: u64,
    done: bool,
}

impl MultiFastxReader {
    /// Returns `true` if any of the files is BGZF that ended without the BGZF end-of-file
    /// marker block; see [`FastxReader::eof_block_missing`].
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        self.readers.iter().any(FastxReader::eof_block_missing)
    }

    /// Number of files.
    #[must_use]
    pub fn len(&self) -> usize {
        self.readers.len()
    }

    /// Returns `true` if there are no files.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.readers.is_empty()
    }

    /// Reads the next record of every file into `dst` (resized to the number of files, reusing
    /// its records) and returns `Ok(false)` at the end of all files or after an error.
    ///
    /// # Errors
    ///
    /// Returns any error from a reader, and [`io::ErrorKind::InvalidData`] if the files hold
    /// different numbers of records or read names differ.
    pub fn read_tuple(&mut self, dst: &mut Vec<FastxRecord>) -> io::Result<bool> {
        if self.done || self.readers.is_empty() {
            return Ok(false);
        }
        let res = self.read_tuple_inner(dst);
        if !matches!(res, Ok(true)) {
            self.done = true;
        }
        res
    }

    fn read_tuple_inner(&mut self, dst: &mut Vec<FastxRecord>) -> io::Result<bool> {
        dst.resize_with(self.readers.len(), FastxRecord::default);
        let mut ended = None;
        let mut longer = None;
        for (i, (reader, rec)) in self.readers.iter_mut().zip(dst.iter_mut()).enumerate() {
            if reader.read_record(rec)? {
                longer.get_or_insert(i);
            } else {
                ended.get_or_insert(i);
            }
        }
        match (ended, longer) {
            (Some(_), None) => return Ok(false),
            (Some(e), Some(l)) => {
                return Err(unequal_counts(
                    &self.labels[e],
                    &self.labels[l],
                    self.records,
                ));
            },
            _ => {},
        }
        self.records += 1;
        if self.check_names {
            let first = normalize_segment_id(dst[0].name());
            if let Some(other) = dst[1..]
                .iter()
                .find(|r| normalize_segment_id(r.name()) != first)
            {
                return Err(name_mismatch("record", self.records, &dst[0], other));
            }
        }
        Ok(true)
    }
}

impl Iterator for MultiFastxReader {
    type Item = io::Result<Vec<FastxRecord>>;

    fn next(&mut self) -> Option<Self::Item> {
        let mut out = Vec::with_capacity(self.readers.len());
        match self.read_tuple(&mut out) {
            Ok(true) => Some(Ok(out)),
            Ok(false) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

impl FusedIterator for MultiFastxReader {}
