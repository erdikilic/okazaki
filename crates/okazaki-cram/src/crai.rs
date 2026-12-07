//! CRAM index (`.crai`).
//!
//! A CRAI file is gzip-compressed text with one line per slice and reference sequence: the
//! reference id, alignment start, alignment span, byte offset of the container, byte offset of
//! the slice from the start of the container payload, and slice size, separated by tabs.
//!
//! [`Writer`](crate::Writer) builds the index of the file it writes; [`Index::build`]
//! indexes an existing file.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::Path;

use crate::num::invalid_data;
use crate::reader::Reader;
use crate::reference::ReferenceSource;

/// One line of a CRAI index: the reference range of the records of one slice on one
/// reference, and the location of the slice in the CRAM file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct Record {
    /// Reference sequence id, or `-1` for unmapped records.
    pub reference_id: i32,
    /// First reference position (1-based) covered by the slice on this reference.
    pub alignment_start: i64,
    /// Number of reference positions covered.
    pub alignment_span: i64,
    /// Byte offset of the container in the CRAM file.
    pub container_offset: u64,
    /// Byte offset of the slice from the start of the container payload (a landmark).
    pub slice_offset: u64,
    /// Size of the slice in bytes.
    pub slice_size: u64,
}

/// A CRAI index: one [`Record`] per slice and reference, in file order, as `samtools index`
/// writes it for CRAM files.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Index {
    records: Vec<Record>,
}

impl Index {
    /// Reads an index from a `.crai` file.
    ///
    /// # Errors
    ///
    /// As for [`Index::read`], and any error opening the file.
    pub fn read_from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::read(File::open(path)?)
    }

    /// Reads a gzip-compressed index. Uncompressed text is accepted as well.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for malformed lines and any read or
    /// decompression error.
    pub fn read<R: Read>(reader: R) -> io::Result<Self> {
        let mut reader = BufReader::new(reader);
        let gzip = reader.fill_buf()?.starts_with(&[0x1f, 0x8b]);
        let text: Box<dyn BufRead> = if gzip {
            Box::new(BufReader::new(flate2::bufread::MultiGzDecoder::new(reader)))
        } else {
            Box::new(reader)
        };
        let mut records = Vec::new();
        for line in text.lines() {
            let line = line?;
            if line.trim().is_empty() {
                continue;
            }
            records.push(parse_line(&line)?);
        }
        Ok(Self { records })
    }

    /// Indexes a CRAM file read from `reader`.
    ///
    /// Slices of a single reference get one line from their slice header. Slices that hold
    /// records of several references get one line per reference, from the decoded records;
    /// decoding them needs `reference` when the file was written against an external reference.
    /// The lines match those of the index built by [`Writer`](crate::Writer).
    ///
    /// # Errors
    ///
    /// As for [`Reader::read_header`] and [`Reader::read_record`].
    pub fn build<R: Read>(
        reader: R,
        reference: Option<Box<dyn ReferenceSource>>,
    ) -> io::Result<Self> {
        let mut reader = Reader::new(Counting {
            inner: reader,
            position: 0,
        });
        reader.read_header()?;
        if let Some(reference) = reference {
            reader.set_reference(reference);
        }
        let mut records = Vec::new();
        loop {
            let container_offset = reader.get_ref().position;
            let Some(container) = reader.read_any_container()? else {
                break;
            };
            if !container.has_records() {
                continue;
            }
            let compression = container.compression_header()?;
            let landmarks = &container.header.landmarks;
            for (i, &landmark) in landmarks.iter().enumerate() {
                let end = landmarks
                    .get(i + 1)
                    .copied()
                    .unwrap_or_else(|| container.payload_len());
                let slice = container.slice_at(landmark)?;
                let mut line = |reference_id: i32, alignment_start: i64, alignment_span: i64| {
                    records.push(Record {
                        reference_id,
                        alignment_start,
                        alignment_span,
                        container_offset,
                        slice_offset: landmark as u64,
                        slice_size: end.saturating_sub(landmark) as u64,
                    });
                };
                let h = &slice.header;
                if h.reference_id != -2 {
                    line(
                        h.reference_id,
                        i64::from(h.alignment_start),
                        i64::from(h.alignment_span),
                    );
                    continue;
                }
                let mut decoded = Vec::new();
                reader.decode_slice(&compression, &slice, &mut decoded)?;
                // Range per reference id; a start of 0 means no positioned record.
                let mut ranges: std::collections::BTreeMap<i32, (i64, i64)> =
                    std::collections::BTreeMap::new();
                for r in &decoded {
                    let id = r.reference_id.map_or(-1, |i| i as i32);
                    let e = ranges.entry(id).or_insert((0, 0));
                    if let (Some(_), Some(start)) = (r.reference_id, r.alignment_start) {
                        let start = i64::from(start);
                        let end =
                            i64::from(r.alignment_end().unwrap_or(r.alignment_start.unwrap_or(0)));
                        if e.0 == 0 || start < e.0 {
                            e.0 = start;
                        }
                        e.1 = e.1.max(end);
                    }
                }
                for (id, (start, end)) in ranges {
                    let (start, span) = if id < 0 || start == 0 {
                        (0, 0)
                    } else {
                        (start, end - start + 1)
                    };
                    line(id, start, span);
                }
            }
        }
        Ok(Self { records })
    }

    /// Creates an index from its lines.
    pub fn from_records(records: Vec<Record>) -> Self {
        Self { records }
    }

    /// Writes the index as gzip-compressed text, the `.crai` format.
    ///
    /// # Errors
    ///
    /// Returns any write error.
    pub fn write<W: Write>(&self, writer: W) -> io::Result<()> {
        let mut gz = flate2::write::GzEncoder::new(writer, flate2::Compression::default());
        for r in &self.records {
            writeln!(
                gz,
                "{}\t{}\t{}\t{}\t{}\t{}",
                r.reference_id,
                r.alignment_start,
                r.alignment_span,
                r.container_offset,
                r.slice_offset,
                r.slice_size
            )?;
        }
        gz.finish()?.flush()
    }

    /// Writes the index to a `.crai` file; see [`Index::write`].
    ///
    /// # Errors
    ///
    /// Returns any error creating or writing the file.
    pub fn write_to_path(&self, path: impl AsRef<Path>) -> io::Result<()> {
        self.write(io::BufWriter::new(File::create(path)?))
    }

    /// Returns the index lines in file order.
    pub fn records(&self) -> &[Record] {
        &self.records
    }

    /// Returns the lines whose slices may contain records overlapping `start..=end` (1-based,
    /// inclusive) on reference `reference_id`.
    pub fn query(
        &self,
        reference_id: usize,
        start: u32,
        end: u32,
    ) -> impl Iterator<Item = &Record> + '_ {
        let (start, end) = (i64::from(start), i64::from(end));
        self.records.iter().filter(move |r| {
            usize::try_from(r.reference_id).ok() == Some(reference_id)
                && r.alignment_start <= end
                && r.alignment_start.saturating_add(r.alignment_span.max(1)) > start
        })
    }

    /// Returns the lines of slices holding unplaced unmapped records (reference id `-1`).
    pub fn query_unmapped(&self) -> impl Iterator<Item = &Record> + '_ {
        self.records.iter().filter(|r| r.reference_id == -1)
    }
}

/// A reader that counts the bytes read, for container offsets.
struct Counting<R> {
    inner: R,
    position: u64,
}

impl<R: Read> Read for Counting<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.position += n as u64;
        Ok(n)
    }
}

fn parse_line(line: &str) -> io::Result<Record> {
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() != 6 {
        return Err(invalid_data(format!(
            "CRAI line does not have 6 fields: {line:?}"
        )));
    }
    let int = |i: usize| -> io::Result<i64> {
        fields[i]
            .trim()
            .parse::<i64>()
            .map_err(|_| invalid_data(format!("invalid number in CRAI line: {line:?}")))
    };
    let uint = |i: usize| -> io::Result<u64> {
        u64::try_from(int(i)?)
            .map_err(|_| invalid_data(format!("negative offset in CRAI line: {line:?}")))
    };
    Ok(Record {
        reference_id: i32::try_from(int(0)?)
            .map_err(|_| invalid_data(format!("invalid reference id in CRAI line: {line:?}")))?,
        alignment_start: int(1)?,
        alignment_span: int(2)?,
        container_offset: uint(3)?,
        slice_offset: uint(4)?,
        slice_size: uint(5)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_plain_and_queries() {
        let text =
            b"0\t1\t100\t500\t200\t1000\n0\t101\t50\t1700\t200\t800\n-1\t0\t1\t2600\t200\t90\n";
        let index = Index::read(&text[..]).unwrap();
        assert_eq!(index.records().len(), 3);
        assert_eq!(index.records()[2].reference_id, -1);
        let hits: Vec<u64> = index
            .query(0, 120, 130)
            .map(|r| r.container_offset)
            .collect();
        assert_eq!(hits, [1700]);
        let hits: Vec<u64> = index
            .query(0, 90, 101)
            .map(|r| r.container_offset)
            .collect();
        assert_eq!(hits, [500, 1700]);
        let unmapped: Vec<u64> = index.query_unmapped().map(|r| r.container_offset).collect();
        assert_eq!(unmapped, [2600]);
        assert!(Index::read(&b"0\t1\t2\n"[..]).is_err());
    }

    #[test]
    fn query_saturates_extreme_alignment_span() {
        let index = Index::from_records(vec![Record {
            reference_id: 0,
            alignment_start: i64::MAX - 5,
            alignment_span: 100,
            container_offset: 0,
            slice_offset: 0,
            slice_size: 10,
        }]);
        assert_eq!(index.query(0, 1, 100).count(), 0);
    }
}
