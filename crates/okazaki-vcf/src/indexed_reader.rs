//! Unified indexed VCF reader supporting both tabix (`.tbi`) and CSI (`.csi`) indexes.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufReader, Read, Seek};
use std::path::{Path, PathBuf};

use okazaki_bgzf::VirtualPosition;
use okazaki_core::{Region, TryIntoRegion};
use okazaki_csi::merge_chunks;

use crate::compression::EofBlockCheck;
use crate::csi;
use crate::header::Header;
use crate::indexing::{FORMAT_VCF, merge_intervals};
use crate::reader::Reader as VcfReader;
use crate::tabix::{self, MultiQuery, Query};

/// Index backing a VCF [`IndexedReader`]: either tabix (`.tbi`) or CSI (`.csi`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum VcfIndex {
    /// A tabix (`.tbi`) index.
    Tabix(tabix::Index),
    /// A CSI (`.csi`) index.
    Csi(csi::Index),
}

/// Reads BGZF-compressed VCF text records overlapping one or more regions, using either a tabix
/// (`.tbi`) or CSI (`.csi`) index.
///
/// [`IndexedReader::from_path`] automatically looks for `<path>.tbi` and falls back to
/// `<path>.csi`. For a `.csi` index built with tabix auxiliary metadata (such as from
/// [`csi::build_from_vcf`], `bcftools index -c`, or `tabix -C`), contig names are read directly
/// from the auxiliary data; for a `.csi` index with empty auxiliary data, contig names are
/// resolved from the VCF header (`##contig` definitions).
#[derive(Debug)]
pub struct IndexedReader<R> {
    reader: VcfReader<okazaki_bgzf::Reader<R>>,
    index: VcfIndex,
    /// Mapping from sequence name to index reference ID (`tid`).
    ///
    /// Populated immediately for `.tbi` indexes and `.csi` indexes with tabix auxiliary data;
    /// lazily populated from the VCF header for `.csi` indexes with empty auxiliary data.
    names: Option<HashMap<String, usize>>,
    /// Comment/header prefix byte (typically `b'#'`).
    meta: u8,
    eof: EofBlockCheck,
}

fn with_appended_extension(path: &Path, ext: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(ext);
    PathBuf::from(s)
}

impl IndexedReader<BufReader<File>> {
    /// Opens a BGZF-compressed VCF file and auto-detects its index, checking `<path>.tbi` first
    /// and then `<path>.csi`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::NotFound`] if neither `<path>.tbi` nor `<path>.csi` exists, or
    /// any error from opening or parsing the file or index.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let tbi = with_appended_extension(path, ".tbi");
        if tbi.exists() {
            return Self::from_path_with_tbi(path, tbi);
        }
        let csi = with_appended_extension(path, ".csi");
        if csi.exists() {
            return Self::from_path_with_csi(path, csi);
        }
        Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!(
                "no tabix (.tbi) or CSI (.csi) index found for {}",
                path.display()
            ),
        ))
    }

    /// Opens a BGZF-compressed VCF file with the tabix index at `tbi_path`.
    ///
    /// # Errors
    ///
    /// Returns an error if either file cannot be opened or if the index is invalid or not for VCF.
    pub fn from_path_with_tbi(
        path: impl AsRef<Path>,
        tbi_path: impl AsRef<Path>,
    ) -> io::Result<Self> {
        let index = tabix::Index::read_from_path(tbi_path)?;
        let file = BufReader::new(File::open(path)?);
        let mut reader = Self::with_tabix(file, index)?;
        reader.eof.check(reader.reader.get_mut().get_mut())?;
        Ok(reader)
    }

    /// Opens a BGZF-compressed VCF file with the CSI index at `csi_path`.
    ///
    /// # Errors
    ///
    /// Returns an error if either file cannot be opened or if the index is invalid or has
    /// non-VCF tabix auxiliary data.
    pub fn from_path_with_csi(
        path: impl AsRef<Path>,
        csi_path: impl AsRef<Path>,
    ) -> io::Result<Self> {
        let index = csi::Index::read_from_path(csi_path)?;
        let file = BufReader::new(File::open(path)?);
        let mut reader = Self::with_csi(file, index)?;
        reader.eof.check(reader.reader.get_mut().get_mut())?;
        Ok(reader)
    }
}

impl<R> IndexedReader<R> {
    /// Creates an indexed VCF reader over BGZF input `inner` and a tabix (`.tbi`) index.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] if the tabix index is not for VCF.
    pub fn with_tabix(inner: R, index: tabix::Index) -> io::Result<Self> {
        if index.format & 0xffff != FORMAT_VCF {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("tabix index format {} is not VCF", index.format),
            ));
        }
        let meta = index.meta;
        let names = index
            .names
            .iter()
            .enumerate()
            .map(|(i, n)| (n.clone(), i))
            .collect();
        Ok(Self {
            reader: VcfReader::new(okazaki_bgzf::Reader::new(inner)),
            index: VcfIndex::Tabix(index),
            names: Some(names),
            meta,
            eof: EofBlockCheck::default(),
        })
    }

    /// Creates an indexed VCF reader over BGZF input `inner` and a CSI (`.csi`) index.
    ///
    /// If `index` contains tabix auxiliary data (as produced by [`csi::build_from_vcf`]), its
    /// format must be VCF and its sequence names are used directly. If `index` has empty
    /// auxiliary data, sequence names are resolved from the VCF header's `##contig` lines.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the CSI auxiliary data is malformed, or
    /// [`io::ErrorKind::Unsupported`] if the auxiliary data describes a non-VCF format.
    pub fn with_csi(inner: R, index: csi::Index) -> io::Result<Self> {
        let (names, meta) = match csi::layout(&index)? {
            Some((config, seq_names)) => {
                if config.format & 0xffff != FORMAT_VCF {
                    return Err(io::Error::new(
                        io::ErrorKind::Unsupported,
                        format!("CSI auxiliary format {} is not VCF", config.format),
                    ));
                }
                if seq_names.len() != index.references.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "CSI auxiliary data has {} sequence names, index has {} references",
                            seq_names.len(),
                            index.references.len()
                        ),
                    ));
                }
                let map = seq_names
                    .into_iter()
                    .enumerate()
                    .map(|(i, n)| (n, i))
                    .collect();
                (Some(map), config.meta)
            },
            None => (None, b'#'),
        };
        Ok(Self {
            reader: VcfReader::new(okazaki_bgzf::Reader::new(inner)),
            index: VcfIndex::Csi(index),
            names,
            meta,
            eof: EofBlockCheck::default(),
        })
    }

    /// Returns the underlying index (`.tbi` or `.csi`).
    pub fn index(&self) -> &VcfIndex {
        &self.index
    }

    /// Returns `true` if the file does not end with the BGZF end-of-file marker block.
    ///
    /// The file is checked once, when a path constructor opens it, or else by the first
    /// [`read_header`](Self::read_header) or query, by comparing its last 28 bytes with the
    /// marker as htslib's `bgzf_check_EOF` does; this is `false` before that. Such a file is read
    /// by default, as bcftools reads it with the warning "No BGZF EOF marker; file may be
    /// truncated"; [`set_require_eof_block(true)`](Self::set_require_eof_block) makes it an
    /// error.
    pub fn eof_block_missing(&self) -> bool {
        self.eof.missing()
    }

    /// Sets whether the file must end with the BGZF end-of-file marker block (default `false`).
    /// With `true`, [`read_header`](Self::read_header) and the queries fail with
    /// [`io::ErrorKind::UnexpectedEof`] for a file without it.
    pub fn set_require_eof_block(&mut self, require: bool) {
        self.eof.set_require(require);
    }

    /// Returns a shared reference to the underlying VCF reader.
    pub fn get_ref(&self) -> &VcfReader<okazaki_bgzf::Reader<R>> {
        &self.reader
    }

    /// Returns a mutable reference to the underlying VCF reader.
    pub fn get_mut(&mut self) -> &mut VcfReader<okazaki_bgzf::Reader<R>> {
        &mut self.reader
    }

    /// Consumes the indexed reader and returns the underlying VCF reader.
    pub fn into_inner(self) -> VcfReader<okazaki_bgzf::Reader<R>> {
        self.reader
    }
}

impl<R: Read + Seek> IndexedReader<R> {
    /// Seeks to the start of the BGZF stream and reads the VCF header.
    ///
    /// For CSI indexes without tabix auxiliary data, this also populates the contig-name map from
    /// the header's `##contig` definitions.
    ///
    /// # Errors
    ///
    /// Returns an error if seeking fails or the VCF header is malformed.
    pub fn read_header(&mut self) -> io::Result<Header> {
        self.eof.check(self.reader.get_mut().get_mut())?;
        self.reader
            .get_mut()
            .seek_to_virtual_position(VirtualPosition::MIN)?;
        let header = self.reader.read_header()?;
        if self.names.is_none() {
            let map = header
                .contig_dictionary()?
                .into_iter()
                .map(|(tid, name)| (name, tid))
                .collect();
            self.names = Some(map);
        }
        Ok(header)
    }

    fn ensure_names(&mut self) -> io::Result<&HashMap<String, usize>> {
        if self.names.is_none() {
            let _ = self.read_header()?;
        }
        Ok(self
            .names
            .as_ref()
            .expect("read_header populates contig map"))
    }

    fn query_chunks_for(&self, ref_id: usize, start: u64, end: u64) -> Vec<okazaki_csi::Chunk> {
        match &self.index {
            VcfIndex::Tabix(tbi) => tbi.query_chunks(ref_id, start, end),
            VcfIndex::Csi(csi) => csi.query_chunks(ref_id, start, end),
        }
    }

    /// Returns an iterator over VCF records overlapping `region`, in file order.
    ///
    /// A contig absent from the index yields no records.
    ///
    /// `region` is a [`Region`] or a region string such as `"chr1:100-200"`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `region` is a string that is not a valid region,
    /// an error if the VCF header must be read (for a CSI index without auxiliary data) and reading
    /// fails, or the end-of-file check error of [`set_require_eof_block`](Self::set_require_eof_block). The iterator yields errors
    /// if seeking, reading, or parsing a record fails.
    pub fn query(&mut self, region: impl TryIntoRegion) -> io::Result<Query<'_, R>> {
        let region = &region.try_into_region()?;
        self.eof.check(self.reader.get_mut().get_mut())?;
        let ref_id = self.ensure_names()?.get(region.name()).copied();
        let (start, end) = region.to_zero_based();
        let chunks = match ref_id {
            Some(id) => self.query_chunks_for(id, start, end),
            None => Vec::new(),
        };
        Ok(Query::new(
            &mut self.reader,
            region.name().to_owned(),
            self.meta,
            start,
            end,
            chunks,
        ))
    }

    /// Returns an iterator over VCF records overlapping any region in `regions`, in file order
    /// and without duplicates.
    ///
    /// Candidate BGZF chunks from all regions are merged into monotonically ordered disjoint
    /// chunks so each record is read at most once even when a long variant spans multiple
    /// queried regions or regions overlap.
    ///
    /// # Errors
    ///
    /// Returns an error if the VCF header must be read (for a CSI index without auxiliary data)
    /// and reading fails. The iterator yields errors if seeking, reading, or parsing a record
    /// fails.
    pub fn query_regions(&mut self, regions: &[Region]) -> io::Result<MultiQuery<'_, R>> {
        self.eof.check(self.reader.get_mut().get_mut())?;
        let mut ref_ids: HashMap<String, usize> = HashMap::new();
        let mut raw_intervals = Vec::with_capacity(regions.len());
        let mut raw_chunks = Vec::new();
        if !regions.is_empty() {
            let names = self.ensure_names()?;
            let mut resolved = Vec::with_capacity(regions.len());
            for region in regions {
                if let Some(&id) = names.get(region.name()) {
                    let (start, end) = region.to_zero_based();
                    ref_ids.entry(region.name().to_owned()).or_insert(id);
                    resolved.push((id, start, end));
                }
            }
            for (id, start, end) in resolved {
                raw_intervals.push((id, start, end));
                raw_chunks.extend(self.query_chunks_for(id, start, end));
            }
        }
        let intervals = merge_intervals(raw_intervals);
        let chunks = merge_chunks(raw_chunks);
        Ok(MultiQuery::new(
            &mut self.reader,
            ref_ids,
            self.meta,
            intervals,
            chunks,
        ))
    }
}

#[cfg(test)]
mod tests {
    use std::io::{Cursor, Write};

    use okazaki_bgzf::{CompressionLevel, Writer as BgzfWriter};
    use okazaki_csi::{Bin, Chunk, ReferenceIndex};

    use super::*;

    #[test]
    fn csi_without_aux_uses_header_contig_idx() {
        let vcf = "\
##fileformat=VCFv4.3
##contig=<ID=chrA,length=1000,IDX=2>
##contig=<ID=chrB,length=1000,IDX=0>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chrA\t100\tv1\tA\tG\t.\tPASS\t.
chrB\t200\tv2\tC\tT\t.\tPASS\t.
";
        let mut bgzf = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
        bgzf.write_all(vcf.as_bytes()).unwrap();
        let compressed = bgzf.finish().unwrap();

        let full_chunk = Chunk {
            start: VirtualPosition::MIN,
            end: VirtualPosition::from_raw(u64::MAX),
        };
        let mut idx = csi::Index {
            min_shift: 14,
            depth: 5,
            aux: Vec::new(),
            references: vec![
                ReferenceIndex::default(),
                ReferenceIndex::default(),
                ReferenceIndex::default(),
            ],
            unplaced_unmapped_count: None,
        };
        let bin_a = okazaki_csi::binning::reg2bin(99, 100, idx.min_shift, idx.depth);
        let bin_b = okazaki_csi::binning::reg2bin(199, 200, idx.min_shift, idx.depth);
        idx.references[2].bins.insert(
            bin_a,
            Bin {
                loffset: VirtualPosition::MIN,
                chunks: vec![full_chunk],
            },
        );
        idx.references[0].bins.insert(
            bin_b,
            Bin {
                loffset: VirtualPosition::MIN,
                chunks: vec![full_chunk],
            },
        );

        let mut reader = IndexedReader::with_csi(Cursor::new(compressed), idx).unwrap();
        let _ = reader.read_header().unwrap();

        let rec_a: Vec<String> = reader
            .query("chrA:90-110")
            .unwrap()
            .map(|r| r.unwrap().ids().next().unwrap().to_owned())
            .collect();
        assert_eq!(rec_a, ["v1"]);

        let rec_b: Vec<String> = reader
            .query("chrB:190-210")
            .unwrap()
            .map(|r| r.unwrap().ids().next().unwrap().to_owned())
            .collect();
        assert_eq!(rec_b, ["v2"]);
    }

    #[test]
    fn csi_with_mismatched_aux_seq_name_count_is_rejected() {
        let vcf = "\
##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10\tv1\tA\tG\t.\tPASS\t.
";
        let mut bgzf = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
        bgzf.write_all(vcf.as_bytes()).unwrap();
        let compressed = bgzf.finish().unwrap();

        let mut idx = csi::build_from_vcf(okazaki_bgzf::Reader::new(Cursor::new(
            compressed.as_slice(),
        )))
        .unwrap();
        idx.references.push(ReferenceIndex::default());

        let err = IndexedReader::with_csi(Cursor::new(compressed), idx).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }
}
