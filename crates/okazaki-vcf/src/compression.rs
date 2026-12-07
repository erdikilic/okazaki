//! [`Compression`] of VCF and BCF files, and the decoders the reader builders put in front of
//! the parsers.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read, Seek, SeekFrom};
use std::num::NonZeroUsize;
use std::path::Path;

use flate2::bufread::MultiGzDecoder;

/// Compression of VCF or BCF input or output.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Compression {
    /// Uncompressed: VCF text, or the BCF binary stream as such.
    Plain,
    /// BGZF (`.vcf.gz`, `.bcf`).
    Bgzf,
}

impl Compression {
    /// The compression a VCF file name asks for: BGZF for the `.gz`, `.bgz` and `.bgzf`
    /// extensions, and plain text otherwise.
    pub(crate) fn from_vcf_path(path: &Path) -> Self {
        match path.extension().and_then(|e| e.to_str()) {
            Some("gz" | "bgz" | "bgzf") => Self::Bgzf,
            _ => Self::Plain,
        }
    }
}

/// Bytes read from the start of the input to detect its compression.
const MAGIC_LEN: usize = 64;

/// Buffer size of the readers over the input and over decoded gzip.
const BUF_BYTES: usize = 256 * 1024;

/// Settings shared by the VCF and BCF reader builders.
#[derive(Debug, Clone)]
pub(crate) struct DecoderSettings {
    pub(crate) compression: Option<Compression>,
    pub(crate) worker_count: Option<NonZeroUsize>,
    pub(crate) require_eof_block: bool,
}

impl Default for DecoderSettings {
    fn default() -> Self {
        Self {
            compression: None,
            worker_count: None,
            require_eof_block: true,
        }
    }
}

impl DecoderSettings {
    /// Opens `path` and returns a decoder over it. For seekable files, compression detection
    /// rewinds the [`File`] and passes it unwrapped so BGZF multithreaded readers can use
    /// positioned reads (`pread`).
    pub(crate) fn decoder_from_path(&self, path: &Path) -> io::Result<Box<dyn BufRead + Send>> {
        let mut file = File::open(path)?;
        let Some(compression) = self.compression else {
            let magic = read_magic(&mut file)?;
            let detected = detect_compression(&magic);
            if file.seek(SeekFrom::Start(0)).is_ok() {
                return Ok(self.wrap_reader(file, detected));
            }
            return Ok(self.wrap_reader(Cursor::new(magic).chain(file), detected));
        };
        Ok(self.wrap_reader(file, Some(compression)))
    }

    /// Returns a decoder over `reader`: BGZF (on the calling thread, or on `worker_count`
    /// threads), other gzip, or none. Without a set compression, it is detected from up to the
    /// first 64 bytes, which are passed on to the decoder, so `reader` need not be seekable.
    pub(crate) fn decoder<R: Read + Send + 'static>(
        &self,
        mut reader: R,
    ) -> io::Result<Box<dyn BufRead + Send>> {
        if let Some(compression) = self.compression {
            return Ok(self.wrap_reader(reader, Some(compression)));
        }
        let magic = read_magic(&mut reader)?;
        let detected = detect_compression(&magic);
        Ok(self.wrap_reader(Cursor::new(magic).chain(reader), detected))
    }

    fn wrap_reader<R: Read + Send + 'static>(
        &self,
        stream: R,
        compression: Option<Compression>,
    ) -> Box<dyn BufRead + Send> {
        match compression {
            Some(Compression::Bgzf) => match self.worker_count {
                Some(workers) => Box::new(
                    okazaki_bgzf::ReaderBuilder::new()
                        .set_worker_count(workers)
                        .set_require_eof_block(self.require_eof_block)
                        .build_from_reader(stream),
                ),
                None => {
                    let mut bgzf =
                        okazaki_bgzf::Reader::new(BufReader::with_capacity(BUF_BYTES, stream));
                    bgzf.set_require_eof_block(self.require_eof_block);
                    Box::new(bgzf)
                },
            },
            Some(Compression::Plain) => Box::new(BufReader::with_capacity(BUF_BYTES, stream)),
            // Gzip other than BGZF, detected only.
            None => {
                let decoder = MultiGzDecoder::new(BufReader::with_capacity(BUF_BYTES, stream));
                Box::new(BufReader::with_capacity(BUF_BYTES, decoder))
            },
        }
    }
}

fn detect_compression(magic: &[u8]) -> Option<Compression> {
    if okazaki_bgzf::is_bgzf(magic) {
        Some(Compression::Bgzf)
    } else if magic.starts_with(&[0x1f, 0x8b]) {
        None
    } else {
        Some(Compression::Plain)
    }
}

/// Reads up to [`MAGIC_LEN`] bytes, fewer only at the end of the input.
fn read_magic<R: Read>(reader: &mut R) -> io::Result<Vec<u8>> {
    let mut magic = Vec::with_capacity(MAGIC_LEN);
    reader.take(MAGIC_LEN as u64).read_to_end(&mut magic)?;
    Ok(magic)
}
