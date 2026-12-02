//! Reference sequence access for sequence reconstruction.

use std::io::{self, Read, Seek};

use md5::{Digest, Md5};
use okazaki_fasta::IndexedReader;

/// A source of reference bases, such as an indexed FASTA file.
///
/// Implemented for [`IndexedReader`]; implement it to serve bases from other stores. Sources
/// are `Send`, so that readers and writers holding one can move between threads.
pub trait ReferenceSource: Send {
    /// Appends bases `[start, end)` (0-based, half-open) of the sequence `name` to `dst`.
    ///
    /// Ranges past the end of the sequence yield the bases that exist.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::NotFound`] if the sequence is unknown, and any read error.
    fn fetch(&mut self, name: &[u8], start: u64, end: u64, dst: &mut Vec<u8>) -> io::Result<()>;
}

impl<T: ReferenceSource + ?Sized> ReferenceSource for Box<T> {
    fn fetch(&mut self, name: &[u8], start: u64, end: u64, dst: &mut Vec<u8>) -> io::Result<()> {
        (**self).fetch(name, start, end, dst)
    }
}

impl<R: Read + Seek + Send> ReferenceSource for IndexedReader<R> {
    fn fetch(&mut self, name: &[u8], start: u64, end: u64, dst: &mut Vec<u8>) -> io::Result<()> {
        self.fetch_into(name, start, end, dst)
    }
}

/// Returns the MD5 digest of a reference segment as defined for CRAM slice headers: the bases
/// in upper case with bytes outside `!`..=`~` removed.
pub(crate) fn segment_md5(bases: &[u8]) -> [u8; 16] {
    let mut hasher = Md5::new();
    if bases
        .iter()
        .all(|b| b.is_ascii_graphic() && !b.is_ascii_lowercase())
    {
        hasher.update(bases);
    } else {
        let normalized: Vec<u8> = bases
            .iter()
            .filter(|b| b.is_ascii_graphic())
            .map(u8::to_ascii_uppercase)
            .collect();
        hasher.update(&normalized);
    }
    hasher.finalize().into()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn md5_normalizes_case() {
        // md5("ACGT")
        let expected = [
            0xf1, 0xf8, 0xf4, 0xbf, 0x41, 0x3b, 0x16, 0xad, 0x13, 0x57, 0x22, 0xaa, 0x45, 0x91,
            0x04, 0x3e,
        ];
        assert_eq!(segment_md5(b"ACGT"), expected);
        assert_eq!(segment_md5(b"acgt"), expected);
    }
}
