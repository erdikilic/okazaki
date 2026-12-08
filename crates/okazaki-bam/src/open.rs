//! [`open`]: the one-line way to read a BAM file and its header.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read};
use std::path::Path;

use okazaki_bgzf::is_bgzf;
use okazaki_sam::Header;

use crate::{Reader, ReaderBuilder};

/// Buffer between an uncompressed BAM source and the record reader.
const IO_BUF: usize = 1 << 20;

/// A BAM reader over BGZF-compressed or uncompressed input, as returned by [`open`].
pub type AnyReader = Reader<Box<dyn BufRead + Send>>;

/// Opens a BAM file (`"-"` for standard input) and reads its header.
///
/// Shortcut for [`ReaderBuilder::open`] with the default settings: BGZF-compressed BAM is
/// inflated on background threads, one per available CPU; uncompressed BAM (starting with
/// `BAM\1`) is read directly. Unaligned BAM (uBAM) files without `@SQ` lines are read like any
/// other BAM file.
///
/// A file without the BGZF end-of-file marker block is read, as htslib reads it with a warning;
/// [`Reader::eof_block_missing`] reports it once the records have been read, and
/// [`ReaderBuilder::set_require_eof_block`] makes it an error.
///
/// ```
/// use okazaki_bam::{Record, RecordBuilder, Writer};
/// use okazaki_sam::{Flags, Header};
///
/// let path =
///     std::env::temp_dir().join(format!("okazaki-bam-doc-{}-open.bam", std::process::id()));
/// let mut writer = Writer::from_path(&path)?;
/// writer.write_header(&Header::new())?;
/// let record = RecordBuilder::new()
///     .set_name("r1")
///     .set_sequence("ACGT")
///     .build()?;
/// writer.write_record(record.as_ref())?;
/// writer.finish()?;
///
/// let (mut reader, header) = okazaki_bam::open(&path)?;
/// assert!(header.references().is_empty());
/// let mut record = Record::default();
/// assert!(reader.read_record(&mut record)?);
/// assert_eq!(record.as_ref().name(), Some(&b"r1"[..]));
/// assert!(!reader.read_record(&mut record)?);
/// assert!(!reader.eof_block_missing());
/// # std::fs::remove_file(&path)?;
/// # Ok::<(), std::io::Error>(())
/// ```
///
/// # Errors
///
/// Returns any error from opening the file, spawning the inflate threads, or reading the
/// header (see [`Reader::read_header`]).
pub fn open(path: impl AsRef<Path>) -> io::Result<(AnyReader, Header)> {
    ReaderBuilder::new().open(path)
}

/// Opens a BAM file (`"-"` for standard input) and reads its header, inflating BGZF input with
/// the settings of `builder`.
pub(crate) fn open_path(path: &Path, builder: ReaderBuilder) -> io::Result<(AnyReader, Header)> {
    let raw: Box<dyn Read + Send> = if path == Path::new("-") {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(path)?)
    };
    open_stream(raw, builder)
}

/// Builds a reader over BGZF-compressed or uncompressed BAM `raw` and reads its header.
pub(crate) fn open_stream(
    mut raw: Box<dyn Read + Send>,
    builder: ReaderBuilder,
) -> io::Result<(AnyReader, Header)> {
    let mut prefix = Vec::with_capacity(18);
    (&mut raw).take(18).read_to_end(&mut prefix)?;
    let bgzf = is_bgzf(&prefix);
    let chained = Cursor::new(prefix).chain(raw);
    let mut reader = if bgzf {
        let bgzf = builder.build_from_reader(chained)?;
        let eof_status = bgzf.eof_block_status();
        let inner: Box<dyn BufRead + Send> = Box::new(bgzf.into_inner());
        Reader::with_eof_status(inner, eof_status)
    } else {
        let inner: Box<dyn BufRead + Send> = Box::new(BufReader::with_capacity(IO_BUF, chained));
        Reader::from_decompressed(inner)
    };
    let header = reader.read_header()?;
    Ok((reader, header))
}
