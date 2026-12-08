#![cfg_attr(docsrs, feature(doc_cfg))]
//! BGZF (Blocked GNU Zip Format, SAMv1 section 4.1) readers and writers, single-threaded and
//! multithreaded, plus sequential and parallel decompression of plain gzip.
//!
//! BGZF is a series of gzip members of at most 64 KiB of data each, so blocks can be inflated
//! and compressed independently and a [`VirtualPosition`] addresses any byte of the
//! uncompressed stream. The streaming types implement [`std::io::Read`] / [`std::io::BufRead`] /
//! [`std::io::Write`]. The batch API hands out contiguous buffers of inflated blocks that
//! workers can parse in place, and the block encoders compress caller-provided data into
//! complete BGZF blocks.
//!
//! # Main types
//!
//! - [`Reader`]: single-threaded reader with virtual-position seeking.
//! - [`MultithreadedReader`]: streaming reader that inflates blocks on background threads, in
//!   stream order.
//! - [`BatchReader`], [`InflatedBatch`], [`OwnedBatch`], [`BlockMeta`]: batch-parallel reading with
//!   per-block metadata; configured through [`ReaderBuilder`]. An optional [`BatchScanner`]
//!   preprocesses each batch on the thread that inflated it.
//! - [`Writer`]: single-threaded writer.
//! - [`MultithreadedWriter`]: writer that compresses blocks on worker threads; configured through
//!   [`WriterBuilder`].
//! - [`AnyWriter`]: uncompressed, single-threaded or multithreaded BGZF output chosen at run time;
//!   the output type of the BAM, VCF and BCF writer builders.
//! - [`encode_block`], [`encode_blocks`]: encode a buffer into framed BGZF blocks, for example on
//!   worker threads; [`Writer::write_compressed_blocks`] and
//!   [`MultithreadedWriter::write_compressed_blocks`] append such blocks to a stream in order.
//! - [`VirtualPosition`], [`CompressionLevel`]: virtual file offsets and compression levels.
//! - [`gzi::Index`] and [`IndexedReader`]: `.gzi` block index and seekable ([`std::io::Seek`]) BGZF
//!   reader over uncompressed offsets.
//! - `gz::Reader`, `gz::ThreadedReader`: decoding of concatenated gzip members (plain gzip and
//!   BGZF) from any reader, such as a pipe or `stdin`, on the calling or a dedicated thread
//!   (feature `gz`).
//! - `parallel_gz`: parallel decompression of plain (non-BGZF) `.gz` files, with
//!   `parallel_gz::Reader` as a [`std::io::Read`] adaptor (feature `parallel-gz`).
//! - `async::Reader`, `async::Writer`: asynchronous BGZF reading (with virtual-position seeking)
//!   and writing on Tokio (feature `async`).
//!
//! # Threads
//!
//! [`MultithreadedReader`] and [`BatchReader`] inflate batches of blocks on dedicated worker
//! threads (one per available CPU by default), or on a shared Rayon pool set with
//! [`ReaderBuilder::set_rayon_pool`]. A regular [`File`](std::fs::File) (on Unix and Windows) is
//! read by those threads with positioned reads, each from its own byte range; any other input is
//! read sequentially on one additional I/O thread. [`MultithreadedWriter`] compresses on
//! dedicated worker threads and writes the blocks in order from one writer thread;
//! its output is identical to that of [`Writer`] at the same level. Call `finish` on either
//! writer to write the end-of-file marker block and observe write errors.
//!
//! # Examples
//!
//! ## Compress and decompress
//!
//! ```
//! use std::io::{Read, Write};
//!
//! use okazaki_bgzf::{Reader, Writer};
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_all(b"ACGT\n")?;
//! let compressed = writer.finish()?;
//! assert!(okazaki_bgzf::is_bgzf(&compressed));
//!
//! let mut text = String::new();
//! Reader::new(compressed.as_slice()).read_to_string(&mut text)?;
//! assert_eq!(text, "ACGT\n");
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Compress and decompress on several threads
//!
//! ```
//! use std::io::{BufRead, Write};
//! use std::num::NonZeroUsize;
//!
//! use okazaki_bgzf::{CompressionLevel, MultithreadedReader, WriterBuilder};
//!
//! let threads = NonZeroUsize::new(4).unwrap();
//!
//! let mut writer = WriterBuilder::new()
//!     .set_worker_count(threads)
//!     .set_compression_level(CompressionLevel::FAST)
//!     .build_from_writer(Vec::new())?;
//! for i in 0..100_000 {
//!     writeln!(writer, "line {i}")?;
//! }
//! // Waits for the workers, writes the end-of-file marker and returns the inner writer.
//! let compressed = writer.finish()?;
//!
//! let input = std::io::Cursor::new(compressed);
//! let reader = MultithreadedReader::with_worker_count(threads, input)?;
//! let mut lines = 0;
//! for line in reader.lines() {
//!     line?;
//!     lines += 1;
//! }
//! assert_eq!(lines, 100_000);
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Inflate on a shared thread pool
//!
//! [`ReaderBuilder::set_rayon_pool`] runs the inflate jobs on the caller's pool instead of
//! dedicated threads (feature `rayon`). Code running on the same pool can consume the reader
//! without deadlocking: a pool thread waiting for a batch executes pending pool jobs.
//!
//! ```
//! # #[cfg(feature = "rayon")]
//! # fn main() -> std::io::Result<()> {
//! use std::io::{Read, Write};
//! use std::sync::Arc;
//!
//! use okazaki_bgzf::{ReaderBuilder, Writer};
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_all(&[b'A'; 1 << 20])?;
//! let compressed = writer.finish()?;
//!
//! let pool = okazaki_bgzf::rayon::ThreadPoolBuilder::new()
//!     .num_threads(4)
//!     .build()
//!     .map_err(std::io::Error::other)?;
//! let mut reader = ReaderBuilder::new()
//!     .set_rayon_pool(Arc::new(pool))
//!     .build_from_reader(std::io::Cursor::new(compressed))?;
//! let mut data = Vec::new();
//! reader.read_to_end(&mut data)?;
//! assert_eq!(data.len(), 1 << 20);
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "rayon"))]
//! # fn main() {}
//! ```
//!
//! ## Process inflated batches
//!
//! A [`BatchReader`] yields the inflated data of several consecutive blocks as one contiguous
//! buffer, in stream order, with the position of every block. [`BatchReader::next_owned_batch`]
//! returns batches that can be moved to other threads.
//!
//! ```
//! use std::io::Write;
//! use std::num::NonZeroUsize;
//!
//! use okazaki_bgzf::{ReaderBuilder, Writer};
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_all(&[b'A'; 300_000])?;
//! let compressed = writer.finish()?;
//!
//! let mut reader = ReaderBuilder::new()
//!     .set_worker_count(NonZeroUsize::new(2).unwrap())
//!     .build_batch_reader(std::io::Cursor::new(compressed))?;
//! let (mut bytes, mut blocks) = (0, 0);
//! while let Some(batch) = reader.next_batch()? {
//!     bytes += batch.data().len();
//!     blocks += batch.blocks().iter().filter(|b| b.data_len > 0).count();
//! }
//! assert_eq!(bytes, 300_000);
//! assert_eq!(blocks, 5); // blocks of at most 65,280 bytes
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Decompress plain gzip in parallel
//!
//! `parallel_gz::Reader` inflates a seekable gzip file on a Rayon pool (feature `parallel-gz`);
//! `gz::Reader` decodes gzip from any reader, such as `stdin`, on the calling thread (feature
//! `gz`).
//!
//! ```
//! # #[cfg(feature = "parallel-gz")]
//! # fn main() -> std::io::Result<()> {
//! use std::io::{Read, Write};
//! use std::sync::Arc;
//!
//! use okazaki_bgzf::{gz, parallel_gz};
//!
//! let path = std::env::temp_dir().join(format!("okazaki-bgzf-doc-{}-pgz.gz", std::process::id()));
//! let mut writer = okazaki_bgzf::Writer::new(std::fs::File::create(&path)?);
//! writer.write_all(b"ACGT\n")?;
//! writer.finish()?;
//!
//! let pool = okazaki_bgzf::rayon::ThreadPoolBuilder::new()
//!     .num_threads(4)
//!     .build()
//!     .map_err(std::io::Error::other)?;
//! let mut text = String::new();
//! parallel_gz::Reader::from_path(&path, &Arc::new(pool))?.read_to_string(&mut text)?;
//! assert_eq!(text, "ACGT\n");
//!
//! let file = std::io::BufReader::new(std::fs::File::open(&path)?);
//! let mut text = String::new();
//! gz::Reader::new(file).read_to_string(&mut text)?;
//! assert_eq!(text, "ACGT\n");
//! # std::fs::remove_file(&path)?;
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "parallel-gz"))]
//! # fn main() {}
//! ```
//!
//! ## Read and write asynchronously
//!
//! ```
//! # #[cfg(feature = "async")]
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_bgzf::r#async::{Reader, Writer};
//! use tokio::io::{AsyncReadExt, AsyncWriteExt};
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_all(b"ACGT\n").await?;
//! let compressed = writer.finish().await?;
//!
//! let mut text = String::new();
//! Reader::new(compressed.as_slice())
//!     .read_to_string(&mut text)
//!     .await?;
//! assert_eq!(text, "ACGT\n");
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "async"))]
//! # fn main() {}
//! ```
//!
//! # The end-of-file marker block
//!
//! Writers end a BGZF stream with an empty block, the end-of-file marker ([`EOF_BLOCK`]). The
//! readers follow htslib when it is missing:
//!
//! - Input that ends right after a complete block holding data is read to its end, and
//!   `eof_block_missing()` on the reader ([`Reader::eof_block_missing`],
//!   [`MultithreadedReader::eof_block_missing`], [`BatchReader::eof_block_missing`],
//!   [`IndexedReader::eof_block_missing`], and the asynchronous reader) returns `true` once the end
//!   has been reached. The data is complete up to that block, but the file may have been cut short
//!   at a block boundary: htslib reads such a file and warns "EOF marker is absent", and a caller
//!   can do the same by checking `eof_block_missing()`. Some tools write BGZF without the marker,
//!   for example some sequencers writing `.fq.gz`.
//! - `set_require_eof_block(true)` turns the missing marker into an
//!   [`UnexpectedEof`](std::io::ErrorKind::UnexpectedEof) error, returned after the data before it.
//! - Input cut inside a block, and a block that fails to inflate or whose CRC-32 or size does not
//!   match its trailer, are errors in either mode. Empty input is an empty stream.
//!
//! ```
//! use std::io::{Read, Write};
//!
//! use okazaki_bgzf::{EOF_BLOCK, Reader, Writer};
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_all(b"ACGT\n")?;
//! let mut data = writer.finish()?;
//! data.truncate(data.len() - EOF_BLOCK.len());
//!
//! let mut reader = Reader::new(&data[..]);
//! let mut text = String::new();
//! reader.read_to_string(&mut text)?;
//! assert_eq!(text, "ACGT\n");
//! assert!(reader.eof_block_missing());
//!
//! let mut strict = Reader::new(&data[..]);
//! strict.set_require_eof_block(true);
//! let err = strict.read_to_string(&mut String::new()).unwrap_err();
//! assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! # Errors
//!
//! Fallible functions return [`std::io::Error`], and its kind tells the cause:
//! [`InvalidData`](std::io::ErrorKind::InvalidData) for corrupt compressed data (a malformed
//! block header, a failed inflate, or a CRC-32 or size mismatch),
//! [`UnexpectedEof`](std::io::ErrorKind::UnexpectedEof) for truncated input, including BGZF
//! input without its end-of-file marker block where the marker is required,
//! [`InvalidInput`](std::io::ErrorKind::InvalidInput) for invalid arguments, and the kind of the
//! underlying reader or writer for I/O failures. Functions with conditions of their own list them
//! under `# Errors`.
//!
//! # Feature flags
//!
//! - `libdeflate` (default): DEFLATE codec backed by libdeflate. Takes precedence over `zlib-rs`
//!   when both are enabled, and allows compression levels 0 to 12.
//! - `zlib-rs`: pure-Rust DEFLATE codec, used when `libdeflate` is disabled (levels 0 to 9; see
//!   [`CompressionLevel`]). At least one of `libdeflate` and `zlib-rs` must be enabled; without
//!   either the build fails with an error naming both. `--no-default-features --features zlib-rs`
//!   builds the crate without C code.
//! - `rayon` (default): enables [`ReaderBuilder::set_rayon_pool`] to inflate on a shared Rayon
//!   pool, and re-exports `rayon`.
//! - `gz`: enables the `gz` module, gzip stream decoding with the pure-Rust `sirocco` inflater (no
//!   C code; builds for `wasm32-unknown-unknown`).
//! - `parallel-gz`: enables the `parallel_gz` module; implies `gz` and `rayon`. It uses the
//!   `zlib-rs` crate for gzip, but does not select it as the BGZF codec.
//! - `async`: enables the `async` module, an asynchronous BGZF reader and writer on Tokio.

mod any_writer;
#[cfg(feature = "async")]
pub mod r#async;
mod codec;
mod format;
#[cfg(feature = "gz")]
pub mod gz;
pub mod gzi;
mod mt_reader;
mod mt_writer;
#[cfg(feature = "parallel-gz")]
pub mod parallel_gz;
mod reader;
mod virtual_position;
mod writer;

pub use any_writer::AnyWriter;
pub use codec::CompressionLevel;
pub use format::{
    BGZF_HEADER_SIZE, BGZF_MAX_BLOCK_SIZE, BGZF_MAX_ISIZE, BGZF_TRAILER_SIZE, EOF_BLOCK,
    MAX_BLOCK_PAYLOAD, is_bgzf,
};
pub use gzi::IndexedReader;
pub use mt_reader::{
    BatchReader, BatchScanner, BlockMeta, InflatedBatch, MultithreadedReader, OwnedBatch,
    ReaderBuilder,
};
pub use mt_writer::{MultithreadedWriter, WriterBuilder};
#[cfg(feature = "rayon")]
pub use rayon;
pub use reader::{EofBlockStatus, Reader};
pub use virtual_position::VirtualPosition;
pub use writer::{Writer, encode_block, encode_blocks};

#[cfg(test)]
thread_local! {
    /// Makes [`try_spawn_named`] on this thread fail once this many more spawns have succeeded,
    /// for tests of thread-creation errors.
    pub(crate) static FAIL_SPAWN_AT: std::cell::Cell<Option<usize>> =
        const { std::cell::Cell::new(None) };
}

/// Spawns a named library thread, returning any OS thread-creation error with the thread name
/// added to its message.
///
/// Linux truncates thread names to 15 bytes, so names stay short to remain distinguishable in
/// `/proc/<pid>/task/*/comm`, `top -H` and profilers.
pub(crate) fn try_spawn_named<F, T>(
    name: String,
    f: F,
) -> std::io::Result<std::thread::JoinHandle<T>>
where
    F: FnOnce() -> T + Send + 'static,
    T: Send + 'static,
{
    #[cfg(test)]
    let refused = FAIL_SPAWN_AT.with(|at| match at.get() {
        Some(0) => true,
        Some(n) => {
            at.set(Some(n - 1));
            false
        },
        None => false,
    });
    #[cfg(not(test))]
    let refused = false;
    let spawned = if refused {
        drop(f);
        Err(std::io::Error::other("thread creation refused by test"))
    } else {
        std::thread::Builder::new().name(name.clone()).spawn(f)
    };
    spawned.map_err(|e| {
        std::io::Error::new(
            e.kind(),
            format!("failed to spawn BGZF thread `{name}`: {e}"),
        )
    })
}
