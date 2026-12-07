//! Batch-parallel BGZF reading: [`BatchReader`], [`OwnedBatch`], and [`MultithreadedReader`].
//!
//! - Positioned framing (regular files on Unix and Windows, `positioned`): every inflate job reads
//!   its own byte range of the file with `pread` or `seek_read`, finds the first block starting in
//!   it, and frames and inflates the blocks starting in the range; the consumer thread confirms the
//!   block boundaries in stream order and runs queued jobs while it waits. No thread is dedicated
//!   to I/O.
//! - Streaming framing (any other input): a dedicated I/O thread reads large contiguous chunks from
//!   `R` directly into a batch buffer (`slot.raw_buf`, without an intermediate `BufReader`) and
//!   locates BGZF block boundaries in memory. Only the trailing partial block (less than 64 KiB) is
//!   copied into the next batch buffer. With a Rayon pool of N threads this keeps N + 1 threads
//!   busy; size the pool N - 1 to stay within a budget of N.
//! - Inflation: framed batches are inflated in parallel, either on dedicated worker threads or on a
//!   caller-supplied Rayon pool ([`ReaderBuilder::set_rayon_pool`]), and are delivered in stream
//!   order.
//! - Hand-off: [`BatchReader::next_owned_batch`] returns an [`OwnedBatch`] that can be moved to
//!   another thread and parsed in place. Dropping it returns its buffers to the reader for reuse.
//!   With a shared Rayon pool, BGZF inflation and downstream parsing or compression run on the same
//!   set of threads.
//! - Scanning: an optional [`BatchScanner`] runs on each batch on the inflating thread, while the
//!   inflated bytes are still in cache, and leaves its marks with the batch.

mod batch;
mod batch_reader;
mod builder;
pub(crate) mod framer;
#[cfg(any(unix, windows))]
mod positioned;
mod streaming;
mod workers;

pub use batch::{BatchScanner, BlockMeta, InflatedBatch, OwnedBatch};
pub use batch_reader::BatchReader;
pub use builder::ReaderBuilder;
pub use streaming::MultithreadedReader;
