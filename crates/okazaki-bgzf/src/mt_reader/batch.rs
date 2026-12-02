//! Batch buffers: inflated batches with per-block metadata, the internal buffer slot they live
//! in, and the owned handle that returns a slot to its reader when dropped.

use std::ops::Range;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::{Arc, OnceLock};
use std::{fmt, io};

use crossbeam_channel::Sender;

use crate::format::{BGZF_MAX_BLOCK_SIZE, BGZF_MAX_ISIZE};
use crate::virtual_position::VirtualPosition;

/// Smallest compressed buffer of a streaming batch, not counting the room kept for one more
/// block.
const MIN_RAW_BATCH_BYTES: usize = 256 * 1024;

/// Function run on the inflated bytes of each batch by the thread that inflated it; see
/// [`ReaderBuilder::set_batch_scanner`](crate::ReaderBuilder::set_batch_scanner).
///
/// It receives the batch's [`data`](InflatedBatch::data) and an empty mark buffer, and may push
/// any values into the buffer. The reader stores them with the batch
/// ([`InflatedBatch::scan_marks`], [`OwnedBatch::scan_marks`]) and does not interpret them.
pub type BatchScanner = Arc<dyn Fn(&[u8], &mut Vec<u32>) + Send + Sync>;

/// Scanner shared by a reader and its batch buffers; set at most once.
pub(super) type ScannerCell = Arc<OnceLock<BatchScanner>>;

/// Metadata for a single inflated BGZF block within an [`InflatedBatch`].
///
/// Batches can contain zero-length blocks (for example the BGZF EOF marker); they appear here with
/// `data_len == 0`.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub struct BlockMeta {
    /// Byte offset of the block's first header byte in the compressed stream, counted from the
    /// position of the underlying reader when the [`BatchReader`](crate::BatchReader) was built.
    pub compressed_offset: u64,
    /// Total size of the compressed block in bytes, header and trailer included (`BSIZE + 1`).
    pub compressed_size: u32,
    /// Offset of the block's first inflated byte within the batch's `data()`.
    pub data_start: u32,
    /// Number of inflated bytes in the block (the trailer's `ISIZE`, at most 65,536).
    pub data_len: u32,
}

impl BlockMeta {
    /// Returns the range of this block's inflated bytes within the batch's `data()`.
    #[inline]
    pub fn data_range(&self) -> Range<usize> {
        let s = self.data_start as usize;
        s..s + (self.data_len as usize)
    }

    /// Returns the virtual position of the byte at offset `in_block` within this block's inflated
    /// data.
    ///
    /// `in_block` is not checked against [`data_len`](Self::data_len). Returns
    /// [`VirtualPosition::MAX`] if `compressed_offset` does not fit in 48 bits.
    #[inline]
    pub fn virtual_position(&self, in_block: u16) -> VirtualPosition {
        VirtualPosition::new(self.compressed_offset, in_block).unwrap_or(VirtualPosition::MAX)
    }
}

/// A contiguous batch of inflated BGZF blocks produced by [`BatchReader`](crate::BatchReader).
///
/// The inflated bytes of consecutive blocks are stored back to back in stream order, so records
/// that span block boundaries are contiguous within one batch.
pub struct InflatedBatch {
    pub(super) data: Vec<u8>,
    pub(super) data_len: usize,
    pub(super) blocks: Vec<BlockMeta>,
    /// Output of the batch scanner for `data`; empty when no scanner ran.
    pub(super) marks: Vec<u32>,
}

impl fmt::Debug for InflatedBatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("InflatedBatch")
            .field("len", &self.data_len)
            .field("blocks", &self.blocks.len())
            .finish()
    }
}

impl InflatedBatch {
    fn with_capacity(blocks_per_batch: usize) -> Self {
        Self::with_data_capacity(blocks_per_batch * BGZF_MAX_ISIZE, blocks_per_batch)
    }

    fn with_data_capacity(bytes: usize, blocks_per_batch: usize) -> Self {
        Self {
            data: vec![0u8; bytes],
            data_len: 0,
            blocks: Vec::with_capacity(blocks_per_batch),
            marks: Vec::new(),
        }
    }

    /// Returns the inflated bytes of every block in the batch, concatenated in stream order.
    #[inline]
    pub fn data(&self) -> &[u8] {
        &self.data[..self.data_len]
    }

    /// Returns per-block metadata in stream order.
    #[inline]
    pub fn blocks(&self) -> &[BlockMeta] {
        &self.blocks
    }

    /// Returns the marks the batch scanner pushed for this batch.
    ///
    /// Empty if no scanner ran on the batch: none was set (see
    /// [`ReaderBuilder::set_batch_scanner`](crate::ReaderBuilder::set_batch_scanner)) when the
    /// batch was inflated, or the scanner pushed nothing.
    #[inline]
    pub fn scan_marks(&self) -> &[u32] {
        &self.marks
    }

    /// Returns `true` if the batch holds no inflated bytes.
    ///
    /// [`BatchReader`](crate::BatchReader) never yields empty batches.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.data_len == 0
    }
}

pub(super) struct RawFrame {
    pub(super) compressed_offset: u64,
    pub(super) start: u32,
    pub(super) len: u32,
    pub(super) cdata_offset: u16,
}

pub(super) struct BatchSlot {
    pub(super) seq: u64,
    pub(super) raw_buf: Vec<u8>,
    pub(super) frames: Vec<RawFrame>,
    pub(super) inflated: InflatedBatch,
    pub(super) scanner: ScannerCell,
}

impl BatchSlot {
    pub(super) fn with_capacity(blocks_per_batch: usize, scanner: &ScannerCell) -> Self {
        let raw_cap =
            (blocks_per_batch * BGZF_MAX_BLOCK_SIZE).max(MIN_RAW_BATCH_BYTES + BGZF_MAX_BLOCK_SIZE);
        Self {
            seq: 0,
            raw_buf: vec![0u8; raw_cap],
            frames: Vec::with_capacity(blocks_per_batch),
            inflated: InflatedBatch::with_capacity(blocks_per_batch),
            scanner: Arc::clone(scanner),
        }
    }

    /// Creates a slot for the positioned engine holding up to `inflated_bytes` of inflated data.
    /// The engine inflates from a per-thread read buffer and leaves `raw_buf` and `frames`
    /// unused.
    #[cfg(any(unix, windows))]
    pub(super) fn without_raw(
        inflated_bytes: usize,
        blocks_per_batch: usize,
        scanner: &ScannerCell,
    ) -> Self {
        Self {
            seq: 0,
            raw_buf: Vec::new(),
            frames: Vec::new(),
            inflated: InflatedBatch::with_data_capacity(inflated_bytes, blocks_per_batch),
            scanner: Arc::clone(scanner),
        }
    }

    /// Replaces the batch's marks with the output of the reader's batch scanner, if one is set.
    ///
    /// A panic in the scanner is caught and returned as an error, so it fails this batch instead
    /// of unwinding through an inflate thread or Rayon job.
    pub(super) fn run_scanner(&mut self) -> io::Result<()> {
        let inflated = &mut self.inflated;
        inflated.marks.clear();
        let Some(scan) = self.scanner.get() else {
            return Ok(());
        };
        if inflated.data_len == 0 {
            return Ok(());
        }
        let data = &inflated.data[..inflated.data_len];
        let marks = &mut inflated.marks;
        catch_unwind(AssertUnwindSafe(|| scan(data, marks)))
            .map_err(|_| io::Error::other("BGZF batch scanner panicked"))
    }
}

/// An owned, `Send` handle to an inflated batch taken from a [`BatchReader`](crate::BatchReader).
///
/// The handle can be moved to another thread and parsed in place through
/// [`data`](Self::data) without copying. Dropping it returns its buffers to the
/// [`BatchReader`](crate::BatchReader) for reuse.
///
/// The reader owns a bounded number of batch buffers (a few per worker). Reading stops while every
/// buffer is held, so a consumer must drop handles it has finished with before it can receive
/// further batches.
pub struct OwnedBatch {
    pub(super) slot: Option<BatchSlot>,
    pub(super) recycle_tx: Sender<BatchSlot>,
}

impl fmt::Debug for OwnedBatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("OwnedBatch")
            .field("batch", &self.slot.as_ref().map(|s| &s.inflated))
            .finish_non_exhaustive()
    }
}

impl OwnedBatch {
    /// Returns the inflated bytes of every block in the batch, concatenated in stream order.
    #[inline]
    pub fn data(&self) -> &[u8] {
        self.slot.as_ref().expect("slot live").inflated.data()
    }

    /// Returns per-block metadata in stream order.
    #[inline]
    pub fn blocks(&self) -> &[BlockMeta] {
        self.slot.as_ref().expect("slot live").inflated.blocks()
    }

    /// Returns the marks the batch scanner pushed for this batch; see
    /// [`InflatedBatch::scan_marks`].
    #[inline]
    pub fn scan_marks(&self) -> &[u32] {
        self.slot.as_ref().expect("slot live").inflated.scan_marks()
    }

    /// Returns `true` if the batch holds no inflated bytes.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.slot.as_ref().expect("slot live").inflated.is_empty()
    }
}

impl Drop for OwnedBatch {
    fn drop(&mut self) {
        if let Some(slot) = self.slot.take() {
            let _ = self.recycle_tx.send(slot);
        }
    }
}
