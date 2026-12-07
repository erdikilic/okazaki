//! The error reported by a parallel batch scan: the one of the earliest batch in stream order.

use std::io;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Mutex, PoisonError};

/// Sequence number of errors found after the last batch handed to the workers, such as a read
/// error or a truncated stream.
pub(crate) const AFTER_LAST_BATCH: u64 = u64::MAX;

/// Keeps the error of the earliest batch, by sequence number, among the errors of a parallel
/// scan.
///
/// Once a batch fails, later batches need not run, but earlier ones still do: one of them may
/// fail too, and its error is the one reported. The reported error therefore does not depend on
/// the order in which the threads finish.
#[derive(Debug)]
pub(crate) struct EarliestError {
    slot: Mutex<Option<(u64, io::Error)>>,
    /// Sequence number of the error in `slot`, or `u64::MAX` when there is none.
    sequence: AtomicU64,
}

impl EarliestError {
    pub(crate) fn new() -> Self {
        Self {
            slot: Mutex::new(None),
            sequence: AtomicU64::new(u64::MAX),
        }
    }

    /// Records the error `err` of batch `sequence`, keeping it if no earlier batch has failed.
    pub(crate) fn record(&self, sequence: u64, err: io::Error) {
        let mut slot = self.slot.lock().unwrap_or_else(PoisonError::into_inner);
        if slot.as_ref().is_none_or(|&(kept, _)| sequence < kept) {
            *slot = Some((sequence, err));
            self.sequence.fetch_min(sequence, Ordering::Relaxed);
        }
    }

    /// Returns whether batch `sequence` has to run: no earlier batch has failed.
    pub(crate) fn must_run(&self, sequence: u64) -> bool {
        sequence < self.sequence.load(Ordering::Relaxed)
    }

    /// Returns the kept error.
    pub(crate) fn into_error(self) -> Option<io::Error> {
        self.slot
            .into_inner()
            .unwrap_or_else(PoisonError::into_inner)
            .map(|(_, err)| err)
    }
}
