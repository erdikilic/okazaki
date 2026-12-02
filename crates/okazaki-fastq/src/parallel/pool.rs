//! Rayon pool helpers shared by the parallel readers: the default pool, blocking receives that
//! keep the pool busy, and capture of callback panics.

use std::io;
use std::sync::{Arc, Mutex};
use std::time::Duration;

use crossbeam_channel::{Receiver, RecvError, RecvTimeoutError, TryRecvError};

/// Creates a shared Rayon pool with one thread per available CPU (or `RAYON_NUM_THREADS`), for
/// the parallel methods called without a pool.
pub(crate) fn default_pool() -> io::Result<Arc<rayon::ThreadPool>> {
    rayon::ThreadPoolBuilder::new()
        .thread_name(|i| format!("okazaki-fastq-{i}"))
        .build()
        .map(Arc::new)
        .map_err(io::Error::other)
}

/// Receives from `rx` while executing pending jobs of the current Rayon pool. Used when the
/// dispatch loop itself runs on a worker of the pool that parses the batches: blocking there
/// would starve the parse jobs that recycle the buffers the I/O thread waits for.
pub(crate) fn recv_while_helping<T>(rx: &Receiver<T>) -> Result<T, RecvError> {
    loop {
        match rx.try_recv() {
            Ok(v) => return Ok(v),
            Err(TryRecvError::Disconnected) => return Err(RecvError),
            Err(TryRecvError::Empty) => {},
        }
        if rayon::yield_now() != Some(rayon::Yield::Executed) {
            match rx.recv_timeout(Duration::from_micros(200)) {
                Ok(v) => return Ok(v),
                Err(RecvTimeoutError::Timeout) => {},
                Err(RecvTimeoutError::Disconnected) => return Err(RecvError),
            }
        }
    }
}

/// First panic of a user callback run on a pool. The panic is turned into an error, so that
/// processing stops as after an error, and resumed on the calling thread afterwards.
#[derive(Default)]
pub(crate) struct CallbackPanic(Mutex<Option<Box<dyn std::any::Any + Send>>>);

impl CallbackPanic {
    /// Runs `f`; a panic is recorded and reported as an error.
    pub(crate) fn call<T>(&self, f: impl FnOnce() -> io::Result<T>) -> io::Result<T> {
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)).unwrap_or_else(|payload| {
            let mut slot = self
                .0
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            slot.get_or_insert(payload);
            Err(io::Error::other("FASTQ batch callback panicked"))
        })
    }

    /// Resumes the recorded panic, if any.
    pub(crate) fn resume(self) {
        let payload = self
            .0
            .into_inner()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(payload) = payload {
            std::panic::resume_unwind(payload);
        }
    }
}
