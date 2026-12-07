//! Reference sequence access for sequence reconstruction.
//!
//! Single-threaded readers and writers accept any [`ReferenceSource`], such as
//! [`okazaki_fasta::IndexedReader`], [`MemoryReference`] or [`RefCacheReference`]. Multithreaded
//! readers and writers accept a shared [`SyncReferenceSource`] (such as
//! [`okazaki_fasta::SharedReference`], [`MemoryReference`], [`RefCacheReference`] or a
//! [`MutexReference`] wrapper around any [`ReferenceSource`]).

use std::collections::HashMap;
use std::fmt;
use std::io::{self, Read, Seek};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex, RwLock};

use md5::{Digest, Md5};
use okazaki_fasta::{IndexedReader, SharedReference};
use okazaki_sam::{Header, ReferenceSequence};

/// Default memory budget for cached contigs in [`RefCacheReference`] (512 MiB).
const DEFAULT_REF_CACHE_BYTES: usize = 512 * 1024 * 1024;

/// A source of reference bases, such as an indexed FASTA file.
///
/// Implemented for [`IndexedReader`], [`SharedReference`], [`MemoryReference`],
/// [`RefCacheReference`] and [`Arc<dyn SyncReferenceSource>`]; implement it to serve bases from
/// other stores. Sources are `Send`, so that readers and writers holding one can move between
/// threads.
pub trait ReferenceSource: Send {
    /// Appends bases `[start, end)` (0-based, half-open) of the sequence `name` to `dst`.
    ///
    /// Ranges past the end of the sequence yield the bases that exist.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::NotFound`] if the sequence is unknown, and any read error.
    fn fetch(&mut self, name: &[u8], start: u64, end: u64, dst: &mut Vec<u8>) -> io::Result<()>;

    /// Appends bases `[start, end)` (0-based, half-open) of reference `ref_id` resolved through
    /// `header` to `dst`.
    ///
    /// The default implementation looks up the sequence name in `header` and delegates to
    /// [`fetch`](Self::fetch). Sources that locate sequences via `@SQ` tags such as `M5` (for
    /// example [`RefCacheReference`]) override this method.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if `ref_id` is not in `header`,
    /// [`io::ErrorKind::NotFound`] if the sequence is unavailable, and any read error.
    fn fetch_with_header(
        &mut self,
        header: &Header,
        ref_id: usize,
        start: u64,
        end: u64,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        let name = &header
            .references()
            .get(ref_id)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("reference id {ref_id} is not in the header"),
                )
            })?
            .name;
        self.fetch(name, start, end, dst)
    }
}

impl<T: ReferenceSource + ?Sized> ReferenceSource for Box<T> {
    fn fetch(&mut self, name: &[u8], start: u64, end: u64, dst: &mut Vec<u8>) -> io::Result<()> {
        (**self).fetch(name, start, end, dst)
    }

    fn fetch_with_header(
        &mut self,
        header: &Header,
        ref_id: usize,
        start: u64,
        end: u64,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        (**self).fetch_with_header(header, ref_id, start, end, dst)
    }
}

impl<R: Read + Seek + Send> ReferenceSource for IndexedReader<R> {
    fn fetch(&mut self, name: &[u8], start: u64, end: u64, dst: &mut Vec<u8>) -> io::Result<()> {
        self.fetch_into(name, start, end, dst)
    }
}

/// Thread-safe (`Send + Sync`) source of reference bases for concurrent CRAM decoding and
/// encoding.
///
/// Implemented for [`SharedReference`], [`MemoryReference`], [`RefCacheReference`],
/// [`MutexReference`] and `Arc<T>`.
pub trait SyncReferenceSource: Send + Sync {
    /// Returns up to `len` bases starting at 0-based position `start` of reference `ref_id` in
    /// `header`.
    ///
    /// Ranges past the end of the sequence yield the bases that exist (or an empty vector if
    /// `start` is at or beyond the end of the sequence, or `len == 0`).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::NotFound`] if `ref_id` is not in `header` or the sequence is
    /// unavailable, [`io::ErrorKind::InvalidData`] for corrupt reference data or an MD5 mismatch,
    /// and any I/O error.
    fn fetch(&self, header: &Header, ref_id: i32, start: u64, len: usize) -> io::Result<Vec<u8>>;

    /// Returns the total length in bases of reference `ref_id` in `header`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::NotFound`] if `ref_id` is not in `header` or the sequence is
    /// unavailable, [`io::ErrorKind::InvalidData`] for corrupt reference data, and any I/O error.
    fn sequence_len(&self, header: &Header, ref_id: i32) -> io::Result<u64>;
}

impl<T: SyncReferenceSource + ?Sized> SyncReferenceSource for Arc<T> {
    fn fetch(&self, header: &Header, ref_id: i32, start: u64, len: usize) -> io::Result<Vec<u8>> {
        (**self).fetch(header, ref_id, start, len)
    }

    fn sequence_len(&self, header: &Header, ref_id: i32) -> io::Result<u64> {
        (**self).sequence_len(header, ref_id)
    }
}

impl ReferenceSource for Arc<dyn SyncReferenceSource> {
    fn fetch(
        &mut self,
        _name: &[u8],
        _start: u64,
        _end: u64,
        _dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "shared reference sources require a SAM header (use fetch_with_header)",
        ))
    }

    fn fetch_with_header(
        &mut self,
        header: &Header,
        ref_id: usize,
        start: u64,
        end: u64,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        let len = usize::try_from(end.saturating_sub(start)).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "reference range too large")
        })?;
        let id = i32::try_from(ref_id).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "reference id exceeds i32::MAX")
        })?;
        let bases = (**self).fetch(header, id, start, len)?;
        dst.extend_from_slice(&bases);
        Ok(())
    }
}

fn resolve_header_ref(header: &Header, ref_id: i32) -> io::Result<(usize, &ReferenceSequence)> {
    let idx = usize::try_from(ref_id).map_err(|_| {
        io::Error::new(
            io::ErrorKind::NotFound,
            format!("reference id {ref_id} is not in the header"),
        )
    })?;
    let sq = header.references().get(idx).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::NotFound,
            format!("reference id {ref_id} is not in the header"),
        )
    })?;
    Ok((idx, sq))
}

impl ReferenceSource for SharedReference {
    fn fetch(&mut self, name: &[u8], start: u64, end: u64, dst: &mut Vec<u8>) -> io::Result<()> {
        let record = self.index().get(name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "sequence not found in FASTA index: {}",
                    String::from_utf8_lossy(name)
                ),
            )
        })?;
        let end = end.min(record.length);
        if start >= end {
            return Ok(());
        }
        let name_str = std::str::from_utf8(name).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "FASTA reference name is not valid UTF-8",
            )
        })?;
        self.fetch_into(name_str, start + 1, end, dst)
    }
}

impl SyncReferenceSource for SharedReference {
    fn fetch(&self, header: &Header, ref_id: i32, start: u64, len: usize) -> io::Result<Vec<u8>> {
        let (_, sq) = resolve_header_ref(header, ref_id)?;
        let record = self.index().get(&sq.name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "sequence not found in FASTA index: {}",
                    String::from_utf8_lossy(&sq.name)
                ),
            )
        })?;
        if len == 0 || start >= record.length {
            return Ok(Vec::new());
        }
        let end = start.saturating_add(len as u64).min(record.length);
        let name_str = std::str::from_utf8(&sq.name).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "FASTA reference name is not valid UTF-8",
            )
        })?;
        self.fetch(name_str, start + 1, end)
    }

    fn sequence_len(&self, header: &Header, ref_id: i32) -> io::Result<u64> {
        let (_, sq) = resolve_header_ref(header, ref_id)?;
        let record = self.index().get(&sq.name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "sequence not found in FASTA index: {}",
                    String::from_utf8_lossy(&sq.name)
                ),
            )
        })?;
        Ok(record.length)
    }
}

/// In-memory map of reference sequences by name.
///
/// Implements both [`ReferenceSource`] and [`SyncReferenceSource`], allowing zero-I/O concurrent
/// reference access across threads.
#[derive(Debug, Clone, Default)]
pub struct MemoryReference {
    sequences: HashMap<Vec<u8>, Arc<[u8]>>,
}

impl MemoryReference {
    /// Creates an empty in-memory reference store.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Inserts or replaces sequence `name` with `bases`.
    pub fn insert(&mut self, name: impl Into<Vec<u8>>, bases: impl Into<Vec<u8>>) {
        self.sequences
            .insert(name.into(), Arc::from(bases.into().into_boxed_slice()));
    }

    /// Builder-style variant of [`insert`](Self::insert).
    #[must_use]
    pub fn with_sequence(mut self, name: impl Into<Vec<u8>>, bases: impl Into<Vec<u8>>) -> Self {
        self.insert(name, bases);
        self
    }

    /// Builds a [`MemoryReference`] from an iterator of `(name, bases)` pairs.
    #[must_use]
    pub fn from_sequences<N, B>(iter: impl IntoIterator<Item = (N, B)>) -> Self
    where
        N: Into<Vec<u8>>,
        B: Into<Vec<u8>>,
    {
        let mut out = Self::new();
        for (name, bases) in iter {
            out.insert(name, bases);
        }
        out
    }

    /// Returns the stored bases for `name`, if present.
    #[must_use]
    pub fn get(&self, name: &[u8]) -> Option<&[u8]> {
        self.sequences.get(name).map(|s| &**s)
    }

    /// Returns the number of stored sequences.
    #[must_use]
    pub fn len(&self) -> usize {
        self.sequences.len()
    }

    /// Returns `true` if no sequences are stored.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.sequences.is_empty()
    }
}

impl ReferenceSource for MemoryReference {
    fn fetch(&mut self, name: &[u8], start: u64, end: u64, dst: &mut Vec<u8>) -> io::Result<()> {
        let seq = self.sequences.get(name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "reference sequence {} is not in MemoryReference",
                    String::from_utf8_lossy(name)
                ),
            )
        })?;
        let s = usize::try_from(start).unwrap_or(seq.len()).min(seq.len());
        let e = usize::try_from(end).unwrap_or(seq.len()).min(seq.len());
        if s < e {
            dst.extend_from_slice(&seq[s..e]);
        }
        Ok(())
    }
}

impl SyncReferenceSource for MemoryReference {
    fn fetch(&self, header: &Header, ref_id: i32, start: u64, len: usize) -> io::Result<Vec<u8>> {
        let (_, sq) = resolve_header_ref(header, ref_id)?;
        let seq = self.sequences.get(&sq.name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "reference sequence {} is not in MemoryReference",
                    String::from_utf8_lossy(&sq.name)
                ),
            )
        })?;
        let s = usize::try_from(start).unwrap_or(seq.len()).min(seq.len());
        let e = s.saturating_add(len).min(seq.len());
        Ok(seq[s..e].to_vec())
    }

    fn sequence_len(&self, header: &Header, ref_id: i32) -> io::Result<u64> {
        let (_, sq) = resolve_header_ref(header, ref_id)?;
        let seq = self.sequences.get(&sq.name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "reference sequence {} is not in MemoryReference",
                    String::from_utf8_lossy(&sq.name)
                ),
            )
        })?;
        Ok(seq.len() as u64)
    }
}

/// Synchronized adapter turning any [`ReferenceSource`] into a [`SyncReferenceSource`].
///
/// Serializes fetches through a [`Mutex`]; prefer [`SharedReference`], [`MemoryReference`] or
/// [`RefCacheReference`], which serve concurrent fetches without serializing every fetch behind
/// one mutex.
#[derive(Debug)]
pub struct MutexReference<T> {
    inner: Mutex<T>,
}

impl<T: ReferenceSource> MutexReference<T> {
    /// Wraps `inner` in a [`Mutex`] for shared access across threads.
    pub fn new(inner: T) -> Self {
        Self {
            inner: Mutex::new(inner),
        }
    }

    /// Consumes the adapter and returns the underlying reference source.
    pub fn into_inner(self) -> T {
        self.inner
            .into_inner()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }
}

impl<T: ReferenceSource> ReferenceSource for MutexReference<T> {
    fn fetch(&mut self, name: &[u8], start: u64, end: u64, dst: &mut Vec<u8>) -> io::Result<()> {
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        guard.fetch(name, start, end, dst)
    }

    fn fetch_with_header(
        &mut self,
        header: &Header,
        ref_id: usize,
        start: u64,
        end: u64,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        guard.fetch_with_header(header, ref_id, start, end, dst)
    }
}

impl<T: ReferenceSource> SyncReferenceSource for MutexReference<T> {
    fn fetch(&self, header: &Header, ref_id: i32, start: u64, len: usize) -> io::Result<Vec<u8>> {
        let (idx, _) = resolve_header_ref(header, ref_id)?;
        let end = start.saturating_add(len as u64);
        let mut out = Vec::with_capacity(len.min(1 << 20));
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        guard.fetch_with_header(header, idx, start, end, &mut out)?;
        Ok(out)
    }

    fn sequence_len(&self, header: &Header, ref_id: i32) -> io::Result<u64> {
        let (_, sq) = resolve_header_ref(header, ref_id)?;
        Ok(u64::from(sq.length))
    }
}

/// One configured lookup location in [`RefCacheReference`].
#[derive(Debug, Clone, PartialEq, Eq)]
enum CacheEntry {
    /// `REF_CACHE` value, expanded with the rules of htslib `expand_cache_path`.
    RefCache(String),
    /// Directory element of `REF_PATH` (or a template given to
    /// [`RefCacheReference::from_dirs`]), expanded with the rules of htslib `expand_path`.
    RefPath(String),
    /// `URL=` element of `REF_PATH` naming a local path or a `file://` URL.
    LocalUrl(String),
    /// Plain directory probed with `%2s/%2s/%s`, `%2s/%s` and flat `%s` layouts.
    Dir(PathBuf),
}

impl CacheEntry {
    fn from_path(path: PathBuf) -> Self {
        if let Some(s) = path.to_str()
            && s.contains('%')
        {
            Self::RefPath(s.to_owned())
        } else {
            Self::Dir(path)
        }
    }

    /// Returns the local file paths to try for a 32-character lowercase hex MD5 string, in order.
    fn candidates(&self, md5_hex: &str) -> Vec<PathBuf> {
        match self {
            Self::RefCache(dir) => vec![PathBuf::from(expand_cache_path(dir, md5_hex))],
            Self::RefPath(dir) => vec![PathBuf::from(expand_path(md5_hex, dir, usize::MAX))],
            Self::LocalUrl(url) => local_url_path(&expand_path(md5_hex, url, 1))
                .into_iter()
                .map(PathBuf::from)
                .collect(),
            Self::Dir(dir) => vec![
                dir.join(&md5_hex[0..2])
                    .join(&md5_hex[2..4])
                    .join(&md5_hex[4..]),
                dir.join(&md5_hex[0..2]).join(&md5_hex[2..4]).join(md5_hex),
                dir.join(&md5_hex[0..2]).join(&md5_hex[2..]),
                dir.join(&md5_hex[0..2]).join(md5_hex),
                dir.join(md5_hex),
            ],
        }
    }

    /// Whether a candidate must be a regular file before it is read. htslib checks this for
    /// `REF_CACHE` and `REF_PATH` directories but opens `URL=` locations directly.
    fn requires_regular_file(&self) -> bool {
        !matches!(self, Self::LocalUrl(_))
    }
}

/// Parses an integer the way C `strtol(s, &endp, 10)` does, starting at `start`.
///
/// Returns the value (saturated) and the index just past the parsed text, or `start` when no
/// digits follow the optional white space and sign.
fn c_strtol(bytes: &[u8], start: usize) -> (i64, usize) {
    let mut i = start;
    while i < bytes.len() && matches!(bytes[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let negative = match bytes.get(i) {
        Some(b'-') => {
            i += 1;
            true
        },
        Some(b'+') => {
            i += 1;
            false
        },
        _ => false,
    };
    let digits_start = i;
    let mut value: i64 = 0;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        value = value
            .saturating_mul(10)
            .saturating_add(i64::from(bytes[i] - b'0'));
        i += 1;
    }
    if i == digits_start {
        return (0, start);
    }
    (if negative { -value } else { value }, i)
}

fn bytes_to_string(bytes: Vec<u8>) -> String {
    String::from_utf8(bytes).unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned())
}

/// Expands a `REF_PATH` directory element for `file` as htslib `expand_path` does.
///
/// Trailing `/` characters are removed. `%Ns` inserts the next `N` characters of `file` and `%s`
/// (or `%0s`) the rest; a `%` sequence with more than `max_s_digits` characters between `%` and
/// `s` is copied literally. Any part of `file` left over is appended after a `/`. The element
/// `.` (or `./`) yields `file` itself, a path relative to the working directory.
fn expand_path(file: &str, dirname: &str, max_s_digits: usize) -> String {
    let d = dirname.as_bytes();
    let mut end = d.len();
    while end > 1 && d[end - 1] == b'/' {
        end -= 1;
    }
    if file.starts_with('/') || (end == 1 && d[0] == b'.') {
        return file.to_owned();
    }
    let mut f = file.as_bytes();
    let mut out = Vec::with_capacity(end + f.len() + 2);
    let mut pos = 0;
    while let Some(off) = d[pos..].iter().position(|&b| b == b'%') {
        let cp = pos + off;
        let (len, endp) = c_strtol(d, cp + 1);
        if d.get(endp) != Some(&b's') || len < 0 || endp - cp - 1 > max_s_digits {
            let e = (endp + 1).min(end);
            out.extend_from_slice(&d[pos..e]);
            pos = e;
            continue;
        }
        out.extend_from_slice(&d[pos..cp]);
        let take = if len > 0 {
            usize::try_from(len).unwrap_or(usize::MAX).min(f.len())
        } else {
            f.len()
        };
        out.extend_from_slice(&f[..take]);
        f = &f[take..];
        pos = endp + 1;
    }
    if pos < end {
        out.extend_from_slice(&d[pos..end]);
    }
    if !f.is_empty() {
        if out.last().is_some_and(|&b| b != b'/') {
            out.push(b'/');
        }
        out.extend_from_slice(f);
    }
    bytes_to_string(out)
}

/// Expands the `REF_CACHE` value for `file` as htslib `expand_cache_path` does.
///
/// `%s` inserts the rest of `file` and `%Ns` the next `N` characters (`%0s` inserts nothing);
/// any other `%` sequence is copied literally. Any part of `file` left over is appended after a
/// `/`.
fn expand_cache_path(dir: &str, file: &str) -> String {
    let d = dir.as_bytes();
    let mut f = file.as_bytes();
    let mut out = Vec::with_capacity(d.len() + f.len() + 2);
    let mut pos = 0;
    while let Some(off) = d[pos..].iter().position(|&b| b == b'%') {
        let cp = pos + off;
        out.extend_from_slice(&d[pos..cp]);
        let next = cp + 1;
        match d.get(next) {
            Some(b's') => {
                out.extend_from_slice(f);
                f = &[];
                pos = next + 1;
            },
            Some(c) if c.is_ascii_digit() => {
                let (len, endp) = c_strtol(d, next);
                if d.get(endp) == Some(&b's') {
                    let take = usize::try_from(len).unwrap_or(usize::MAX).min(f.len());
                    out.extend_from_slice(&f[..take]);
                    f = &f[take..];
                    pos = endp + 1;
                } else {
                    out.extend_from_slice(&[b'%', *c]);
                    pos = next + 1;
                }
            },
            Some(&c) => {
                out.extend_from_slice(&[b'%', c]);
                pos = next + 1;
            },
            None => {
                out.push(b'%');
                pos = next;
            },
        }
    }
    out.extend_from_slice(&d[pos..]);
    if !f.is_empty() {
        if out.last().is_some_and(|&b| b != b'/') {
            out.push(b'/');
        }
        out.extend_from_slice(f);
    }
    bytes_to_string(out)
}

/// Returns the URL scheme of `s` as htslib `find_scheme_handler` detects it: 2 to 11 characters
/// from `[A-Za-z0-9+.-]` followed by `:`, lowercased.
fn url_scheme(s: &str) -> Option<String> {
    let b = s.as_bytes();
    let n = b
        .iter()
        .take(12)
        .position(|&c| !(c.is_ascii_alphanumeric() || matches!(c, b'+' | b'-' | b'.')))?;
    if b[n] != b':' || n <= 1 {
        return None;
    }
    Some(s[..n].to_ascii_lowercase())
}

/// Schemes that htslib opens with a network or cloud-storage handler.
const REMOTE_SCHEMES: &[&str] = &[
    "http", "https", "ftp", "ftps", "sftp", "scp", "s3", "s3+http", "s3+https", "gs", "gs+http",
    "gs+https", "dict", "gopher", "gophers", "imap", "imaps", "ldap", "ldaps", "mqtt", "pop3",
    "pop3s", "rtmp", "rtsp", "smb", "smbs", "smtp", "smtps", "telnet", "tftp", "ws", "wss",
];

/// Returns `true` if htslib `hisremote` treats `s` as a remote location.
fn is_remote(s: &str) -> bool {
    match url_scheme(s).as_deref() {
        Some("preload") => is_remote(&s["preload:".len()..]),
        Some(scheme) => REMOTE_SCHEMES.contains(&scheme),
        None => false,
    }
}

/// Maps an expanded `URL=` location to the local path htslib `hopen` would read, or `None` for
/// a remote or unsupported scheme.
fn local_url_path(url: &str) -> Option<String> {
    match url_scheme(url).as_deref() {
        None => Some(url.to_owned()),
        Some("file") => {
            if let Some(rest) = url.strip_prefix("file://localhost/") {
                Some(format!("/{rest}"))
            } else {
                url.strip_prefix("file://")
                    .filter(|rest| rest.starts_with('/'))
                    .map(str::to_owned)
            }
        },
        Some(scheme) if REMOTE_SCHEMES.contains(&scheme) => None,
        Some("data" | "mem" | "preload" | "crypt4gh") => None,
        // htslib opens a path with an unregistered scheme as a plain file name.
        Some(_) => Some(url.to_owned()),
    }
}

/// Splits a `REF_PATH` value into elements as htslib `tokenise_search_path` does.
///
/// Elements are separated by `:`; `::` stands for a literal `:`. An element starting with
/// `http:`, `https:` or `ftp:` (optionally after `|` or `URL=`) keeps the `:` of its scheme and
/// of a `host:port`. Empty elements are skipped, and `./` is appended as the last element unless
/// the value ends with `:`, which ends the list early as it does in htslib.
fn tokenise_search_path(search_path: &str) -> Vec<String> {
    const URL_PREFIXES: [&[u8]; 9] = [
        b"http:",
        b"https:",
        b"ftp:",
        b"|http:",
        b"|https:",
        b"|ftp:",
        b"URL=http:",
        b"URL=https:",
        b"URL=ftp:",
    ];
    let s = search_path.as_bytes();
    let len = s.len();
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut out: Vec<u8> = Vec::with_capacity(len + 5);
    let mut i = 0;
    while i < len {
        if i + 1 < len && s[i] == b':' && s[i + 1] == b':' {
            out.push(b':');
            i += 2;
            continue;
        }
        if (i == 0 || s[i - 1] == b':') && URL_PREFIXES.iter().any(|p| s[i..].starts_with(p)) {
            loop {
                let c = at(i);
                out.push(c);
                if i >= len {
                    break;
                }
                i += 1;
                if c == b':' {
                    break;
                }
            }
            if at(i) == b':' {
                i += 1;
            }
            for _ in 0..2 {
                if at(i) == b'/' {
                    out.push(b'/');
                    i += 1;
                }
            }
            loop {
                out.push(at(i));
                i += 1;
                if !(i < len && at(i) != b':' && at(i) != b'/') {
                    break;
                }
            }
            out.push(at(i));
            i += 1;
            if at(i) == b':' {
                i += 1;
            }
        }
        if at(i) == b':' {
            if out.last().is_some_and(|&b| b != 0) {
                out.push(0);
            }
        } else {
            out.push(at(i));
        }
        i += 1;
    }
    if !out.is_empty() {
        out.push(0);
    }
    out.extend_from_slice(b"./\0\0");
    out.split(|&b| b == 0)
        .take_while(|e| !e.is_empty())
        .map(|e| bytes_to_string(e.to_vec()))
        .collect()
}

/// Builds the lookup entries for `REF_CACHE` and `REF_PATH` values in htslib order: the
/// `REF_CACHE` location first, then each `REF_PATH` element. Remote `REF_PATH` elements are
/// skipped, since this source reads local files only.
fn parse_env_entries(ref_cache: Option<&str>, ref_path: Option<&str>) -> Vec<CacheEntry> {
    let mut entries = Vec::new();
    if let Some(cache) = ref_cache
        && !cache.is_empty()
    {
        entries.push(CacheEntry::RefCache(cache.to_owned()));
    }
    for element in tokenise_search_path(ref_path.unwrap_or("")) {
        let location = element.strip_prefix('|').unwrap_or(&element);
        if let Some(url) = location.strip_prefix("URL=") {
            if !is_remote(url) {
                entries.push(CacheEntry::LocalUrl(url.to_owned()));
            }
        } else if !is_remote(location) {
            entries.push(CacheEntry::RefPath(location.to_owned()));
        }
    }
    entries
}

/// Parses a 32-hex-digit MD5 string (case-insensitive) into its 16-byte digest and lowercase
/// 32-byte ASCII hex representation.
fn parse_md5_hex(raw: &[u8]) -> Option<([u8; 16], [u8; 32])> {
    if raw.len() != 32 {
        return None;
    }
    let hex_val = |b: u8| -> Option<u8> {
        match b {
            b'0'..=b'9' => Some(b - b'0'),
            b'a'..=b'f' => Some(b - b'a' + 10),
            b'A'..=b'F' => Some(b - b'A' + 10),
            _ => None,
        }
    };
    let mut digest = [0u8; 16];
    let mut lower = [0u8; 32];
    for i in 0..16 {
        let hi = hex_val(raw[2 * i])?;
        let lo = hex_val(raw[2 * i + 1])?;
        digest[i] = (hi << 4) | lo;
        lower[2 * i] = raw[2 * i].to_ascii_lowercase();
        lower[2 * i + 1] = raw[2 * i + 1].to_ascii_lowercase();
    }
    Some((digest, lower))
}

/// Reads one candidate reference file. Returns `Ok(None)` when it does not exist or, with
/// `regular_only`, is not a regular file; other errors are returned so the caller can report them
/// after trying the remaining candidates.
fn read_candidate(path: &Path, regular_only: bool) -> io::Result<Option<Vec<u8>>> {
    if regular_only {
        match std::fs::metadata(path) {
            Ok(meta) if meta.is_file() => {},
            Ok(_) => return Ok(None),
            Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(e),
        }
    }
    match std::fs::read(path) {
        Ok(bytes) => Ok(Some(bytes)),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e),
    }
}

struct CachedContig {
    bases: Arc<Vec<u8>>,
    last_used: AtomicU64,
}

struct ContigCache {
    max_bytes: usize,
    used_bytes: usize,
    entries: HashMap<[u8; 16], CachedContig>,
    /// Most recently loaded contig that is larger than `max_bytes`.
    oversize: Option<([u8; 16], Arc<Vec<u8>>)>,
}

impl ContigCache {
    fn new(max_bytes: usize) -> Self {
        Self {
            max_bytes,
            used_bytes: 0,
            entries: HashMap::new(),
            oversize: None,
        }
    }

    fn get(&self, key: &[u8; 16], tick: u64) -> Option<Arc<Vec<u8>>> {
        if let Some(entry) = self.entries.get(key) {
            entry.last_used.store(tick, Ordering::Relaxed);
            return Some(Arc::clone(&entry.bases));
        }
        match &self.oversize {
            Some((k, bases)) if k == key => Some(Arc::clone(bases)),
            _ => None,
        }
    }

    fn insert(&mut self, key: [u8; 16], bases: Arc<Vec<u8>>, tick: u64) {
        let len = bases.len();
        if len > self.max_bytes {
            self.oversize = Some((key, bases));
            return;
        }
        if let Some(existing) = self.entries.get(&key) {
            existing.last_used.store(tick, Ordering::Relaxed);
            return;
        }
        while self.used_bytes + len > self.max_bytes {
            let Some((&evict_key, _)) = self
                .entries
                .iter()
                .min_by_key(|(_, v)| v.last_used.load(Ordering::Relaxed))
            else {
                break;
            };
            if let Some(removed) = self.entries.remove(&evict_key) {
                self.used_bytes -= removed.bases.len();
            }
        }
        self.used_bytes += len;
        self.entries.insert(
            key,
            CachedContig {
                bases,
                last_used: AtomicU64::new(tick),
            },
        );
    }
}

/// Result of one contig load, shared with the threads waiting for it.
type SharedLoad = Result<Arc<Vec<u8>>, (io::ErrorKind, String)>;

/// A contig load in progress; threads that need the same digest wait for its result.
#[derive(Default)]
struct InFlightLoad {
    result: Mutex<Option<SharedLoad>>,
    ready: Condvar,
}

impl InFlightLoad {
    fn wait(&self) -> io::Result<Arc<Vec<u8>>> {
        let mut guard = self
            .result
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        loop {
            match guard.as_ref() {
                Some(Ok(bases)) => return Ok(Arc::clone(bases)),
                Some(Err((kind, msg))) => return Err(io::Error::new(*kind, msg.clone())),
                None => {
                    guard = self
                        .ready
                        .wait(guard)
                        .unwrap_or_else(std::sync::PoisonError::into_inner);
                },
            }
        }
    }
}

/// Publishes the outcome of a load to waiting threads and removes it from the in-flight map,
/// also when the loading thread unwinds.
struct LoadCompletion<'a> {
    loading: &'a Mutex<HashMap<[u8; 16], Arc<InFlightLoad>>>,
    slot: &'a InFlightLoad,
    digest: [u8; 16],
    outcome: Option<SharedLoad>,
}

impl Drop for LoadCompletion<'_> {
    fn drop(&mut self) {
        let outcome = self.outcome.take().unwrap_or_else(|| {
            Err((
                io::ErrorKind::Other,
                "reference cache load did not complete".to_owned(),
            ))
        });
        self.loading
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .remove(&self.digest);
        *self
            .slot
            .result
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = Some(outcome);
        self.slot.ready.notify_all();
    }
}

/// Local filesystem MD5 reference cache resolving `@SQ M5:` digests from `REF_CACHE` and
/// `REF_PATH` locations.
///
/// [`from_env`](Self::from_env) searches the locations htslib searches, in the same order and
/// with the same path expansion: the `REF_CACHE` location, then each `REF_PATH` element, then
/// the working directory. Remote URLs (`http://`, `https://`, `ftp://`, `s3://`, ...) are
/// skipped, since this source reads local files only. A location that does not exist, is not a
/// regular file or cannot be read is skipped. Loaded contigs have ASCII whitespace stripped, are
/// uppercased, and are verified against their MD5 digest by default.
///
/// # Memory
///
/// Loaded contigs are kept in an LRU cache bounded by
/// [`with_cache_bytes`](Self::with_cache_bytes) (512 MiB by default) behind a [`RwLock`]. The
/// most recently loaded contig that is larger than the budget is kept as well, outside the
/// budget, so fetches along one large contig read its file once; fetches that alternate between
/// two such contigs reload them. Each digest is loaded by one thread at a time: other threads
/// that need it wait for that load, which holds one buffer of the file's size. Each fetch copies
/// its window out of the contig.
///
/// Implements both [`SyncReferenceSource`] and [`ReferenceSource`].
pub struct RefCacheReference {
    entries: Vec<CacheEntry>,
    verify_md5: bool,
    cache: RwLock<ContigCache>,
    /// Contig loads in progress, by digest.
    loading: Mutex<HashMap<[u8; 16], Arc<InFlightLoad>>>,
    clock: AtomicU64,
    /// Number of contig file loads, for tests.
    #[cfg(test)]
    loads: std::sync::atomic::AtomicUsize,
}

impl fmt::Debug for RefCacheReference {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (cached_contigs, cached_bytes, max_bytes) = {
            let cache = self
                .cache
                .read()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            (cache.entries.len(), cache.used_bytes, cache.max_bytes)
        };
        f.debug_struct("RefCacheReference")
            .field("entries", &self.entries)
            .field("verify_md5", &self.verify_md5)
            .field("cached_contigs", &cached_contigs)
            .field("cached_bytes", &cached_bytes)
            .field("max_cache_bytes", &max_bytes)
            .finish()
    }
}

impl RefCacheReference {
    /// Creates a reference cache from the `REF_CACHE` and `REF_PATH` environment variables, as
    /// htslib does.
    ///
    /// `REF_CACHE` is one location: `%s` stands for the digest, `%Ns` for its next `N`
    /// characters, and any part of the digest left over is appended after a `/`. `REF_PATH` is a
    /// `:`-separated list (`::` stands for a literal `:`) searched in order, with the same
    /// expansion (`%s` and `%0s` insert the rest of the digest); a `|` before an element is
    /// ignored, and `URL=` elements are read when they name a local path or a `file://` URL.
    /// When `REF_PATH` is unset, `RAWDATA` is used. The working directory (`./<digest>`) is
    /// searched last, unless `REF_PATH` ends with `:`.
    #[must_use]
    pub fn from_env() -> Self {
        let ref_cache = std::env::var("REF_CACHE").ok();
        let ref_path = std::env::var("REF_PATH")
            .or_else(|_| std::env::var("RAWDATA"))
            .ok();
        Self::with_entries(parse_env_entries(ref_cache.as_deref(), ref_path.as_deref()))
    }

    /// Creates a reference cache searching the given local directories or templates in order.
    ///
    /// Paths containing `%` (such as `/cache/%2s/%2s/%s`) are expanded as `REF_PATH` elements
    /// are by [`from_env`](Self::from_env); plain directories are probed with `%2s/%2s/%s`,
    /// `%2s/%s` and flat `%s` layouts.
    #[must_use]
    pub fn from_dirs(dirs: Vec<PathBuf>) -> Self {
        Self::with_entries(dirs.into_iter().map(CacheEntry::from_path).collect())
    }

    fn with_entries(entries: Vec<CacheEntry>) -> Self {
        Self {
            entries,
            verify_md5: true,
            cache: RwLock::new(ContigCache::new(DEFAULT_REF_CACHE_BYTES)),
            loading: Mutex::new(HashMap::new()),
            clock: AtomicU64::new(1),
            #[cfg(test)]
            loads: std::sync::atomic::AtomicUsize::new(0),
        }
    }

    /// Sets the memory budget in bytes for the LRU contig cache (default: 512 MiB).
    ///
    /// A contig larger than the budget is not added to the LRU cache; only the most recently
    /// loaded such contig is kept. With `0`, that one contig is all that is kept.
    #[must_use]
    pub fn with_cache_bytes(mut self, bytes: usize) -> Self {
        self.cache = RwLock::new(ContigCache::new(bytes));
        self
    }

    /// Sets whether loaded contigs are checked against their `@SQ M5:` MD5 digest (default
    /// `true`).
    #[must_use]
    pub fn with_verify_md5(mut self, verify: bool) -> Self {
        self.verify_md5 = verify;
        self
    }

    fn cached(&self, digest: &[u8; 16], tick: u64) -> Option<Arc<Vec<u8>>> {
        self.cache
            .read()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .get(digest, tick)
    }

    /// Returns the contig with `digest`, loading it unless it is cached. Only one thread loads a
    /// given digest at a time; others that miss meanwhile wait for its result.
    fn load_md5(&self, digest: [u8; 16], lower_hex: &[u8; 32]) -> io::Result<Arc<Vec<u8>>> {
        let tick = self.clock.fetch_add(1, Ordering::Relaxed);
        if let Some(bases) = self.cached(&digest, tick) {
            return Ok(bases);
        }
        let slot = {
            let mut loading = self
                .loading
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            if let Some(slot) = loading.get(&digest).map(Arc::clone) {
                drop(loading);
                return slot.wait();
            }
            // A load that completed after the check above inserted its contig before leaving
            // the in-flight map.
            if let Some(bases) = self.cached(&digest, tick) {
                return Ok(bases);
            }
            let slot = Arc::new(InFlightLoad::default());
            loading.insert(digest, Arc::clone(&slot));
            slot
        };
        let mut completion = LoadCompletion {
            loading: &self.loading,
            slot: &slot,
            digest,
            outcome: None,
        };
        let result = self.read_contig(digest, lower_hex);
        if let Ok(bases) = &result {
            self.cache
                .write()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .insert(digest, Arc::clone(bases), tick);
        }
        completion.outcome = Some(match &result {
            Ok(bases) => Ok(Arc::clone(bases)),
            Err(e) => Err((e.kind(), e.to_string())),
        });
        drop(completion);
        result
    }

    /// Reads, normalizes and verifies the contig with `digest` from the first location that
    /// holds it.
    fn read_contig(&self, digest: [u8; 16], lower_hex: &[u8; 32]) -> io::Result<Arc<Vec<u8>>> {
        #[cfg(test)]
        self.loads.fetch_add(1, Ordering::Relaxed);
        let md5_str = std::str::from_utf8(lower_hex).expect("hex bytes are ASCII");
        let mut raw = None;
        let mut last_err: Option<(PathBuf, io::Error)> = None;
        'entries: for entry in &self.entries {
            for path in entry.candidates(md5_str) {
                match read_candidate(&path, entry.requires_regular_file()) {
                    Ok(Some(bytes)) => {
                        raw = Some(bytes);
                        break 'entries;
                    },
                    Ok(None) => {},
                    Err(e) => last_err = Some((path, e)),
                }
            }
        }
        let raw = raw.ok_or_else(|| {
            let detail = last_err.map_or_else(String::new, |(path, e)| {
                format!(" (last error: {}: {e})", path.display())
            });
            io::Error::new(
                io::ErrorKind::NotFound,
                format!("reference MD5 {md5_str} not found in local reference cache{detail}"),
            )
        })?;

        let mut bases = raw;
        bases.retain(u8::is_ascii_graphic);
        bases.make_ascii_uppercase();

        if self.verify_md5 {
            let actual: [u8; 16] = Md5::digest(&bases).into();
            if actual != digest {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("cached reference MD5 mismatch for {md5_str}"),
                ));
            }
        }

        Ok(Arc::new(bases))
    }

    fn load_for_header(&self, header: &Header, ref_id: i32) -> io::Result<Arc<Vec<u8>>> {
        let (idx, sq) = resolve_header_ref(header, ref_id)?;
        let record = header.reference_sequence_record(idx).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "@SQ record missing for reference {}",
                    String::from_utf8_lossy(&sq.name)
                ),
            )
        })?;
        let m5 = record.get(b"M5").ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "@SQ {} lacks an M5 MD5 digest for reference cache lookup",
                    String::from_utf8_lossy(&sq.name)
                ),
            )
        })?;
        let (digest, lower_hex) = parse_md5_hex(m5).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "invalid @SQ M5 digest for {}: {}",
                    String::from_utf8_lossy(&sq.name),
                    String::from_utf8_lossy(m5)
                ),
            )
        })?;
        self.load_md5(digest, &lower_hex)
    }
}

impl SyncReferenceSource for RefCacheReference {
    fn fetch(&self, header: &Header, ref_id: i32, start: u64, len: usize) -> io::Result<Vec<u8>> {
        let contig = self.load_for_header(header, ref_id)?;
        let s = usize::try_from(start)
            .unwrap_or(contig.len())
            .min(contig.len());
        let e = s.saturating_add(len).min(contig.len());
        Ok(contig[s..e].to_vec())
    }

    fn sequence_len(&self, header: &Header, ref_id: i32) -> io::Result<u64> {
        let contig = self.load_for_header(header, ref_id)?;
        Ok(contig.len() as u64)
    }
}

impl ReferenceSource for RefCacheReference {
    fn fetch(&mut self, name: &[u8], start: u64, end: u64, dst: &mut Vec<u8>) -> io::Result<()> {
        let Some((digest, lower_hex)) = parse_md5_hex(name) else {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "RefCacheReference requires an @SQ M5 digest or 32-hex MD5 name (got {})",
                    String::from_utf8_lossy(name)
                ),
            ));
        };
        let contig = self.load_md5(digest, &lower_hex)?;
        let s = usize::try_from(start)
            .unwrap_or(contig.len())
            .min(contig.len());
        let e = usize::try_from(end)
            .unwrap_or(contig.len())
            .min(contig.len());
        if s < e {
            dst.extend_from_slice(&contig[s..e]);
        }
        Ok(())
    }

    fn fetch_with_header(
        &mut self,
        header: &Header,
        ref_id: usize,
        start: u64,
        end: u64,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        let id = i32::try_from(ref_id).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "reference id exceeds i32::MAX")
        })?;
        let len = usize::try_from(end.saturating_sub(start)).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "reference range too large")
        })?;
        let bases = <Self as SyncReferenceSource>::fetch(self, header, id, start, len)?;
        dst.extend_from_slice(&bases);
        Ok(())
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

    fn hex_md5(seq: &[u8]) -> String {
        let digest = segment_md5(seq);
        let mut s = String::with_capacity(32);
        for b in digest {
            s.push_str(&format!("{b:02x}"));
        }
        s
    }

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

    #[test]
    fn parse_env_entries_ignores_remote_urls_and_preserves_local_templates() {
        let entries = parse_env_entries(
            Some("/tmp/refcache/%2s/%2s/%s"),
            Some(
                "http://www.ebi.ac.uk/ena/cram/md5/%s:/data/refs/%2s/%s:https://example.org:8443/md5/%s:https://example.org:8443:/local/dir:ftp://ftp.example.org/ref/%s:/flat/dir",
            ),
        );
        assert_eq!(
            entries,
            vec![
                CacheEntry::RefCache("/tmp/refcache/%2s/%2s/%s".to_owned()),
                CacheEntry::RefPath("/data/refs/%2s/%s".to_owned()),
                CacheEntry::RefPath("/local/dir".to_owned()),
                CacheEntry::RefPath("/flat/dir".to_owned()),
                CacheEntry::RefPath("./".to_owned()),
            ]
        );
    }

    #[test]
    fn tokenise_search_path_matches_htslib() {
        let t = |s: &str| tokenise_search_path(s);
        assert_eq!(t(""), ["./"]);
        assert_eq!(t("/a:/b"), ["/a", "/b", "./"]);
        assert_eq!(t("/a::b/%s"), ["/a:b/%s", "./"]);
        assert_eq!(t("/a::"), ["/a:", "./"]);
        assert_eq!(t(":/a::/b:"), ["/a:/b"]);
        // A trailing `:` ends the list before the working directory, as in htslib.
        assert_eq!(t("/a:"), ["/a"]);
        assert_eq!(
            t("http://h:8080/x/%s:/l"),
            ["http://h:8080/x/%s", "/l", "./"]
        );
        assert_eq!(
            t("|http://h/%s:URL=https://h:1/%s:|/l"),
            ["|http://h/%s", "URL=https://h:1/%s", "|/l", "./"]
        );
    }

    #[test]
    fn parse_env_entries_handles_pipe_url_and_unset_values() {
        assert_eq!(
            parse_env_entries(Some(""), None),
            [CacheEntry::RefPath("./".to_owned())]
        );
        assert_eq!(
            parse_env_entries(
                None,
                Some("|/a/%2s:URL=file::///b/%s:URL=http://h/%s:URL=/c/%s:s3:://bucket/%s")
            ),
            [
                CacheEntry::RefPath("/a/%2s".to_owned()),
                CacheEntry::LocalUrl("file:///b/%s".to_owned()),
                CacheEntry::LocalUrl("/c/%s".to_owned()),
                CacheEntry::RefPath("./".to_owned()),
            ]
        );
    }

    #[test]
    fn expand_path_matches_htslib() {
        let md5 = "0123456789abcdef0123456789abcdef";
        let e = |dir: &str| expand_path(md5, dir, usize::MAX);
        assert_eq!(e("/c/%2s/%2s/%s"), "/c/01/23/456789abcdef0123456789abcdef");
        assert_eq!(e("/c/%2s/%2s"), "/c/01/23/456789abcdef0123456789abcdef");
        assert_eq!(e("/c/%2s/%2s//"), "/c/01/23/456789abcdef0123456789abcdef");
        assert_eq!(e("/c/%2s%2s"), "/c/0123/456789abcdef0123456789abcdef");
        assert_eq!(e("/c/%s/"), format!("/c/{md5}"));
        assert_eq!(e("/c/%0s"), format!("/c/{md5}"));
        assert_eq!(e("/c/%s%s"), format!("/c/{md5}"));
        assert_eq!(e("/c"), format!("/c/{md5}"));
        assert_eq!(e("/"), format!("/{md5}"));
        assert_eq!(e("./"), md5);
        assert_eq!(e("."), md5);
        assert_eq!(e("/c/%%s"), format!("/c/%%s/{md5}"));
        assert_eq!(e("/c/%+2s/%2s"), "/c/01/23/456789abcdef0123456789abcdef");
        assert_eq!(e("/c/%-2s"), format!("/c/%-2s/{md5}"));
        assert_eq!(e("/c/%x/%"), format!("/c/%x/%/{md5}"));
        assert_eq!(e("/c/%40s"), format!("/c/{md5}"));
        // `URL=` locations allow one digit between `%` and `s`.
        assert_eq!(expand_path(md5, "/c/%12s", 1), format!("/c/%12s/{md5}"));
        assert_eq!(
            expand_path(md5, "/c/%2s/%s", 1),
            "/c/01/23456789abcdef0123456789abcdef"
        );
    }

    #[test]
    fn expand_cache_path_matches_htslib() {
        let md5 = "0123456789abcdef0123456789abcdef";
        let e = |dir: &str| expand_cache_path(dir, md5);
        assert_eq!(e("/c/%2s/%2s/%s"), "/c/01/23/456789abcdef0123456789abcdef");
        assert_eq!(e("/c/%2s/%2s"), "/c/01/23/456789abcdef0123456789abcdef");
        assert_eq!(e("/c/%2s/%2s/%0s"), "/c/01/23/456789abcdef0123456789abcdef");
        assert_eq!(e("/c"), format!("/c/{md5}"));
        assert_eq!(e("/c/"), format!("/c/{md5}"));
        assert_eq!(e("/c/%s"), format!("/c/{md5}"));
        assert_eq!(e("/c/%x"), format!("/c/%x/{md5}"));
        assert_eq!(e("/c/%2x"), format!("/c/%2x/{md5}"));
        assert_eq!(e("/c/%"), format!("/c/%/{md5}"));
    }

    #[test]
    fn local_url_path_maps_file_urls() {
        assert_eq!(local_url_path("file:///a/b").as_deref(), Some("/a/b"));
        assert_eq!(local_url_path("file://localhost/a").as_deref(), Some("/a"));
        assert_eq!(local_url_path("file://host/a"), None);
        assert_eq!(local_url_path("/a/b").as_deref(), Some("/a/b"));
        assert_eq!(local_url_path("http://h/a"), None);
        assert_eq!(local_url_path("S3://b/a"), None);
        assert!(is_remote("preload:https://h/a"));
        assert!(!is_remote("preload:/a"));
        assert!(!is_remote("c:/a"));
    }

    /// Returns a runnable `samtools`, from `OKAZAKI_TEST_SAMTOOLS` or `PATH`.
    fn find_samtools() -> Option<PathBuf> {
        let candidate = std::env::var_os("OKAZAKI_TEST_SAMTOOLS")
            .map_or_else(|| PathBuf::from("samtools"), PathBuf::from);
        std::process::Command::new(&candidate)
            .arg("--version")
            .output()
            .is_ok_and(|o| o.status.success())
            .then_some(candidate)
    }

    /// `REF_CACHE` / `REF_PATH` lookups resolve the same reference as samtools 1.24. Each case
    /// records the samtools outcome; when samtools is available it is also run on every case.
    #[test]
    fn ref_cache_env_lookup_matches_samtools() {
        use std::os::unix::fs::PermissionsExt;

        use okazaki_sam::{CigarKind, CigarOp, Flags};

        use crate::{Record, WriterBuilder};

        let dir = scratch_dir("refpath-samtools");
        let d = dir.display().to_string();
        let seq = b"ACGTACGTAAACCCGGGTTTACGTACGT";
        let (header, m5) = header_with_m5(seq);
        let nested = dir.join("cache").join(&m5[0..2]).join(&m5[2..4]);
        std::fs::create_dir_all(&nested).unwrap();
        std::fs::write(nested.join(&m5[4..]), seq).unwrap();
        std::fs::create_dir_all(dir.join("flat")).unwrap();
        std::fs::write(dir.join("flat").join(&m5), seq).unwrap();
        std::fs::create_dir_all(dir.join("col:on").join(&m5[0..2])).unwrap();
        std::fs::write(dir.join("col:on").join(&m5[0..2]).join(&m5[2..]), seq).unwrap();
        std::fs::create_dir_all(dir.join("isdir").join(&m5)).unwrap();
        std::fs::create_dir_all(dir.join("unreadable")).unwrap();
        let unreadable = dir.join("unreadable").join(&m5);
        std::fs::write(&unreadable, seq).unwrap();
        std::fs::set_permissions(&unreadable, std::fs::Permissions::from_mode(0o000)).unwrap();
        let noperm = dir.join("noperm");
        std::fs::create_dir_all(&noperm).unwrap();
        std::fs::set_permissions(&noperm, std::fs::Permissions::from_mode(0o000)).unwrap();

        let cases: Vec<(String, String, bool)> = vec![
            (String::new(), format!("{d}/cache/%2s/%2s"), true),
            (String::new(), format!("{d}/cache/%2s/%2s/"), true),
            (String::new(), format!("{d}/cache/%2s/%2s/%s/"), true),
            (String::new(), format!("{d}/nope/%2s/%2s"), false),
            (String::new(), format!("{d}/cache/%2s%2s"), false),
            (String::new(), format!("{d}/cache/%2s/%2s/%%s"), false),
            (String::new(), format!("{d}/cache/%+2s/%2s"), true),
            (String::new(), format!("{d}/flat/%s%s"), true),
            (String::new(), format!("{d}/flat/%0s"), true),
            (String::new(), format!("{d}/isdir:{d}/flat"), true),
            (
                String::new(),
                format!("{d}/noperm/%s:{d}/cache/%2s/%2s"),
                true,
            ),
            (
                String::new(),
                format!("{d}/unreadable:{d}/cache/%2s/%2s"),
                true,
            ),
            (String::new(), format!("{d}/col::on/%2s"), true),
            (String::new(), format!("{d}/col:on/%2s"), false),
            (String::new(), format!("|{d}/flat"), true),
            (String::new(), format!("|{d}/cache/%2s/%2s"), true),
            (String::new(), format!("URL=file://{d}/flat/%s"), true),
            (String::new(), format!("URL={d}/flat/%s"), true),
            (String::new(), format!("URL={d}/cache/%2s/%2s/%s"), true),
            (format!("{d}/flat"), format!("{d}/nope"), true),
            (format!("{d}/flat/%s"), format!("{d}/nope"), true),
            (format!("{d}/cache/%2s/%2s/%s"), format!("{d}/nope"), true),
            (format!("{d}/cache/%2s/%2s"), format!("{d}/nope"), true),
            (format!("{d}/cache/%2s/%2s/%0s"), format!("{d}/nope"), true),
            (format!("{d}/cache"), format!("{d}/nope"), false),
            (format!("{d}/isdir/%s/.."), format!("{d}/flat"), true),
        ];

        let samtools = find_samtools();
        let cram_path = dir.join("in.cram");
        if samtools.is_some() {
            let record = Record {
                name: b"r1".to_vec(),
                flags: Flags::empty(),
                reference_id: Some(0),
                alignment_start: Some(9),
                mapping_quality: Some(60),
                cigar: vec![CigarOp::new(CigarKind::Match, 8)],
                sequence: b"AAACCAGG".to_vec(),
                quality_scores: vec![30; 8],
                ..Record::default()
            };
            let mut writer = WriterBuilder::new()
                .set_reference(MemoryReference::new().with_sequence("chr1", seq.to_vec()))
                .build_from_writer(Vec::new())
                .unwrap();
            writer.write_header(&header).unwrap();
            writer.write_record(&record).unwrap();
            std::fs::write(&cram_path, writer.finish().unwrap()).unwrap();
        }

        for (ref_cache, ref_path, expected) in &cases {
            let cache = RefCacheReference::with_entries(parse_env_entries(
                Some(ref_cache.as_str()),
                Some(ref_path.as_str()),
            ));
            let found = cache.fetch(&header, 0, 0, seq.len());
            assert_eq!(
                found.is_ok(),
                *expected,
                "okazaki REF_CACHE={ref_cache:?} REF_PATH={ref_path:?}: {found:?}"
            );
            if *expected {
                assert_eq!(found.unwrap(), seq);
            }
            if let Some(samtools) = &samtools {
                let out = std::process::Command::new(samtools)
                    .arg("view")
                    .arg(&cram_path)
                    .current_dir(&dir)
                    .env("REF_CACHE", ref_cache)
                    .env("REF_PATH", ref_path)
                    .output()
                    .unwrap();
                let samtools_found = out.status.success() && !out.stdout.is_empty();
                assert_eq!(
                    samtools_found,
                    *expected,
                    "samtools REF_CACHE={ref_cache:?} REF_PATH={ref_path:?}: {}",
                    String::from_utf8_lossy(&out.stderr)
                );
            }
        }

        std::fs::set_permissions(&unreadable, std::fs::Permissions::from_mode(0o644)).unwrap();
        std::fs::set_permissions(&noperm, std::fs::Permissions::from_mode(0o755)).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn memory_reference_sync_and_mutable() {
        let mut header = Header::new();
        header.add_reference("chr1", 12).unwrap();
        let mem = MemoryReference::new().with_sequence("chr1", b"ACGTACGTACGT");
        assert_eq!(mem.sequence_len(&header, 0).unwrap(), 12);
        assert_eq!(mem.fetch(&header, 0, 4, 4).unwrap(), b"ACGT");
        assert_eq!(mem.fetch(&header, 0, 10, 10).unwrap(), b"GT");
        assert_eq!(mem.fetch(&header, 0, 20, 5).unwrap(), b"");
        assert_eq!(
            mem.fetch(&header, 1, 0, 4).unwrap_err().kind(),
            io::ErrorKind::NotFound
        );
    }

    #[test]
    fn ref_cache_resolves_templates_strips_whitespace_and_verifies_md5() {
        let dir =
            std::env::temp_dir().join(format!("okazaki-cram-refcache-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let seq1 = b"ACGTACGTAAACCCGGGTTT";
        let m5_1 = hex_md5(seq1);
        let p1 = dir.join(&m5_1[0..2]).join(&m5_1[2..4]).join(&m5_1[4..]);
        std::fs::create_dir_all(p1.parent().unwrap()).unwrap();
        std::fs::write(&p1, b"acgt\nacgt\r\nAAAC CC\tGGGTTT\n").unwrap();

        let seq2 = b"TTTTGGGGCCCCAAAA";
        let m5_2 = hex_md5(seq2);
        let p2 = dir.join(&m5_2[0..2]).join(&m5_2[2..]);
        std::fs::create_dir_all(p2.parent().unwrap()).unwrap();
        std::fs::write(&p2, seq2).unwrap();

        let seq3 = b"NNNNACGT";
        let m5_3 = hex_md5(seq3);
        let p3 = dir.join(&m5_3);
        std::fs::write(&p3, seq3).unwrap();

        let mut header = Header::new();
        header.add_reference("chr1", seq1.len() as u32).unwrap();
        // Uppercase M5 tests case-insensitive lookup.
        header
            .set_reference_sequence_field(0, *b"M5", m5_1.to_ascii_uppercase())
            .unwrap();
        header.add_reference("chr2", seq2.len() as u32).unwrap();
        header
            .set_reference_sequence_field(1, *b"M5", m5_2.as_str())
            .unwrap();
        header.add_reference("chr3", seq3.len() as u32).unwrap();
        header
            .set_reference_sequence_field(2, *b"M5", m5_3.as_str())
            .unwrap();

        let cache = RefCacheReference::from_dirs(vec![dir.clone()]).with_cache_bytes(32);
        assert_eq!(cache.sequence_len(&header, 0).unwrap(), seq1.len() as u64);
        assert_eq!(cache.fetch(&header, 0, 4, 8).unwrap(), b"ACGTAAAC");
        assert_eq!(cache.fetch(&header, 1, 0, 16).unwrap(), seq2);
        // Trigger LRU eviction by loading chr3.
        assert_eq!(cache.fetch(&header, 2, 0, 8).unwrap(), seq3);
        // Re-fetching chr1 still succeeds (reloaded cleanly).
        assert_eq!(cache.fetch(&header, 0, 0, 20).unwrap(), seq1);

        // Corrupt a file and verify MD5 check catches it.
        std::fs::write(&p3, b"AAAAAAAA").unwrap();
        let uncached = RefCacheReference::from_dirs(vec![dir.clone()]).with_cache_bytes(0);
        assert_eq!(
            uncached.fetch(&header, 2, 0, 8).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );

        // Template path `%2s/%2s/%s`.
        let tmpl = PathBuf::from(format!("{}/%2s/%2s/%s", dir.display()));
        let tmpl_cache = RefCacheReference::from_dirs(vec![tmpl]);
        assert_eq!(tmpl_cache.fetch(&header, 0, 0, 20).unwrap(), seq1);

        let _ = std::fs::remove_dir_all(&dir);
    }

    fn scratch_dir(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("okazaki-cram-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn header_with_m5(seq: &[u8]) -> (Header, String) {
        let m5 = hex_md5(seq);
        let mut header = Header::new();
        header.add_reference("chr1", seq.len() as u32).unwrap();
        header
            .set_reference_sequence_field(0, *b"M5", m5.as_str())
            .unwrap();
        (header, m5)
    }

    #[test]
    fn ref_cache_loads_a_contig_once_for_concurrent_misses() {
        let dir = scratch_dir("refcache-flight");
        let seq: Vec<u8> = (0..8 << 20).map(|i| b"ACGT"[(i * 7 + i / 5) % 4]).collect();
        let (header, m5) = header_with_m5(&seq);
        std::fs::write(dir.join(&m5), &seq).unwrap();

        let cache = RefCacheReference::from_dirs(vec![dir.clone()]);
        let barrier = std::sync::Barrier::new(8);
        std::thread::scope(|s| {
            for t in 0..8u64 {
                let (cache, barrier, header, seq) = (&cache, &barrier, &header, &seq);
                s.spawn(move || {
                    barrier.wait();
                    let start = t * 1000;
                    let got = cache.fetch(header, 0, start, 100).unwrap();
                    assert_eq!(got, &seq[start as usize..start as usize + 100]);
                });
            }
        });
        assert_eq!(cache.loads.load(Ordering::Relaxed), 1);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn ref_cache_keeps_the_latest_contig_larger_than_the_budget() {
        let dir = scratch_dir("refcache-oversize");
        let seq = b"ACGTACGTAAACCCGGGTTTACGTACGT";
        let (header, m5) = header_with_m5(seq);
        std::fs::write(dir.join(&m5), seq).unwrap();

        for budget in [0, 16] {
            let cache = RefCacheReference::from_dirs(vec![dir.clone()]).with_cache_bytes(budget);
            for start in 0..4 {
                assert_eq!(
                    cache.fetch(&header, 0, start, 4).unwrap(),
                    &seq[start as usize..][..4]
                );
            }
            assert_eq!(cache.sequence_len(&header, 0).unwrap(), 28);
            assert_eq!(cache.loads.load(Ordering::Relaxed), 1, "budget {budget}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn ref_path_template_appends_unconsumed_digest() {
        let dir = scratch_dir("refpath-rest");
        let seq = b"ACGTACGTAAACCCGGGTTTACGTACGT";
        let (header, m5) = header_with_m5(seq);
        let p = dir.join(&m5[0..2]).join(&m5[2..4]).join(&m5[4..]);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        std::fs::write(&p, seq).unwrap();

        let tmpl = PathBuf::from(format!("{}/%2s/%2s", dir.display()));
        let cache = RefCacheReference::from_dirs(vec![tmpl]);
        assert_eq!(cache.fetch(&header, 0, 0, 28).unwrap(), seq);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn ref_path_entries_that_fail_to_open_fall_through() {
        use std::os::unix::fs::PermissionsExt;

        let dir = scratch_dir("refpath-skip");
        let seq = b"ACGTACGTAAACCCGGGTTTACGTACGT";
        let (header, m5) = header_with_m5(seq);
        let good = dir.join("good");
        std::fs::create_dir_all(&good).unwrap();
        std::fs::write(good.join(&m5), seq).unwrap();
        // `%2s` expands to `<dir>/<2 hex>/<30 hex>`: make the 2-hex part a file's parent and the
        // expansion a directory.
        std::fs::create_dir_all(dir.join("isdir").join(&m5[0..2]).join(&m5[2..])).unwrap();
        let unreadable = dir.join("unreadable");
        std::fs::create_dir_all(&unreadable).unwrap();
        std::fs::write(unreadable.join(&m5), seq).unwrap();
        std::fs::set_permissions(unreadable.join(&m5), std::fs::Permissions::from_mode(0o000))
            .unwrap();

        let cache = RefCacheReference::from_dirs(vec![
            PathBuf::from(format!("{}/isdir/%2s", dir.display())),
            PathBuf::from(format!("{}/%s", unreadable.display())),
            PathBuf::from(format!("{}/%s", good.display())),
        ]);
        assert_eq!(cache.fetch(&header, 0, 0, 28).unwrap(), seq);
        std::fs::set_permissions(unreadable.join(&m5), std::fs::Permissions::from_mode(0o644))
            .unwrap();
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn ref_cache_and_shared_references_round_trip_cram() {
        use okazaki_sam::{CigarKind, CigarOp, Flags};

        use crate::{ReaderBuilder, Record, WriterBuilder};

        let dir =
            std::env::temp_dir().join(format!("okazaki-cram-refcache-rt-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let seq = b"ACGTACGTAAACCCGGGTTTACGTACGT";
        let m5 = hex_md5(seq);
        let p = dir.join(&m5[0..2]).join(&m5[2..4]).join(&m5[4..]);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        std::fs::write(&p, seq).unwrap();

        let fa_path = dir.join("ref.fa");
        std::fs::write(
            &fa_path,
            format!(">chr1\n{}\n", std::str::from_utf8(seq).unwrap()),
        )
        .unwrap();

        let mut header = Header::new();
        header.add_reference("chr1", seq.len() as u32).unwrap();
        header
            .set_reference_sequence_field(0, *b"M5", m5.as_str())
            .unwrap();

        let record = Record {
            name: b"r1".to_vec(),
            flags: Flags::empty(),
            reference_id: Some(0),
            alignment_start: Some(9),
            mapping_quality: Some(60),
            cigar: vec![CigarOp::new(CigarKind::Match, 8)],
            sequence: b"AAACCAGG".to_vec(),
            quality_scores: vec![30; 8],
            ..Record::default()
        };

        // Write with RefCacheReference directly via ReferenceSource.
        let mut writer = WriterBuilder::new()
            .set_reference(RefCacheReference::from_dirs(vec![dir.clone()]))
            .build_from_writer(Vec::new())
            .unwrap();
        writer.write_header(&header).unwrap();
        writer.write_record(&record).unwrap();
        let cram = writer.finish().unwrap();

        // Read back with RefCacheReference via set_reference, set_shared_reference,
        // MemoryReference, MutexReference, and okazaki_fasta::SharedReference.
        let mut r1 = ReaderBuilder::new()
            .set_reference(RefCacheReference::from_dirs(vec![dir.clone()]))
            .set_generate_md_nm(false)
            .build_from_reader(cram.as_slice());
        r1.read_header().unwrap();
        assert_eq!(
            r1.records().collect::<io::Result<Vec<_>>>().unwrap(),
            std::slice::from_ref(&record)
        );

        let shared_cache: Arc<dyn SyncReferenceSource> =
            Arc::new(RefCacheReference::from_dirs(vec![dir.clone()]));
        let mut r2 = ReaderBuilder::new()
            .set_shared_reference(shared_cache)
            .set_generate_md_nm(false)
            .build_from_reader(cram.as_slice());
        r2.read_header().unwrap();
        assert_eq!(
            r2.records().collect::<io::Result<Vec<_>>>().unwrap(),
            std::slice::from_ref(&record)
        );

        let mem: Arc<dyn SyncReferenceSource> =
            Arc::new(MemoryReference::new().with_sequence("chr1", seq.to_vec()));
        let mut r3 = ReaderBuilder::new()
            .set_shared_reference(mem)
            .set_generate_md_nm(false)
            .build_from_reader(cram.as_slice());
        r3.read_header().unwrap();
        assert_eq!(
            r3.records().collect::<io::Result<Vec<_>>>().unwrap(),
            std::slice::from_ref(&record)
        );

        let shared_fa: Arc<dyn SyncReferenceSource> =
            Arc::new(SharedReference::from_path(&fa_path).unwrap());
        let mut r4 = ReaderBuilder::new()
            .set_shared_reference(shared_fa)
            .set_generate_md_nm(false)
            .build_from_reader(cram.as_slice());
        r4.read_header().unwrap();
        assert_eq!(
            r4.records().collect::<io::Result<Vec<_>>>().unwrap(),
            std::slice::from_ref(&record)
        );

        let mutex_ref: Arc<dyn SyncReferenceSource> = Arc::new(MutexReference::new(
            MemoryReference::new().with_sequence("chr1", seq.to_vec()),
        ));
        let mut r5 = ReaderBuilder::new()
            .set_shared_reference(mutex_ref)
            .set_generate_md_nm(false)
            .build_from_reader(cram.as_slice());
        r5.read_header().unwrap();
        assert_eq!(
            r5.records().collect::<io::Result<Vec<_>>>().unwrap(),
            [record]
        );

        let _ = std::fs::remove_dir_all(&dir);
    }
}
