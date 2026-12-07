//! Zstandard-compressed FASTQ: detection, reading through `ParallelReader`, writing through
//! `Writer`, and the behaviour without the `zstd` feature.

use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use okazaki_bgzf::CompressionLevel;
use okazaki_fastq::{Compression, ParallelReader, Record, detect_compression};

struct TempDir(PathBuf);

impl TempDir {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("okazaki-zstd-{tag}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

type Rec = (Vec<u8>, Vec<u8>, Vec<u8>);

/// Deterministic FASTQ text and its records.
fn fastq(n: usize) -> (Vec<u8>, Vec<Rec>) {
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut text = Vec::new();
    let mut recs = Vec::new();
    for i in 0..n {
        let len = 1 + (next() % 180) as usize;
        let seq: Vec<u8> = (0..len).map(|_| b"ACGTN"[(next() % 5) as usize]).collect();
        let qual: Vec<u8> = (0..len).map(|_| b'!' + (next() % 42) as u8).collect();
        let id = format!("read{i:07}").into_bytes();
        text.push(b'@');
        text.extend_from_slice(&id);
        text.extend_from_slice(b" desc\n");
        text.extend_from_slice(&seq);
        text.extend_from_slice(b"\n+\n");
        text.extend_from_slice(&qual);
        text.push(b'\n');
        recs.push((id, seq, qual));
    }
    (text, recs)
}

fn pool() -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap(),
    )
}

fn read_parallel(path: &Path) -> std::io::Result<Vec<Rec>> {
    let reader = ParallelReader::from_path(path)?;
    let seen = Mutex::new(Vec::new());
    reader.par_for_each_batch_on_pool(&pool(), |batch| {
        let mut out: Vec<Rec> = batch
            .iter()
            .map(|r| {
                (
                    r.id().to_vec(),
                    r.sequence().to_vec(),
                    r.quality_scores().to_vec(),
                )
            })
            .collect();
        seen.lock().unwrap().append(&mut out);
        Ok(())
    })?;
    let mut recs = seen.into_inner().unwrap();
    recs.sort();
    Ok(recs)
}

fn read_sequential(path: &Path) -> std::io::Result<Vec<Rec>> {
    let mut reader = ParallelReader::from_path(path)?.sequential_reader()?;
    let mut rec = Record::default();
    let mut out = Vec::new();
    while reader.read_record(&mut rec)? {
        let r = rec.as_ref();
        out.push((
            r.id().to_vec(),
            r.sequence().to_vec(),
            r.quality_scores().to_vec(),
        ));
    }
    Ok(out)
}

/// A skippable Zstandard frame with an arbitrary payload.
fn skippable_frame(payload: &[u8]) -> Vec<u8> {
    let mut out = vec![0x53, 0x2a, 0x4d, 0x18];
    out.extend_from_slice(&(payload.len() as u32).to_le_bytes());
    out.extend_from_slice(payload);
    out
}

#[test]
fn detects_zstd_magic_numbers() {
    assert_eq!(
        detect_compression(&[0x28, 0xb5, 0x2f, 0xfd, 0x00]),
        Compression::Zstd
    );
    assert_eq!(
        detect_compression(&skippable_frame(b"x")),
        Compression::Zstd
    );
    assert_eq!(detect_compression(&[0x28, 0xb5, 0x2f]), Compression::Plain);
    assert_eq!(
        detect_compression(&[0x60, 0x2a, 0x4d, 0x18]),
        Compression::Plain
    );
    assert_eq!(detect_compression(b"@r1\nACGT\n"), Compression::Plain);
}

#[cfg(feature = "zstd")]
mod with_feature {
    use std::io::Write;
    use std::num::NonZeroUsize;

    use super::*;

    #[test]
    fn round_trip_through_fastq_output() {
        let dir = TempDir::new("roundtrip");
        let (text, recs) = fastq(20_000);
        for level in [
            CompressionLevel::NONE,
            CompressionLevel::FAST,
            CompressionLevel::DEFAULT,
        ] {
            let path = dir.path(&format!("reads{}.fastq.zst", level.get()));
            for workers in [None, NonZeroUsize::new(3)] {
                let mut builder = okazaki_fastq::WriterBuilder::new().set_compression_level(level);
                if let Some(n) = workers {
                    builder = builder.set_worker_count(n);
                }
                let mut out = builder.build_from_path(&path).unwrap();
                assert_eq!(out.compression(), Compression::Zstd);
                for chunk in text.chunks(70_001) {
                    out.write_all(chunk).unwrap();
                }
                out.finish().unwrap();

                let raw = std::fs::read(&path).unwrap();
                assert_eq!(zstd::stream::decode_all(raw.as_slice()).unwrap(), text);
                assert_eq!(
                    ParallelReader::from_path(&path).unwrap().compression(),
                    Compression::Zstd
                );
                assert_eq!(read_sequential(&path).unwrap(), recs);
                let mut sorted = recs.clone();
                sorted.sort();
                assert_eq!(read_parallel(&path).unwrap(), sorted);
            }
        }
    }

    #[test]
    fn reads_concatenated_and_skippable_frames() {
        let dir = TempDir::new("frames");
        let (text, recs) = fastq(5_000);
        let split = text
            .windows(2)
            .enumerate()
            .filter(|(_, w)| *w == b"\n@")
            .nth(2_000)
            .unwrap()
            .0
            + 1;
        let mut data = skippable_frame(b"metadata");
        data.extend(zstd::stream::encode_all(&text[..split], 19).unwrap());
        data.extend(skippable_frame(&[]));
        data.extend(zstd::stream::encode_all(&text[split..], 1).unwrap());
        let path = dir.path("frames.fastq.zst");
        std::fs::write(&path, &data).unwrap();

        assert_eq!(read_sequential(&path).unwrap(), recs);
        let mut sorted = recs;
        sorted.sort();
        assert_eq!(read_parallel(&path).unwrap(), sorted);
    }

    #[test]
    fn empty_input_and_corruption() {
        let dir = TempDir::new("corrupt");
        let empty = dir.path("empty.fastq.zst");
        std::fs::write(&empty, zstd::stream::encode_all(&b""[..], 3).unwrap()).unwrap();
        assert!(read_sequential(&empty).unwrap().is_empty());
        assert!(read_parallel(&empty).unwrap().is_empty());

        let (text, _) = fastq(2_000);
        // With a content checksum, any corruption of the frame is detected.
        let mut enc = zstd::stream::write::Encoder::new(Vec::new(), 3).unwrap();
        enc.include_checksum(true).unwrap();
        enc.write_all(&text).unwrap();
        let good = enc.finish().unwrap();

        let truncated = dir.path("truncated.fastq.zst");
        std::fs::write(&truncated, &good[..good.len() / 2]).unwrap();
        assert!(read_sequential(&truncated).is_err());
        assert!(read_parallel(&truncated).is_err());

        let trailing = dir.path("trailing.fastq.zst");
        let mut data = good.clone();
        data.extend_from_slice(b"garbage after the frame");
        std::fs::write(&trailing, &data).unwrap();
        assert!(read_sequential(&trailing).is_err());
        assert!(read_parallel(&trailing).is_err());

        let flipped = dir.path("flipped.fastq.zst");
        let mut data = good;
        let mid = data.len() / 2;
        data[mid] ^= 0xff;
        std::fs::write(&flipped, &data).unwrap();
        assert!(read_sequential(&flipped).is_err());
    }

    #[test]
    fn independent_encoder_output_is_read() {
        let dir = TempDir::new("encoder");
        let (text, recs) = fastq(3_000);
        let path = dir.path("encoder.fastq.zst");
        let mut enc = zstd::stream::write::Encoder::new(Vec::new(), 7).unwrap();
        enc.include_checksum(true).unwrap();
        enc.write_all(&text).unwrap();
        std::fs::write(&path, enc.finish().unwrap()).unwrap();
        assert_eq!(read_sequential(&path).unwrap(), recs);
    }
}

#[cfg(not(feature = "zstd"))]
mod without_feature {
    use std::io::ErrorKind;

    use super::*;

    #[test]
    fn zstd_input_and_output_are_unsupported() {
        let dir = TempDir::new("nofeature");
        let path = dir.path("reads.fastq.zst");
        let mut data = vec![0x28, 0xb5, 0x2f, 0xfd];
        data.extend_from_slice(&[0; 16]);
        std::fs::write(&path, &data).unwrap();

        assert_eq!(
            ParallelReader::from_path(&path).unwrap().compression(),
            Compression::Zstd
        );
        assert_eq!(
            read_sequential(&path).unwrap_err().kind(),
            ErrorKind::Unsupported
        );
        assert_eq!(
            read_parallel(&path).unwrap_err().kind(),
            ErrorKind::Unsupported
        );

        let (text, _) = fastq(10);
        let _ = text;
        let err = okazaki_fastq::WriterBuilder::new()
            .set_compression(Compression::Zstd)
            .set_compression_level(CompressionLevel::FAST)
            .build_from_writer(Vec::new())
            .unwrap_err();
        assert_eq!(err.kind(), ErrorKind::Unsupported);

        // build_from_path must fail before creating or truncating the file.
        let new_path = dir.path("should_not_exist.fastq.zst");
        let err = okazaki_fastq::WriterBuilder::new()
            .build_from_path(&new_path)
            .unwrap_err();
        assert_eq!(err.kind(), ErrorKind::Unsupported);
        assert!(!new_path.exists());

        let existing = dir.path("keep_me.fastq");
        std::fs::write(&existing, b"keep").unwrap();
        let err = okazaki_fastq::WriterBuilder::new()
            .set_compression(Compression::Zstd)
            .build_from_path(&existing)
            .unwrap_err();
        assert_eq!(err.kind(), ErrorKind::Unsupported);
        assert_eq!(std::fs::read(&existing).unwrap(), b"keep");
    }
}
