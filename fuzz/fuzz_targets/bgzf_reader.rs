//! Decompresses fuzzer input with the single-threaded and multithreaded BGZF readers.
//!
//! The first input byte selects the mode: odd values BGZF-compress the remaining bytes in blocks
//! of a size chosen by the input and may flip one byte or truncate the result, even values use
//! the remaining bytes directly. Both readers must agree whenever both succeed.
#![no_main]

use std::io::{Cursor, Read};
use std::num::NonZeroUsize;

use libfuzzer_sys::fuzz_target;
use okazaki_bgzf::{CompressionLevel, MultithreadedReader, Reader, VirtualPosition, gzi};

fn build_input(data: &[u8]) -> Option<Vec<u8>> {
    let (&mode, rest) = data.split_first()?;
    if mode & 1 == 0 {
        return Some(rest.to_vec());
    }
    let block = usize::from(mode >> 3) * 64 + 1;
    let mut out = Vec::new();
    for chunk in rest.chunks(block) {
        okazaki_bgzf::encode_block(CompressionLevel::default(), chunk, &mut out).ok()?;
    }
    if mode & 2 == 2 && !out.is_empty() {
        let at = usize::from(mode) * 131 % out.len();
        out[at] ^= mode;
    }
    if mode & 4 == 4 {
        out.truncate(out.len().saturating_sub(usize::from(mode >> 4)));
    } else {
        out.extend_from_slice(&okazaki_bgzf::EOF_BLOCK);
    }
    Some(out)
}

fuzz_target!(|data: &[u8]| {
    let Some(input) = build_input(data) else {
        return;
    };
    let data = input.as_slice();
    let _ = okazaki_bgzf::is_bgzf(data);

    let mut reader = Reader::new(Cursor::new(data));
    let mut single = Vec::new();
    let single_ok = reader.read_to_end(&mut single).is_ok();
    let _ = reader.virtual_position();

    let mut reader = Reader::new(Cursor::new(data));
    reader.set_verify_crc(false);
    let _ = reader.read_to_end(&mut Vec::new());

    if data.len() >= 8 {
        let vpos = VirtualPosition::from(u64::from_le_bytes(data[..8].try_into().unwrap()));
        let mut reader = Reader::new(Cursor::new(data));
        if reader.seek_to_virtual_position(vpos).is_ok() {
            let _ = reader.read(&mut [0u8; 64]);
        }
    }

    let mut multi = Vec::new();
    let workers = NonZeroUsize::new(2).unwrap();
    let multi_ok = MultithreadedReader::with_worker_count(workers, Cursor::new(data.to_vec()))
        .expect("spawn the BGZF threads")
        .read_to_end(&mut multi)
        .is_ok();
    if single_ok && multi_ok {
        assert_eq!(single, multi);
    }

    if let Ok(index) = gzi::Index::build(Cursor::new(data)) {
        let _ = index.query(single.len() as u64 / 2);
    }
});
