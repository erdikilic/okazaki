//! Parses arbitrary bytes as BAI, CSI and GZI indexes and queries the parsed indexes.
#![no_main]

use std::io::Cursor;

use libfuzzer_sys::fuzz_target;
use okazaki_bam::{bai, csi};
use okazaki_bgzf::gzi;

fuzz_target!(|data: &[u8]| {
    let (query, body) = data.split_at(data.len().min(16));
    let mut q = [0u8; 16];
    q[..query.len()].copy_from_slice(query);
    let ref_id = usize::from(q[0] % 4);
    let a = u64::from_le_bytes(q[..8].try_into().unwrap());
    let b = u64::from_le_bytes(q[8..].try_into().unwrap());
    let (start, end) = (a.min(b), a.max(b));

    if let Ok(index) = bai::Index::read(&mut Cursor::new(body)) {
        let _ = index.query_chunks(ref_id, start, end);
        let _ = index.last_placed_record_end();
        let mut out = Vec::new();
        index.write(&mut out).expect("write to Vec");
        let reparsed = bai::Index::read(&mut Cursor::new(&out)).expect("reparse BAI");
        assert_eq!(
            reparsed.query_chunks(ref_id, start, end),
            index.query_chunks(ref_id, start, end)
        );
    }

    if let Ok(index) = csi::Index::read(&mut Cursor::new(body)) {
        let _ = index.max_position();
        let _ = index.last_placed_record_end();
        let _ = index.query_chunks(ref_id, start, end);
        let mut out = Vec::new();
        index.write(&mut out).expect("write to Vec");
        let reparsed = csi::Index::read(&mut Cursor::new(&out)).expect("reparse CSI");
        assert_eq!(
            reparsed.query_chunks(ref_id, start, end),
            index.query_chunks(ref_id, start, end)
        );
    }

    if let Ok(index) = gzi::Index::read(&mut Cursor::new(body)) {
        let _ = index.query(a);
        let mut out = Vec::new();
        index.write(&mut out).expect("write to Vec");
    }
});
