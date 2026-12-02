//! Allocation bound of asynchronous indexed queries on a corrupt `block_size`.
#![cfg(feature = "async")]

use std::alloc::{GlobalAlloc, Layout, System};
use std::io::{self, Cursor, Read, Write};
use std::sync::atomic::{AtomicUsize, Ordering};

use okazaki_bam::r#async::IndexedReader as AsyncIndexedReader;
use okazaki_bam::{RecordBuilder, Writer, bai};
use okazaki_bgzf::{CompressionLevel, Reader as BgzfReader, Writer as BgzfWriter};
use okazaki_sam::{CigarKind, CigarOp, Flags, Header};

/// Records the largest single allocation request.
struct Tracking;

static LARGEST: AtomicUsize = AtomicUsize::new(0);

// SAFETY: every method forwards to `System` with the caller's arguments unchanged, so the
// `GlobalAlloc` contract holds as it does for `System`.
unsafe impl GlobalAlloc for Tracking {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        LARGEST.fetch_max(layout.size(), Ordering::Relaxed);
        // SAFETY: the caller upholds `GlobalAlloc::alloc`'s contract for `layout`.
        unsafe { System.alloc(layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        LARGEST.fetch_max(layout.size(), Ordering::Relaxed);
        // SAFETY: the caller upholds `GlobalAlloc::alloc_zeroed`'s contract for `layout`.
        unsafe { System.alloc_zeroed(layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        LARGEST.fetch_max(new_size, Ordering::Relaxed);
        // SAFETY: `ptr` was allocated by this allocator, that is by `System`, with `layout`.
        unsafe { System.realloc(ptr, layout, new_size) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: `ptr` was allocated by this allocator, that is by `System`, with `layout`.
        unsafe { System.dealloc(ptr, layout) }
    }
}

#[global_allocator]
static GLOBAL: Tracking = Tracking;

fn mapped(name: &str, pos: u32) -> okazaki_bam::Record {
    RecordBuilder::new()
        .set_name(name)
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(pos))
        .set_cigar(vec![CigarOp::new(CigarKind::Match, 10)])
        .set_sequence(vec![b'A'; 10])
        .build()
        .unwrap()
}

#[tokio::test(flavor = "current_thread")]
async fn query_with_huge_block_size_does_not_preallocate_it() {
    let mut header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:coordinate\n").unwrap();
    header.add_reference(b"chr1", 1_000_000).unwrap();
    let recs = [mapped("r1", 100), mapped("r2", 5000)];
    let mut bam = Vec::new();
    let mut w = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
        &mut bam,
        CompressionLevel::FAST,
    ));
    w.write_header(&header).unwrap();
    for r in &recs {
        w.write_record(r.as_ref()).unwrap();
    }
    w.into_inner().finish().unwrap();
    let index = bai::Index::build_from_bgzf(BgzfReader::new(Cursor::new(&bam))).unwrap();

    // Everything fits in one BGZF block, so the index offsets stay valid after re-compression.
    let mut raw = Vec::new();
    BgzfReader::new(Cursor::new(&bam))
        .read_to_end(&mut raw)
        .unwrap();
    let r2_start = raw.len() - 4 - recs[1].as_bytes().len();
    raw[r2_start..r2_start + 4].copy_from_slice(&0x4000_0000u32.to_le_bytes());
    raw.truncate(r2_start + 20);
    let mut corrupt = Vec::new();
    let mut w = BgzfWriter::with_level(&mut corrupt, CompressionLevel::FAST);
    w.write_all(&raw).unwrap();
    w.finish().unwrap();

    let mut rdr = AsyncIndexedReader::new(Cursor::new(corrupt), index);
    rdr.read_header().await.unwrap();
    let region = "chr1:1-6000".parse().unwrap();
    let mut q = rdr.query(&region).unwrap();
    assert_eq!(q.next().await.unwrap().unwrap().as_ref().raw_name(), b"r1");
    LARGEST.store(0, Ordering::Relaxed);
    let err = q.next().await.unwrap().unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
    let largest = LARGEST.load(Ordering::Relaxed);
    assert!(largest < 64 << 20, "allocated {largest} bytes");
}
