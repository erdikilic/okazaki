//! Block compression with the best of the candidate codecs, and serialization of blocks, slices,
//! container headers and the end-of-file container.

use std::collections::HashMap;
use std::io;

use super::records::EncodedSlice;
use crate::codecs::{self, Encoder};
use crate::container::ContentType;
use crate::num::{write_itf8, write_ltf8};

/// Number of slices after which a learned codec choice is tried again against all candidates.
const RETRY_INTERVAL: u32 = 32;

/// Blocks smaller than this are always compressed with every candidate.
const ALWAYS_TRY_BELOW: usize = 4096;

/// Picks a codec per block content id by trying all candidates and remembering the winner.
#[derive(Debug)]
pub(super) struct CodecChooser {
    pub(super) candidates: Vec<Encoder>,
    pub(super) learned: HashMap<i32, (Encoder, u32)>,
}

impl CodecChooser {
    pub(super) fn compress(
        &mut self,
        content_id: i32,
        data: &[u8],
    ) -> io::Result<(Encoder, Vec<u8>)> {
        if data.is_empty() {
            return Ok((Encoder::Raw, Vec::new()));
        }
        if let Some((encoder, uses)) = self.learned.get_mut(&content_id)
            && *uses < RETRY_INTERVAL
            && data.len() >= ALWAYS_TRY_BELOW
        {
            *uses += 1;
            let out = codecs::compress(*encoder, data)?;
            if out.len() < data.len() {
                return Ok((*encoder, out));
            }
            return Ok((Encoder::Raw, data.to_vec()));
        }
        let mut best = (Encoder::Raw, data.to_vec());
        for &encoder in &self.candidates {
            let out = codecs::compress(encoder, data)?;
            if out.len() < best.1.len() {
                best = (encoder, out);
            }
        }
        self.learned.insert(content_id, (best.0, 0));
        Ok(best)
    }
}

/// The end-of-file container of CRAM 3.
pub(super) const EOF_CONTAINER: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

/// Reference id, start and span of a container from those of its slices.
pub(super) fn container_span(slices: &[EncodedSlice]) -> (i32, i32, i32) {
    let first = slices[0].reference_id;
    if slices.iter().any(|s| s.reference_id != first) {
        return (-2, 0, 0);
    }
    if first < 0 {
        return (first, 0, 0);
    }
    let start = slices.iter().map(|s| s.alignment_start).min().unwrap_or(0);
    let end = slices
        .iter()
        .map(|s| s.alignment_start + s.alignment_span)
        .max()
        .unwrap_or(0);
    (first, start, end - start)
}

/// Fields of a container header.
pub(super) struct ContainerHeaderFields {
    pub(super) reference_id: i32,
    pub(super) alignment_start: i32,
    pub(super) alignment_span: i32,
    pub(super) record_count: usize,
    pub(super) record_counter: i64,
    pub(super) base_count: i64,
    pub(super) block_count: usize,
    pub(super) landmarks: Vec<usize>,
}

impl ContainerHeaderFields {
    /// Appends the header of a container whose payload is `length` bytes, with its CRC32.
    pub(super) fn write(&self, dst: &mut Vec<u8>, length: usize) {
        let start = dst.len();
        dst.extend_from_slice(&(length as i32).to_le_bytes());
        write_itf8(dst, self.reference_id);
        write_itf8(dst, self.alignment_start);
        write_itf8(dst, self.alignment_span);
        write_itf8(dst, self.record_count as i32);
        write_ltf8(dst, self.record_counter);
        write_ltf8(dst, self.base_count);
        write_itf8(dst, self.block_count as i32);
        write_itf8(dst, self.landmarks.len() as i32);
        for &l in &self.landmarks {
            write_itf8(dst, l as i32);
        }
        let mut crc = flate2::Crc::new();
        crc.update(&dst[start..]);
        dst.extend_from_slice(&crc.sum().to_le_bytes());
    }
}

/// Appends a block with its CRC32.
pub(super) fn write_block(
    dst: &mut Vec<u8>,
    encoder: Encoder,
    content_type: ContentType,
    content_id: i32,
    raw_size: usize,
    data: &[u8],
) {
    let start = dst.len();
    dst.push(u8::from(encoder.method()));
    dst.push(u8::from(content_type));
    write_itf8(dst, content_id);
    write_itf8(dst, data.len() as i32);
    write_itf8(dst, raw_size as i32);
    dst.extend_from_slice(data);
    let mut crc = flate2::Crc::new();
    crc.update(&dst[start..]);
    dst.extend_from_slice(&crc.sum().to_le_bytes());
}

/// Appends the slice header block and the data blocks of a slice, returning the block count.
pub(super) fn write_slice(dst: &mut Vec<u8>, slice: &EncodedSlice) -> usize {
    write_block(
        dst,
        Encoder::Raw,
        ContentType::SliceHeader,
        0,
        slice.header.len(),
        &slice.header,
    );
    for block in &slice.blocks {
        write_block(
            dst,
            block.encoder,
            block.content_type,
            block.content_id,
            block.raw_size,
            &block.data,
        );
    }
    1 + slice.blocks.len()
}
