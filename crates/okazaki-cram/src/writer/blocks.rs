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

fn checked_i32<T: TryInto<i32>>(value: T, what: &str) -> io::Result<i32> {
    value.try_into().map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{what} exceeds CRAM 32-bit signed range"),
        )
    })
}

/// Reference id, start and span of a container from those of its slices.
pub(super) fn container_span(slices: &[EncodedSlice]) -> io::Result<(i32, i32, i32)> {
    let first = slices[0].reference_id;
    if slices.iter().any(|s| s.reference_id != first) {
        return Ok((-2, 0, 0));
    }
    if first < 0 {
        return Ok((first, 0, 0));
    }
    let mut positioned = slices.iter().filter(|s| s.alignment_start > 0);
    let Some(head) = positioned.next() else {
        return Ok((first, 0, 0));
    };
    let mut min_start = i64::from(head.alignment_start);
    let mut max_end = min_start + i64::from(head.alignment_span);
    for s in positioned {
        let start = i64::from(s.alignment_start);
        let end = start + i64::from(s.alignment_span);
        min_start = min_start.min(start);
        max_end = max_end.max(end);
    }
    let start = checked_i32(min_start, "container alignment start")?;
    let span = checked_i32(max_end - min_start, "container alignment span")?;
    Ok((first, start, span))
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
    pub(super) fn write(&self, dst: &mut Vec<u8>, length: usize) -> io::Result<()> {
        let length = checked_i32(length, "container payload length")?;
        let record_count = checked_i32(self.record_count, "container record count")?;
        let block_count = checked_i32(self.block_count, "container block count")?;
        let landmark_count = checked_i32(self.landmarks.len(), "container landmark count")?;
        let landmarks: Vec<i32> = self
            .landmarks
            .iter()
            .map(|&l| checked_i32(l, "container landmark"))
            .collect::<io::Result<_>>()?;
        let start = dst.len();
        dst.extend_from_slice(&length.to_le_bytes());
        write_itf8(dst, self.reference_id);
        write_itf8(dst, self.alignment_start);
        write_itf8(dst, self.alignment_span);
        write_itf8(dst, record_count);
        write_ltf8(dst, self.record_counter);
        write_ltf8(dst, self.base_count);
        write_itf8(dst, block_count);
        write_itf8(dst, landmark_count);
        for l in landmarks {
            write_itf8(dst, l);
        }
        let mut crc = flate2::Crc::new();
        crc.update(&dst[start..]);
        dst.extend_from_slice(&crc.sum().to_le_bytes());
        Ok(())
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
) -> io::Result<()> {
    let data_len = checked_i32(data.len(), "block compressed size")?;
    let raw_size = checked_i32(raw_size, "block raw size")?;
    let start = dst.len();
    dst.push(u8::from(encoder.method()));
    dst.push(u8::from(content_type));
    write_itf8(dst, content_id);
    write_itf8(dst, data_len);
    write_itf8(dst, raw_size);
    dst.extend_from_slice(data);
    let mut crc = flate2::Crc::new();
    crc.update(&dst[start..]);
    dst.extend_from_slice(&crc.sum().to_le_bytes());
    Ok(())
}

/// Appends the slice header block and the data blocks of a slice, returning the block count.
pub(super) fn write_slice(dst: &mut Vec<u8>, slice: &EncodedSlice) -> io::Result<usize> {
    write_block(
        dst,
        Encoder::Raw,
        ContentType::SliceHeader,
        0,
        slice.header.len(),
        &slice.header,
    )?;
    for block in &slice.blocks {
        write_block(
            dst,
            block.encoder,
            block.content_type,
            block.content_id,
            block.raw_size,
            &block.data,
        )?;
    }
    Ok(1 + slice.blocks.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dummy_slice(reference_id: i32, alignment_start: i32, alignment_span: i32) -> EncodedSlice {
        EncodedSlice {
            reference_id,
            alignment_start,
            alignment_span,
            record_count: 1,
            base_count: 1,
            header: Vec::new(),
            blocks: Vec::new(),
            index_spans: Vec::new(),
        }
    }

    #[test]
    fn container_span_skips_unpositioned_slices_and_checks_overflow() {
        let slices = [dummy_slice(0, 0, 0), dummy_slice(0, 1000, 100)];
        assert_eq!(container_span(&slices).unwrap(), (0, 1000, 100));

        let unpositioned = [dummy_slice(0, 0, 0), dummy_slice(0, 0, 0)];
        assert_eq!(container_span(&unpositioned).unwrap(), (0, 0, 0));

        let huge = [dummy_slice(0, 1, i32::MAX), dummy_slice(0, 10, i32::MAX)];
        let err = container_span(&huge).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    }
}
