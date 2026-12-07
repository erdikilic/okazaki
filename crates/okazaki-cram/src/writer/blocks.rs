//! Block compression with the best of the candidate codecs, and serialization of blocks, slices,
//! container headers and the end-of-file container.

use std::collections::HashMap;
use std::io;

use okazaki_sam::Header;

use super::records::{EncodedContainer, EncodedSlice, IndexSpan};
use crate::codecs::{self, Encoder};
use crate::container::ContentType;
use crate::num::{write_itf8, write_ltf8};
use crate::writer::Version;

/// Number of slices after which a learned codec choice is tried again against all candidates.
const RETRY_INTERVAL: u32 = 32;

/// Blocks smaller than this are always compressed with every candidate.
const ALWAYS_TRY_BELOW: usize = 4096;

/// Specialization hint describing the kind of external block being compressed.
#[derive(Debug, Clone, Copy)]
pub(crate) enum BlockHint<'a> {
    /// Generic external block eligible for general-purpose codecs.
    Generic,
    /// Read name (`RN`) block of NUL-terminated names, also eligible for `tok3`.
    ReadNames,
    /// Quality score (`QS`) block with per-read byte lengths, also eligible for `fqzcomp`.
    QualityScores(&'a [usize]),
}

/// Picks a codec per block content id by trying all candidates and remembering the winner.
#[derive(Debug, Clone)]
pub(crate) struct CodecChooser {
    pub(crate) candidates: Vec<Encoder>,
    pub(crate) learned: HashMap<i32, (Encoder, u32)>,
}

fn try_compress_block(
    encoder: Encoder,
    hint: BlockHint<'_>,
    data: &[u8],
) -> io::Result<Option<Vec<u8>>> {
    match encoder {
        Encoder::NameTokeniser => {
            if matches!(hint, BlockHint::ReadNames) {
                Ok(Some(codecs::compress(encoder, data)?))
            } else {
                Ok(None)
            }
        },
        Encoder::Fqzcomp => {
            if let BlockHint::QualityScores(lengths) = hint
                && !lengths.is_empty()
            {
                Ok(Some(codecs::compress_fqzcomp(data, lengths)?))
            } else {
                Ok(None)
            }
        },
        _ => Ok(Some(codecs::compress(encoder, data)?)),
    }
}

impl CodecChooser {
    pub(crate) fn compress_with_candidates(
        candidates: &[Encoder],
        learned: Option<(Encoder, u32)>,
        hint: BlockHint<'_>,
        data: &[u8],
    ) -> io::Result<(Encoder, Vec<u8>, bool)> {
        if data.is_empty() {
            return Ok((Encoder::Raw, Vec::new(), false));
        }
        if let Some((encoder, uses)) = learned
            && uses < RETRY_INTERVAL
            && data.len() >= ALWAYS_TRY_BELOW
            && let Some(out) = try_compress_block(encoder, hint, data)?
        {
            if out.len() < data.len() {
                return Ok((encoder, out, false));
            }
            return Ok((Encoder::Raw, data.to_vec(), false));
        }
        let mut best = (Encoder::Raw, data.to_vec());
        for &encoder in candidates {
            if let Some(out) = try_compress_block(encoder, hint, data)?
                && out.len() < best.1.len()
            {
                best = (encoder, out);
            }
        }
        Ok((best.0, best.1, true))
    }

    pub(crate) fn compress(
        &mut self,
        content_id: i32,
        hint: BlockHint<'_>,
        data: &[u8],
    ) -> io::Result<(Encoder, Vec<u8>)> {
        let learned = self.learned.get(&content_id).copied();
        let (encoder, packed, retried) =
            Self::compress_with_candidates(&self.candidates, learned, hint, data)?;
        if !data.is_empty() {
            if retried {
                self.learned.insert(content_id, (encoder, 0));
            } else if let Some((_, uses)) = self.learned.get_mut(&content_id) {
                *uses += 1;
            }
        }
        Ok((encoder, packed))
    }
}

/// The end-of-file container of CRAM 3.
pub(crate) const EOF_CONTAINER: [u8; 38] = [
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
        dst.extend_from_slice(&crate::num::crc32(&dst[start..]).to_le_bytes());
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
    dst.extend_from_slice(&crate::num::crc32(&dst[start..]).to_le_bytes());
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

/// Per-slice CRAI metadata ready to be combined with the container's file offset.
#[derive(Debug)]
pub(crate) struct SliceIndexMeta {
    pub(crate) landmark: u64,
    pub(crate) size: u64,
    pub(crate) spans: Vec<IndexSpan>,
}

/// Fully serialized CRAM container bytes together with its CRAI slice metadata.
#[derive(Debug)]
pub(crate) struct SerializedContainer {
    pub(crate) bytes: Vec<u8>,
    pub(crate) record_count: usize,
    pub(crate) slices: Vec<SliceIndexMeta>,
}

/// Serializes the CRAM file definition and SAM header container.
pub(crate) fn encode_file_header(version: Version, header: &Header) -> io::Result<Vec<u8>> {
    let mut out = b"CRAM".to_vec();
    out.push(3);
    out.push(match version {
        Version::V3_0 => 0,
        Version::V3_1 => 1,
    });
    out.extend_from_slice(&[0; 20]);

    let text = header.to_sam_text();
    let len = i32::try_from(text.len())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "SAM header too large"))?;
    let mut data = len.to_le_bytes().to_vec();
    data.extend_from_slice(&text);
    let mut block = Vec::new();
    write_block(
        &mut block,
        Encoder::Raw,
        ContentType::FileHeader,
        0,
        data.len(),
        &data,
    )?;
    let fields = ContainerHeaderFields {
        reference_id: 0,
        alignment_start: 0,
        alignment_span: 0,
        record_count: 0,
        record_counter: 0,
        base_count: 0,
        block_count: 1,
        landmarks: Vec::new(),
    };
    fields.write(&mut out, block.len())?;
    out.extend_from_slice(&block);
    Ok(out)
}

/// Serializes an [`EncodedContainer`] into container bytes and per-slice CRAI metadata.
pub(crate) fn serialize_container(
    encoded: EncodedContainer,
    record_counter: i64,
) -> io::Result<SerializedContainer> {
    let mut payload = Vec::new();
    write_block(
        &mut payload,
        Encoder::Raw,
        ContentType::CompressionHeader,
        0,
        encoded.compression_header.len(),
        &encoded.compression_header,
    )?;
    let mut landmarks = Vec::with_capacity(encoded.slices.len());
    let mut block_count = 1;
    let mut slice_sizes = Vec::with_capacity(encoded.slices.len());
    for slice in &encoded.slices {
        landmarks.push(payload.len());
        let start = payload.len();
        block_count += write_slice(&mut payload, slice)?;
        slice_sizes.push(payload.len() - start);
    }

    let (reference_id, alignment_start, alignment_span) = container_span(&encoded.slices)?;
    let record_count: usize = encoded.slices.iter().map(|s| s.record_count).sum();
    let base_count: i64 = encoded.slices.iter().map(|s| s.base_count).sum();
    let header = ContainerHeaderFields {
        reference_id,
        alignment_start,
        alignment_span,
        record_count,
        record_counter,
        base_count,
        block_count,
        landmarks: landmarks.clone(),
    };
    let mut bytes = Vec::with_capacity(payload.len() + 64);
    header.write(&mut bytes, payload.len())?;
    bytes.extend_from_slice(&payload);

    let slices = encoded
        .slices
        .into_iter()
        .zip(landmarks)
        .zip(slice_sizes)
        .map(|((slice, landmark), size)| SliceIndexMeta {
            landmark: landmark as u64,
            size: size as u64,
            spans: slice.index_spans,
        })
        .collect();

    Ok(SerializedContainer {
        bytes,
        record_count,
        slices,
    })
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
