//! Name tokeniser decoder (tok3, CRAM 3.1 block compression method 8).
//!
//! Each read name is split into tokens (alphabetic runs, characters, numbers with and without
//! leading zeros). Token `n` of every name is described by a set of streams: a type stream and
//! one stream per value kind. Names are coded either as a duplicate of an earlier name or as a
//! difference against an earlier name, where tokens can repeat (`MATCH`) or increment (`DELTA`)
//! the corresponding token of that name. The output is every name followed by a NUL byte.

use std::io;
use std::rc::Rc;

use super::{arith, rans_nx16};
use crate::num::{
    MAX_PREALLOC_ITEMS, invalid_data, read_u8, read_u32_le, read_uint7_usize, split_off,
    stream_size,
};

const TYPE: usize = 0;
const ALPHA: usize = 1;
const CHAR: usize = 2;
const DIGITS0: usize = 3;
const DZLEN: usize = 4;
const DUP: usize = 5;
const DIFF: usize = 6;
const DIGITS: usize = 7;
const DELTA: usize = 8;
const DELTA0: usize = 9;
const MATCH: usize = 10;
const NOP: usize = 11;

/// Maximum number of token positions per name, including position 0 (htscodecs `MAX_TOKENS`).
const MAX_TOKENS: usize = 128;

/// One decoded stream with a read cursor.
///
/// A stream may end in `matches` implied `MATCH` bytes after `data`: the type stream of a new
/// token position is not stored, and holds one byte per name.
#[derive(Debug, Clone, Default)]
struct Stream {
    data: Rc<[u8]>,
    matches: usize,
    pos: usize,
}

impl Stream {
    fn byte(&self, i: usize) -> Option<u8> {
        match self.data.get(i) {
            Some(&b) => Some(b),
            None => (i - self.data.len() < self.matches).then_some(MATCH as u8),
        }
    }

    fn read_u8(&mut self) -> Option<u8> {
        let b = self.byte(self.pos)?;
        self.pos += 1;
        Some(b)
    }

    fn read_u32(&mut self) -> Option<u32> {
        let mut bytes = [0; 4];
        for (k, b) in bytes.iter_mut().enumerate() {
            *b = self.byte(self.pos + k)?;
        }
        self.pos += 4;
        Some(u32::from_le_bytes(bytes))
    }

    /// Reads a NUL-terminated string. Implied bytes are never NUL, so the string and its
    /// terminator lie in `data`.
    fn read_cstr(&mut self) -> Option<&[u8]> {
        let rest = self.data.get(self.pos..)?;
        let end = rest.iter().position(|&b| b == 0)?;
        self.pos += end + 1;
        Some(&rest[..end])
    }
}

#[derive(Debug, Clone, Copy)]
enum Token {
    Char(u8),
    /// Byte range of an alphabetic token within its name.
    Alpha(usize, usize),
    Digits(u32),
    Digits0(u32, u8),
    Nop,
}

impl Token {
    fn int(self) -> u32 {
        match self {
            Self::Char(c) => u32::from(c),
            Self::Alpha(_, len) => len as u32,
            Self::Digits(v) | Self::Digits0(v, _) => v,
            Self::Nop => 0,
        }
    }
}

fn truncated(what: &str) -> io::Error {
    invalid_data(format!("name tokeniser {what} stream is truncated"))
}

/// Decodes a name tokeniser stream into NUL-terminated names.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] for malformed streams and
/// [`io::ErrorKind::UnexpectedEof`] for truncated input.
pub(crate) fn decode(mut src: &[u8]) -> io::Result<Vec<u8>> {
    let len = stream_size(read_u32_le(&mut src)? as usize)?;
    // Every name takes at least its NUL terminator.
    let count = read_u32_le(&mut src)? as usize;
    if count > len {
        return Err(invalid_data(
            "name tokeniser declares more names than bytes",
        ));
    }
    let use_arith = read_u8(&mut src)? != 0;

    // Token streams hold at most a type byte per token and four bytes per numeric token, a few
    // times the size of the names; bounding their total keeps a small block from expanding into
    // many large streams.
    let mut stream_budget = len.saturating_mul(8).saturating_add(1 << 16);
    let mut desc: Vec<[Option<Stream>; 16]> = Vec::new();
    while !src.is_empty() {
        let ttype = read_u8(&mut src)?;
        let ty = usize::from(ttype & 15);
        if ttype & 0x80 != 0 {
            if desc.len() >= MAX_TOKENS {
                return Err(invalid_data("name tokeniser has too many token positions"));
            }
            let mut streams: [Option<Stream>; 16] = Default::default();
            if ty != TYPE && count > 0 {
                // A new position with an implicit type stream: the first name has `ty` and
                // every later name matches its predecessor.
                streams[TYPE] = Some(Stream {
                    data: Rc::from([ty as u8]),
                    matches: count - 1,
                    pos: 0,
                });
            }
            desc.push(streams);
        }
        let tnum = desc
            .len()
            .checked_sub(1)
            .ok_or_else(|| invalid_data("name tokeniser stream precedes its token position"))?;

        let stream = if ttype & 0x40 != 0 {
            let j = usize::from(read_u8(&mut src)?);
            let jt = usize::from(read_u8(&mut src)? & 15);
            if (j << 4 | jt) >= (tnum << 4 | ty) {
                return Err(invalid_data("name tokeniser duplicates a later stream"));
            }
            let source = desc
                .get(j)
                .and_then(|s| s[jt].as_ref())
                .ok_or_else(|| invalid_data("name tokeniser duplicates a missing stream"))?;
            Stream {
                data: Rc::clone(&source.data),
                matches: source.matches,
                pos: 0,
            }
        } else {
            let clen = read_uint7_usize(&mut src)?;
            let buf = split_off(&mut src, clen)?;
            let data = if use_arith {
                arith::decode_limited(buf, 0, stream_budget)?
            } else {
                rans_nx16::decode_limited(buf, 0, stream_budget)?
            };
            stream_budget -= data.len();
            Stream {
                data: Rc::from(data),
                ..Stream::default()
            }
        };
        desc[tnum][ty] = Some(stream);
    }

    let mut names: Vec<Rc<[u8]>> = Vec::with_capacity(count.min(MAX_PREALLOC_ITEMS));
    let mut tokens: Vec<Rc<[Token]>> = Vec::with_capacity(count.min(MAX_PREALLOC_ITEMS));
    let mut total_len = 0usize;
    // Every token the htscodecs encoder writes adds at least one byte to its name, and the
    // name-type slot pairs with the NUL terminator, so valid streams never keep more tokens than
    // output bytes. Bounding the count stops empty tokens from growing the token lists without
    // growing the output.
    let mut total_tokens = 0usize;
    for cnum in 0..count {
        let (name, toks) = decode_name(&mut desc, &names, &tokens, cnum, len - total_len)?;
        total_tokens += toks.len();
        if total_tokens > len {
            return Err(invalid_data(format!(
                "name tokeniser holds more tokens than its declared size of {len} bytes"
            )));
        }
        total_len = total_len
            .checked_add(name.len() + 1)
            .filter(|&n| n <= len)
            .ok_or_else(|| {
                invalid_data(format!(
                    "name tokeniser output exceeds declared size of {len} bytes"
                ))
            })?;
        names.push(name);
        tokens.push(toks);
    }

    if total_len != len {
        return Err(invalid_data(format!(
            "name tokeniser decoded {total_len} bytes, expected {len}"
        )));
    }
    let mut dst = Vec::with_capacity(total_len);
    for name in &names {
        dst.extend_from_slice(name);
        dst.push(0);
    }
    Ok(dst)
}

fn stream(desc: &mut [[Option<Stream>; 16]], ntok: usize, ty: usize) -> Option<&mut Stream> {
    desc.get_mut(ntok)?[ty].as_mut()
}

type DecodedName = (Rc<[u8]>, Rc<[Token]>);

fn decode_name(
    desc: &mut [[Option<Stream>; 16]],
    names: &[Rc<[u8]>],
    tokens: &[Rc<[Token]>],
    cnum: usize,
    remaining: usize,
) -> io::Result<DecodedName> {
    let t0 = stream(desc, 0, TYPE)
        .and_then(Stream::read_u8)
        .ok_or_else(|| truncated("name type"))?;
    let t0 = usize::from(t0);
    if t0 != DUP && t0 != DIFF {
        return Err(invalid_data(format!(
            "invalid name tokeniser name type {t0}"
        )));
    }
    let dist = stream(desc, 0, t0)
        .and_then(Stream::read_u32)
        .ok_or_else(|| truncated("name distance"))? as usize;
    let pnum = cnum
        .checked_sub(dist)
        .ok_or_else(|| invalid_data("name tokeniser distance precedes the first name"))?;

    if t0 == DUP {
        if pnum == cnum {
            return Err(invalid_data("name tokeniser duplicates the current name"));
        }
        if names[pnum].len() + 1 > remaining {
            return Err(invalid_data("name tokeniser output exceeds declared size"));
        }
        return Ok((Rc::clone(&names[pnum]), Rc::clone(&tokens[pnum])));
    }

    let prev = (pnum < cnum).then(|| (names[pnum].as_ref(), tokens[pnum].as_ref()));
    let prev_token = |ntok: usize| -> io::Result<Token> {
        prev.and_then(|(_, toks)| toks.get(ntok).copied())
            .ok_or_else(|| invalid_data("name tokeniser refers to a missing token"))
    };
    let check_len = |current: usize, add: usize| -> io::Result<()> {
        if current
            .checked_add(add)
            .and_then(|n| n.checked_add(1))
            .is_none_or(|n| n > remaining)
        {
            return Err(invalid_data("name tokeniser output exceeds declared size"));
        }
        Ok(())
    };
    check_len(0, 0)?;

    let mut name = Vec::new();
    // Position 0 holds the name type; tokens start at position 1.
    let mut toks = vec![Token::Nop];
    for ntok in 1..desc.len() {
        // A missing or exhausted type stream ends the name, like `END`.
        let Some(ty) = stream(desc, ntok, TYPE).and_then(Stream::read_u8) else {
            return Ok((Rc::from(name), Rc::from(toks)));
        };
        let token = match usize::from(ty) {
            CHAR => {
                let c = stream(desc, ntok, CHAR)
                    .and_then(Stream::read_u8)
                    .ok_or_else(|| truncated("character"))?;
                Token::Char(c)
            },
            ALPHA => {
                let s = stream(desc, ntok, ALPHA)
                    .and_then(Stream::read_cstr)
                    .ok_or_else(|| truncated("string"))?;
                check_len(name.len(), s.len())?;
                let start = name.len();
                name.extend_from_slice(s);
                Token::Alpha(start, s.len())
            },
            DIGITS0 => {
                let v = stream(desc, ntok, DIGITS0)
                    .and_then(Stream::read_u32)
                    .ok_or_else(|| truncated("padded number"))?;
                let w = stream(desc, ntok, DZLEN)
                    .and_then(Stream::read_u8)
                    .ok_or_else(|| truncated("number width"))?;
                Token::Digits0(v, w)
            },
            DELTA0 => {
                let d = stream(desc, ntok, DELTA0)
                    .and_then(Stream::read_u8)
                    .ok_or_else(|| truncated("padded delta"))?;
                let p = prev_token(ntok)?;
                let width = match p {
                    Token::Digits0(_, w) => w,
                    _ => 0,
                };
                Token::Digits0(p.int().wrapping_add(u32::from(d)), width)
            },
            DIGITS => {
                let v = stream(desc, ntok, DIGITS)
                    .and_then(Stream::read_u32)
                    .ok_or_else(|| truncated("number"))?;
                Token::Digits(v)
            },
            DELTA => {
                let d = stream(desc, ntok, DELTA)
                    .and_then(Stream::read_u8)
                    .ok_or_else(|| truncated("delta"))?;
                Token::Digits(prev_token(ntok)?.int().wrapping_add(u32::from(d)))
            },
            NOP => Token::Nop,
            MATCH => match prev_token(ntok)? {
                Token::Alpha(start, len) => {
                    let (prev_name, _) = prev.ok_or_else(|| truncated("name"))?;
                    let s = prev_name
                        .get(start..start + len)
                        .ok_or_else(|| invalid_data("name tokeniser match out of range"))?;
                    check_len(name.len(), s.len())?;
                    let start = name.len();
                    name.extend_from_slice(s);
                    toks.push(Token::Alpha(start, len));
                    continue;
                },
                Token::Nop => {
                    return Err(invalid_data("name tokeniser matches an empty token"));
                },
                t => t,
            },
            // END and unassigned types terminate the name.
            _ => return Ok((Rc::from(name), Rc::from(toks))),
        };
        match token {
            Token::Char(c) => {
                check_len(name.len(), 1)?;
                name.push(c);
            },
            // Alphabetic tokens are appended when they are read.
            Token::Alpha(_, _) | Token::Nop => {},
            Token::Digits(v) => {
                let s = v.to_string();
                check_len(name.len(), s.len())?;
                name.extend_from_slice(s.as_bytes());
            },
            Token::Digits0(v, w) => {
                let s = format!("{v:0width$}", width = usize::from(w));
                check_len(name.len(), s.len())?;
                name.extend_from_slice(s.as_bytes());
            },
        }
        toks.push(token);
    }
    Err(invalid_data("name tokeniser name has no end token"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sub-stream that decodes to far more than the names could need is rejected from its
    /// declared size, before its output is allocated.
    #[test]
    fn oversized_sub_streams_are_rejected() {
        let big = rans_nx16::encode(&vec![0u8; 1 << 20], 0).unwrap();
        let mut stream = Vec::new();
        stream.extend_from_slice(&10u32.to_le_bytes());
        stream.extend_from_slice(&1u32.to_le_bytes());
        stream.push(0); // rANS Nx16 sub-streams
        stream.push(0x80); // new token position, type stream
        crate::num::write_uint7(&mut stream, big.len() as u32);
        stream.extend_from_slice(&big);
        let err = decode(&stream).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("more than"), "{err}");
    }

    /// Counts read from the input bound the memory reserved up front.
    #[test]
    fn hostile_counts_do_not_allocate() {
        // 2^30 names in 2^30 bytes, without any token streams.
        let mut names = Vec::new();
        names.extend((1u32 << 30).to_le_bytes());
        names.extend((1u32 << 30).to_le_bytes());
        names.push(0);
        assert!(decode(&names).is_err());
        // A token position whose type stream is implied for every one of the 2^30 names.
        names.push(0x80 | 1);
        assert!(decode(&names).is_err());
    }

    fn push_stream(dst: &mut Vec<u8>, ttype: u8, payload: &[u8], flags: u8) {
        let coded = rans_nx16::encode(payload, flags).unwrap();
        dst.push(ttype);
        crate::num::write_uint7(dst, coded.len() as u32);
        dst.extend_from_slice(&coded);
    }

    fn push_cat_stream(dst: &mut Vec<u8>, ttype: u8, payload: &[u8]) {
        push_stream(dst, ttype, payload, rans_nx16::CAT);
    }

    const END: u8 = 12;

    /// A header for a single name of `len - 1` bytes, then position 0 (the name diffs against
    /// itself) and position 1 (a CHAR token `A`).
    fn one_char_name(len: u32) -> Vec<u8> {
        let mut src = Vec::new();
        src.extend(len.to_le_bytes());
        src.extend(1u32.to_le_bytes());
        src.push(0); // rANS Nx16
        push_cat_stream(&mut src, 0x80 | TYPE as u8, &[DIFF as u8]);
        push_cat_stream(&mut src, DIFF as u8, &0u32.to_le_bytes());
        push_cat_stream(&mut src, 0x80 | CHAR as u8, b"A");
        src
    }

    #[test]
    fn name_without_end_is_rejected() {
        let mut src = one_char_name(2);
        let err = decode(&src).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("no end token"), "{err}");

        push_cat_stream(&mut src, 0x80 | TYPE as u8, &[END]);
        assert_eq!(decode(&src).unwrap(), b"A\0");
    }

    #[test]
    fn token_positions_are_capped() {
        let mut src = one_char_name(MAX_TOKENS as u32);
        for _ in 2..MAX_TOKENS {
            push_cat_stream(&mut src, 0x80 | CHAR as u8, b"A");
        }
        let err = decode(&src).unwrap_err();
        assert!(err.to_string().contains("no end token"), "{err}");
        push_cat_stream(&mut src, 0x80 | TYPE as u8, &[END]);
        let err = decode(&src).unwrap_err();
        assert!(
            err.to_string().contains("too many token positions"),
            "{err}"
        );
    }

    /// Names made of empty alphabetic tokens keep one token per position while writing only
    /// their NUL terminator; the token count is bounded by the declared output size.
    #[test]
    fn empty_tokens_cannot_outgrow_declared_size() {
        let count: u32 = 1 << 20; // 1 Mi empty names, 1 MiB of output
        let n = count as usize;
        let mut src = Vec::new();
        src.extend(count.to_le_bytes());
        src.extend(count.to_le_bytes());
        src.push(0); // rANS Nx16
        push_stream(
            &mut src,
            0x80 | TYPE as u8,
            &vec![DIFF as u8; n],
            rans_nx16::PACK,
        );
        let mut dist = vec![0u8; 4 * n];
        for k in 1..n {
            dist[4 * k] = 1; // every name diffs against the one before it
        }
        let flags = rans_nx16::STRIPE | rans_nx16::PACK | rans_nx16::RLE;
        push_stream(&mut src, DIFF as u8, &dist, flags);
        // Positions 1 to 125: an empty string for the first name, matched by every later one.
        for _ in 1..MAX_TOKENS - 2 {
            push_cat_stream(&mut src, 0x80 | ALPHA as u8, &[0]);
        }
        push_stream(&mut src, 0x80 | TYPE as u8, &vec![END; n], rans_nx16::PACK);
        assert!(src.len() < 4096, "{} bytes", src.len());

        let err = decode(&src).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("more tokens"), "{err}");
    }

    #[test]
    fn dup_exceeding_declared_length_is_rejected_early() {
        // One 100-byte name followed by 50 DUPs, declaring only 200 output bytes.
        let count = 51u32;
        let mut src = Vec::new();
        src.extend(200u32.to_le_bytes());
        src.extend(count.to_le_bytes());
        src.push(0); // rANS Nx16

        let mut types = vec![DIFF as u8];
        types.resize(count as usize, DUP as u8);
        push_cat_stream(&mut src, 0x80 | TYPE as u8, &types);
        push_cat_stream(&mut src, DIFF as u8, &0u32.to_le_bytes());
        let dup_dists: Vec<u8> = (0..count - 1).flat_map(|_| 1u32.to_le_bytes()).collect();
        push_cat_stream(&mut src, DUP as u8, &dup_dists);

        let mut alpha = vec![b'A'; 100];
        alpha.push(0);
        push_cat_stream(&mut src, 0x80 | ALPHA as u8, &alpha);

        let err = decode(&src).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn cloned_streams_share_buffer_and_decode() {
        // Two names, each with two identical CHAR token positions where the second position
        // duplicates the first position's CHAR stream with flag 0x40.
        let mut src = Vec::new();
        src.extend(6u32.to_le_bytes()); // "AA\0BB\0"
        src.extend(2u32.to_le_bytes());
        src.push(0); // rANS Nx16

        push_cat_stream(&mut src, 0x80 | TYPE as u8, &[DIFF as u8, DIFF as u8]);
        let diffs: Vec<u8> = [0u32, 0].into_iter().flat_map(u32::to_le_bytes).collect();
        push_cat_stream(&mut src, DIFF as u8, &diffs);
        // Position 1: explicit CHAR type stream and values [b'A', b'B'].
        push_cat_stream(&mut src, 0x80 | TYPE as u8, &[CHAR as u8, CHAR as u8]);
        push_cat_stream(&mut src, CHAR as u8, b"AB");
        // Position 2: duplicate position 1's TYPE and CHAR streams via 0x40.
        src.extend_from_slice(&[0x80 | 0x40 | TYPE as u8, 1, TYPE as u8]);
        src.extend_from_slice(&[0x40 | CHAR as u8, 1, CHAR as u8]);
        push_cat_stream(&mut src, 0x80 | TYPE as u8, &[END, END]);

        assert_eq!(decode(&src).unwrap(), b"AA\0BB\0");
    }
}
