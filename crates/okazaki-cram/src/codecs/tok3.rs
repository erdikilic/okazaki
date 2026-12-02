//! Name tokeniser decoder (tok3, CRAM 3.1 block compression method 8).
//!
//! Each read name is split into tokens (alphabetic runs, characters, numbers with and without
//! leading zeros). Token `n` of every name is described by a set of streams: a type stream and
//! one stream per value kind. Names are coded either as a duplicate of an earlier name or as a
//! difference against an earlier name, where tokens can repeat (`MATCH`) or increment (`DELTA`)
//! the corresponding token of that name. The output is every name followed by a NUL byte.

use std::io;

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

/// Maximum number of token positions per name.
const MAX_TOKENS: usize = 256;

/// One decoded stream with a read cursor.
///
/// A stream may end in `matches` implied `MATCH` bytes after `data`: the type stream of a new
/// token position is not stored, and holds one byte per name.
#[derive(Debug, Clone, Default)]
struct Stream {
    data: Vec<u8>,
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
                    data: vec![ty as u8],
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
                pos: 0,
                ..source.clone()
            }
        } else {
            let clen = read_uint7_usize(&mut src)?;
            let buf = split_off(&mut src, clen)?;
            let data = if use_arith {
                arith::decode(buf, 0)?
            } else {
                rans_nx16::decode(buf, 0)?
            };
            Stream {
                data,
                ..Stream::default()
            }
        };
        desc[tnum][ty] = Some(stream);
    }

    let mut names: Vec<Vec<u8>> = Vec::with_capacity(count.min(MAX_PREALLOC_ITEMS));
    let mut tokens: Vec<Vec<Token>> = Vec::with_capacity(count.min(MAX_PREALLOC_ITEMS));
    for cnum in 0..count {
        let (name, toks) = decode_name(&mut desc, &names, &tokens, cnum)?;
        names.push(name);
        tokens.push(toks);
    }

    let mut dst = Vec::with_capacity(names.iter().map(|n| n.len() + 1).sum());
    for name in &names {
        dst.extend_from_slice(name);
        dst.push(0);
    }
    if dst.len() != len {
        return Err(invalid_data(format!(
            "name tokeniser decoded {} bytes, expected {len}",
            dst.len()
        )));
    }
    Ok(dst)
}

fn stream(desc: &mut [[Option<Stream>; 16]], ntok: usize, ty: usize) -> Option<&mut Stream> {
    desc.get_mut(ntok)?[ty].as_mut()
}

fn decode_name(
    desc: &mut [[Option<Stream>; 16]],
    names: &[Vec<u8>],
    tokens: &[Vec<Token>],
    cnum: usize,
) -> io::Result<(Vec<u8>, Vec<Token>)> {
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
        return Ok((names[pnum].clone(), tokens[pnum].clone()));
    }

    let prev = (pnum < cnum).then(|| (&names[pnum], &tokens[pnum]));
    let prev_token = |ntok: usize| -> io::Result<Token> {
        prev.and_then(|(_, toks)| toks.get(ntok).copied())
            .ok_or_else(|| invalid_data("name tokeniser refers to a missing token"))
    };

    let mut name = Vec::new();
    // Position 0 holds the name type; tokens start at position 1.
    let mut toks = vec![Token::Nop];
    for ntok in 1..desc.len() {
        let Some(ty) = stream(desc, ntok, TYPE).and_then(Stream::read_u8) else {
            break;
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
            _ => break,
        };
        match token {
            Token::Char(c) => name.push(c),
            // Alphabetic tokens are appended when they are read.
            Token::Alpha(_, _) | Token::Nop => {},
            Token::Digits(v) => name.extend_from_slice(v.to_string().as_bytes()),
            Token::Digits0(v, w) => {
                name.extend_from_slice(format!("{v:0width$}", width = usize::from(w)).as_bytes());
            },
        }
        toks.push(token);
    }
    Ok((name, toks))
}

#[cfg(test)]
mod tests {
    use super::*;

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
}
