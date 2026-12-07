//! Name tokeniser encoder and decoder (tok3, CRAM 3.1 block compression method 8).
//!
//! Each read name is split into tokens (alphabetic runs, characters, numbers with and without
//! leading zeros). Token `n` of every name is described by a set of streams: a type stream and
//! one stream per value kind. Names are coded either as a duplicate of an earlier name or as a
//! difference against an earlier name, where tokens can repeat (`MATCH`) or increment (`DELTA`)
//! the corresponding token of that name. The output is every name followed by a NUL byte.

use std::collections::HashMap;
use std::io;
use std::rc::Rc;

use super::{arith, rans_nx16};
use crate::num::{
    MAX_PREALLOC_BYTES, MAX_PREALLOC_ITEMS, invalid_data, read_u8, read_u32_le, read_uint7_usize,
    split_off, stream_size, write_uint7,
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
const END: usize = 12;

/// Maximum number of token positions per name, including position 0 and `END` (htscodecs
/// `MAX_TOKENS`).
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
        if let Some(chunk) = self.data.get(self.pos..self.pos + 4) {
            self.pos += 4;
            return Some(u32::from_le_bytes(chunk.try_into().unwrap()));
        }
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
        let end = memchr::memchr(0, rest)?;
        self.pos += end + 1;
        Some(&rest[..end])
    }
}

#[derive(Debug, Clone, Copy)]
enum Token {
    Char(u8),
    /// Byte range `(start, len)` of an alphabetic token within the output buffer.
    Alpha(u32, u32),
    Digits(u32),
    Digits0(u32, u8),
    Nop,
}

impl Token {
    fn int(self) -> u32 {
        match self {
            Self::Char(c) => u32::from(c),
            Self::Alpha(_, len) => len,
            Self::Digits(v) | Self::Digits0(v, _) => v,
            Self::Nop => 0,
        }
    }
}

/// Formats `v` in base 10 into `buf` from the right and returns the slice of ASCII digits.
#[inline]
fn format_u32(mut v: u32, buf: &mut [u8; 10]) -> &[u8] {
    let mut i = buf.len();
    loop {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    &buf[i..]
}

fn truncated(what: &str) -> io::Error {
    invalid_data(format!("name tokeniser {what} stream is truncated"))
}

/// [`decode_limited`] with the global stream size limit.
#[cfg(test)]
pub(crate) fn decode(src: &[u8]) -> io::Result<Vec<u8>> {
    decode_limited(src, crate::num::MAX_STREAM_SIZE)
}

/// Decodes a name tokeniser stream into NUL-terminated names.
///
/// A stream that declares more than `max` decoded bytes is rejected before its names are
/// decoded.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] for malformed streams and
/// [`io::ErrorKind::UnexpectedEof`] for truncated input.
pub(crate) fn decode_limited(mut src: &[u8], max: usize) -> io::Result<Vec<u8>> {
    let len = stream_size(read_u32_le(&mut src)? as usize)?;
    if len > max {
        return Err(invalid_data(format!(
            "name tokeniser stream declares {len} bytes, more than the {max} expected"
        )));
    }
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

    let mut dst = Vec::with_capacity(len.min(MAX_PREALLOC_BYTES));
    let cap_items = count.min(MAX_PREALLOC_ITEMS);
    let mut name_spans: Vec<(u32, u32)> = Vec::with_capacity(cap_items);
    let mut tok_arena: Vec<Token> = Vec::with_capacity(cap_items);
    let mut tok_spans: Vec<(u32, u16)> = Vec::with_capacity(cap_items);
    for cnum in 0..count {
        let remaining = len - dst.len();
        decode_name(
            &mut desc,
            &mut dst,
            &mut name_spans,
            &mut tok_arena,
            &mut tok_spans,
            cnum,
            remaining,
        )?;
        // Every token the htscodecs encoder writes adds at least one byte to its name, and the
        // name-type slot pairs with the NUL terminator, so valid streams never keep more tokens
        // than output bytes. Bounding the count stops empty tokens from growing the token arena
        // without growing the output.
        if tok_arena.len() > len {
            return Err(invalid_data(format!(
                "name tokeniser holds more tokens than its declared size of {len} bytes"
            )));
        }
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
    dst: &mut Vec<u8>,
    name_spans: &mut Vec<(u32, u32)>,
    tok_arena: &mut Vec<Token>,
    tok_spans: &mut Vec<(u32, u16)>,
    cnum: usize,
    remaining: usize,
) -> io::Result<()> {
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
        let (pstart, plen) = name_spans[pnum];
        if (plen as usize) + 1 > remaining {
            return Err(invalid_data("name tokeniser output exceeds declared size"));
        }
        let start = dst.len() as u32;
        dst.extend_from_within(pstart as usize..pstart as usize + plen as usize);
        dst.push(0);
        name_spans.push((start, plen));
        tok_spans.push(tok_spans[pnum]);
        return Ok(());
    }

    let prev_tok_span = (pnum < cnum).then(|| {
        let (s, l) = tok_spans[pnum];
        (s as usize, usize::from(l))
    });
    let prev_token = |arena: &[Token], ntok: usize| -> io::Result<Token> {
        prev_tok_span
            .filter(|&(_, len)| ntok < len)
            .map(|(start, _)| arena[start + ntok])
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

    let name_start = dst.len();
    let tok_start = u32::try_from(tok_arena.len())
        .map_err(|_| invalid_data("name tokeniser token arena overflow"))?;
    // Position 0 holds the name type; tokens start at position 1.
    tok_arena.push(Token::Nop);
    let mut digits_buf = [0u8; 10];
    let mut ended = false;
    for ntok in 1..desc.len() {
        // A missing or exhausted type stream ends the name, like `END`.
        let Some(ty) = stream(desc, ntok, TYPE).and_then(Stream::read_u8) else {
            ended = true;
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
                check_len(dst.len() - name_start, s.len())?;
                let start = dst.len() as u32;
                dst.extend_from_slice(s);
                Token::Alpha(start, s.len() as u32)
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
                let p = prev_token(tok_arena, ntok)?;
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
                Token::Digits(
                    prev_token(tok_arena, ntok)?
                        .int()
                        .wrapping_add(u32::from(d)),
                )
            },
            NOP => Token::Nop,
            MATCH => match prev_token(tok_arena, ntok)? {
                Token::Alpha(pstart, plen) => {
                    let alen = plen as usize;
                    check_len(dst.len() - name_start, alen)?;
                    let start = dst.len() as u32;
                    dst.extend_from_within(pstart as usize..pstart as usize + alen);
                    tok_arena.push(Token::Alpha(start, plen));
                    continue;
                },
                Token::Nop => {
                    return Err(invalid_data("name tokeniser matches an empty token"));
                },
                t => t,
            },
            // END and unassigned types terminate the name.
            _ => {
                ended = true;
                break;
            },
        };
        match token {
            Token::Char(c) => {
                check_len(dst.len() - name_start, 1)?;
                dst.push(c);
            },
            // Alphabetic tokens are appended when they are read.
            Token::Alpha(_, _) | Token::Nop => {},
            Token::Digits(v) => {
                let s = format_u32(v, &mut digits_buf);
                check_len(dst.len() - name_start, s.len())?;
                dst.extend_from_slice(s);
            },
            Token::Digits0(v, w) => {
                let s = format_u32(v, &mut digits_buf);
                let total = s.len().max(usize::from(w));
                let zeros = total - s.len();
                check_len(dst.len() - name_start, total)?;
                if zeros > 0 {
                    dst.resize(dst.len() + zeros, b'0');
                }
                dst.extend_from_slice(s);
            },
        }
        tok_arena.push(token);
    }
    if !ended {
        return Err(invalid_data("name tokeniser name has no end token"));
    }
    let name_len = (dst.len() - name_start) as u32;
    dst.push(0);
    name_spans.push((name_start as u32, name_len));
    let tok_len = (tok_arena.len() - tok_start as usize) as u16;
    tok_spans.push((tok_start, tok_len));
    Ok(())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RawToken<'a> {
    Char(u8),
    Alpha(&'a [u8]),
    Digits(u32),
    Digits0(u32, u8),
}

fn tokenize_name(name: &[u8]) -> Vec<RawToken<'_>> {
    let mut tokens = Vec::with_capacity(16);
    let mut i = 0;
    while i < name.len() {
        // Reserve position 0 for name type and a trailing position for `END`, leaving at most
        // `MAX_TOKENS - 2` value tokens; fold any remainder into the final slot.
        if tokens.len() == MAX_TOKENS - 3 {
            tokens.push(RawToken::Alpha(&name[i..]));
            break;
        }
        let b = name[i];
        if b.is_ascii_digit() {
            let mut j = i;
            let mut val = 0u32;
            while j < name.len() && j - i < 9 && name[j].is_ascii_digit() {
                val = val * 10 + u32::from(name[j] - b'0');
                j += 1;
            }
            let width = j - i;
            if b == b'0' {
                tokens.push(RawToken::Digits0(val, width as u8));
            } else {
                tokens.push(RawToken::Digits(val));
            }
            i = j;
        } else if b.is_ascii_alphabetic() {
            let mut j = i + 1;
            while j < name.len() && name[j].is_ascii_alphabetic() {
                j += 1;
            }
            if j - i == 1 {
                tokens.push(RawToken::Char(b));
            } else {
                tokens.push(RawToken::Alpha(&name[i..j]));
            }
            i = j;
        } else {
            tokens.push(RawToken::Char(b));
            i += 1;
        }
    }
    tokens
}

fn similarity_score(cur: &[RawToken<'_>], prev: &[RawToken<'_>]) -> usize {
    let mut score = 0;
    for (&c, &p) in cur.iter().zip(prev) {
        if c == p {
            score += 3;
        } else {
            match (c, p) {
                (RawToken::Digits(v), RawToken::Digits(pv)) if v > pv && v - pv <= 255 => {
                    score += 2;
                },
                (RawToken::Digits0(v, w), RawToken::Digits0(pv, pw))
                    if w == pw && v > pv && v - pv <= 255 =>
                {
                    score += 2;
                },
                _ => {},
            }
        }
    }
    score
}

fn encode_substream(data: &[u8], use_arith: bool) -> io::Result<Vec<u8>> {
    if use_arith {
        let mut best = arith::encode(data, 0)?;
        for flags in [arith::ORDER, arith::RLE, arith::PACK] {
            let cand = arith::encode(data, flags)?;
            if cand.len() < best.len() {
                best = cand;
            }
        }
        Ok(best)
    } else {
        let mut best = rans_nx16::encode(data, 0)?;
        for flags in [rans_nx16::ORDER, rans_nx16::RLE, rans_nx16::PACK] {
            let cand = rans_nx16::encode(data, flags)?;
            if cand.len() < best.len() {
                best = cand;
            }
        }
        Ok(best)
    }
}

fn push_encoded_stream(
    dst: &mut Vec<u8>,
    ttype: u8,
    payload: &[u8],
    use_arith: bool,
) -> io::Result<()> {
    let coded = encode_substream(payload, use_arith)?;
    let clen = u32::try_from(coded.len()).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "name tokeniser sub-stream exceeds u32::MAX",
        )
    })?;
    dst.push(ttype);
    write_uint7(dst, clen);
    dst.extend_from_slice(&coded);
    Ok(())
}

/// Encodes NUL-terminated read names as a CRAM 3.1 name tokeniser (`tok3`) stream.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if `names` is empty, lacks a trailing NUL byte, or
/// exceeds `u32::MAX` bytes.
pub(crate) fn encode(names: &[u8]) -> io::Result<Vec<u8>> {
    encode_with_coder(names, false)
}

/// Encodes NUL-terminated read names using either `rans_nx16` (`use_arith == false`) or `arith`
/// (`use_arith == true`) for the token sub-streams.
pub(crate) fn encode_with_coder(names: &[u8], use_arith: bool) -> io::Result<Vec<u8>> {
    let len = u32::try_from(names.len()).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "name tokeniser input exceeds u32::MAX",
        )
    })?;
    if names.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "name tokeniser input must contain at least one read name",
        ));
    }
    if *names.last().expect("names is non-empty") != 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "name tokeniser input must end with a NUL terminator",
        ));
    }

    let body = &names[..names.len() - 1];
    let name_list: Vec<&[u8]> = body.split(|&b| b == 0).collect();
    let count = u32::try_from(name_list.len()).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "name tokeniser name count exceeds u32::MAX",
        )
    })?;

    enum NamePlan {
        Dup {
            dist: u32,
        },
        Diff {
            dist: u32,
            tok_idx: usize,
            prev_tok_idx: Option<usize>,
        },
    }

    let mut last_seen: HashMap<&[u8], usize> = HashMap::with_capacity(name_list.len().min(65_536));
    let mut diff_tokens: Vec<Vec<RawToken<'_>>> = Vec::new();
    let mut tok_for_name: Vec<usize> = Vec::with_capacity(name_list.len());
    let mut plans: Vec<NamePlan> = Vec::with_capacity(name_list.len());
    let mut max_ntok = 0usize;

    for (cnum, &name) in name_list.iter().enumerate() {
        if let Some(&pnum) = last_seen.get(name)
            && let Ok(dist) = u32::try_from(cnum - pnum)
            && dist > 0
        {
            last_seen.insert(name, cnum);
            tok_for_name.push(tok_for_name[pnum]);
            plans.push(NamePlan::Dup { dist });
            continue;
        }
        let tokens = tokenize_name(name);
        max_ntok = max_ntok.max(tokens.len());

        let mut best_pnum: Option<usize> = None;
        let mut best_score = 0usize;
        for back in 1..=2usize {
            if let Some(cand) = cnum.checked_sub(back) {
                let prev = &diff_tokens[tok_for_name[cand]];
                let score = similarity_score(&tokens, prev);
                if score > best_score {
                    best_score = score;
                    best_pnum = Some(cand);
                }
            }
        }
        let (dist, prev_tok_idx) = match best_pnum {
            Some(pnum) => (
                u32::try_from(cnum - pnum).unwrap_or(0),
                Some(tok_for_name[pnum]),
            ),
            None => (0, None),
        };
        let tok_idx = diff_tokens.len();
        diff_tokens.push(tokens);
        tok_for_name.push(tok_idx);
        last_seen.insert(name, cnum);
        plans.push(NamePlan::Diff {
            dist,
            tok_idx,
            prev_tok_idx,
        });
    }

    let mut streams: Vec<[Vec<u8>; 16]> = (0..=max_ntok + 1)
        .map(|_| std::array::from_fn(|_| Vec::new()))
        .collect();

    for plan in &plans {
        match *plan {
            NamePlan::Dup { dist } => {
                streams[0][TYPE].push(DUP as u8);
                streams[0][DUP].extend_from_slice(&dist.to_le_bytes());
            },
            NamePlan::Diff {
                dist,
                tok_idx,
                prev_tok_idx,
            } => {
                streams[0][TYPE].push(DIFF as u8);
                streams[0][DIFF].extend_from_slice(&dist.to_le_bytes());
                let cur = &diff_tokens[tok_idx];
                let prev = prev_tok_idx.map(|i| diff_tokens[i].as_slice());

                for (k, &tok) in cur.iter().enumerate() {
                    let pos = k + 1;
                    let prev_tok = prev.and_then(|p| p.get(k).copied());
                    if prev_tok == Some(tok) {
                        streams[pos][TYPE].push(MATCH as u8);
                        continue;
                    }
                    match (tok, prev_tok) {
                        (RawToken::Digits(v), Some(RawToken::Digits(pv)))
                            if v > pv && v - pv <= 255 =>
                        {
                            streams[pos][TYPE].push(DELTA as u8);
                            streams[pos][DELTA].push((v - pv) as u8);
                        },
                        (RawToken::Digits0(v, w), Some(RawToken::Digits0(pv, pw)))
                            if w == pw && v > pv && v - pv <= 255 =>
                        {
                            streams[pos][TYPE].push(DELTA0 as u8);
                            streams[pos][DELTA0].push((v - pv) as u8);
                        },
                        (RawToken::Char(c), _) => {
                            streams[pos][TYPE].push(CHAR as u8);
                            streams[pos][CHAR].push(c);
                        },
                        (RawToken::Alpha(s), _) => {
                            streams[pos][TYPE].push(ALPHA as u8);
                            streams[pos][ALPHA].extend_from_slice(s);
                            streams[pos][ALPHA].push(0);
                        },
                        (RawToken::Digits(v), _) => {
                            streams[pos][TYPE].push(DIGITS as u8);
                            streams[pos][DIGITS].extend_from_slice(&v.to_le_bytes());
                        },
                        (RawToken::Digits0(v, w), _) => {
                            streams[pos][TYPE].push(DIGITS0 as u8);
                            streams[pos][DIGITS0].extend_from_slice(&v.to_le_bytes());
                            streams[pos][DZLEN].push(w);
                        },
                    }
                }
                streams[cur.len() + 1][TYPE].push(END as u8);
            },
        }
    }

    let mut out = Vec::with_capacity(names.len() / 2 + 64);
    out.extend_from_slice(&len.to_le_bytes());
    out.extend_from_slice(&count.to_le_bytes());
    out.push(u8::from(use_arith));

    for (tnum, pos_streams) in streams.iter().enumerate() {
        let ts = &pos_streams[TYPE];
        let implicit_first = if tnum >= 1
            && !ts.is_empty()
            && matches!(usize::from(ts[0]), ALPHA | CHAR | DIGITS | DIGITS0)
            && ts[1..].iter().all(|&b| usize::from(b) == MATCH)
            && !pos_streams[usize::from(ts[0])].is_empty()
        {
            Some(usize::from(ts[0]))
        } else {
            None
        };

        if let Some(first_ty) = implicit_first {
            push_encoded_stream(
                &mut out,
                0x80 | first_ty as u8,
                &pos_streams[first_ty],
                use_arith,
            )?;
            for (ty, data) in pos_streams.iter().enumerate().skip(1) {
                if ty != first_ty && !data.is_empty() {
                    push_encoded_stream(&mut out, ty as u8, data, use_arith)?;
                }
            }
        } else {
            push_encoded_stream(&mut out, 0x80 | TYPE as u8, ts, use_arith)?;
            for (ty, data) in pos_streams.iter().enumerate().skip(1) {
                if !data.is_empty() {
                    push_encoded_stream(&mut out, ty as u8, data, use_arith)?;
                }
            }
        }
    }

    Ok(out)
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

    fn push_stream(dst: &mut Vec<u8>, ttype: u8, payload: &[u8], flags: u8) {
        let coded = rans_nx16::encode(payload, flags).unwrap();
        dst.push(ttype);
        write_uint7(dst, coded.len() as u32);
        dst.extend_from_slice(&coded);
    }

    fn push_cat_stream(dst: &mut Vec<u8>, ttype: u8, payload: &[u8]) {
        push_stream(dst, ttype, payload, rans_nx16::CAT);
    }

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

        push_cat_stream(&mut src, 0x80 | TYPE as u8, &[END as u8]);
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
        push_cat_stream(&mut src, 0x80 | TYPE as u8, &[END as u8]);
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
        push_stream(
            &mut src,
            0x80 | TYPE as u8,
            &vec![END as u8; n],
            rans_nx16::PACK,
        );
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
        push_cat_stream(&mut src, 0x80 | TYPE as u8, &[END as u8, END as u8]);

        assert_eq!(decode(&src).unwrap(), b"AA\0BB\0");
    }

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
        write_uint7(&mut stream, big.len() as u32);
        stream.extend_from_slice(&big);
        let err = decode(&stream).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("more than"), "{err}");
    }

    #[test]
    fn encode_round_trips_illumina_pacbio_ont_duplicates_and_edge_cases() {
        // Illumina read names with paired duplicates and incrementing tile/coordinate numbers.
        let mut illumina = Vec::new();
        for i in 0..200u32 {
            let name = format!(
                "LH00123:45:223344:1:1101:{}:{}\0",
                1000 + i / 2,
                5000 + (i % 7) * 13
            );
            illumina.extend_from_slice(name.as_bytes());
        }
        for use_arith in [false, true] {
            let packed = encode_with_coder(&illumina, use_arith).unwrap();
            assert!(
                packed.len() < illumina.len() / 5,
                "illumina should compress well (use_arith={use_arith}, {} vs {})",
                packed.len(),
                illumina.len()
            );
            assert_eq!(decode(&packed).unwrap(), illumina);
        }

        // PacBio CCS names.
        let mut pacbio = Vec::new();
        for zmw in 100..250u32 {
            pacbio.extend_from_slice(format!("m64011_190830_220126/{zmw}/ccs\0").as_bytes());
        }
        let packed = encode(&pacbio).unwrap();
        assert!(packed.len() < pacbio.len() / 5);
        assert_eq!(decode(&packed).unwrap(), pacbio);

        // ONT UUID-style names with varying hex/digit tokenization lengths.
        let mut ont = Vec::new();
        let uuids = [
            "f47ac10b-58cc-4372-a567-0e02b2c3d479",
            "00000000-1111-2222-3333-444444444444",
            "a1b2c3d4-e5f6-0007-0890-abcdef123456",
            "f47ac10b-58cc-4372-a567-0e02b2c3d479",
            "deadbeef-cafe-babe-0000-000000000001",
        ];
        for u in uuids {
            ont.extend_from_slice(u.as_bytes());
            ont.push(0);
        }
        assert_eq!(decode(&encode(&ont).unwrap()).unwrap(), ont);

        // Edge cases: empty input rejected, empty names, standalone '0', leading zeros,
        // >9 digit numbers, >300 tokens.
        assert_eq!(encode(b"").unwrap_err().kind(), io::ErrorKind::InvalidInput);
        assert_eq!(decode(&encode(b"\0").unwrap()).unwrap(), b"\0");
        assert_eq!(decode(&encode(b"\0\0\0").unwrap()).unwrap(), b"\0\0\0");
        let mut edge = Vec::new();
        for name in [
            b"" as &[u8],
            b"a",
            b"0",
            b"inst:1:N:0:ACGT",
            b"00",
            b"0001",
            b"0002",
            b"1234567890123456789",
            b"000000000000001",
            b"r1",
            b"r1",
        ] {
            edge.extend_from_slice(name);
            edge.push(0);
        }
        assert_eq!(decode(&encode(&edge).unwrap()).unwrap(), edge);
        assert_eq!(
            tokenize_name(b"inst:1:N:0:ACGT"),
            vec![
                RawToken::Alpha(b"inst"),
                RawToken::Char(b':'),
                RawToken::Digits(1),
                RawToken::Char(b':'),
                RawToken::Char(b'N'),
                RawToken::Char(b':'),
                RawToken::Digits0(0, 1),
                RawToken::Char(b':'),
                RawToken::Alpha(b"ACGT"),
            ]
        );

        // Name with more than MAX_TOKENS alternating separators and digits folds its tail
        // within MAX_TOKENS token positions (position 0 + value tokens + END).
        let mut long_name = Vec::new();
        for i in 0..300 {
            long_name.extend_from_slice(format!("{i}:").as_bytes());
        }
        assert!(tokenize_name(&long_name).len() <= MAX_TOKENS - 2);
        long_name.push(0);
        long_name.extend_from_slice(b"short\0");
        assert_eq!(decode(&encode(&long_name).unwrap()).unwrap(), long_name);

        // Non-NUL-terminated input is rejected.
        assert_eq!(
            encode(b"no_nul").unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
    }

    /// Rewrites method-8 (`tok3`) external blocks in a single-slice CRAM 3.1 stream using
    /// arithmetic sub-stream coding (`use_arith = true`) and verifies both `okazaki-cram` and
    /// `samtools view` (when available) decode the names identically.
    #[test]
    fn tok3_arith_substreams_interop_with_samtools() {
        use std::sync::Arc;

        use okazaki_sam::{CigarKind, CigarOp, Flags, Header};

        use crate::codecs::Encoder;
        use crate::num::{read_itf8, read_ltf8, write_itf8};
        use crate::{
            MemoryReference, ReaderBuilder, Record, ReferenceMode, SyncReferenceSource, Version,
            WriterBuilder,
        };

        let ref_seq: Vec<u8> = (0..4096).map(|i| b"ACGT"[(i * 7 + 1) % 4]).collect();
        let mut header = Header::new();
        header.add_reference("chr1", ref_seq.len() as u32).unwrap();
        let mem: Arc<dyn SyncReferenceSource> =
            Arc::new(MemoryReference::new().with_sequence("chr1", ref_seq.clone()));

        // 240-byte alternating name (<= SAM 254-byte QNAME limit) with 240 tokens (> 128).
        let long_alt = "0:1:".repeat(60);
        let mut records = Vec::new();
        for i in 0..80usize {
            let pos = (i * 20 + 1) as u32;
            let len = 40usize;
            let name = match i {
                0 => long_alt.clone(),
                1 => "0".to_owned(),
                2 => "inst:1:N:0:ACGT".to_owned(),
                3 => "inst:1:N:0:ACGT".to_owned(),
                _ => format!("inst:0:flow:1:1101:{}:0", 1000 + i / 2),
            };
            records.push(Record {
                name: name.into_bytes(),
                flags: Flags::empty(),
                reference_id: Some(0),
                alignment_start: Some(pos),
                mapping_quality: Some(60),
                cigar: vec![CigarOp::new(CigarKind::Match, len as u32)],
                sequence: ref_seq[(pos - 1) as usize..(pos - 1) as usize + len].to_vec(),
                quality_scores: vec![37u8; len],
                ..Record::default()
            });
        }

        let mut writer = WriterBuilder::new()
            .set_version(Version::V3_1)
            .set_records_per_slice(200)
            .set_shared_reference(Arc::clone(&mem))
            .set_reference_mode(ReferenceMode::External)
            .set_block_encoders([Encoder::NameTokeniser])
            .build_from_writer(Vec::new())
            .unwrap();
        writer.write_header(&header).unwrap();
        for r in &records {
            writer.write_record(r).unwrap();
        }
        let cram = writer.finish().unwrap();

        // Rewrite every method-8 external block using arith sub-streams (`use_arith = true`).
        let mut patched = Vec::with_capacity(cram.len() + 64);
        patched.extend_from_slice(&cram[..26]); // FileDefinition
        let mut rest = &cram[26..];
        let mut container_idx = 0usize;
        let mut rewrote_tok3 = false;
        while !rest.is_empty() {
            let hdr_start = rest;
            let length = i32::from_le_bytes(rest[..4].try_into().unwrap()) as usize;
            rest = &rest[4..];
            let _ref_id = read_itf8(&mut rest).unwrap();
            let start = read_itf8(&mut rest).unwrap();
            let _span = read_itf8(&mut rest).unwrap();
            let rec_count = read_itf8(&mut rest).unwrap();
            let _rec_counter = read_ltf8(&mut rest).unwrap();
            let _base_count = read_ltf8(&mut rest).unwrap();
            let block_count = read_itf8(&mut rest).unwrap() as usize;
            let landmark_count = read_itf8(&mut rest).unwrap() as usize;
            for _ in 0..landmark_count {
                let _ = read_itf8(&mut rest).unwrap();
            }
            let hdr_len = hdr_start.len() - rest.len();
            let hdr_bytes = &hdr_start[..hdr_len];
            rest = &rest[4..]; // container header CRC32
            let mut payload = &rest[..length];
            rest = &rest[length..];

            if container_idx > 0 && !(length == 15 && start == 4_542_278) && rec_count > 0 {
                let mut new_payload = Vec::with_capacity(length + 64);
                for _ in 0..block_count {
                    let blk_start = payload;
                    let method = payload[0];
                    let content_type = payload[1];
                    payload = &payload[2..];
                    let content_id = read_itf8(&mut payload).unwrap();
                    let comp_size = read_itf8(&mut payload).unwrap() as usize;
                    let raw_size = read_itf8(&mut payload).unwrap();
                    let blk_data = &payload[..comp_size];
                    payload = &payload[comp_size + 4..];

                    if content_type == 4 && method == 8 {
                        let raw_names = decode(blk_data).unwrap();
                        let arith_tok3 = encode_with_coder(&raw_names, true).unwrap();
                        assert_eq!(arith_tok3[8], 1);
                        let mut blk = Vec::with_capacity(arith_tok3.len() + 32);
                        blk.push(method);
                        blk.push(content_type);
                        write_itf8(&mut blk, content_id);
                        write_itf8(&mut blk, arith_tok3.len() as i32);
                        write_itf8(&mut blk, raw_size);
                        blk.extend_from_slice(&arith_tok3);
                        let crc = crate::num::crc32(&blk);
                        blk.extend_from_slice(&crc.to_le_bytes());
                        new_payload.extend_from_slice(&blk);
                        rewrote_tok3 = true;
                    } else {
                        let raw_blk_len = blk_start.len() - payload.len();
                        new_payload.extend_from_slice(&blk_start[..raw_blk_len]);
                    }
                }
                let mut new_hdr = hdr_bytes.to_vec();
                new_hdr[..4].copy_from_slice(&(new_payload.len() as i32).to_le_bytes());
                let hdr_crc = crate::num::crc32(&new_hdr);
                patched.extend_from_slice(&new_hdr);
                patched.extend_from_slice(&hdr_crc.to_le_bytes());
                patched.extend_from_slice(&new_payload);
            } else {
                let raw_container_len = hdr_len + 4 + length;
                patched.extend_from_slice(&hdr_start[..raw_container_len]);
            }
            container_idx += 1;
        }
        assert!(rewrote_tok3, "expected a method-8 tok3 RN block");

        let mut reader = ReaderBuilder::new()
            .set_shared_reference(Arc::clone(&mem))
            .set_generate_md_nm(false)
            .build_from_reader(patched.as_slice());
        reader.read_header().unwrap();
        let decoded: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
        assert_eq!(decoded, records);

        let samtools = std::env::var_os("OKAZAKI_TEST_SAMTOOLS").map_or_else(
            || std::path::PathBuf::from("samtools"),
            std::path::PathBuf::from,
        );
        if !std::process::Command::new(&samtools)
            .arg("--version")
            .output()
            .is_ok_and(|o| o.status.success())
        {
            return;
        }

        let dir = std::env::temp_dir().join(format!("okazaki-tok3-arith-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa_path = dir.join("ref.fa");
        let cram_path = dir.join("tok3_arith.cram");
        std::fs::write(
            &fa_path,
            format!(">chr1\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        std::fs::write(&cram_path, &patched).unwrap();

        let out = std::process::Command::new(&samtools)
            .args(["view", "-T"])
            .arg(&fa_path)
            .arg(&cram_path)
            .output()
            .unwrap();
        let _ = std::fs::remove_dir_all(&dir);

        assert!(
            out.status.success(),
            "samtools view failed on tok3 arith CRAM: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let stdout = String::from_utf8(out.stdout).unwrap();
        let names: Vec<&str> = stdout
            .lines()
            .map(|l| l.split('\t').next().unwrap())
            .collect();
        let expected_names: Vec<&str> = records
            .iter()
            .map(|r| std::str::from_utf8(&r.name).unwrap())
            .collect();
        assert_eq!(names, expected_names);
    }
}
