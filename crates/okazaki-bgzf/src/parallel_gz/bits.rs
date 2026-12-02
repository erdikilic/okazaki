//! LSB-first bit reader over a byte slice, and a bit writer used to build test streams.

#[derive(Clone)]
pub(super) struct BitReader<'a> {
    pub(super) data: &'a [u8],
    byte_pos: usize,
    pub(super) bit_buf: u64,
    pub(super) bits_avail: u32,
}

impl<'a> BitReader<'a> {
    #[inline]
    pub(super) fn from_bit_offset(data: &'a [u8], bit_offset: usize) -> Self {
        let byte_pos = bit_offset >> 3;
        let skip = (bit_offset & 7) as u32;
        let mut r = Self {
            data,
            byte_pos,
            bit_buf: 0,
            bits_avail: 0,
        };
        r.refill();
        if skip > 0 && r.bits_avail >= skip {
            r.bit_buf >>= skip;
            r.bits_avail -= skip;
        }
        r
    }

    #[inline]
    pub(super) fn bit_pos(&self) -> usize {
        (self.byte_pos << 3) - (self.bits_avail as usize)
    }

    #[inline]
    pub(super) fn refill(&mut self) {
        if self.bits_avail <= 32 && self.byte_pos + 4 <= self.data.len() {
            let word = u32::from_le_bytes(
                self.data[self.byte_pos..self.byte_pos + 4]
                    .try_into()
                    .unwrap(),
            );
            self.bit_buf |= u64::from(word) << self.bits_avail;
            self.byte_pos += 4;
            self.bits_avail += 32;
        } else {
            while self.bits_avail <= 56 && self.byte_pos < self.data.len() {
                self.bit_buf |= u64::from(self.data[self.byte_pos]) << self.bits_avail;
                self.byte_pos += 1;
                self.bits_avail += 8;
            }
        }
    }

    #[inline]
    pub(super) fn peek_bits(&mut self, n: u32) -> Option<u32> {
        if self.bits_avail < n {
            self.refill();
            if self.bits_avail < n {
                return None;
            }
        }
        Some((self.bit_buf & ((1u64 << n) - 1)) as u32)
    }

    #[inline]
    pub(super) fn read_bits(&mut self, n: u32) -> Option<u32> {
        if n == 0 {
            return Some(0);
        }
        let v = self.peek_bits(n)?;
        self.bit_buf >>= n;
        self.bits_avail -= n;
        Some(v)
    }

    #[inline]
    pub(super) fn drop_bits(&mut self, n: u32) {
        self.bit_buf >>= n;
        self.bits_avail -= n;
    }

    #[inline]
    pub(super) fn align_to_byte(&mut self) {
        let drop = self.bits_avail & 7;
        self.bit_buf >>= drop;
        self.bits_avail -= drop;
    }

    #[inline]
    pub(super) fn read_u16_aligned(&mut self) -> Option<u16> {
        let lo = self.read_bits(8)? as u16;
        let hi = self.read_bits(8)? as u16;
        Some(lo | (hi << 8))
    }
}

#[cfg(test)]
pub(super) struct BitWriter {
    pub(super) bytes: Vec<u8>,
    pub(super) cur: u64,
    pub(super) bits: u32,
}

#[cfg(test)]
impl BitWriter {
    pub(super) fn new() -> Self {
        Self {
            bytes: Vec::with_capacity(24),
            cur: 0,
            bits: 0,
        }
    }

    pub(super) fn write_bits(&mut self, val: u32, count: u32) {
        self.cur |= u64::from(val & ((1u32 << count) - 1)) << self.bits;
        self.bits += count;
        while self.bits >= 8 {
            self.bytes.push((self.cur & 0xff) as u8);
            self.cur >>= 8;
            self.bits -= 8;
        }
    }
}
