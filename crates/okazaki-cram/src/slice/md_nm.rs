//! MD and NM generation for mapped reads from their read features and the reference.

use okazaki_sam::{AuxValueBuf, Tag};

use super::{CF_TAG_NO_MD, CF_TAG_NO_NM, ReferenceWindows};

/// Computes the MD and NM fields of a mapped read from its read features and the reference,
/// as htslib's decoder does.
///
/// Bases that match the reference count towards MD's match runs, except where the reference
/// base is `N`, which counts as a mismatch. Bases stored verbatim (`B` and `b` features) count
/// as mismatches whatever their value, as in htslib, insertions and deletions add their length to
/// NM, and soft clips, skips and padding are ignored. Reads that run past the end of the reference
/// (by the `@SQ` length) are handled as in htslib: a stretch of matching bases that crosses the end
/// counts as matches, and MD ends at the first difference past the end, which NM does not count.
pub(super) struct MdNm<'a> {
    windows: &'a ReferenceWindows,
    ref_id: Option<usize>,
    /// Length of the reference sequence in the header.
    reference_length: i64,
    md: Vec<u8>,
    /// Length of the current run of matches, or `-1` once the read has passed the reference end.
    run: i64,
    nm: u32,
}

impl<'a> MdNm<'a> {
    pub(super) fn new(
        windows: &'a ReferenceWindows,
        ref_id: Option<usize>,
        reference_length: i64,
    ) -> Self {
        Self {
            windows,
            ref_id,
            reference_length,
            md: Vec::new(),
            run: 0,
            nm: 0,
        }
    }

    fn base(&self, pos: i64) -> u8 {
        self.windows.base(self.ref_id, pos)
    }

    fn push_run(&mut self) {
        if self.run >= 0 {
            self.md.extend_from_slice(self.run.to_string().as_bytes());
        }
    }

    /// Records a mismatch against reference base `r`.
    fn mismatch(&mut self, r: u8) {
        self.push_run();
        self.md.push(r);
        self.run = 0;
    }

    /// `n` read bases taken from the reference at 1-based `pos`.
    pub(super) fn matches(&mut self, pos: i64, n: usize) {
        if self.run < 0 {
            return;
        }
        let n = n as i64;
        let in_bounds = self
            .reference_length
            .saturating_sub(pos.saturating_sub(1))
            .clamp(0, n);
        let tail = n - in_bounds;
        if in_bounds > 0 {
            if self
                .windows
                .segment(self.ref_id, pos, in_bounds as usize)
                .is_some_and(|bases| !bases.contains(&b'N'))
            {
                self.run += in_bounds;
            } else {
                for k in 0..in_bounds {
                    if self.base(pos + k) == b'N' {
                        self.mismatch(b'N');
                        self.nm = self.nm.saturating_add(1);
                    } else {
                        self.run += 1;
                    }
                }
            }
        }
        self.run += tail;
    }

    /// A substitution (`X`) at `pos`.
    pub(super) fn substitution(&mut self, pos: i64) {
        if pos > self.reference_length {
            self.push_run();
            self.run = -1;
        } else {
            self.mismatch(self.base(pos));
            self.nm = self.nm.saturating_add(1);
        }
    }

    /// One base stored verbatim (`B`) at `pos`.
    pub(super) fn read_base(&mut self, pos: i64) {
        self.push_run();
        if pos > self.reference_length {
            self.run = -1;
        } else {
            self.md.push(self.base(pos));
            self.nm = self.nm.saturating_add(1);
            self.run = 0;
        }
    }

    /// `n` bases stored verbatim (`b`) from `pos`.
    pub(super) fn bases(&mut self, pos: i64, n: usize) {
        self.push_run();
        let mut done = 0;
        while done < n {
            if done > 0 {
                self.md.push(b'0');
            }
            let p = pos + done as i64;
            if p > self.reference_length {
                break;
            }
            self.md.push(self.base(p));
            done += 1;
        }
        self.nm = self.nm.saturating_add(done as u32);
        self.run = 0;
    }

    /// `n` reference bases deleted from `pos`.
    pub(super) fn deletion(&mut self, pos: i64, n: u32) {
        self.push_run();
        let end = pos - 1 + i64::from(n);
        let available = if end <= self.reference_length {
            self.run = 0;
            i64::from(n)
        } else {
            self.run = -1;
            self.reference_length - (pos - 1)
        };
        if available > 0 {
            self.md.push(b'^');
            for k in 0..available {
                let b = self.base(pos + k);
                self.md.push(b);
            }
            if end > self.reference_length {
                self.md.push(b'0');
            }
            self.nm = self.nm.saturating_add(available as u32);
        }
    }

    pub(super) fn insertion(&mut self, n: usize) {
        self.nm = self.nm.saturating_add(n as u32);
    }

    /// Inserts MD and NM into `aux` at index `at`, except for fields the record stores or
    /// `tag_flags` marks as absent.
    pub(super) fn finish(mut self, aux: &mut Vec<(Tag, AuxValueBuf)>, at: usize, tag_flags: u8) {
        let has = |tag: &[u8; 2]| aux.iter().any(|(t, _)| *t == Tag::from(*tag));
        let add_md = tag_flags & CF_TAG_NO_MD == 0 && !has(b"MD");
        let add_nm = tag_flags & CF_TAG_NO_NM == 0 && !has(b"NM");
        self.push_run();
        let mut fields = Vec::with_capacity(2);
        if add_md {
            fields.push((Tag::from(*b"MD"), AuxValueBuf::String(self.md)));
        }
        if add_nm {
            let nm = match (u8::try_from(self.nm), u16::try_from(self.nm)) {
                (Ok(v), _) => AuxValueBuf::UInt8(v),
                (_, Ok(v)) => AuxValueBuf::UInt16(v),
                _ => AuxValueBuf::UInt32(self.nm),
            };
            fields.push((Tag::from(*b"NM"), nm));
        }
        aux.splice(at..at, fields);
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashMap;

    use super::*;

    fn windows(seq: &[u8]) -> ReferenceWindows {
        let mut map = HashMap::new();
        map.insert(0, (1, seq.to_ascii_uppercase()));
        ReferenceWindows {
            windows: map,
            embedded: None,
        }
    }

    fn finish(m: MdNm<'_>) -> (String, u32) {
        let mut aux = Vec::new();
        m.finish(&mut aux, 0, 0);
        let md = match &aux[0].1 {
            AuxValueBuf::String(s) => String::from_utf8(s.clone()).unwrap(),
            other => panic!("unexpected MD: {other:?}"),
        };
        let nm = match aux[1].1 {
            AuxValueBuf::UInt8(v) => u32::from(v),
            AuxValueBuf::UInt16(v) => u32::from(v),
            AuxValueBuf::UInt32(v) => v,
            ref other => panic!("unexpected NM: {other:?}"),
        };
        (md, nm)
    }

    #[test]
    fn verbatim_bases_always_count_as_mismatches() {
        // As htslib's `cram_decode_seq`: every `B` and `b` base is a mismatch, even when it equals
        // the reference base.
        let w = windows(b"ACGTNACGT");
        let mut m = MdNm::new(&w, Some(0), 9);
        m.read_base(1);
        m.read_base(2);
        m.bases(3, 4);
        m.matches(7, 3);
        assert_eq!(finish(m), ("0A0C0G0T0N0A3".to_owned(), 6));
    }

    #[test]
    fn bases_crossing_reference_end_match_htslib() {
        // htslib appends the `0` separator before checking the reference end, then resets the
        // match run, so MD ends in `00`.
        let w = windows(b"ACGT");
        let mut m = MdNm::new(&w, Some(0), 4);
        m.matches(1, 2);
        m.bases(3, 4);
        assert_eq!(finish(m), ("2G0T00".to_owned(), 2));
    }

    #[test]
    fn deletion_starting_at_reference_end_plus_one_omits_empty_caret() {
        let w = windows(b"ACGT");
        let mut m = MdNm::new(&w, Some(0), 4);
        m.matches(1, 4);
        m.deletion(5, 2);
        assert_eq!(finish(m), ("4".to_owned(), 0));
    }

    #[test]
    fn matches_crossing_reference_end_scans_in_bounds_for_n() {
        let w = windows(b"ACNNACGT");
        let mut m = MdNm::new(&w, Some(0), 8);
        // Covers positions 1..=12 (4 past reference end); positions 3 and 4 are 'N'.
        m.matches(1, 12);
        assert_eq!(finish(m), ("2N0N8".to_owned(), 2));
    }
}
