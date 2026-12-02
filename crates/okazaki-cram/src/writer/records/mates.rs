//! Mate linking within a slice: which pairs are stored attached and the template lengths the
//! decoder derives for them.

use std::collections::HashMap;

use super::{MateLink, Prepared, is_mapped};
use crate::record::Record;

/// Template lengths that both this crate's decoder and htslib compute for an attached pair `a`,
/// `b`, as `(tlen of a, tlen of b)`, or `None` when the two would differ.
fn attached_template_lengths(a: (&Record, i64), b: (&Record, i64)) -> Option<(i32, i32)> {
    let ((ra, span_a), (rb, span_b)) = (a, b);
    if !is_mapped(ra) || !is_mapped(rb) {
        return Some((0, 0));
    }
    let (Some(ref_a), Some(ref_b)) = (ra.reference_id, rb.reference_id) else {
        return None;
    };
    let (Some(start_a), Some(start_b)) = (ra.alignment_start, rb.alignment_start) else {
        return None;
    };
    if ref_a != ref_b {
        return Some((0, 0));
    }
    if span_a < 1 || span_b < 1 {
        return None;
    }
    let (sa, sb) = (i64::from(start_a), i64::from(start_b));
    let (ea, eb) = (sa + span_a - 1, sb + span_b - 1);
    let min_start = sa.min(sb);
    let max_end = ea.max(eb);
    let left = [sa, sb].iter().filter(|&&s| s == min_start).count();
    let right = [ea, eb].iter().filter(|&&e| e == max_end).count();
    let len = i32::try_from(max_end - min_start + 1).ok()?;

    // This crate's decoder signs each segment on its own.
    let positive = |s: i64, e: i64, first: bool| {
        if s != min_start {
            false
        } else if left == 1 || e < max_end {
            true
        } else if right > 1 {
            first
        } else {
            false
        }
    };
    let sign = |p: bool| if p { len } else { -len };
    let ours = (
        sign(positive(sa, ea, ra.flags.is_first_segment())),
        sign(positive(sb, eb, rb.flags.is_first_segment())),
    );

    // htslib signs the first segment and gives the second the opposite sign.
    let a_positive = if sa == min_start && (ea < max_end || left <= 1) {
        true
    } else if sa == min_start && ea == max_end && left > 1 && right > 1 {
        ra.flags.is_first_segment()
    } else {
        false
    };
    let htslib = (sign(a_positive), sign(!a_positive));
    (ours == htslib).then_some(ours)
}

/// Returns `true` if decoding `a` and `b` as an attached pair restores their mate fields.
fn attachable(a: (&Record, i64), b: (&Record, i64)) -> bool {
    let ((ra, _), (rb, _)) = (a, b);
    let mates = |r: &Record, m: &Record| {
        r.mate_reference_id == m.reference_id
            && r.mate_alignment_start == m.alignment_start
            && r.flags.is_mate_reverse_complemented() == m.flags.is_reverse_complemented()
            && r.flags.is_mate_unmapped() == m.flags.is_unmapped()
    };
    mates(ra, rb)
        && mates(rb, ra)
        && attached_template_lengths(a, b) == Some((ra.template_length, rb.template_length))
}

/// Finds attached pairs: two primary paired records of the same name in the slice whose mate
/// fields decode exactly. Other records with mate information are detached.
pub(super) fn link_mates(records: &[Record], prepared: &[Prepared]) -> Vec<MateLink> {
    let mut links: Vec<MateLink> = records
        .iter()
        .map(|r| {
            let no_mate = !r.flags.is_segmented()
                && r.mate_reference_id.is_none()
                && r.mate_alignment_start.is_none()
                && r.template_length == 0
                && !r.flags.is_mate_reverse_complemented()
                && !r.flags.is_mate_unmapped();
            if no_mate {
                MateLink::None
            } else {
                MateLink::Detached
            }
        })
        .collect();
    let mut by_name: HashMap<&[u8], (usize, Option<usize>, bool)> = HashMap::new();
    for (i, r) in records.iter().enumerate() {
        let eligible = r.flags.is_segmented()
            && !r.flags.is_secondary()
            && !r.flags.is_supplementary()
            && !r.name.is_empty();
        if !eligible {
            continue;
        }
        by_name
            .entry(r.name.as_slice())
            .and_modify(|e| match e.1 {
                None => e.1 = Some(i),
                Some(_) => e.2 = true,
            })
            .or_insert((i, None, false));
    }
    for &(i, j, crowded) in by_name.values() {
        let Some(j) = j else { continue };
        if crowded {
            continue;
        }
        let a = (&records[i], prepared[i].span);
        let b = (&records[j], prepared[j].span);
        if attachable(a, b) {
            links[i] = MateLink::Downstream(j - i - 1);
            links[j] = MateLink::Upstream;
        }
    }
    links
}
