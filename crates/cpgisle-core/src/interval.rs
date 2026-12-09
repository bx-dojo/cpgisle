//! Interval utilities on 0-based half-open `[start, end)` intervals
//! (DESIGN §7): merge, subtract, complement, clip.
//!
//! "Merged" means sorted by start, non-empty, and neither overlapping nor
//! touching — the form `bedtools merge` produces.

/// A half-open interval `[start, end)`.
pub type Interval = (u64, u64);

/// Union of `intervals` (any order) as merged intervals; empty intervals are
/// dropped, overlapping or touching ones are joined.
pub fn merge(intervals: impl IntoIterator<Item = Interval>) -> Vec<Interval> {
    let mut v: Vec<Interval> = intervals.into_iter().filter(|&(s, e)| s < e).collect();
    v.sort_unstable();
    let mut out: Vec<Interval> = Vec::with_capacity(v.len());
    for (s, e) in v {
        match out.last_mut() {
            Some(last) if s <= last.1 => last.1 = last.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

/// The parts of `[start, end)` not covered by `cut`, which must be merged.
/// Appends the pieces, in order, to `out`.
pub fn subtract_into(iv: Interval, cut: &[Interval], out: &mut Vec<Interval>) {
    debug_assert!(is_merged(cut));
    let (mut s, e) = iv;
    // First cut interval that ends after `s`.
    let first = cut.partition_point(|&(_, ce)| ce <= s);
    for &(cs, ce) in &cut[first..] {
        if cs >= e {
            break;
        }
        if cs > s {
            out.push((s, cs));
        }
        s = s.max(ce);
        if s >= e {
            return;
        }
    }
    if s < e {
        out.push((s, e));
    }
}

/// `a` minus `cut` (which must be merged), interval by interval: each
/// interval of `a` yields its uncovered pieces, in `a`'s order.
pub fn subtract(a: &[Interval], cut: &[Interval]) -> Vec<Interval> {
    let mut out = Vec::with_capacity(a.len());
    for &iv in a {
        subtract_into(iv, cut, &mut out);
    }
    out
}

/// `[0, len)` minus `covered` (which must be merged).
pub fn complement(covered: &[Interval], len: u64) -> Vec<Interval> {
    subtract(&[(0, len)], covered)
}

/// `[start, end)` clipped to `[0, len)`; `None` if nothing remains. `start`
/// may be negative.
pub fn clip(start: i128, end: i128, len: u64) -> Option<Interval> {
    let s = start.max(0);
    let e = end.min(i128::from(len));
    (s < e).then(|| {
        // Both are within [0, len] here.
        let to_u64 = |x: i128| u64::try_from(x).unwrap_or(u64::MAX);
        (to_u64(s), to_u64(e))
    })
}

/// True if `v` is sorted, non-empty per interval, and neither overlapping
/// nor touching.
pub fn is_merged(v: &[Interval]) -> bool {
    v.iter().all(|&(s, e)| s < e) && v.windows(2).all(|w| w[0].1 < w[1].0)
}

#[cfg(test)]
#[allow(clippy::cast_possible_truncation)] // small test data
mod tests {
    use super::*;
    use proptest::prelude::*;

    #[test]
    fn merge_joins_overlapping_and_touching() {
        assert_eq!(
            merge([(10, 20), (0, 5), (5, 7), (15, 30), (40, 40), (31, 35)]),
            vec![(0, 7), (10, 30), (31, 35)]
        );
    }

    #[test]
    fn subtract_by_hand() {
        let cut = [(5, 10), (20, 30)];
        assert_eq!(subtract(&[(0, 40)], &cut), vec![(0, 5), (10, 20), (30, 40)]);
        assert_eq!(subtract(&[(6, 9)], &cut), vec![]);
        assert_eq!(subtract(&[(8, 22)], &cut), vec![(10, 20)]);
        assert_eq!(subtract(&[(30, 31), (0, 5)], &cut), vec![(30, 31), (0, 5)]);
        assert_eq!(complement(&cut, 25), vec![(0, 5), (10, 20)]);
        assert_eq!(complement(&[], 3), vec![(0, 3)]);
        assert_eq!(complement(&[], 0), vec![]);
    }

    #[test]
    fn clip_by_hand() {
        assert_eq!(clip(-5, 10, 8), Some((0, 8)));
        assert_eq!(clip(3, 3, 8), None);
        assert_eq!(clip(8, 12, 8), None);
        assert_eq!(clip(-4, 0, 8), None);
    }

    fn intervals() -> impl Strategy<Value = Vec<Interval>> {
        proptest::collection::vec((0u64..100, 0u64..20).prop_map(|(s, l)| (s, s + l)), 0..15)
    }

    fn covered(v: &[Interval]) -> Vec<bool> {
        let mut c = vec![false; 130];
        for &(s, e) in v {
            for x in s..e {
                c[x as usize] = true;
            }
        }
        c
    }

    proptest! {
        #[test]
        fn merge_is_union_and_merged(v in intervals()) {
            let m = merge(v.iter().copied());
            prop_assert!(is_merged(&m));
            prop_assert_eq!(covered(&m), covered(&v));
            prop_assert_eq!(merge(m.iter().copied()), m); // idempotent
        }

        #[test]
        fn subtract_is_set_difference(a in intervals(), b in intervals()) {
            let cut = merge(b.iter().copied());
            let d = subtract(&a, &cut);
            prop_assert!(d.iter().all(|&(s, e)| s < e));
            let (ca, cb, cd) = (covered(&a), covered(&cut), covered(&d));
            for x in 0..130 {
                prop_assert_eq!(cd[x], ca[x] && !cb[x]);
            }
            // Pieces never extend outside their source interval.
            prop_assert!(d.iter().all(|&(s, e)| a.iter().any(|&(as_, ae)| as_ <= s && e <= ae)));
        }
    }
}
