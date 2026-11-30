//! Threshold / sliding-window detection (`ggf`; `takai-jones` follows).
//!
//! Gardiner-Garden & Frommer (J Mol Biol 196:261, 1987) define a CpG island as
//! "a 200-bp stretch of DNA with a C+G content of 50% and an observed
//! CpG/expected CpG in excess of 0.6" (wording as quoted by Takai & Jones,
//! PNAS 99:3740, 2002). `ggf` formalizes this as the union of all passing
//! windows. Spec: `docs/ALGORITHMS.md` §2. Clean-room implementation; no code
//! from EMBOSS or other tools was consulted.

use crate::detect::{DetectOutput, Detector, RawIsland, islands_are_valid};
use crate::error::CoreError;
use crate::seq::ContigView;
use crate::stats::{Composition, ObsExpFormula};

/// How a value is compared with its threshold.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Comparison {
    /// `value > threshold`.
    Greater,
    /// `value >= threshold`.
    AtLeast,
}

impl Comparison {
    /// Whether `value` passes `threshold`.
    #[inline]
    pub fn holds<T: PartialOrd + Copy>(self, value: T, threshold: T) -> bool {
        match self {
            Self::Greater => value > threshold,
            Self::AtLeast => value >= threshold,
        }
    }
}

/// Composition criteria of a window or region.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Criteria {
    /// Minimum GC fraction.
    pub min_gc: f64,
    /// Comparison for the GC fraction.
    pub gc_cmp: Comparison,
    /// Minimum observed/expected CpG ratio.
    pub min_obs_exp: f64,
    /// Comparison for obs/exp.
    pub obs_exp_cmp: Comparison,
    /// Obs/exp formula.
    pub formula: ObsExpFormula,
}

impl Criteria {
    /// Whether a region with these counts passes. GC fraction is
    /// `(C + G) / length` (N included in the length), as in
    /// [`crate::region::IslandStats`].
    #[allow(clippy::cast_precision_loss)] // counts are far below 2^52
    pub fn passes(&self, k: &Composition) -> bool {
        if k.length == 0 {
            return false;
        }
        let gc = (k.c + k.g) as f64 / k.length as f64;
        self.gc_cmp.holds(gc, self.min_gc)
            && self.obs_exp_cmp.holds(
                self.formula.compute(k.length, k.c, k.g, k.cpg),
                self.min_obs_exp,
            )
    }

    fn validate(&self) -> Result<(), CoreError> {
        if !(0.0..=1.0).contains(&self.min_gc) {
            return Err(CoreError::InvalidParameter(format!(
                "minimum GC fraction must be within [0, 1], got {}",
                self.min_gc
            )));
        }
        if self.min_obs_exp.is_nan() || self.min_obs_exp < 0.0 {
            return Err(CoreError::InvalidParameter(format!(
                "minimum obs/exp must be >= 0, got {}",
                self.min_obs_exp
            )));
        }
        Ok(())
    }
}

/// Counts of every window `[i, i + w)`, `i = 0, 1, …, len − w`, updated in O(1)
/// per step. A CpG belongs to a window when both its bases are inside.
#[derive(Debug, Clone)]
pub struct WindowScan<'a> {
    seq: &'a [u8],
    w: usize,
    /// Start of the next window to yield.
    next: usize,
    counts: Composition,
}

impl<'a> WindowScan<'a> {
    /// Scan `seq` with windows of `w` bp (no windows if `seq` is shorter).
    ///
    /// # Panics
    /// If `w < 2`.
    pub fn new(seq: &'a [u8], w: usize) -> Self {
        assert!(w >= 2, "window must be at least 2 bp");
        let counts = if seq.len() >= w {
            Composition::count(&seq[..w])
        } else {
            Composition::default()
        };
        Self {
            seq,
            w,
            next: 0,
            counts,
        }
    }
}

impl Iterator for WindowScan<'_> {
    type Item = (usize, Composition);

    fn next(&mut self) -> Option<Self::Item> {
        let (seq, w, i) = (self.seq, self.w, self.next);
        if i + w > seq.len() {
            return None;
        }
        if i > 0 {
            // Slide [i-1, i-1+w) → [i, i+w).
            let k = &mut self.counts;
            let (out, inn) = (seq[i - 1], seq[i + w - 1]);
            k.c -= u64::from(out == b'C');
            k.g -= u64::from(out == b'G');
            k.n -= u64::from(out == b'N');
            k.cpg -= u64::from(out == b'C' && seq[i] == b'G');
            k.c += u64::from(inn == b'C');
            k.g += u64::from(inn == b'G');
            k.n += u64::from(inn == b'N');
            k.cpg += u64::from(seq[i + w - 2] == b'C' && inn == b'G');
        }
        self.next += 1;
        Some((i, self.counts))
    }
}

/// Parameters of `ggf`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GgfParams {
    /// Window length (bp).
    pub window: u64,
    /// Minimum island length (bp), compared with `length_cmp`.
    pub min_length: u64,
    /// Comparison for the length.
    pub length_cmp: Comparison,
    /// Window (and, with `reevaluate`, region) criteria.
    pub criteria: Criteria,
    /// Trim united regions until the whole region passes `criteria`.
    pub reevaluate: bool,
}

impl Default for GgfParams {
    /// Gardiner-Garden & Frommer: ≥ 200 bp, GC ≥ 50%, obs/exp > 0.6.
    fn default() -> Self {
        Self {
            window: 200,
            min_length: 200,
            length_cmp: Comparison::AtLeast,
            criteria: Criteria {
                min_gc: 0.5,
                gc_cmp: Comparison::AtLeast,
                min_obs_exp: 0.6,
                obs_exp_cmp: Comparison::Greater,
                formula: ObsExpFormula::Ggf,
            },
            reevaluate: false,
        }
    }
}

/// The `ggf` detector: union of all passing windows.
#[derive(Debug, Clone)]
pub struct GgfDetector {
    params: GgfParams,
}

impl GgfDetector {
    /// Create a detector after validating `params`.
    ///
    /// # Errors
    /// If the window is shorter than 2 bp or a threshold is out of range.
    pub fn new(params: GgfParams) -> Result<Self, CoreError> {
        if params.window < 2 {
            return Err(CoreError::InvalidParameter(format!(
                "window must be at least 2 bp, got {}",
                params.window
            )));
        }
        params.criteria.validate()?;
        Ok(Self { params })
    }

    /// The detector's parameters.
    pub fn params(&self) -> &GgfParams {
        &self.params
    }

    /// Passing windows united into regions (overlapping or adjacent windows
    /// join), before the length filter.
    pub fn united_regions(&self, seq: &[u8]) -> Vec<(u64, u64)> {
        let w = crate::region::to_usize(self.params.window);
        let mut regions: Vec<(u64, u64)> = Vec::new();
        for (i, k) in WindowScan::new(seq, w) {
            if !self.params.criteria.passes(&k) {
                continue;
            }
            let (s, e) = (i as u64, (i + w) as u64);
            match regions.last_mut() {
                Some(last) if s <= last.1 => last.1 = e,
                _ => regions.push((s, e)),
            }
        }
        regions
    }

    /// Shrink `[start, end)` by 1 bp at both ends until it passes the
    /// criteria; `None` if it becomes too short.
    fn trim(&self, seq: &[u8], start: u64, end: u64) -> Option<(u64, u64)> {
        use crate::region::to_usize;
        let (mut lo, mut hi) = (to_usize(start), to_usize(end));
        let mut counts = Composition::count(&seq[lo..hi]);
        loop {
            if !self.length_ok((hi - lo) as u64) {
                return None;
            }
            if self.params.criteria.passes(&counts) {
                return Some((lo as u64, hi as u64));
            }
            if hi - lo < 3 {
                return None;
            }
            // Remove the first and last base (and the CpGs they belong to).
            remove_base(&mut counts, seq[lo]);
            counts.cpg -= u64::from(seq[lo] == b'C' && seq[lo + 1] == b'G');
            remove_base(&mut counts, seq[hi - 1]);
            counts.cpg -= u64::from(seq[hi - 2] == b'C' && seq[hi - 1] == b'G');
            counts.length -= 2;
            lo += 1;
            hi -= 1;
        }
    }

    fn length_ok(&self, len: u64) -> bool {
        self.params.length_cmp.holds(len, self.params.min_length)
    }
}

fn remove_base(k: &mut Composition, b: u8) {
    k.c -= u64::from(b == b'C');
    k.g -= u64::from(b == b'G');
    k.n -= u64::from(b == b'N');
}

impl Detector for GgfDetector {
    fn name(&self) -> &'static str {
        "ggf"
    }

    fn detect(&self, view: &ContigView) -> Result<DetectOutput, CoreError> {
        let seq = view.seq;
        let islands: Vec<RawIsland> = self
            .united_regions(seq)
            .into_iter()
            .filter_map(|(s, e)| {
                if self.params.reevaluate {
                    self.trim(seq, s, e)
                } else {
                    self.length_ok(e - s).then_some((s, e))
                }
            })
            .map(|(start, end)| RawIsland {
                start,
                end,
                score: None,
                p_value: None,
            })
            .collect();
        debug_assert!(islands_are_valid(&islands, seq.len() as u64));
        Ok(DetectOutput {
            islands,
            track: None,
        })
    }
}

#[cfg(test)]
#[allow(clippy::cast_possible_truncation)] // test sequences are short
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn detect(d: &GgfDetector, seq: &[u8]) -> Vec<(u64, u64)> {
        d.detect(&ContigView::whole("t", seq))
            .unwrap()
            .islands
            .iter()
            .map(|i| (i.start, i.end))
            .collect()
    }

    fn small(window: u64, min_gc: f64, min_oe: f64) -> GgfDetector {
        GgfDetector::new(GgfParams {
            window,
            min_length: window,
            criteria: Criteria {
                min_gc,
                min_obs_exp: min_oe,
                ..GgfParams::default().criteria
            },
            ..GgfParams::default()
        })
        .unwrap()
    }

    #[test]
    fn window_scan_matches_recount() {
        let seq = b"ACGCGTTCGNNCGCGATCGGGCCGTA";
        for w in 2..=seq.len() {
            for (i, k) in WindowScan::new(seq, w) {
                assert_eq!(k, Composition::count(&seq[i..i + w]), "w={w} i={i}");
            }
            assert_eq!(WindowScan::new(seq, w).count(), seq.len() - w + 1);
        }
        assert_eq!(WindowScan::new(b"ACG", 4).count(), 0);
    }

    #[test]
    fn union_of_passing_windows() {
        // AT-rich flank, CG-rich core, AT-rich flank; window 4.
        let seq = b"ATATATCGCGCGATATAT";
        // Windows passing GC >= 0.5 and O/E > 0.6 with w = 4 cover [4, 14).
        let d = small(4, 0.5, 0.6);
        let got = detect(&d, seq);
        let brute = brute_union(seq, &d);
        assert_eq!(got, brute);
        assert_eq!(got, vec![(4, 14)]);
    }

    #[test]
    fn comparisons_follow_parameters() {
        // GCAT: GC = 0.5 exactly, no CpG → O/E = 0.
        let at_least = small(4, 0.5, 0.0);
        let mut strict = at_least.clone();
        strict.params.criteria.gc_cmp = Comparison::Greater;
        // obs/exp must be >= 0 here, use AtLeast so a CpG-free window can pass.
        let mut d = at_least;
        d.params.criteria.obs_exp_cmp = Comparison::AtLeast;
        strict.params.criteria.obs_exp_cmp = Comparison::AtLeast;
        assert_eq!(detect(&d, b"GCAT"), vec![(0, 4)]);
        assert_eq!(detect(&strict, b"GCAT"), vec![]);
    }

    #[test]
    fn reevaluate_trims_to_a_passing_region() {
        let seq = b"ATATATCGCGCGATATAT";
        let mut d = small(4, 0.5, 0.6);
        d.params.reevaluate = true;
        d.params.min_length = 4;
        for (s, e) in detect(&d, seq) {
            let k = Composition::count(&seq[s as usize..e as usize]);
            assert!(d.params.criteria.passes(&k));
        }
    }

    #[test]
    fn defaults_find_a_planted_island() {
        let mut seq = b"AT".repeat(500);
        seq.extend(b"CGCA".repeat(100));
        seq.extend(b"AT".repeat(500));
        let d = GgfDetector::new(GgfParams::default()).unwrap();
        let got = detect(&d, &seq);
        assert_eq!(got.len(), 1);
        let (s, e) = got[0];
        assert!(s <= 1000 && e >= 1400, "{s}-{e}");
    }

    fn brute_union(seq: &[u8], d: &GgfDetector) -> Vec<(u64, u64)> {
        let w = d.params.window as usize;
        let mut covered = vec![false; seq.len()];
        if seq.len() >= w {
            for i in 0..=seq.len() - w {
                if d.params
                    .criteria
                    .passes(&Composition::count(&seq[i..i + w]))
                {
                    covered[i..i + w].iter_mut().for_each(|c| *c = true);
                }
            }
        }
        let mut out = Vec::new();
        let mut i = 0;
        while i < seq.len() {
            if covered[i] {
                let s = i;
                while i < seq.len() && covered[i] {
                    i += 1;
                }
                if d.length_ok((i - s) as u64) {
                    out.push((s as u64, i as u64));
                }
            } else {
                i += 1;
            }
        }
        out
    }

    proptest! {
        #[test]
        fn union_matches_brute_force(
            seq in proptest::collection::vec(prop_oneof![
                3 => Just(b'A'), 3 => Just(b'T'), 4 => Just(b'C'), 4 => Just(b'G'), 1 => Just(b'N')
            ], 0..300),
            w in 2u64..40,
            min_gc in 0.3f64..0.8,
            min_oe in 0.0f64..1.5,
            min_len_extra in 0u64..30,
        ) {
            let mut d = small(w, min_gc, min_oe);
            d.params.min_length = w + min_len_extra;
            prop_assert_eq!(detect(&d, &seq), brute_union(&seq, &d));
        }

        #[test]
        fn reevaluated_islands_pass(
            seq in proptest::collection::vec(prop_oneof![
                3 => Just(b'A'), 3 => Just(b'T'), 4 => Just(b'C'), 4 => Just(b'G')
            ], 0..300),
            w in 4u64..40,
        ) {
            let mut d = small(w, 0.5, 0.6);
            d.params.reevaluate = true;
            let islands = detect(&d, &seq);
            let unions = d.united_regions(&seq);
            for &(s, e) in &islands {
                let k = Composition::count(&seq[s as usize..e as usize]);
                prop_assert!(d.params.criteria.passes(&k));
                prop_assert!(d.length_ok(e - s));
                prop_assert!(unions.iter().any(|&(us, ue)| us <= s && e <= ue));
            }
        }
    }
}
