//! Threshold / sliding-window detection: `ggf` and `takai-jones`.
//!
//! Gardiner-Garden & Frommer (J Mol Biol 196:261, 1987) define a CpG island as
//! "a 200-bp stretch of DNA with a C+G content of 50% and an observed
//! CpG/expected CpG in excess of 0.6" (wording as quoted by Takai & Jones,
//! PNAS 99:3740, 2002). `ggf` formalizes this as the union of all passing
//! windows. `takai-jones` follows the stepwise search of Takai & Jones 2002
//! (Fig. 1: slide, jump, step back, trim, join). Spec: `docs/ALGORITHMS.md` §2.
//! Clean-room implementation; no code from EMBOSS, the CpG Island Searcher or
//! other tools was consulted.

use rayon::prelude::*;

use crate::chunk::{map_pieces, pieces};
use crate::detect::{DetectOutput, Detector, Evaluation, Evaluator, RawIsland, islands_are_valid};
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
    #[inline]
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
    /// `counts` already describe the window at `next`.
    first: bool,
}

impl<'a> WindowScan<'a> {
    /// Scan `seq` with windows of `w` bp (no windows if `seq` is shorter).
    ///
    /// # Panics
    /// If `w < 2`.
    pub fn new(seq: &'a [u8], w: usize) -> Self {
        Self::starting_at(seq, w, 0)
    }

    /// Scan the windows starting at `start, start + 1, …`.
    ///
    /// # Panics
    /// If `w < 2`.
    pub fn starting_at(seq: &'a [u8], w: usize, start: usize) -> Self {
        assert!(w >= 2, "window must be at least 2 bp");
        let counts = if start + w <= seq.len() {
            Composition::count(&seq[start..start + w])
        } else {
            Composition::default()
        };
        Self {
            seq,
            w,
            next: start,
            counts,
            first: true,
        }
    }
}

impl Iterator for WindowScan<'_> {
    type Item = (usize, Composition);

    // Always inlined: the counts then stay in registers in the scanning
    // loops (measured: without it `ggf` ran three times slower).
    #[allow(clippy::inline_always)]
    #[inline(always)]
    fn next(&mut self) -> Option<Self::Item> {
        let (seq, w, i) = (self.seq, self.w, self.next);
        if i + w > seq.len() {
            return None;
        }
        if !std::mem::take(&mut self.first) {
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
        self.united_chunked(seq, 0)
    }

    /// [`Self::united_regions`] over pieces of `chunk_size` window starts in
    /// parallel: whether a window passes depends on its own bases only, so
    /// each piece unites its windows and the pieces' regions are united
    /// across the boundaries with the same rule.
    fn united_chunked(&self, seq: &[u8], chunk_size: u64) -> Vec<(u64, u64)> {
        let w = crate::region::to_usize(self.params.window);
        let starts = (seq.len() + 1).saturating_sub(w);
        let per_piece = map_pieces(&pieces(starts, chunk_size), |r| {
            let mut regions: Vec<(u64, u64)> = Vec::new();
            for (i, k) in WindowScan::starting_at(seq, w, r.start).take(r.len()) {
                if self.params.criteria.passes(&k) {
                    unite(&mut regions, (i as u64, (i + w) as u64));
                }
            }
            regions
        });
        let mut regions = Vec::new();
        for r in per_piece.into_iter().flatten() {
            unite(&mut regions, r);
        }
        regions
    }

    fn length_ok(&self, len: u64) -> bool {
        self.params.length_cmp.holds(len, self.params.min_length)
    }
}

/// Append `(s, e)` to sorted `regions`, joining it to the last region if
/// they overlap or touch.
fn unite(regions: &mut Vec<(u64, u64)>, (s, e): (u64, u64)) {
    match regions.last_mut() {
        Some(last) if s <= last.1 => last.1 = last.1.max(e),
        _ => regions.push((s, e)),
    }
}

fn remove_base(k: &mut Composition, b: u8) {
    k.c -= u64::from(b == b'C');
    k.g -= u64::from(b == b'G');
    k.n -= u64::from(b == b'N');
}

fn add_base(k: &mut Composition, b: u8) {
    k.c += u64::from(b == b'C');
    k.g += u64::from(b == b'G');
    k.n += u64::from(b == b'N');
}

/// Shrink `[start, end)` by 1 bp at both ends at once until it passes
/// `criteria`; `None` once `long_enough` rejects its length.
fn trim(
    seq: &[u8],
    criteria: &Criteria,
    start: u64,
    end: u64,
    long_enough: impl Fn(u64) -> bool,
) -> Option<(u64, u64)> {
    use crate::region::to_usize;
    let (mut lo, mut hi) = (to_usize(start), to_usize(end));
    let mut counts = Composition::count(&seq[lo..hi]);
    loop {
        if !long_enough((hi - lo) as u64) {
            return None;
        }
        if criteria.passes(&counts) {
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

impl Detector for GgfDetector {
    fn name(&self) -> &'static str {
        "ggf"
    }

    /// No score; passes if the whole region meets the criteria and length.
    fn evaluator<'a>(&'a self, _seq: &'a [u8]) -> Evaluator<'a> {
        Box::new(move |k: &Composition| Evaluation {
            score: None,
            p_value: None,
            passes: self.length_ok(k.length) && self.params.criteria.passes(k),
        })
    }

    fn detect(&self, view: &ContigView) -> Result<DetectOutput, CoreError> {
        self.detect_chunked(view, 0)
    }

    /// Regions are united across pieces ([`GgfDetector::united_regions`]);
    /// the length filter and re-evaluation judge each region on its own.
    fn detect_chunked(
        &self,
        view: &ContigView,
        chunk_size: u64,
    ) -> Result<DetectOutput, CoreError> {
        let seq = view.seq;
        let regions = self.united_chunked(seq, chunk_size);
        let judge = |&(s, e): &(u64, u64)| {
            if self.params.reevaluate {
                trim(seq, &self.params.criteria, s, e, |l| self.length_ok(l))
            } else {
                self.length_ok(e - s).then_some((s, e))
            }
        };
        let kept: Vec<Option<(u64, u64)>> = if chunk_size == 0 {
            regions.iter().map(judge).collect()
        } else {
            regions.par_iter().map(judge).collect()
        };
        let islands: Vec<RawIsland> = kept
            .into_iter()
            .flatten()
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

/// One pass of the Takai–Jones scan (steps 1–4).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Step {
    /// Scan position the search started from.
    from: usize,
    /// Start of the first passing window at or after `from`.
    start: usize,
    /// Island end before trimming; the scan resumes here.
    end: usize,
    /// The trimmed island (`None` if trimming dropped it).
    island: Option<(u64, u64)>,
}

/// Parameters of `takai-jones`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TakaiJonesParams {
    /// Window length (bp); also the jump length.
    pub window: u64,
    /// Minimum island length (bp), compared with `length_cmp`.
    pub min_length: u64,
    /// Comparison for the length.
    pub length_cmp: Comparison,
    /// Window and island criteria (GC and obs/exp).
    pub criteria: Criteria,
    /// Minimum CpGs in a passing window (windows only, not whole islands).
    pub min_window_cpg: u64,
    /// Islands separated by fewer bp than this are joined if the result passes
    /// (0 = never join).
    pub join_gap: u64,
}

impl Default for TakaiJonesParams {
    /// Takai & Jones 2002: ≥ 500 bp, GC ≥ 55%, obs/exp ≥ 0.65, ≥ 7 CpGs per
    /// 200-bp window, joining gap < 100 bp.
    fn default() -> Self {
        Self {
            window: 200,
            min_length: 500,
            length_cmp: Comparison::AtLeast,
            criteria: Criteria {
                min_gc: 0.55,
                gc_cmp: Comparison::AtLeast,
                min_obs_exp: 0.65,
                obs_exp_cmp: Comparison::AtLeast,
                formula: ObsExpFormula::Ggf,
            },
            min_window_cpg: 7,
            join_gap: 100,
        }
    }
}

/// The `takai-jones` detector (ALGORITHMS §2, procedure `takai-jones`).
#[derive(Debug, Clone)]
pub struct TakaiJonesDetector {
    params: TakaiJonesParams,
}

impl TakaiJonesDetector {
    /// Create a detector after validating `params`.
    ///
    /// # Errors
    /// If the window is shorter than 2 bp or a threshold is out of range.
    pub fn new(params: TakaiJonesParams) -> Result<Self, CoreError> {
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
    pub fn params(&self) -> &TakaiJonesParams {
        &self.params
    }

    fn window_passes(&self, k: &Composition) -> bool {
        k.cpg >= self.params.min_window_cpg && self.params.criteria.passes(k)
    }

    /// Steps 1–5: islands before joining, sorted and non-overlapping.
    pub fn candidates(&self, seq: &[u8]) -> Vec<(u64, u64)> {
        self.steps_chunked(seq, 0)
            .into_iter()
            .filter_map(|st| st.island)
            .collect()
    }

    /// Steps 1–4 from scan position `from`: the first passing window
    /// starting in `[from, limit)` (none → `None`), extended, closed and
    /// trimmed. The scan resumes at the returned step's `end`.
    fn step(&self, seq: &[u8], from: usize, limit: usize) -> Option<Step> {
        let w = crate::region::to_usize(self.params.window);
        let len = seq.len();
        if from + w > len {
            return None;
        }
        // (A) Slide 1 bp at a time until a window passes.
        let (start, _) = WindowScan::starting_at(seq, w, from)
            .take(limit.saturating_sub(from))
            .find(|(_, k)| self.window_passes(k))?;
        // (B–D) Jump by the window length while the next window passes.
        let mut last = start;
        while last + 2 * w <= len
            && self.window_passes(&Composition::count(&seq[last + w..last + 2 * w]))
        {
            last += w;
        }
        // (E) Shift the following window back toward 5' until it passes.
        let end = self.step_back(seq, last, (last + w).min(len - w), w) + w;
        // (G, H) Evaluate the whole island; trim both ends until it passes.
        let island = trim(seq, &self.params.criteria, start as u64, end as u64, |l| {
            l >= w as u64
        });
        Some(Step {
            from,
            start,
            end,
            island,
        })
    }

    /// Every step of the scan (steps 1–5), with the window starts split into
    /// pieces of `chunk_size` scanned in parallel (`0` = one piece).
    ///
    /// Each piece is scanned speculatively from its first position, taking
    /// only islands whose first window starts inside the piece. A step is
    /// determined by its start alone, and its start is the first passing
    /// window at or after the scan position. So when the true scan position
    /// `r` lies in a speculative step's search range `[from, start]`, that
    /// step and all later ones of the piece are the true ones; when `r` is
    /// at or before the piece start, no window passes between `r` and the
    /// piece (the previous piece searched there). Only where `r` falls inside
    /// a speculative island is the scan redone from `r`, until it meets a
    /// search range again.
    fn steps_chunked(&self, seq: &[u8], chunk_size: u64) -> Vec<Step> {
        let w = crate::region::to_usize(self.params.window);
        let starts = (seq.len() + 1).saturating_sub(w);
        let parts = pieces(starts, chunk_size);
        let speculative = map_pieces(&parts, |r| {
            let mut steps = Vec::new();
            let mut from = r.start;
            while let Some(st) = self.step(seq, from, r.end) {
                from = st.end;
                steps.push(st);
            }
            (steps, from)
        });
        let mut out = Vec::new();
        // True scan position; invariant when moving to piece k with
        // `r < parts[k].start`: no window starting in `[r, parts[k].start)`
        // passes.
        let mut r = 0;
        let mut k = 0;
        while k < parts.len() {
            let (piece, (steps, last_from)) = (&parts[k], &speculative[k]);
            if r >= piece.end {
                k += 1;
                continue;
            }
            let sync = if r <= piece.start {
                Some(0)
            } else {
                steps.iter().position(|st| st.from <= r && r <= st.start)
            };
            if let Some(j) = sync {
                out.extend_from_slice(&steps[j..]);
                r = r.max(*last_from);
                k += 1;
            } else if r >= *last_from {
                k += 1; // no window passes in [r, piece.end)
            } else if let Some(st) = self.step(seq, r, piece.end) {
                r = st.end; // r was inside a speculative island
                out.push(st);
            } else {
                k += 1;
            }
        }
        out
    }

    /// Largest window start in `[lowest, from]` that passes, scanning down
    /// from `from`; the window at `lowest` passes.
    fn step_back(&self, seq: &[u8], lowest: usize, from: usize, w: usize) -> usize {
        let mut i = from;
        let mut k = Composition::count(&seq[i..i + w]);
        while i > lowest && !self.window_passes(&k) {
            // Slide [i, i+w) → [i-1, i-1+w).
            let (out, inn) = (seq[i + w - 1], seq[i - 1]);
            remove_base(&mut k, out);
            k.cpg -= u64::from(seq[i + w - 2] == b'C' && out == b'G');
            add_base(&mut k, inn);
            k.cpg += u64::from(inn == b'C' && seq[i] == b'G');
            i -= 1;
        }
        i
    }

    /// Step 6: join islands separated by `< join_gap` bp when the joined
    /// region passes the criteria.
    fn join(&self, seq: &[u8], islands: Vec<(u64, u64)>) -> Vec<(u64, u64)> {
        use crate::region::to_usize;
        let mut out: Vec<((u64, u64), Composition)> = Vec::with_capacity(islands.len());
        for (s, e) in islands {
            let own = Composition::count(&seq[to_usize(s)..to_usize(e)]);
            // (let-chains need Rust 1.88; MSRV is 1.85)
            let close = out
                .last_mut()
                .filter(|((_, last_end), _)| s - *last_end < self.params.join_gap);
            if let Some(((_, last_end), last)) = close {
                let joined = Composition::join(last, &own, seq, to_usize(*last_end), to_usize(s));
                if self.params.criteria.passes(&joined) {
                    *last_end = e;
                    *last = joined;
                    continue;
                }
            }
            out.push(((s, e), own));
        }
        out.into_iter().map(|(r, _)| r).collect()
    }
}

impl Detector for TakaiJonesDetector {
    fn name(&self) -> &'static str {
        "takai-jones"
    }

    /// No score; passes if the whole region meets the GC / obs/exp criteria
    /// and the length (the per-window CpG minimum applies to windows only).
    fn evaluator<'a>(&'a self, _seq: &'a [u8]) -> Evaluator<'a> {
        let p = &self.params;
        Box::new(move |k: &Composition| Evaluation {
            score: None,
            p_value: None,
            passes: p.length_cmp.holds(k.length, p.min_length) && p.criteria.passes(k),
        })
    }

    fn detect(&self, view: &ContigView) -> Result<DetectOutput, CoreError> {
        self.detect_chunked(view, 0)
    }

    /// Steps 1–5 are scanned in parallel pieces and reconciled exactly
    /// ([`TakaiJonesDetector::steps_chunked`]); joining (step 6) runs over
    /// the reconciled islands.
    fn detect_chunked(
        &self,
        view: &ContigView,
        chunk_size: u64,
    ) -> Result<DetectOutput, CoreError> {
        let seq = view.seq;
        let p = &self.params;
        let candidates = self
            .steps_chunked(seq, chunk_size)
            .into_iter()
            .filter_map(|st| st.island)
            .collect();
        let islands: Vec<RawIsland> = self
            .join(seq, candidates)
            .into_iter()
            .filter(|&(s, e)| p.length_cmp.holds(e - s, p.min_length))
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
    use crate::chunk::mosaic;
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

    fn tj(window: u64, min_window_cpg: u64, join_gap: u64, min_length: u64) -> TakaiJonesDetector {
        TakaiJonesDetector::new(TakaiJonesParams {
            window,
            min_length,
            min_window_cpg,
            join_gap,
            ..TakaiJonesParams::default()
        })
        .unwrap()
    }

    fn detect_tj(d: &TakaiJonesDetector, seq: &[u8]) -> Vec<(u64, u64)> {
        d.detect(&ContigView::whole("t", seq))
            .unwrap()
            .islands
            .iter()
            .map(|i| (i.start, i.end))
            .collect()
    }

    #[test]
    fn takai_jones_steps_by_hand() {
        // 10 A, CCCCCCCCCG, 10 A; window 10, GC >= 0.55, O/E >= 0.65.
        let seq = b"AAAAAAAAAACCCCCCCCCGAAAAAAAAAA";
        // (A) First passing window: [10, 20) (C=9, G=1, CpG=1, O/E 1.11).
        // (B–D) [20, 30) is all A → no jump.
        // (E) Step back from 20: [14, 24) = CCCCCG + 4 A has GC 0.6 and passes;
        //     [15, 25) has GC 0.5 → island [10, 24).
        // (G) Whole island: GC 10/14, O/E 14/9 → passes, no trim.
        assert_eq!(tj(10, 1, 0, 10).candidates(seq), vec![(10, 24)]);
        assert_eq!(detect_tj(&tj(10, 1, 0, 10), seq), vec![(10, 24)]);
        // Length filter is >= by default.
        assert_eq!(detect_tj(&tj(10, 1, 0, 14), seq), vec![(10, 24)]);
        assert_eq!(detect_tj(&tj(10, 1, 0, 15), seq), vec![]);
        // One CpG is a "mathematical CpG island": rejected with 2 required.
        assert_eq!(detect_tj(&tj(10, 2, 0, 10), seq), vec![]);
    }

    #[test]
    fn takai_jones_joins_close_islands_that_still_pass() {
        let block = b"CG".repeat(10);
        let join = |gap: &[u8], join_gap: u64| {
            let seq = [&block[..], gap, &block[..]].concat();
            let second = (20 + gap.len()) as u64;
            tj(10, 1, join_gap, 1).join(&seq, vec![(0, 20), (second, second + 20)])
        };
        // Gap of 3 bp: joined only if 3 < join_gap.
        assert_eq!(join(b"AAA", 3), vec![(0, 20), (23, 43)]);
        assert_eq!(join(b"AAA", 4), vec![(0, 43)]);
        // Gap of 50 A: the joined region has GC 40/90 < 0.55 → kept apart.
        assert_eq!(join(&[b'A'; 50], 100), vec![(0, 20), (70, 90)]);
    }

    #[test]
    fn takai_jones_defaults_find_a_planted_island() {
        let mut seq = b"AT".repeat(500);
        seq.extend(b"CGCA".repeat(200));
        seq.extend(b"AT".repeat(500));
        let d = TakaiJonesDetector::new(TakaiJonesParams::default()).unwrap();
        let got = detect_tj(&d, &seq);
        assert_eq!(got.len(), 1, "{got:?}");
        let (s, e) = got[0];
        assert!(s <= 1000 && e >= 1800 && e - s <= 1000, "{s}-{e}");
    }

    /// ALGORITHMS §2 procedure `takai-jones`, recounting every window.
    #[allow(clippy::many_single_char_names)] // mirrors the spec's notation
    fn brute_tj(seq: &[u8], p: &TakaiJonesParams) -> Vec<(u64, u64)> {
        let w = p.window as usize;
        let n = seq.len();
        let count = |a: usize, b: usize| Composition::count(&seq[a..b]);
        let win = |i: usize| {
            let k = count(i, i + w);
            k.cpg >= p.min_window_cpg && p.criteria.passes(&k)
        };
        let mut cands = Vec::new();
        let mut from = 0;
        while from + w <= n {
            let Some(s) = (from..=n - w).find(|&i| win(i)) else {
                break;
            };
            let mut e = s;
            while e + 2 * w <= n && win(e + w) {
                e += w;
            }
            let j = (e..=(e + w).min(n - w)).rev().find(|&j| win(j)).unwrap();
            let (mut lo, mut hi) = (s, j + w);
            while hi - lo >= w {
                if p.criteria.passes(&count(lo, hi)) {
                    cands.push((lo, hi));
                    break;
                }
                lo += 1;
                hi -= 1;
            }
            from = j + w;
        }
        let mut joined: Vec<(usize, usize)> = Vec::new();
        for (s, e) in cands {
            match joined.last_mut() {
                Some(last)
                    if ((s - last.1) as u64) < p.join_gap
                        && p.criteria.passes(&count(last.0, e)) =>
                {
                    last.1 = e;
                }
                _ => joined.push((s, e)),
            }
        }
        joined
            .into_iter()
            .map(|(s, e)| (s as u64, e as u64))
            .filter(|&(s, e)| p.length_cmp.holds(e - s, p.min_length))
            .collect()
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(512))]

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
        #[test]
        fn takai_jones_matches_brute_force(
            seq in proptest::collection::vec(prop_oneof![
                3 => Just(b'A'), 3 => Just(b'T'), 4 => Just(b'C'), 4 => Just(b'G'), 1 => Just(b'N')
            ], 0..400),
            w in 2u64..40,
            min_gc in 0.3f64..0.7,
            min_oe in 0.0f64..1.2,
            min_cpg in 0u64..5,
            join_gap in 0u64..40,
            min_length in 0u64..120,
        ) {
            let mut d = tj(w, min_cpg, join_gap, min_length);
            d.params.criteria.min_gc = min_gc;
            d.params.criteria.min_obs_exp = min_oe;
            let got = detect_tj(&d, &seq);
            prop_assert_eq!(&got, &brute_tj(&seq, &d.params));
            for &(s, e) in &got {
                let k = Composition::count(&seq[s as usize..e as usize]);
                prop_assert!(d.params.criteria.passes(&k));
                prop_assert!(e - s >= min_length.max(w));
            }
        }

        /// Chunked `ggf` equals whole-contig `ggf` for any chunk size,
        /// with and without re-evaluation.
        #[test]
        fn ggf_chunked_equals_whole(
            seq in mosaic(),
            w in 2u64..30,
            min_gc in 0.3f64..0.8,
            min_oe in 0.0f64..1.5,
            reevaluate in any::<bool>(),
            chunk in 1u64..50,
        ) {
            let mut d = small(w, min_gc, min_oe);
            d.params.reevaluate = reevaluate;
            let view = ContigView::whole("t", &seq);
            prop_assert_eq!(d.detect_chunked(&view, chunk).unwrap(), d.detect(&view).unwrap());
        }

        /// Chunked `takai-jones` equals the whole-contig scan for any chunk
        /// size: islands cross piece boundaries, span several pieces, and
        /// trimming or the 5' step-back makes speculative scans disagree.
        #[test]
        fn takai_jones_chunked_equals_whole(
            seq in mosaic(),
            w in 2u64..30,
            min_gc in 0.3f64..0.7,
            min_oe in 0.0f64..1.2,
            min_cpg in 0u64..4,
            join_gap in 0u64..30,
            chunk in 1u64..50,
        ) {
            let mut d = tj(w, min_cpg, join_gap, 0);
            d.params.criteria.min_gc = min_gc;
            d.params.criteria.min_obs_exp = min_oe;
            let view = ContigView::whole("t", &seq);
            let found = |c| -> Vec<_> {
                d.steps_chunked(&seq, c).iter().map(|st| (st.start, st.end, st.island)).collect()
            };
            prop_assert_eq!(found(chunk), found(0));
            prop_assert_eq!(d.detect_chunked(&view, chunk).unwrap(), d.detect(&view).unwrap());
        }
    }
}
