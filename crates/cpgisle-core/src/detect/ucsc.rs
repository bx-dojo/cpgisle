//! `ucsc` detector: running dinucleotide score + maximal scoring segments,
//! then the Gardiner-Garden & Frommer style filters.
//!
//! Method as published in the UCSC `cpgIslandExt` track description: each
//! dinucleotide scores +17 for CG and −1 otherwise, maximally scoring segments
//! are identified, and a segment is kept if GC > 50%, length > 200 bp and
//! obs/exp > 0.6 (Gardiner-Garden & Frommer, J Mol Biol 1987). The text says
//! "GC content of 50% or greater"; we follow the published hg38 tables, which
//! reject every segment with exactly 50% (strict `>`). All
//! ratios are evaluated exactly (no single-precision emulation; ALGORITHMS §1,
//! §7). Maximal
//! segments are found with the linear-time algorithm of Ruzzo & Tompa,
//! ISMB 1999. Spec: `docs/ALGORITHMS.md` §1. Clean-room implementation; no
//! code from UCSC kent was consulted.

use crate::detect::{DetectOutput, Detector, Evaluation, Evaluator, RawIsland, islands_are_valid};
use crate::error::CoreError;
use crate::region::IslandStats;
use crate::seq::ContigView;
use crate::stats::{Composition, ObsExpFormula};

/// How maximal scoring segments are found.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SegmentMode {
    /// All maximal scoring subsequences (Ruzzo & Tompa 1999).
    #[default]
    RuzzoTompa,
    /// Running sum reset at ≤ 0; one segment (start → running-sum maximum) per
    /// positive excursion.
    Reset,
}

/// Parameters of the `ucsc` detector.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UcscParams {
    /// Score of a CpG dinucleotide (> 0).
    pub cg_score: i64,
    /// Score of any other dinucleotide (≤ 0).
    pub non_cg_score: i64,
    /// Segments with total score ≤ this are dropped.
    pub min_score: i64,
    /// Segment procedure.
    pub segment_mode: SegmentMode,
    /// Islands must be strictly longer than this.
    pub min_length: u64,
    /// Islands must have GC fraction strictly greater than this.
    pub min_gc: f64,
    /// Islands must have obs/exp strictly greater than this.
    pub min_obs_exp: f64,
    /// Obs/exp formula used for filtering.
    pub formula: ObsExpFormula,
}

impl Default for UcscParams {
    fn default() -> Self {
        Self {
            cg_score: 17,
            non_cg_score: -1,
            min_score: 0,
            segment_mode: SegmentMode::RuzzoTompa,
            min_length: 200,
            min_gc: 0.5,
            min_obs_exp: 0.6,
            formula: ObsExpFormula::Ggf,
        }
    }
}

/// The `ucsc` detector.
#[derive(Debug, Clone)]
pub struct UcscDetector {
    params: UcscParams,
}

impl UcscDetector {
    /// Create a detector after validating `params`.
    ///
    /// # Errors
    /// If `cg_score <= 0`, `non_cg_score > 0`, `min_gc` is outside `[0, 1]` or
    /// `min_obs_exp` is negative or not a number.
    pub fn new(params: UcscParams) -> Result<Self, CoreError> {
        if params.cg_score <= 0 {
            return Err(CoreError::InvalidParameter(format!(
                "CpG score must be positive, got {}",
                params.cg_score
            )));
        }
        if params.non_cg_score > 0 {
            return Err(CoreError::InvalidParameter(format!(
                "non-CpG score must be zero or negative, got {}",
                params.non_cg_score
            )));
        }
        if !(0.0..=1.0).contains(&params.min_gc) {
            return Err(CoreError::InvalidParameter(format!(
                "minimum GC fraction must be within [0, 1], got {}",
                params.min_gc
            )));
        }
        if params.min_obs_exp.is_nan() || params.min_obs_exp < 0.0 {
            return Err(CoreError::InvalidParameter(format!(
                "minimum obs/exp must be >= 0, got {}",
                params.min_obs_exp
            )));
        }
        Ok(Self { params })
    }

    /// The detector's parameters.
    pub fn params(&self) -> &UcscParams {
        &self.params
    }

    /// Acceptance filter: length > min, GC > min, obs/exp > min.
    pub fn passes(&self, stats: &IslandStats) -> bool {
        let p = &self.params;
        stats.length > p.min_length && stats.gc_fraction > p.min_gc && stats.obs_exp > p.min_obs_exp
    }

    /// Total dinucleotide score of a region: every dinucleotide inside it
    /// scores `cg_score` if it is a CpG, else `non_cg_score`.
    pub fn region_score(&self, k: &Composition) -> i64 {
        let p = &self.params;
        let pairs = i64::try_from(k.length.saturating_sub(1)).unwrap_or(i64::MAX);
        let cpg = i64::try_from(k.cpg).unwrap_or(i64::MAX);
        p.cg_score * cpg + p.non_cg_score * (pairs - cpg)
    }
}

impl Detector for UcscDetector {
    fn name(&self) -> &'static str {
        "ucsc"
    }

    /// Score as in detection; passes the GC / obs/exp / length filters and
    /// the minimum score.
    #[allow(clippy::cast_precision_loss)] // scores are far below 2^52
    fn evaluator<'a>(&'a self, _seq: &'a [u8]) -> Evaluator<'a> {
        Box::new(move |k: &Composition| {
            let score = self.region_score(k);
            let stats = IslandStats::from_composition(k, self.params.formula);
            Evaluation {
                score: Some(score as f64),
                p_value: None,
                passes: score > self.params.min_score && self.passes(&stats),
            }
        })
    }

    #[allow(clippy::cast_precision_loss)] // segment scores are far below 2^52
    fn detect(&self, view: &ContigView) -> Result<DetectOutput, CoreError> {
        let p = &self.params;
        let seq = view.seq;
        let mut islands = Vec::new();
        let mut on_segment = |first: usize, last: usize, score: i64| {
            if score <= p.min_score {
                return;
            }
            // Score position q covers bases q and q+1.
            let (start, end) = (first as u64, last as u64 + 2);
            if end - start <= p.min_length {
                return; // cheap pre-check, identical to the length filter
            }
            let stats = IslandStats::compute(seq, start, end, p.formula);
            if self.passes(&stats) {
                islands.push(RawIsland {
                    start,
                    end,
                    score: Some(score as f64),
                    p_value: None,
                });
            }
        };
        let scores = dinucleotide_scores(seq, p.cg_score, p.non_cg_score);
        match p.segment_mode {
            SegmentMode::RuzzoTompa => maximal_segments(scores, &mut on_segment),
            SegmentMode::Reset => reset_segments(scores, &mut on_segment),
        }
        debug_assert!(islands_are_valid(&islands, seq.len() as u64));
        Ok(DetectOutput {
            islands,
            track: None,
        })
    }
}

/// Score of each dinucleotide position `i ∈ [0, n-1)`: `cg` if a CpG starts
/// at `i`, else `non_cg`. `N` never forms a CpG.
pub fn dinucleotide_scores(seq: &[u8], cg: i64, non_cg: i64) -> impl Iterator<Item = i64> + '_ {
    seq.windows(2)
        .map(move |w| if w == b"CG" { cg } else { non_cg })
}

const NONE: usize = usize::MAX;

/// A candidate segment of the Ruzzo–Tompa list.
struct Candidate {
    first: usize,
    last: usize,
    /// Cumulative score before `first`.
    left: i64,
    /// Cumulative score after `last`.
    right: i64,
    /// Index of the candidate found by this one's leftward search (or NONE).
    /// All candidates strictly between it and this one have `left >= self.left`.
    prev: usize,
}

/// Find all maximal scoring subsequences of `scores` (Ruzzo & Tompa 1999) and
/// call `emit(first, last, score)` for each, in increasing position order
/// (`first..=last` are score indices).
///
/// Linear time: each new positive element searches leftward for the nearest
/// candidate with a smaller left cumulative score, skipping via `prev`
/// pointers, and merges with it while that candidate's right cumulative score
/// is smaller. Memory is bounded by flushing the candidate list whenever the
/// running sum drops to or below the left score of every candidate: no later
/// element can then merge across that point, so the candidates are final.
pub fn maximal_segments<I, F>(scores: I, mut emit: F)
where
    I: IntoIterator<Item = i64>,
    F: FnMut(usize, usize, i64),
{
    let mut list: Vec<Candidate> = Vec::new();
    let mut cum: i64 = 0;
    let mut min_left = i64::MAX;
    for (i, x) in scores.into_iter().enumerate() {
        if x > 0 {
            let mut cand = Candidate {
                first: i,
                last: i,
                left: cum,
                right: cum + x,
                prev: NONE,
            };
            cum += x;
            loop {
                // Rightmost candidate j with left_j < cand.left.
                let mut j = list.len().wrapping_sub(1); // NONE when empty
                while j != NONE && list[j].left >= cand.left {
                    j = list[j].prev;
                }
                if j == NONE || list[j].right >= cand.right {
                    cand.prev = j;
                    break;
                }
                // Extend cand leftward to cover candidates j..end.
                cand.first = list[j].first;
                cand.left = list[j].left;
                list.truncate(j);
            }
            min_left = min_left.min(cand.left);
            list.push(cand);
        } else {
            cum += x;
            if cum <= min_left {
                flush(&mut list, &mut emit);
                min_left = i64::MAX;
            }
        }
    }
    flush(&mut list, &mut emit);
}

fn flush<F: FnMut(usize, usize, i64)>(list: &mut Vec<Candidate>, emit: &mut F) {
    for c in list.drain(..) {
        emit(c.first, c.last, c.right - c.left);
    }
}

/// Reset variant: running sum `r = r + x`, reset to 0 when `r ≤ 0`; each
/// positive excursion emits one segment from its first element to the
/// position of its maximum (first occurrence).
pub fn reset_segments<I, F>(scores: I, mut emit: F)
where
    I: IntoIterator<Item = i64>,
    F: FnMut(usize, usize, i64),
{
    let (mut run, mut best) = (0i64, 0i64);
    let (mut first, mut best_last) = (0usize, 0usize);
    for (i, x) in scores.into_iter().enumerate() {
        if run == 0 && x > 0 {
            first = i;
        }
        run += x;
        if run > best {
            best = run;
            best_last = i;
        }
        if run <= 0 {
            if best > 0 {
                emit(first, best_last, best);
            }
            run = 0;
            best = 0;
        }
    }
    if best > 0 {
        emit(first, best_last, best);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::region::to_usize;
    use proptest::prelude::*;

    fn rt(scores: &[i64]) -> Vec<(usize, usize, i64)> {
        let mut out = Vec::new();
        maximal_segments(scores.iter().copied(), |a, b, s| out.push((a, b, s)));
        out
    }

    /// Reference: the formal definition of maximal scoring subsequences
    /// (Ruzzo & Tompa 1999): I is maximal iff (P1) every proper subsequence
    /// of I scores strictly less than I, and (P2) no proper supersequence of
    /// I satisfies P1. O(n^3).
    fn brute(scores: &[i64]) -> Vec<(usize, usize, i64)> {
        let n = scores.len();
        let mut p1 = Vec::new();
        for a in 0..n {
            for b in a..n {
                let seg = &scores[a..=b];
                let total: i64 = seg.iter().sum();
                if total <= 0 {
                    continue;
                }
                // P1 ⇔ every non-empty proper prefix and suffix sums to > 0.
                let mut ok = true;
                let mut pre = 0;
                for &x in &seg[..seg.len() - 1] {
                    pre += x;
                    ok &= pre > 0;
                }
                let mut suf = 0;
                for &x in seg[1..].iter().rev() {
                    suf += x;
                    ok &= suf > 0;
                }
                if ok {
                    p1.push((a, b, total));
                }
            }
        }
        p1.iter()
            .copied()
            .filter(|&(a, b, _)| {
                !p1.iter()
                    .any(|&(c, d, _)| c <= a && b <= d && (c, d) != (a, b))
            })
            .collect()
    }

    fn detector(min_length: u64) -> UcscDetector {
        UcscDetector::new(UcscParams {
            min_length,
            ..UcscParams::default()
        })
        .unwrap()
    }

    fn detect(d: &UcscDetector, seq: &[u8]) -> Vec<(u64, u64, f64)> {
        d.detect(&ContigView::whole("t", seq))
            .unwrap()
            .islands
            .iter()
            .map(|i| (i.start, i.end, i.score.unwrap()))
            .collect()
    }

    #[test]
    fn scores_per_dinucleotide() {
        let s: Vec<i64> = dinucleotide_scores(b"ACGNCG", 17, -1).collect();
        assert_eq!(s, vec![-1, 17, -1, -1, 17]);
        assert_eq!(dinucleotide_scores(b"C", 17, -1).count(), 0);
    }

    #[test]
    fn rt_hand_computed() {
        assert_eq!(rt(&[]), vec![]);
        assert_eq!(rt(&[-1, -2]), vec![]);
        assert_eq!(rt(&[17]), vec![(0, 0, 17)]);
        // Dip not below the first segment's start → merge.
        assert_eq!(rt(&[17, -1, -1, -1, 17]), vec![(0, 4, 31)]);
        // Ruzzo & Tompa's example: 4, -5, 3, -3, 1, 2, -2, 2, -2, 1, 5
        assert_eq!(
            rt(&[4, -5, 3, -3, 1, 2, -2, 2, -2, 1, 5]),
            vec![(0, 0, 4), (2, 2, 3), (4, 10, 7)]
        );
        // Equal-score neighbours stay separate.
        assert_eq!(rt(&[1, -1, 1]), vec![(0, 0, 1), (2, 2, 1)]);
    }

    #[test]
    fn rt_flush_boundary() {
        // CG, 16 bp gap, CG: the gap sums to exactly −17 → separate segments.
        let mut seq = b"CG".to_vec();
        seq.extend_from_slice(&[b'A'; 16]);
        seq.extend_from_slice(b"CG");
        let mut segs = Vec::new();
        maximal_segments(dinucleotide_scores(&seq, 17, -1), |a, b, s| {
            segs.push((a, b, s));
        });
        assert_eq!(segs, vec![(0, 0, 17), (18, 18, 17)]);
        // 15 bp gap (−16) → one merged segment covering both CpGs.
        let mut seq = b"CG".to_vec();
        seq.extend_from_slice(&[b'A'; 15]);
        seq.extend_from_slice(b"CG");
        let mut segs = Vec::new();
        maximal_segments(dinucleotide_scores(&seq, 17, -1), |a, b, s| {
            segs.push((a, b, s));
        });
        assert_eq!(segs, vec![(0, 17, 18)]);
    }

    #[test]
    fn reset_hand_computed() {
        let mut out = Vec::new();
        reset_segments([4, -5, 3, -3, 1, 2, -2, 2, -2, 1, 5], |a, b, s| {
            out.push((a, b, s));
        });
        assert_eq!(out, vec![(0, 0, 4), (2, 2, 3), (4, 10, 7)]);
        // The tail after the maximum is dropped by the reset variant.
        let mut out = Vec::new();
        reset_segments([5, -3, 1], |a, b, s| out.push((a, b, s)));
        assert_eq!(out, vec![(0, 0, 5)]);
        assert_eq!(rt(&[5, -3, 1]), vec![(0, 0, 5), (2, 2, 1)]);
    }

    #[test]
    fn island_coordinates_start_at_c_end_at_g() {
        let mut seq = b"AAAA".to_vec();
        for _ in 0..150 {
            seq.extend_from_slice(b"CG");
        }
        seq.extend_from_slice(b"TTTT");
        let found = detect(&detector(200), &seq);
        assert_eq!(found, vec![(4, 304, 150.0 * 17.0 - 149.0)]);
    }

    #[test]
    fn length_filter_is_strict() {
        let seq = b"CG".repeat(100); // 200 bp island
        assert_eq!(detect(&detector(200), &seq), []);
        assert_eq!(detect(&detector(199), &seq).len(), 1);
    }

    #[test]
    fn gc_and_obs_exp_are_strict() {
        // CGATATCG: length 8, GC = 0.5 exactly, obs/exp = 2*8/(2*2) = 4 exactly.
        let seq = b"CGATATCG";
        let mk = |min_gc: f64, min_obs_exp: f64| {
            UcscDetector::new(UcscParams {
                min_length: 7,
                min_gc,
                min_obs_exp,
                ..UcscParams::default()
            })
            .unwrap()
        };
        assert_eq!(detect(&mk(0.5, 0.6), seq), []);
        assert_eq!(detect(&mk(0.49, 0.6), seq), vec![(0, 8, 29.0)]);
        assert_eq!(detect(&mk(0.49, 4.0), seq), []);
        assert_eq!(detect(&mk(0.49, 3.99), seq).len(), 1);
    }

    #[test]
    fn min_score_is_exclusive() {
        // CGATCG: one segment of score 17 - 3 + 17 = 31, GC 4/6.
        let mk = |min_score| {
            UcscDetector::new(UcscParams {
                min_length: 5,
                min_score,
                ..UcscParams::default()
            })
            .unwrap()
        };
        assert_eq!(detect(&mk(31), b"CGATCG"), []);
        assert_eq!(detect(&mk(30), b"CGATCG"), vec![(0, 6, 31.0)]);
    }

    #[test]
    fn n_never_scores() {
        assert_eq!(detect(&detector(0), &[b'N'; 500]), []);
    }

    #[test]
    fn invalid_params() {
        let bad = [
            UcscParams {
                cg_score: 0,
                ..UcscParams::default()
            },
            UcscParams {
                non_cg_score: 1,
                ..UcscParams::default()
            },
            UcscParams {
                min_gc: 1.5,
                ..UcscParams::default()
            },
            UcscParams {
                min_obs_exp: f64::NAN,
                ..UcscParams::default()
            },
        ];
        for p in bad {
            assert!(UcscDetector::new(p).is_err());
        }
    }

    fn dna(max_len: usize) -> impl Strategy<Value = Vec<u8>> {
        // CpG-rich alphabet so that segments and islands are frequent.
        proptest::collection::vec(
            prop_oneof![
                3 => Just(b'C'), 3 => Just(b'G'), 1 => Just(b'A'),
                1 => Just(b'T'), 1 => Just(b'N'),
            ],
            0..max_len,
        )
    }

    proptest! {
        #[test]
        fn rt_matches_definition_small_ints(scores in proptest::collection::vec(-6i64..=6, 0..40)) {
            prop_assert_eq!(rt(&scores), brute(&scores));
        }

        #[test]
        fn rt_matches_definition_dna(seq in dna(90), non_cg in -3i64..=0) {
            let scores: Vec<i64> = dinucleotide_scores(&seq, 17, non_cg).collect();
            prop_assert_eq!(rt(&scores), brute(&scores));
        }

        #[test]
        fn detector_output_invariants(seq in dna(600), min_length in 0u64..60) {
            let d = detector(min_length);
            let out = d.detect(&ContigView::whole("t", &seq)).unwrap();
            prop_assert!(islands_are_valid(&out.islands, seq.len() as u64));
            for isl in &out.islands {
                let st = IslandStats::compute(&seq, isl.start, isl.end, ObsExpFormula::Ggf);
                prop_assert!(d.passes(&st));
                prop_assert_eq!(seq[to_usize(isl.start)], b'C');
                prop_assert_eq!(seq[to_usize(isl.end) - 1], b'G');
            }
        }

        #[test]
        fn reset_segments_are_valid(scores in proptest::collection::vec(-6i64..=6, 0..60)) {
            let mut out: Vec<(usize, usize, i64)> = Vec::new();
            reset_segments(scores.iter().copied(), |a, b, s| out.push((a, b, s)));
            for w in out.windows(2) {
                prop_assert!(w[0].1 < w[1].0);
            }
            for &(a, b, s) in &out {
                prop_assert!(s > 0);
                prop_assert_eq!(scores[a..=b].iter().sum::<i64>(), s);
            }
        }
    }
}
