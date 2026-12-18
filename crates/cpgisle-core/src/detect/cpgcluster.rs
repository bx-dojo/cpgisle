//! `cpgcluster`: distance-based CpG clustering with a negative-binomial
//! p-value.
//!
//! Hackenberg et al., "CpGcluster: a distance-based algorithm for CpG-island
//! detection", BMC Bioinformatics 7:446 (2006). Neighbouring CpGs no farther
//! apart than the median CpG distance (`d_i ≤ d_t`) form clusters (distances
//! across an `N` are left out of the median); a cluster with `N`
//! CpGs over `L` bp is kept if the probability of `N − 1` further CpGs among
//! `L − 2N` independent non-CpG dinucleotides (lower tail of the negative
//! binomial) is below the cut-off. Spec and verification: `docs/ALGORITHMS.md`
//! §3, §7. Clean-room implementation; the CpGcluster Perl code was not
//! consulted.

use std::ops::Range;

use rayon::prelude::*;
use statrs::function::gamma::ln_gamma;

use crate::chunk::{map_pieces, pieces};
use crate::detect::{DetectOutput, Detector, Evaluation, Evaluator, RawIsland, islands_are_valid};
use crate::error::CoreError;
use crate::seq::ContigView;
use crate::stats::{Composition, CpgBackground, GenomeStats};

/// Where the distance threshold and CpG probability come from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StatsScope {
    /// Each contig on its own (as in the paper).
    #[default]
    Contig,
    /// All input contigs together (needs a pre-pass).
    Genome,
}

/// Parameters of `cpgcluster`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CpgclusterParams {
    /// Percentile of the CpG distance distribution used as `d_t` (0–100).
    pub distance_percentile: f64,
    /// Keep clusters with a p-value below this.
    pub max_p_value: f64,
    /// Scope of the statistics.
    pub scope: StatsScope,
}

impl Default for CpgclusterParams {
    /// The paper's settings: median distance, p < 1e-5, per chromosome.
    fn default() -> Self {
        Self {
            distance_percentile: 50.0,
            max_p_value: 1e-5,
            scope: StatsScope::Contig,
        }
    }
}

/// Distance threshold and CpG probability of a scope.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Background {
    /// Distance threshold `d_t`.
    pub threshold: f64,
    /// CpG probability `p`.
    pub cpg_probability: f64,
}

/// The `cpgcluster` detector.
#[derive(Debug, Clone)]
pub struct CpgclusterDetector {
    params: CpgclusterParams,
    /// Genome-scope background (`None`: too few CpGs), set by
    /// [`Detector::prepare`].
    genome: Option<Background>,
    /// Whether [`Detector::prepare`] was called.
    prepared: bool,
}

impl CpgclusterDetector {
    /// Create a detector after validating `params`.
    ///
    /// # Errors
    /// If the percentile is outside `[0, 100]` or the p-value cut-off outside
    /// `(0, 1]`.
    pub fn new(params: CpgclusterParams) -> Result<Self, CoreError> {
        if !(0.0..=100.0).contains(&params.distance_percentile) {
            return Err(CoreError::InvalidParameter(format!(
                "distance percentile must be within [0, 100], got {}",
                params.distance_percentile
            )));
        }
        if !(params.max_p_value > 0.0 && params.max_p_value <= 1.0) {
            return Err(CoreError::InvalidParameter(format!(
                "maximum p-value must be within (0, 1], got {}",
                params.max_p_value
            )));
        }
        Ok(Self {
            params,
            genome: None,
            prepared: false,
        })
    }

    /// The detector's parameters.
    pub fn params(&self) -> &CpgclusterParams {
        &self.params
    }

    /// Threshold and probability from background counts; `None` if there
    /// are too few CpGs to define them.
    pub fn background(&self, bg: &CpgBackground) -> Option<Background> {
        Some(Background {
            threshold: bg.distances.percentile(self.params.distance_percentile)?,
            cpg_probability: bg.cpg_probability()?,
        })
    }

    /// All clusters of `seq` (before the p-value filter) with their p-values,
    /// for a given background.
    pub fn clusters(&self, seq: &[u8], bg: Background) -> Vec<RawIsland> {
        self.clusters_chunked(seq, bg, 0)
    }

    /// [`Self::clusters`] over pieces of `chunk_size` positions in parallel
    /// (`0` = one piece). Each piece groups its CpGs into runs and keeps its
    /// first and last run even when they hold a single CpG; a piece's first
    /// run joins the last run so far when the distance between them is
    /// within the threshold. The threshold is fixed beforehand, so this is
    /// exactly the sequential grouping.
    pub fn clusters_chunked(&self, seq: &[u8], bg: Background, chunk_size: u64) -> Vec<RawIsland> {
        let positions = seq.len().saturating_sub(1);
        let parts = map_pieces(&pieces(positions, chunk_size), |r| {
            runs(seq, r, bg.threshold)
        });
        let mut all: Vec<Run> = Vec::new();
        for part in parts {
            let mut part = part.into_iter();
            if let Some(first) = part.next() {
                match all.last_mut() {
                    Some(prev) if within(first.first - prev.last - 1, bg.threshold) => {
                        prev.last = first.last;
                        prev.n += first.n;
                    }
                    _ => all.push(first),
                }
            }
            all.extend(part);
        }
        let island = |r: &Run| cluster_island(r.first, r.last, r.n, bg.cpg_probability);
        let kept = all.into_iter().filter(|r| r.n >= 2);
        if chunk_size == 0 {
            kept.map(|r| island(&r)).collect()
        } else {
            kept.collect::<Vec<_>>().par_iter().map(island).collect()
        }
    }
}

/// Consecutive CpGs (positions of their C's) with every distance within the
/// threshold.
#[derive(Debug, Clone, Copy)]
struct Run {
    first: usize,
    last: usize,
    n: u64,
}

/// Whether a distance between neighbouring CpGs joins them (inclusive).
/// An `N` between them does not prevent it (ALGORITHMS §7): whatever the
/// unknown bases are, the true distances there are no longer.
#[allow(clippy::cast_precision_loss)] // distances are far below 2^52
fn within(d: usize, threshold: f64) -> bool {
    d as f64 <= threshold
}

/// Runs of the CpGs starting at `positions`: every run of two or more, plus
/// the first and last run even if they hold one CpG (they may continue into
/// the neighbouring pieces).
fn runs(seq: &[u8], positions: Range<usize>, threshold: f64) -> Vec<Run> {
    let mut out = Vec::new();
    let mut open: Option<Run> = None;
    if positions.is_empty() {
        return out;
    }
    let base = positions.start;
    for (j, w) in seq[base..=positions.end].windows(2).enumerate() {
        if w != b"CG" {
            continue;
        }
        let i = base + j;
        match &mut open {
            Some(r) if within(i - r.last - 1, threshold) => {
                r.last = i;
                r.n += 1;
            }
            _ => {
                let closed = open.replace(Run {
                    first: i,
                    last: i,
                    n: 1,
                });
                // (let-chains need Rust 1.88; MSRV is 1.85)
                if let Some(r) = closed.filter(|r| r.n >= 2 || out.is_empty()) {
                    out.push(r);
                }
            }
        }
    }
    out.extend(open);
    out
}

/// The island of a cluster `[first, last + 2)` with `n` CpGs.
fn cluster_island(first: usize, last: usize, n: u64, p: f64) -> RawIsland {
    let (start, end) = (first as u64, (last + 2) as u64);
    let (score, p_value) = cluster_p_value(end - start, n, p);
    RawIsland {
        start,
        end,
        score: Some(score),
        p_value: Some(p_value),
    }
}

/// `(−log10 p, p)` of `n ≥ 2` CpGs in a region of `len` bp: the probability
/// of `n − 1` further CpGs among `len − 2n` non-CpG dinucleotides.
fn cluster_p_value(len: u64, n: u64, p: f64) -> (f64, f64) {
    let ln_p = ln_neg_binomial_cdf(n - 1, len - 2 * n, p);
    (-ln_p / std::f64::consts::LN_10, ln_p.exp())
}

/// `ln P(X ≤ k)` for `X` ~ number of failures before the `r`-th success with
/// success probability `p` (`r ≥ 1`, `0 < p ≤ 1`).
///
/// Summed in log space from the largest term down, so very small p-values do
/// not underflow; equals `ln I_p(r, k + 1)`. `p = 1` (a background in which
/// every independent dinucleotide is a CpG) gives `X = 0` surely, so `0`.
#[allow(clippy::cast_precision_loss)] // counts are far below 2^52
pub fn ln_neg_binomial_cdf(r: u64, k: u64, p: f64) -> f64 {
    debug_assert!(r >= 1 && p > 0.0 && p <= 1.0);
    if p >= 1.0 {
        return 0.0;
    }
    let (rf, kf) = (r as f64, k as f64);
    let ln_q = (-p).ln_1p();
    // ln pmf(x) = lnΓ(x + r) − lnΓ(r) − lnΓ(x + 1) + r ln p + x ln q
    let ln_pmf =
        |x: f64| ln_gamma(x + rf) - ln_gamma(rf) - ln_gamma(x + 1.0) + rf * p.ln() + x * ln_q;
    // Terms grow with x while (x + r − 1)·q / x > 1; find the mode within [0, k].
    let mode = if rf > 1.0 {
        (((rf - 1.0) * (1.0 - p) / p).floor()).min(kf).max(0.0)
    } else {
        0.0
    };
    let peak = ln_pmf(mode);
    // Sum t(x)/t(mode) going down from the mode and up to k.
    let mut sum = 1.0;
    let mut rel = 1.0;
    let mut x = mode;
    while x >= 1.0 {
        // t(x−1)/t(x) = x / ((x + r − 1)·q)
        rel *= x / ((x + rf - 1.0) * (1.0 - p));
        sum += rel;
        if rel < sum * 1e-17 {
            break;
        }
        x -= 1.0;
    }
    rel = 1.0;
    x = mode;
    while x < kf {
        // t(x+1)/t(x) = (x + r)·q / (x + 1)
        rel *= (x + rf) * (1.0 - p) / (x + 1.0);
        sum += rel;
        if rel < sum * 1e-17 {
            break;
        }
        x += 1.0;
    }
    (peak + sum.ln()).min(0.0)
}

impl Detector for CpgclusterDetector {
    fn name(&self) -> &'static str {
        "cpgcluster"
    }

    fn needs_genome_stats(&self) -> bool {
        self.params.scope == StatsScope::Genome
    }

    /// p-value recomputed for the region with the contig's (or genome's)
    /// background; passes if it is below the cut-off. Regions with fewer
    /// than two CpGs have no p-value and fail.
    fn evaluator<'a>(&'a self, seq: &'a [u8]) -> Evaluator<'a> {
        let bg = match self.params.scope {
            StatsScope::Contig => self.background(&CpgBackground::scan(seq)),
            StatsScope::Genome => self.genome,
        };
        Box::new(move |k: &Composition| {
            let pv = bg
                .filter(|_| k.cpg >= 2)
                .map(|bg| cluster_p_value(k.length, k.cpg, bg.cpg_probability));
            Evaluation {
                score: pv.map(|(s, _)| s),
                p_value: pv.map(|(_, p)| p),
                passes: pv.is_some_and(|(_, p)| p < self.params.max_p_value),
            }
        })
    }

    fn prepare(&mut self, stats: &GenomeStats) -> Result<(), CoreError> {
        self.genome = self.background(&stats.background);
        self.prepared = true;
        Ok(())
    }

    fn detect(&self, view: &ContigView) -> Result<DetectOutput, CoreError> {
        self.detect_chunked(view, 0)
    }

    /// The contig background is counted in parallel pieces
    /// ([`CpgBackground::scan_chunked`]), then clusters are grouped in
    /// pieces and joined across boundaries
    /// ([`CpgclusterDetector::clusters_chunked`]).
    fn detect_chunked(
        &self,
        view: &ContigView,
        chunk_size: u64,
    ) -> Result<DetectOutput, CoreError> {
        let seq = view.seq;
        let bg = match (self.params.scope, self.prepared) {
            (StatsScope::Contig, _) => {
                self.background(&CpgBackground::scan_chunked(seq, chunk_size))
            }
            (StatsScope::Genome, true) => self.genome,
            (StatsScope::Genome, false) => {
                return Err(CoreError::InvalidParameter(
                    "genome statistics were not prepared".to_owned(),
                ));
            }
        };
        let islands: Vec<RawIsland> = bg.map_or_else(Vec::new, |bg| {
            self.clusters_chunked(seq, bg, chunk_size)
                .into_iter()
                .filter(|c| c.p_value.is_some_and(|p| p < self.params.max_p_value))
                .collect()
        });
        debug_assert!(islands_are_valid(&islands, seq.len() as u64));
        Ok(DetectOutput {
            islands,
            track: None,
        })
    }
}

#[cfg(test)]
#[allow(clippy::cast_possible_truncation, clippy::cast_precision_loss)] // small test data
mod tests {
    use super::*;
    use crate::chunk::mosaic;
    use proptest::prelude::*;
    use statrs::function::beta::beta_reg;

    #[test]
    fn neg_binomial_cdf_matches_incomplete_beta() {
        for &(r, k, p) in &[
            (1u64, 0u64, 0.01),
            (1, 10, 0.01),
            (5, 3, 0.3),
            (5, 200, 0.02),
            (30, 150, 0.01),
            (60, 400, 0.05),
            (2, 1, 0.5),
        ] {
            let want = beta_reg(r as f64, (k + 1) as f64, p);
            let got = ln_neg_binomial_cdf(r, k, p).exp();
            assert!(
                (got - want).abs() <= 1e-10 * want.max(1e-300),
                "r={r} k={k} p={p}: {got} vs {want}"
            );
        }
    }

    #[test]
    fn neg_binomial_cdf_does_not_underflow() {
        // A long, dense cluster: the p-value is far below f64::MIN_POSITIVE.
        let ln_p = ln_neg_binomial_cdf(2000, 2000, 0.01);
        assert!(ln_p.is_finite() && ln_p < -2000.0, "{ln_p}");
    }

    #[test]
    fn all_cpg_contig_has_p_one() {
        // Every independent dinucleotide is a CpG: p = 1, so no cluster is
        // denser than expected (p-value 1).
        assert_eq!(ln_neg_binomial_cdf(1, 0, 1.0), 0.0);
        assert_eq!(CpgBackground::scan(b"CGCG").cpg_probability(), Some(1.0));
        let d = CpgclusterDetector::new(CpgclusterParams::default()).unwrap();
        let bg = d.background(&CpgBackground::scan(b"CGCG")).unwrap();
        let clusters = d.clusters(b"CGCG", bg);
        assert_eq!(clusters.len(), 1);
        assert_eq!(
            (clusters[0].score, clusters[0].p_value),
            (Some(0.0), Some(1.0))
        );
        // p-value 1 is never below the cut-off.
        let view = ContigView::whole("t", b"CGCG");
        assert_eq!(d.detect(&view).unwrap().islands, vec![]);
    }

    fn brute_clusters(seq: &[u8], threshold: f64) -> Vec<(u64, u64, u64)> {
        let xs: Vec<usize> = (0..seq.len().saturating_sub(1))
            .filter(|&i| &seq[i..i + 2] == b"CG")
            .collect();
        let mut out = Vec::new();
        let mut j = 0;
        while j < xs.len() {
            let mut k = j;
            while k + 1 < xs.len() && ((xs[k + 1] - xs[k] - 1) as f64) <= threshold {
                k += 1;
            }
            if k > j {
                out.push((xs[j] as u64, (xs[k] + 2) as u64, (k - j + 1) as u64));
            }
            j = k + 1;
        }
        out
    }

    #[test]
    fn hand_computed_cluster() {
        // CpGs at 2, 4, 6 (distances 1, 1), then 20 (distance 13).
        let seq = b"AACGCGCGAAAAAAAAAAAACGAA";
        let d = CpgclusterDetector::new(CpgclusterParams::default()).unwrap();
        let bg = Background {
            threshold: 2.0,
            cpg_probability: 0.1,
        };
        let c = d.clusters(seq, bg);
        assert_eq!(c.len(), 1);
        assert_eq!((c[0].start, c[0].end), (2, 8));
        // N = 3, L = 6 → n_f = 0, successes 2: P(X ≤ 0) = p^2.
        assert!((c[0].p_value.unwrap() - 0.01).abs() < 1e-12);
        assert!((c[0].score.unwrap() - 2.0).abs() < 1e-9);
    }

    #[test]
    fn threshold_is_inclusive() {
        // CpGs at 0 and 3: distance 2.
        let seq = b"CGACGA";
        let d = CpgclusterDetector::new(CpgclusterParams::default()).unwrap();
        let bg = |t| Background {
            threshold: t,
            cpg_probability: 0.1,
        };
        assert_eq!(d.clusters(seq, bg(1.5)), vec![]);
        assert_eq!(d.clusters(seq, bg(2.0)).len(), 1);
    }

    /// Regression (cpgisle-analyses DEFECTS `cpgcluster-n-runs`): two records
    /// that differ only in 10 A vs 10 N between the fifth and sixth CpG
    /// (distances 5, 8, 5, 8, 30). With the N run the distance 30 is left out
    /// of the median (8 → 6.5), so the cluster splits.
    #[test]
    fn n_run_distance_is_left_out_of_the_median() {
        let a = b"AAAAAAAAAAAAAAAAAAAACGAAAACGAAAAAAACGAAAACGAAAAAAACGAAAAAAAAAAAAAAAAAAAAAAAAAAAAACGAAAAAAAAAAAAAAAAAAAA";
        let n = b"AAAAAAAAAAAAAAAAAAAACGAAAACGAAAAAAACGAAAACGAAAAAAACGAAAAAAAAAANNNNNNNNNNAAAAAAAAACGAAAAAAAAAAAAAAAAAAAA";
        let d = CpgclusterDetector::new(CpgclusterParams {
            max_p_value: 1.0,
            ..CpgclusterParams::default()
        })
        .unwrap();
        let regions = |seq: &[u8]| -> (f64, Vec<(u64, u64)>) {
            let bg = d.background(&CpgBackground::scan(seq)).unwrap();
            let out = d.detect(&ContigView::whole("t", seq)).unwrap();
            (
                bg.threshold,
                out.islands.iter().map(|i| (i.start, i.end)).collect(),
            )
        };
        assert_eq!(regions(a), (8.0, vec![(20, 52)]));
        assert_eq!(regions(n), (6.5, vec![(20, 28), (35, 43)]));
    }

    #[test]
    fn cpgs_across_a_short_n_run_are_joined() {
        // CpGs at 0 and 3 (distance 2) with an N between (decision
        // 2026-12-18, ALGORITHMS §7): left out of the median, but joined
        // when within the threshold.
        let bg = Background {
            threshold: 10.0,
            cpg_probability: 0.1,
        };
        let d = CpgclusterDetector::new(CpgclusterParams::default()).unwrap();
        for seq in [&b"CGACGA"[..], b"CGNCGA"] {
            let c = d.clusters(seq, bg);
            assert_eq!((c.len(), c[0].start, c[0].end), (1, 0, 5));
        }
    }

    #[test]
    fn contig_scope_finds_a_dense_cluster() {
        // Background: one CpG every 20–79 bp (irregular, so distances vary).
        let mut state = 0x2545_F491_4F6C_DD1D_u64;
        let mut seq = Vec::new();
        while seq.len() < 18_000 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let gap = 20 + (state % 60) as usize;
            seq.extend(b"ATTGCA".iter().cycle().take(gap));
            seq.extend(b"CG");
        }
        let mid = seq.len() / 2;
        seq.splice(mid..mid, b"CGGCGACGCG".repeat(20));
        let d = CpgclusterDetector::new(CpgclusterParams::default()).unwrap();
        let out = d.detect(&ContigView::whole("t", &seq)).unwrap();
        assert!(
            out.islands
                .iter()
                .any(|i| i.start <= mid as u64 + 2 && i.end >= mid as u64 + 190),
            "{:?}",
            out.islands
        );
        assert!(out.islands.iter().all(|i| i.p_value.unwrap() < 1e-5));
    }

    #[test]
    fn genome_scope_needs_prepare() {
        let mut d = CpgclusterDetector::new(CpgclusterParams {
            scope: StatsScope::Genome,
            ..CpgclusterParams::default()
        })
        .unwrap();
        assert!(d.needs_genome_stats());
        assert!(d.detect(&ContigView::whole("t", b"CGCG")).is_err());
        d.prepare(&GenomeStats::default()).unwrap();
        assert_eq!(
            d.detect(&ContigView::whole("t", b"CGCG")).unwrap().islands,
            vec![]
        );
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(512))]

        #[test]
        fn clusters_match_brute_force(
            seq in proptest::collection::vec(prop_oneof![
                2 => Just(b'A'), 2 => Just(b'T'), 3 => Just(b'C'), 3 => Just(b'G'), 1 => Just(b'N')
            ], 0..400),
            threshold in 0.5f64..30.0,
        ) {
            let d = CpgclusterDetector::new(CpgclusterParams::default()).unwrap();
            let bg = Background { threshold, cpg_probability: 0.05 };
            let got: Vec<(u64, u64, u64)> = d.clusters(&seq, bg).iter().map(|c| {
                let n = seq[c.start as usize..c.end as usize].windows(2).filter(|w| w == b"CG").count();
                (c.start, c.end, n as u64)
            }).collect();
            prop_assert_eq!(got, brute_clusters(&seq, threshold));
        }

        /// Chunked detection equals whole-contig detection (contig-scope
        /// background counted in pieces, clusters joined across pieces).
        #[test]
        fn chunked_equals_whole(
            seq in mosaic(),
            percentile in 0.0f64..=100.0,
            max_p in prop_oneof![Just(1.0), Just(0.5), Just(1e-3)],
            chunk in 1u64..50,
        ) {
            let d = CpgclusterDetector::new(CpgclusterParams {
                distance_percentile: percentile,
                max_p_value: max_p,
                ..CpgclusterParams::default()
            })
            .unwrap();
            prop_assert_eq!(
                CpgBackground::scan_chunked(&seq, chunk),
                CpgBackground::scan(&seq)
            );
            let view = ContigView::whole("t", &seq);
            prop_assert_eq!(d.detect_chunked(&view, chunk).unwrap(), d.detect(&view).unwrap());
        }
    }
}
