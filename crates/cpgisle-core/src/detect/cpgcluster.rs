//! `cpgcluster`: distance-based CpG clustering with a negative-binomial
//! p-value.
//!
//! Hackenberg et al., "CpGcluster: a distance-based algorithm for CpG-island
//! detection", BMC Bioinformatics 7:446 (2006). Neighbouring CpGs no farther
//! apart than the median CpG distance (`d_i ≤ d_t`) form clusters; a cluster with `N`
//! CpGs over `L` bp is kept if the probability of `N − 1` further CpGs among
//! `L − 2N` independent non-CpG dinucleotides (lower tail of the negative
//! binomial) is below the cut-off. Spec and verification: `docs/ALGORITHMS.md`
//! §3, §7. Clean-room implementation; the CpGcluster Perl code was not
//! consulted.

use statrs::function::gamma::ln_gamma;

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
        let mut out = Vec::new();
        // (first C, last C, number of CpGs) of the open cluster.
        let mut open: Option<(usize, usize, u64)> = None;
        let mut prev: Option<usize> = None;
        let mut close = |cluster: Option<(usize, usize, u64)>| {
            if let Some((first, last, n)) = cluster.filter(|c| c.2 >= 2) {
                out.push(cluster_island(first, last, n, bg.cpg_probability));
            }
        };
        for (i, w) in seq.windows(2).enumerate() {
            if w != b"CG" {
                continue;
            }
            if let Some(p) = prev {
                #[allow(clippy::cast_precision_loss)] // distances are far below 2^52
                let d = (i - p - 1) as f64;
                if d <= bg.threshold {
                    open = Some(match open {
                        Some((first, _, n)) => (first, i, n + 1),
                        None => (p, i, 2),
                    });
                } else {
                    close(open.take());
                }
            }
            prev = Some(i);
        }
        close(open);
        out
    }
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
/// success probability `p` (`r ≥ 1`, `0 < p < 1`).
///
/// Summed in log space from the largest term down, so very small p-values do
/// not underflow; equals `ln I_p(r, k + 1)`.
#[allow(clippy::cast_precision_loss)] // counts are far below 2^52
pub fn ln_neg_binomial_cdf(r: u64, k: u64, p: f64) -> f64 {
    debug_assert!(r >= 1 && p > 0.0 && p < 1.0);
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
        let seq = view.seq;
        let bg = match (self.params.scope, self.prepared) {
            (StatsScope::Contig, _) => self.background(&CpgBackground::scan(seq)),
            (StatsScope::Genome, true) => self.genome,
            (StatsScope::Genome, false) => {
                return Err(CoreError::InvalidParameter(
                    "genome statistics were not prepared".to_owned(),
                ));
            }
        };
        let islands: Vec<RawIsland> = bg.map_or_else(Vec::new, |bg| {
            self.clusters(seq, bg)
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
    }
}
