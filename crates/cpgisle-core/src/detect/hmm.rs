//! `hmm`: two-state hidden Markov model of CpG islands.
//!
//! Durbin, Eddy, Krogh & Mitchison, *Biological Sequence Analysis* (1998),
//! ch. 3: two first-order Markov chains over `A C G T`, one for CpG islands
//! (`+`) and one for the rest of the genome (`−`), joined into one hidden
//! Markov model. The book's eight states (`A+ … T−`) emit their own base,
//! which is equivalent to the two-state form used here: a hidden state
//! `z_i ∈ {island, background}` and the observation `x_i` drawn from
//! `P(x_i | x_{i−1}, z_i)`, row `x_{i−1}` of the state's 4×4 table.
//! Spec, defaults and verification: `docs/ALGORITHMS.md` §4, §7.
//!
//! - Dinucleotides involving `N` are missing data (probability 1 in both
//!   states); runs of `N` longer than `break_n` split the contig into
//!   independent segments, which start in the stationary distribution.
//! - `viterbi`: the most probable state path, in log space with the
//!   running scores renormalized at every position; 2 bits of backpointers
//!   per position. Ties go to the background state.
//! - `posterior`: forward–backward, rescaled by exact powers of two when
//!   the vectors get small. The forward and backward vectors are kept only
//!   at the ends of blocks of a fixed grid ([`GRID`]); each block is then
//!   recomputed from its checkpoints (in parallel when chunking is on).
//!   Recomputation repeats exactly the operations of a sequential run, so
//!   the result is the same for every `--chunk-size` and thread count
//!   (invariant 6). The track is the posterior rounded to
//!   `track_decimals`, as runs.
//! - Fitting: [`HmmCounts`] holds the sufficient statistics; they come from
//!   labelled islands ([`count_labelled`], supervised) or as expected counts
//!   from forward–backward ([`HmmModel::expected_counts`], one Baum–Welch
//!   step).
//!
//! Clean-room implementation from the book's description; no code from
//! other CpG island HMM implementations was consulted.

// The recurrences read best in the notation of the book (f, b, t, …).
#![allow(clippy::many_single_char_names)]

use std::ops::Range;

use rayon::prelude::*;

use crate::chunk::pieces;
use crate::detect::{
    DetectOutput, Detector, Evaluation, Evaluator, RawIsland, ScoreTrack, TrackRun,
    islands_are_valid,
};
use crate::error::CoreError;
use crate::region::{IslandStats, to_usize};
use crate::seq::ContigView;
use crate::stats::{Composition, ObsExpFormula};

/// A 4×4 table of base transition probabilities: row = previous base,
/// column = next base, both in the order `A C G T`.
pub type Table = [[f64; 4]; 4];

/// Durbin et al. (1998) Table 3.1, `+` model (CpG islands), as printed.
pub const DURBIN_ISLAND: Table = [
    [0.180, 0.274, 0.426, 0.120],
    [0.171, 0.368, 0.274, 0.188],
    [0.161, 0.339, 0.375, 0.125],
    [0.079, 0.355, 0.384, 0.182],
];

/// Durbin et al. (1998) Table 3.1, `−` model (background), as printed.
pub const DURBIN_BACKGROUND: Table = [
    [0.300, 0.205, 0.285, 0.210],
    [0.322, 0.298, 0.078, 0.302],
    [0.248, 0.246, 0.298, 0.208],
    [0.177, 0.239, 0.292, 0.292],
];

/// Default mean island length (bp). The book gives no lengths; chosen on
/// the planted-island simulations (best mean per-base MCC over a grid, which
/// is flat within 0.01; ALGORITHMS §4.1, `docs/validation/hmm_m7.md`).
pub const DEFAULT_ISLAND_LENGTH: f64 = 300.0;
/// Default mean length of the background between islands (bp); chosen with
/// [`DEFAULT_ISLAND_LENGTH`].
pub const DEFAULT_BACKGROUND_LENGTH: f64 = 30_000.0;

/// Positions per block of the posterior checkpoint grid. Fixed, so that the
/// summation order of island scores does not depend on `--chunk-size`.
pub const GRID: usize = 1 << 16;

/// Default number of decimals of track values (`--track-decimals`).
pub const DEFAULT_TRACK_DECIMALS: u8 = 2;

const ISLAND: usize = 0;
const BACKGROUND: usize = 1;

/// How far a table row may be from summing to 1 before it is rejected
/// (published tables are rounded to 3 decimals).
pub const ROW_SUM_TOLERANCE: f64 = 0.01;

/// Parameters of the two-state model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HmmModel {
    /// Base transitions inside islands; rows sum to 1.
    pub island: Table,
    /// Base transitions in the background; rows sum to 1.
    pub background: Table,
    /// Mean island length (bp): the island state is left with probability
    /// `1 / island_length` per position.
    pub island_length: f64,
    /// Mean background length (bp) between islands.
    pub background_length: f64,
}

impl Default for HmmModel {
    fn default() -> Self {
        Self::durbin()
    }
}

impl HmmModel {
    /// Durbin et al. Table 3.1 with rows rescaled to sum to 1, and the
    /// default mean lengths.
    pub fn durbin() -> Self {
        Self {
            island: normalize_rows(DURBIN_ISLAND),
            background: normalize_rows(DURBIN_BACKGROUND),
            island_length: DEFAULT_ISLAND_LENGTH,
            background_length: DEFAULT_BACKGROUND_LENGTH,
        }
    }

    /// Check that every probability is positive and finite, every row sums
    /// to 1 (within 1e-9) and both mean lengths are finite and > 1.
    ///
    /// # Errors
    /// Describing the first offending value.
    pub fn validate(&self) -> Result<(), CoreError> {
        for (name, t) in [("island", &self.island), ("background", &self.background)] {
            for (r, row) in t.iter().enumerate() {
                if let Some(x) = row.iter().find(|x| !(x.is_finite() && **x > 0.0)) {
                    return Err(CoreError::InvalidParameter(format!(
                        "{name} table, row {}: probabilities must be positive, got {x}",
                        BASES[r] as char
                    )));
                }
                let sum: f64 = row.iter().sum();
                if (sum - 1.0).abs() > 1e-9 {
                    return Err(CoreError::InvalidParameter(format!(
                        "{name} table, row {}: probabilities sum to {sum}, not 1",
                        BASES[r] as char
                    )));
                }
            }
        }
        for (name, l) in [
            ("island", self.island_length),
            ("background", self.background_length),
        ] {
            if !(l.is_finite() && l > 1.0) {
                return Err(CoreError::InvalidParameter(format!(
                    "mean {name} length must be > 1 bp, got {l}"
                )));
            }
        }
        Ok(())
    }

    /// Expected counts of one contig under this model (the E step of
    /// Baum–Welch), and the log-likelihood of the contig. Segments and
    /// blocks run in parallel when `chunk_size > 0`; the result is the same
    /// for every `chunk_size`.
    ///
    /// # Errors
    /// If the model is invalid.
    pub fn expected_counts(
        &self,
        seq: &[u8],
        break_n: u64,
        chunk_size: u64,
    ) -> Result<(HmmCounts, f64), CoreError> {
        self.validate()?;
        let m = Compiled::new(self);
        let segs = segments(seq, break_n);
        let one = |seg: &Range<usize>| m.expected_counts(seq, seg.clone(), GRID, chunk_size > 0);
        let parts: Vec<(HmmCounts, f64)> = if chunk_size > 0 {
            segs.par_iter().map(one).collect()
        } else {
            segs.iter().map(one).collect()
        };
        let mut total = HmmCounts::default();
        let mut log_likelihood = 0.0;
        for (c, l) in &parts {
            total.merge(c);
            log_likelihood += l;
        }
        Ok((total, log_likelihood))
    }
}

/// The bases in table order.
pub const BASES: [u8; 4] = *b"ACGT";

/// `t` with every row divided by its sum. Rows that already sum to 1
/// within 1e-12 are left as they are, so normalized tables (e.g. read back
/// from a written parameter file) do not change.
pub fn normalize_rows(mut t: Table) -> Table {
    for row in &mut t {
        let sum: f64 = row.iter().sum();
        if (sum - 1.0).abs() > 1e-12 {
            for x in row.iter_mut() {
                *x /= sum;
            }
        }
    }
    t
}

/// How islands are called.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Decode {
    /// Maximal runs of the island state on the most probable path.
    #[default]
    Viterbi,
    /// Maximal runs with posterior probability of the island state
    /// `≥ min_post`.
    Posterior,
}

/// Parameters of the `hmm` detector.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HmmParams {
    /// The model.
    pub model: HmmModel,
    /// Decoding method.
    pub decode: Decode,
    /// Posterior threshold (`Decode::Posterior`), in `(0, 1]`.
    pub min_post: f64,
    /// Runs of `N` longer than this split the contig into independent
    /// segments.
    pub break_n: u64,
    /// Islands must be at least this long (0 = no filter).
    pub min_length: u64,
    /// Islands must have at least this GC fraction (0 = no filter).
    pub min_gc: f64,
    /// Islands must have at least this obs/exp ratio (0 = no filter).
    pub min_obs_exp: f64,
    /// Obs/exp formula of the filter.
    pub formula: ObsExpFormula,
    /// Also produce the posterior track ([`ScoreTrack::Runs`]), whatever
    /// the decoding.
    pub track: bool,
    /// Track values are rounded to this many decimals (1–4), and touching
    /// positions with equal rounded values form one run.
    pub track_decimals: u8,
}

impl Default for HmmParams {
    fn default() -> Self {
        Self {
            model: HmmModel::durbin(),
            decode: Decode::Viterbi,
            min_post: 0.5,
            break_n: 1000,
            min_length: 0,
            min_gc: 0.0,
            min_obs_exp: 0.0,
            formula: ObsExpFormula::Ggf,
            track: false,
            track_decimals: DEFAULT_TRACK_DECIMALS,
        }
    }
}

/// The `hmm` detector.
#[derive(Debug, Clone)]
pub struct HmmDetector {
    params: HmmParams,
    m: Compiled,
}

impl HmmDetector {
    /// Create a detector after validating `params`.
    ///
    /// # Errors
    /// If the model is invalid, `min_post` is outside `(0, 1]`, `min_gc`
    /// outside `[0, 1]` or `min_obs_exp` negative.
    pub fn new(params: HmmParams) -> Result<Self, CoreError> {
        params.model.validate()?;
        if !(params.min_post > 0.0 && params.min_post <= 1.0) {
            return Err(CoreError::InvalidParameter(format!(
                "minimum posterior must be within (0, 1], got {}",
                params.min_post
            )));
        }
        if !(0.0..=1.0).contains(&params.min_gc) {
            return Err(CoreError::InvalidParameter(format!(
                "minimum GC fraction must be within [0, 1], got {}",
                params.min_gc
            )));
        }
        if !(1..=4).contains(&params.track_decimals) {
            return Err(CoreError::InvalidParameter(format!(
                "track decimals must be within 1–4, got {}",
                params.track_decimals
            )));
        }
        if params.min_obs_exp.is_nan() || params.min_obs_exp < 0.0 {
            return Err(CoreError::InvalidParameter(format!(
                "minimum obs/exp must be >= 0, got {}",
                params.min_obs_exp
            )));
        }
        Ok(Self {
            m: Compiled::new(&params.model),
            params,
        })
    }

    /// The detector's parameters.
    pub fn params(&self) -> &HmmParams {
        &self.params
    }

    /// Optional filters: length, GC and obs/exp at least their minimum.
    pub fn passes(&self, stats: &IslandStats) -> bool {
        let p = &self.params;
        stats.length >= p.min_length
            && stats.gc_fraction >= p.min_gc
            && stats.obs_exp >= p.min_obs_exp
    }

    /// Log-odds score of `seq[start..end]` in bits: the sum over its
    /// dinucleotides without `N` of `log2(island / background)`.
    pub fn log_odds(&self, seq: &[u8], start: usize, end: usize) -> f64 {
        let mut s = 0.0;
        for i in start + 1..end {
            s += self.m.lod[pair(seq, i)];
        }
        s
    }

    /// Decode one segment: islands (with score) and track runs.
    fn segment(&self, seq: &[u8], seg: Range<usize>, parallel: bool) -> SegmentOut {
        let p = &self.params;
        let viterbi = || self.m.viterbi(seq, seg.clone());
        let posterior = || {
            self.m.posterior(
                seq,
                seg.clone(),
                GRID,
                p.min_post,
                track_scale(p.track_decimals),
                parallel,
            )
        };
        let (islands, post) = match (p.decode, p.track) {
            (Decode::Viterbi, false) => (viterbi(), None),
            (Decode::Viterbi, true) if parallel => {
                let (v, q) = rayon::join(viterbi, posterior);
                (v, Some(q))
            }
            (Decode::Viterbi, true) => (viterbi(), Some(posterior())),
            (Decode::Posterior, _) => (Vec::new(), Some(posterior())),
        };
        let mut out = SegmentOut::default();
        if p.decode == Decode::Viterbi {
            out.islands = islands
                .into_iter()
                .map(|r| (r.start, r.end, self.log_odds(seq, r.start, r.end)))
                .collect();
        }
        if let Some(post) = post {
            if p.decode == Decode::Posterior {
                #[allow(clippy::cast_precision_loss)] // lengths are far below 2^52
                let mean = |(s, e, sum): (usize, usize, f64)| (s, e, sum / (e - s) as f64);
                out.islands = post.islands.into_iter().map(mean).collect();
            }
            if p.track {
                out.runs = post.runs;
            }
        }
        out
    }
}

/// Result of one segment.
#[derive(Debug, Default)]
struct SegmentOut {
    /// Islands with their score.
    islands: Vec<(usize, usize, f64)>,
    /// Track runs.
    runs: Vec<TrackRun>,
}

impl Detector for HmmDetector {
    fn name(&self) -> &'static str {
        "hmm"
    }

    /// No score (the model scores paths, not regions); passes the optional
    /// filters.
    fn evaluator<'a>(&'a self, _seq: &'a [u8]) -> Evaluator<'a> {
        Box::new(move |k: &Composition| Evaluation {
            score: None,
            p_value: None,
            passes: self.passes(&IslandStats::from_composition(k, self.params.formula)),
        })
    }

    fn detect(&self, view: &ContigView) -> Result<DetectOutput, CoreError> {
        self.detect_chunked(view, 0)
    }

    /// Segments (split at long `N` runs) are independent and run in
    /// parallel; posterior blocks run in parallel from their checkpoints.
    /// Viterbi within a segment is sequential.
    fn detect_chunked(
        &self,
        view: &ContigView,
        chunk_size: u64,
    ) -> Result<DetectOutput, CoreError> {
        let seq = view.seq;
        let parallel = chunk_size > 0;
        let segs = segments(seq, self.params.break_n);
        let one = |seg: &Range<usize>| self.segment(seq, seg.clone(), parallel);
        let outs: Vec<SegmentOut> = if parallel {
            segs.par_iter().map(one).collect()
        } else {
            segs.iter().map(one).collect()
        };
        let mut islands = Vec::new();
        let mut runs = Vec::new();
        for o in outs {
            for (s, e, score) in o.islands {
                let st = IslandStats::compute(seq, s as u64, e as u64, self.params.formula);
                if self.passes(&st) {
                    islands.push(RawIsland {
                        start: s as u64,
                        end: e as u64,
                        score: Some(score),
                        p_value: None,
                    });
                }
            }
            runs.extend(o.runs);
        }
        debug_assert!(islands_are_valid(&islands, seq.len() as u64));
        Ok(DetectOutput {
            islands,
            track: self.params.track.then_some(ScoreTrack::Runs(runs)),
        })
    }
}

/// Sufficient statistics of the model: dinucleotide counts per state and
/// state transition counts (observed, or expected under a model).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct HmmCounts {
    /// Dinucleotides emitted in the island state (row = previous base).
    pub island: Table,
    /// Dinucleotides emitted in the background state.
    pub background: Table,
    /// Island → island transitions.
    pub island_stay: f64,
    /// Island → background transitions.
    pub island_leave: f64,
    /// Background → background transitions.
    pub background_stay: f64,
    /// Background → island transitions.
    pub background_leave: f64,
}

impl HmmCounts {
    /// Add another set of counts.
    pub fn merge(&mut self, other: &Self) {
        for r in 0..4 {
            for c in 0..4 {
                self.island[r][c] += other.island[r][c];
                self.background[r][c] += other.background[r][c];
            }
        }
        self.island_stay += other.island_stay;
        self.island_leave += other.island_leave;
        self.background_stay += other.background_stay;
        self.background_leave += other.background_leave;
    }

    /// Maximum-likelihood model from the counts, with `pseudocount` added to
    /// every table cell and to every transition count.
    ///
    /// # Errors
    /// If the resulting model is invalid (e.g. no counts and no
    /// pseudocount).
    pub fn model(&self, pseudocount: f64) -> Result<HmmModel, CoreError> {
        let table = |t: &Table| {
            let mut out = *t;
            for row in &mut out {
                for x in row.iter_mut() {
                    *x += pseudocount;
                }
            }
            normalize_rows(out)
        };
        let length =
            |stay: f64, leave: f64| (stay + leave + 2.0 * pseudocount) / (leave + pseudocount);
        let m = HmmModel {
            island: table(&self.island),
            background: table(&self.background),
            island_length: length(self.island_stay, self.island_leave),
            background_length: length(self.background_stay, self.background_leave),
        };
        m.validate()?;
        Ok(m)
    }
}

/// Observed counts of a contig whose islands are known (supervised
/// fitting). `islands` are sorted, non-overlapping `[start, end)` ranges of
/// `seq`; positions inside them are in the island state. Segments as in
/// detection: transitions and dinucleotides are counted within segments
/// only, a dinucleotide (`x_{i−1}`, `x_i`) under the state of `i`.
pub fn count_labelled(seq: &[u8], islands: &[(u64, u64)], break_n: u64) -> HmmCounts {
    let mut state = vec![false; seq.len()];
    for &(s, e) in islands {
        state[to_usize(s)..to_usize(e)].fill(true);
    }
    let mut k = HmmCounts::default();
    for seg in segments(seq, break_n) {
        for i in seg.start + 1..seg.end {
            let (from, to) = (state[i - 1], state[i]);
            match (from, to) {
                (true, true) => k.island_stay += 1.0,
                (true, false) => k.island_leave += 1.0,
                (false, false) => k.background_stay += 1.0,
                (false, true) => k.background_leave += 1.0,
            }
            let (a, b) = (CODE[seq[i - 1] as usize], CODE[seq[i] as usize]);
            if a < 4 && b < 4 {
                let t = if to { &mut k.island } else { &mut k.background };
                t[a as usize][b as usize] += 1.0;
            }
        }
    }
    k
}

/// `[0, len)` minus the runs of `N` longer than `break_n`, as maximal
/// ranges (empty ranges left out).
pub fn segments(seq: &[u8], break_n: u64) -> Vec<Range<usize>> {
    let limit = usize::try_from(break_n).unwrap_or(usize::MAX);
    let mut out = Vec::new();
    let mut start = 0;
    let mut i = 0;
    while i < seq.len() {
        if seq[i] != b'N' {
            i += 1;
            continue;
        }
        let run = i;
        while i < seq.len() && seq[i] == b'N' {
            i += 1;
        }
        if i - run > limit {
            if run > start {
                out.push(start..run);
            }
            start = i;
        }
    }
    if seq.len() > start {
        out.push(start..seq.len());
    }
    out
}

/// Base → table index; `N` (and anything else) → 4.
const CODE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t
};

/// Forward and backward vectors are not normalized at every position;
/// instead both components are multiplied by `2^RESCALE` when their sum
/// drops below `2^-RESCALE`. Scaling by a power of two is exact, the
/// posterior and the expected counts are ratios (unaffected), and the
/// log-likelihood subtracts the rescales.
const RESCALE: i32 = 256;
/// `2^-RESCALE`.
const TINY: f64 = f64::from_bits(((1023 - RESCALE) as u64) << 52);
/// `2^RESCALE`.
const HUGE: f64 = f64::from_bits(((1023 + RESCALE) as u64) << 52);

/// `v`, rescaled if its sum is below [`TINY`], and whether it was.
#[inline]
fn rescaled(v: [f64; 2]) -> ([f64; 2], bool) {
    if v[0] + v[1] < TINY {
        ([v[0] * HUGE, v[1] * HUGE], true)
    } else {
        (v, false)
    }
}

/// Index of the dinucleotide ending at `i` (`5 · prev + cur`, with 4 for
/// `N` or a missing previous base).
#[inline]
fn pair(seq: &[u8], i: usize) -> usize {
    let prev = if i == 0 { 4 } else { CODE[seq[i - 1] as usize] };
    usize::from(prev) * 5 + usize::from(CODE[seq[i] as usize])
}

/// Posterior islands (with the sum of their posteriors) and track runs of
/// one segment.
#[derive(Debug, Default)]
struct Posterior {
    islands: Vec<(usize, usize, f64)>,
    runs: Vec<TrackRun>,
}

/// Forward and backward vectors at the last position of every grid block.
struct Checkpoints {
    fwd: Vec<[f64; 2]>,
    bwd: Vec<[f64; 2]>,
    log_likelihood: f64,
}

/// The model in the form used by the recurrences.
#[derive(Debug, Clone)]
struct Compiled {
    /// Emission probability per state and dinucleotide index (1 if `N`).
    em: [[f64; 25]; 2],
    /// Its logarithm (0 if `N`).
    log_em: [[f64; 25]; 2],
    /// `t[from][to]`.
    t: [[f64; 2]; 2],
    log_t: [[f64; 2]; 2],
    /// Stationary distribution (segment start).
    init: [f64; 2],
    log_init: [f64; 2],
    /// `log2(island / background)` per dinucleotide index (0 if `N`).
    lod: [f64; 25],
}

impl Compiled {
    fn new(m: &HmmModel) -> Self {
        let mut em = [[1.0; 25]; 2];
        let mut lod = [0.0; 25];
        for a in 0..4 {
            for b in 0..4 {
                em[ISLAND][a * 5 + b] = m.island[a][b];
                em[BACKGROUND][a * 5 + b] = m.background[a][b];
                lod[a * 5 + b] = (m.island[a][b] / m.background[a][b]).log2();
            }
        }
        let leave_i = 1.0 / m.island_length;
        let leave_b = 1.0 / m.background_length;
        let t = [[1.0 - leave_i, leave_i], [leave_b, 1.0 - leave_b]];
        let total = m.island_length + m.background_length;
        let init = [m.island_length / total, m.background_length / total];
        let ln2 = |x: [f64; 2]| [x[0].ln(), x[1].ln()];
        Self {
            log_em: em.map(|row| row.map(f64::ln)),
            em,
            log_t: [ln2(t[0]), ln2(t[1])],
            t,
            log_init: ln2(init),
            init,
            lod,
        }
    }

    /// Island ranges on the Viterbi path of one segment.
    fn viterbi(&self, seq: &[u8], seg: Range<usize>) -> Vec<Range<usize>> {
        let (s, n) = (seg.start, seg.len());
        if n == 0 {
            return Vec::new();
        }
        // Bits 2j and 2j+1 of the packed array: the predecessor of the
        // island (bit 0) and background (bit 1) state at position s + j is
        // the island state.
        let mut ptr = vec![0u8; n.div_ceil(4)];
        let p = pair(seq, s);
        let mut v = [
            self.log_init[ISLAND] + self.log_em[ISLAND][p],
            self.log_init[BACKGROUND] + self.log_em[BACKGROUND][p],
        ];
        let lt = self.log_t;
        for j in 1..n {
            let p = pair(seq, s + j);
            let (a, b) = (v[0] + lt[0][0], v[1] + lt[1][0]);
            let (to_i, from_i_i) = if a > b { (a, 1u8) } else { (b, 0) };
            let (a, b) = (v[0] + lt[0][1], v[1] + lt[1][1]);
            let (to_b, from_i_b) = if a > b { (a, 1u8) } else { (b, 0) };
            let vi = to_i + self.log_em[ISLAND][p];
            let vb = to_b + self.log_em[BACKGROUND][p];
            let m = vi.max(vb);
            v = [vi - m, vb - m];
            ptr[j / 4] |= (from_i_i | (from_i_b << 1)) << (2 * (j % 4));
        }
        let mut state = if v[ISLAND] > v[BACKGROUND] {
            ISLAND
        } else {
            BACKGROUND
        };
        let mut islands = Vec::new();
        let mut end: Option<usize> = None;
        for j in (0..n).rev() {
            if state == ISLAND {
                end.get_or_insert(j + 1);
            } else if let Some(e) = end.take() {
                islands.push(s + j + 1..s + e);
            }
            if j > 0 {
                let from_island = (ptr[j / 4] >> (2 * (j % 4) + state)) & 1 == 1;
                state = if from_island { ISLAND } else { BACKGROUND };
            }
        }
        if let Some(e) = end {
            islands.push(s..s + e);
        }
        islands.reverse();
        islands
    }

    /// Forward vector at the first position of a segment.
    #[inline]
    fn forward_init(&self, p: usize) -> [f64; 2] {
        rescaled([self.init[0] * self.em[0][p], self.init[1] * self.em[1][p]]).0
    }

    /// Forward vector after `f`, at a position with dinucleotide `p`, and
    /// whether it was rescaled.
    #[inline]
    fn forward_step(&self, f: [f64; 2], p: usize) -> ([f64; 2], bool) {
        let t = &self.t;
        rescaled([
            self.em[0][p] * (f[0] * t[0][0] + f[1] * t[1][0]),
            self.em[1][p] * (f[0] * t[0][1] + f[1] * t[1][1]),
        ])
    }

    /// Backward vector before `b`, whose position has dinucleotide `p`.
    #[inline]
    fn backward_step(&self, b: [f64; 2], p: usize) -> [f64; 2] {
        let t = &self.t;
        let h0 = self.em[0][p] * b[0];
        let h1 = self.em[1][p] * b[1];
        rescaled([t[0][0] * h0 + t[0][1] * h1, t[1][0] * h0 + t[1][1] * h1]).0
    }

    /// Forward vectors at the end of every block, and the log-likelihood.
    fn forward_pass(
        &self,
        seq: &[u8],
        seg: &Range<usize>,
        blocks: &[Range<usize>],
    ) -> (Vec<[f64; 2]>, f64) {
        let mut out = Vec::with_capacity(blocks.len());
        let mut f = self.forward_init(pair(seq, seg.start));
        let mut rescales = 0u64;
        for (k, b) in blocks.iter().enumerate() {
            let from = if k == 0 { b.start + 1 } else { b.start };
            for i in from..b.end {
                let (g, r) = self.forward_step(f, pair(seq, i));
                f = g;
                rescales += u64::from(r);
            }
            out.push(f);
        }
        #[allow(clippy::cast_precision_loss)] // far below 2^52 rescales
        let log_likelihood =
            (f[0] + f[1]).ln() - rescales as f64 * f64::from(RESCALE) * std::f64::consts::LN_2;
        (out, log_likelihood)
    }

    /// Backward vectors at the end of every block.
    fn backward_pass(
        &self,
        seq: &[u8],
        seg: &Range<usize>,
        blocks: &[Range<usize>],
    ) -> Vec<[f64; 2]> {
        let mut out = vec![[0.0; 2]; blocks.len()];
        let mut b = [1.0, 1.0];
        let mut i = seg.end - 1;
        for k in (0..blocks.len()).rev() {
            while i >= blocks[k].end {
                b = self.backward_step(b, pair(seq, i));
                i -= 1;
            }
            out[k] = b;
        }
        out
    }

    /// Both passes (at the same time when `parallel`).
    fn checkpoints(
        &self,
        seq: &[u8],
        seg: &Range<usize>,
        blocks: &[Range<usize>],
        parallel: bool,
    ) -> Checkpoints {
        let fwd = || self.forward_pass(seq, seg, blocks);
        let bwd = || self.backward_pass(seq, seg, blocks);
        let ((fwd, log_likelihood), bwd) = if parallel {
            rayon::join(fwd, bwd)
        } else {
            (fwd(), bwd())
        };
        Checkpoints {
            fwd,
            bwd,
            log_likelihood,
        }
    }

    /// Recompute block `k` from its checkpoints and call
    /// `visit(i, f(i), b(i), f(i − 1))` for every position, last first;
    /// `f(i − 1)` is `None` at the segment start.
    fn block<V>(
        &self,
        seq: &[u8],
        blocks: &[Range<usize>],
        cp: &Checkpoints,
        k: usize,
        fs: &mut Vec<[f64; 2]>,
        mut visit: V,
    ) where
        V: FnMut(usize, [f64; 2], [f64; 2], Option<[f64; 2]>),
    {
        let r = blocks[k].clone();
        fs.clear();
        let mut f = if k == 0 {
            self.forward_init(pair(seq, r.start))
        } else {
            self.forward_step(cp.fwd[k - 1], pair(seq, r.start)).0
        };
        fs.push(f);
        for i in r.start + 1..r.end {
            f = self.forward_step(f, pair(seq, i)).0;
            fs.push(f);
        }
        let mut b = cp.bwd[k];
        for i in (r.start..r.end).rev() {
            let j = i - r.start;
            let prev = if j > 0 {
                Some(fs[j - 1])
            } else if k > 0 {
                Some(cp.fwd[k - 1])
            } else {
                None
            };
            visit(i, fs[j], b, prev);
            if i > r.start {
                b = self.backward_step(b, pair(seq, i));
            }
        }
    }

    /// Posterior islands and track runs of one segment.
    fn posterior(
        &self,
        seq: &[u8],
        seg: Range<usize>,
        grid: usize,
        min_post: f64,
        scale: f64,
        parallel: bool,
    ) -> Posterior {
        if seg.is_empty() {
            return Posterior::default();
        }
        let blocks: Vec<Range<usize>> = pieces(seg.len(), grid as u64)
            .into_iter()
            .map(|r| seg.start + r.start..seg.start + r.end)
            .collect();
        let cp = self.checkpoints(seq, &seg, &blocks, parallel);
        let one = |k: usize| {
            let r = blocks[k].clone();
            let mut post = vec![0.0; r.len()];
            let mut fs = Vec::with_capacity(r.len());
            self.block(seq, &blocks, &cp, k, &mut fs, |i, f, b, _| {
                let fi = f[0] * b[0];
                post[i - r.start] = fi / (fi + f[1] * b[1]);
            });
            scan(r.start, &post, min_post, scale)
        };
        let parts: Vec<Posterior> = if parallel {
            (0..blocks.len()).into_par_iter().map(one).collect()
        } else {
            (0..blocks.len()).map(one).collect()
        };
        let mut out = Posterior::default();
        for p in parts {
            let mut islands = p.islands.into_iter();
            if let Some(first) = islands.next() {
                match out.islands.last_mut() {
                    Some(last) if last.1 == first.0 => {
                        last.1 = first.1;
                        last.2 += first.2;
                    }
                    _ => out.islands.push(first),
                }
            }
            out.islands.extend(islands);
            let mut runs = p.runs.into_iter();
            if let Some(first) = runs.next() {
                match out.runs.last_mut() {
                    Some(last)
                        if last.end == first.start
                            && last.value.to_bits() == first.value.to_bits() =>
                    {
                        last.end = first.end;
                    }
                    _ => out.runs.push(first),
                }
            }
            out.runs.extend(runs);
        }
        out
    }

    /// Expected counts of one segment and its log-likelihood.
    fn expected_counts(
        &self,
        seq: &[u8],
        seg: Range<usize>,
        grid: usize,
        parallel: bool,
    ) -> (HmmCounts, f64) {
        if seg.is_empty() {
            return (HmmCounts::default(), 0.0);
        }
        let blocks: Vec<Range<usize>> = pieces(seg.len(), grid as u64)
            .into_iter()
            .map(|r| seg.start + r.start..seg.start + r.end)
            .collect();
        let cp = self.checkpoints(seq, &seg, &blocks, parallel);
        let t = self.t;
        let one = |k: usize| {
            let mut c = HmmCounts::default();
            let mut fs = Vec::with_capacity(blocks[k].len());
            self.block(seq, &blocks, &cp, k, &mut fs, |i, f, b, prev| {
                let (fi, fb) = (f[0] * b[0], f[1] * b[1]);
                let z = fi + fb;
                let (gi, gb) = (fi / z, fb / z);
                let (a, x) = (
                    CODE[seq[i - usize::from(i > 0)] as usize],
                    CODE[seq[i] as usize],
                );
                if i > 0 && a < 4 && x < 4 {
                    c.island[a as usize][x as usize] += gi;
                    c.background[a as usize][x as usize] += gb;
                }
                if let Some(fp) = prev {
                    let p = pair(seq, i);
                    let ei = self.em[0][p] * b[0];
                    let eb = self.em[1][p] * b[1];
                    let xi = [
                        [fp[0] * t[0][0] * ei, fp[0] * t[0][1] * eb],
                        [fp[1] * t[1][0] * ei, fp[1] * t[1][1] * eb],
                    ];
                    let z = xi[0][0] + xi[0][1] + xi[1][0] + xi[1][1];
                    c.island_stay += xi[0][0] / z;
                    c.island_leave += xi[0][1] / z;
                    c.background_leave += xi[1][0] / z;
                    c.background_stay += xi[1][1] / z;
                }
            });
            c
        };
        let parts: Vec<HmmCounts> = if parallel {
            (0..blocks.len()).into_par_iter().map(one).collect()
        } else {
            (0..blocks.len()).map(one).collect()
        };
        let mut total = HmmCounts::default();
        for c in &parts {
            total.merge(c);
        }
        (total, cp.log_likelihood)
    }
}

/// Islands (runs of posterior `≥ min_post`, with their posterior sums) and
/// track runs (posterior rounded to 4 decimals) of one block starting at
/// `start`.
fn scan(start: usize, post: &[f64], min_post: f64, scale: f64) -> Posterior {
    let mut out = Posterior::default();
    let mut open: Option<(usize, f64)> = None;
    let mut run: Option<(usize, u16)> = None;
    for (j, &p) in post.iter().enumerate() {
        let i = start + j;
        if p >= min_post {
            open.get_or_insert((i, 0.0)).1 += p;
        } else if let Some((s, sum)) = open.take() {
            out.islands.push((s, i, sum));
        }
        let q = quantize(p, scale);
        match run {
            Some((_, v)) if v == q => {}
            _ => {
                if let Some((s, v)) = run.replace((i, q)) {
                    out.runs.push(track_run(s, i, v, scale));
                }
            }
        }
    }
    let end = start + post.len();
    if let Some((s, sum)) = open {
        out.islands.push((s, end, sum));
    }
    if let Some((s, v)) = run {
        out.runs.push(track_run(s, end, v, scale));
    }
    out
}

/// Steps per unit of a track with `decimals` decimals.
fn track_scale(decimals: u8) -> f64 {
    10f64.powi(i32::from(decimals))
}

/// A probability in steps of `1 / scale`, rounded half away from zero.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 0 ≤ p ≤ 1, scale ≤ 1e4
fn quantize(p: f64, scale: f64) -> u16 {
    (p * scale).round() as u16
}

/// A track run with a value of `q / scale`.
#[allow(clippy::cast_possible_truncation)] // printed with ≤ 4 decimals: f32 is exact enough
fn track_run(start: usize, end: usize, q: u16, scale: f64) -> TrackRun {
    TrackRun {
        start: start as u64,
        end: end as u64,
        value: (f64::from(q) / scale) as f32,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chunk::mosaic;
    use proptest::prelude::*;

    /// A model with short lengths, so that brute-force sequences of a few
    /// bases still switch states.
    fn small_model(li: f64, lb: f64) -> HmmModel {
        HmmModel {
            island_length: li,
            background_length: lb,
            ..HmmModel::durbin()
        }
    }

    /// Joint log-probability of a state path (true = island) and `seq`,
    /// segment by segment, straight from the model definition.
    fn path_log_prob(m: &HmmModel, seq: &[u8], path: &[bool], segs: &[Range<usize>]) -> f64 {
        let st = |z: bool| usize::from(!z);
        let leave = [1.0 / m.island_length, 1.0 / m.background_length];
        let t = |a: bool, b: bool| {
            if a == b {
                1.0 - leave[st(a)]
            } else {
                leave[st(a)]
            }
        };
        let total = m.island_length + m.background_length;
        let init = |z: bool| {
            if z {
                m.island_length / total
            } else {
                m.background_length / total
            }
        };
        let em = |z: bool, i: usize| -> f64 {
            if i == 0 {
                return 1.0;
            }
            let (a, b) = (CODE[seq[i - 1] as usize], CODE[seq[i] as usize]);
            if a == 4 || b == 4 {
                return 1.0;
            }
            let tab = if z { &m.island } else { &m.background };
            tab[a as usize][b as usize]
        };
        let mut lp = 0.0;
        for seg in segs {
            for i in seg.clone() {
                let z = path[i - segs[0].start];
                let tr = if i == seg.start {
                    init(z)
                } else {
                    t(path[i - 1 - segs[0].start], z)
                };
                lp += tr.ln() + em(z, i).ln();
            }
        }
        lp
    }

    /// All state paths of a segment (true = island).
    fn paths(n: usize) -> impl Iterator<Item = Vec<bool>> {
        (0u32..1 << n).map(move |bits| (0..n).map(|i| bits >> i & 1 == 1).collect())
    }

    fn runs_of(path: &[bool], offset: usize) -> Vec<Range<usize>> {
        let mut out = Vec::new();
        let mut i = 0;
        while i < path.len() {
            if path[i] {
                let s = i;
                while i < path.len() && path[i] {
                    i += 1;
                }
                out.push(offset + s..offset + i);
            } else {
                i += 1;
            }
        }
        out
    }

    fn short_dna(max: usize) -> impl Strategy<Value = Vec<u8>> {
        proptest::collection::vec(
            prop_oneof![3 => Just(b'C'), 3 => Just(b'G'), 2 => Just(b'A'), 2 => Just(b'T'), 1 => Just(b'N')],
            1..max,
        )
    }

    #[test]
    fn durbin_tables_are_normalized_and_valid() {
        let m = HmmModel::durbin();
        m.validate().unwrap();
        // The printed C row of the + table sums to 1.001.
        assert!((m.island[1][0] - 0.171 / 1.001).abs() < 1e-15);
        assert_eq!(m.background[1][2], 0.078);
        let bad = HmmModel {
            island_length: 1.0,
            ..m
        };
        assert!(bad.validate().is_err());
        let mut zero = m;
        zero.background[0] = [0.0, 0.5, 0.25, 0.25];
        assert!(zero.validate().is_err());
    }

    #[test]
    fn segments_split_at_long_n_runs() {
        assert_eq!(segments(b"", 2), vec![]);
        assert_eq!(segments(b"NNN", 2), vec![]);
        assert_eq!(segments(b"NN", 2), vec![0..2]);
        assert_eq!(segments(b"ACNNNGT", 2), vec![0..2, 5..7]);
        assert_eq!(segments(b"ACNNGT", 2), vec![0..6]);
        assert_eq!(segments(b"NNNACNNNN", 2), vec![3..5]);
    }

    #[test]
    fn finds_a_planted_island() {
        // 3 kb of CpG-poor sequence around 600 bp of CpG-rich sequence.
        let mut seq = b"ATTGACATTCAGAT".repeat(200);
        seq.extend(b"GCGCACGGCGTCCG".repeat(43));
        seq.extend(b"TTAGACATGAATCA".repeat(200));
        let det = HmmDetector::new(HmmParams::default()).unwrap();
        let out = det.detect(&ContigView::whole("t", &seq)).unwrap();
        assert_eq!(out.islands.len(), 1);
        let isl = out.islands[0];
        assert!(
            isl.start.abs_diff(2800) < 10 && isl.end.abs_diff(3402) < 10,
            "{isl:?}"
        );
        assert!(isl.score.unwrap() > 100.0);
        let post = HmmDetector::new(HmmParams {
            decode: Decode::Posterior,
            track: true,
            ..HmmParams::default()
        })
        .unwrap()
        .detect(&ContigView::whole("t", &seq))
        .unwrap();
        assert_eq!(post.islands.len(), 1);
        let p = post.islands[0];
        assert!(
            p.start.abs_diff(2800) < 10 && p.end.abs_diff(3402) < 10,
            "{p:?}"
        );
        assert!(p.score.unwrap() > 0.5 && p.score.unwrap() <= 1.0);
        let Some(ScoreTrack::Runs(runs)) = post.track else {
            panic!("no track")
        };
        assert_eq!(runs.first().unwrap().start, 0);
        assert_eq!(runs.last().unwrap().end, seq.len() as u64);
        assert!(
            runs.windows(2)
                .all(|w| w[0].end == w[1].start && w[0].value.to_bits() != w[1].value.to_bits())
        );
    }

    #[test]
    fn supervised_counts_by_hand() {
        // Island [2, 5) in ACGCGTA: states B B I I I B B.
        let k = count_labelled(b"ACGCGTA", &[(2, 5)], 10);
        assert_eq!(
            (
                k.island_stay,
                k.island_leave,
                k.background_stay,
                k.background_leave
            ),
            (2.0, 1.0, 2.0, 1.0)
        );
        // Dinucleotides under the state of their second base: CG GC CG in
        // the island; AC GT TA in the background.
        assert_eq!(k.island[1][2], 2.0);
        assert_eq!(k.island[2][1], 1.0);
        assert_eq!(
            k.background[0][1] + k.background[2][3] + k.background[3][0],
            3.0
        );
        let m = k.model(1.0).unwrap();
        assert!((m.island_length - 5.0 / 2.0).abs() < 1e-12);
        assert!((m.island[1][2] - 3.0 / 6.0).abs() < 1e-12);
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(256))]

        /// Viterbi finds a path of maximal joint probability (checked by
        /// enumerating every path), and its islands are that path's island
        /// runs when the maximum is unique.
        #[test]
        fn viterbi_is_the_most_probable_path(seq in short_dna(12), li in 2.0f64..20.0, lb in 2.0f64..20.0, break_n in 0u64..3) {
            let m = small_model(li, lb);
            let c = Compiled::new(&m);
            let segs = segments(&seq, break_n);
            for seg in &segs {
                let mut scored: Vec<(f64, Vec<bool>)> = paths(seg.len())
                    .map(|p| (path_log_prob(&m, &seq, &p, std::slice::from_ref(seg)), p))
                    .collect();
                scored.sort_by(|a, b| b.0.total_cmp(&a.0));
                let got = c.viterbi(&seq, seg.clone());
                let mut path = vec![false; seg.len()];
                for r in &got {
                    path[r.start - seg.start..r.end - seg.start].fill(true);
                }
                let lp = path_log_prob(&m, &seq, &path, std::slice::from_ref(seg));
                prop_assert!((lp - scored[0].0).abs() < 1e-9, "{lp} vs {}", scored[0].0);
                if scored.len() == 1 || scored[0].0 - scored[1].0 > 1e-9 {
                    prop_assert_eq!(got, runs_of(&scored[0].1, seg.start));
                }
            }
        }

        /// Posterior probabilities equal the brute-force marginals, and the
        /// log-likelihood equals the log of the summed path probabilities.
        #[test]
        fn posterior_matches_enumeration(seq in short_dna(11), li in 2.0f64..20.0, lb in 2.0f64..20.0, grid in 1usize..5) {
            let m = small_model(li, lb);
            let c = Compiled::new(&m);
            let seg = 0..seq.len();
            let blocks: Vec<Range<usize>> = pieces(seq.len(), grid as u64);
            let cp = c.checkpoints(&seq, &seg, &blocks, false);
            let mut post = vec![0.0; seq.len()];
            let mut fs = Vec::new();
            for k in 0..blocks.len() {
                c.block(&seq, &blocks, &cp, k, &mut fs, |i, f, b, _| {
                    post[i] = f[0] * b[0] / (f[0] * b[0] + f[1] * b[1]);
                });
            }
            let all: Vec<(f64, Vec<bool>)> = paths(seq.len())
                .map(|p| (path_log_prob(&m, &seq, &p, std::slice::from_ref(&seg)).exp(), p))
                .collect();
            let z: f64 = all.iter().map(|a| a.0).sum();
            prop_assert!((cp.log_likelihood - z.ln()).abs() < 1e-9);
            for i in 0..seq.len() {
                let want: f64 = all.iter().filter(|a| a.1[i]).map(|a| a.0).sum::<f64>() / z;
                prop_assert!((post[i] - want).abs() < 1e-9, "position {i}: {} vs {want}", post[i]);
            }
        }

        /// Expected counts equal brute-force expectations over all paths.
        #[test]
        fn expected_counts_match_enumeration(seq in short_dna(10), li in 2.0f64..20.0, lb in 2.0f64..20.0, grid in 1usize..5) {
            let m = small_model(li, lb);
            let c = Compiled::new(&m);
            let (got, _) = c.expected_counts(&seq, 0..seq.len(), grid, false);
            let seg = 0..seq.len();
            let mut want = HmmCounts::default();
            let mut z = 0.0;
            for p in paths(seq.len()) {
                let w = path_log_prob(&m, &seq, &p, std::slice::from_ref(&seg)).exp();
                z += w;
                let isl: Vec<(u64, u64)> = runs_of(&p, 0).iter().map(|r| (r.start as u64, r.end as u64)).collect();
                let mut k = count_labelled(&seq, &isl, u64::MAX);
                let scale = |x: &mut f64| *x *= w;
                k.island.iter_mut().flatten().for_each(scale);
                k.background.iter_mut().flatten().for_each(scale);
                for x in [&mut k.island_stay, &mut k.island_leave, &mut k.background_stay, &mut k.background_leave] {
                    *x *= w;
                }
                want.merge(&k);
            }
            let close = |a: f64, b: f64| (a - b / z).abs() < 1e-9;
            for r in 0..4 {
                for col in 0..4 {
                    prop_assert!(close(got.island[r][col], want.island[r][col]));
                    prop_assert!(close(got.background[r][col], want.background[r][col]));
                }
            }
            prop_assert!(close(got.island_stay, want.island_stay));
            prop_assert!(close(got.island_leave, want.island_leave));
            prop_assert!(close(got.background_stay, want.background_stay));
            prop_assert!(close(got.background_leave, want.background_leave));
        }

        /// Posterior results (islands, scores, track) are bit-identical for
        /// every block grid, sequential or parallel, and the track is the
        /// rounded per-position posterior.
        #[test]
        fn posterior_is_identical_for_every_grid(seq in mosaic(), grid in 1usize..50, min_post in 0.05f64..1.0, parallel in any::<bool>()) {
            let c = Compiled::new(&small_model(30.0, 200.0));
            let seg = 0..seq.len();
            let whole = c.posterior(&seq, seg.clone(), usize::MAX, min_post, 1e4, false);
            let split = c.posterior(&seq, seg.clone(), grid, min_post, 1e4, parallel);
            prop_assert_eq!(format!("{:?}", split.runs), format!("{:?}", whole.runs));
            // Island sums are added block by block: equal up to rounding.
            prop_assert_eq!(split.islands.len(), whole.islands.len());
            for (a, b) in split.islands.iter().zip(&whole.islands) {
                prop_assert_eq!((a.0, a.1), (b.0, b.1));
                prop_assert!((a.2 - b.2).abs() < 1e-9);
            }
            // Same grid: bit-identical either way.
            let again = c.posterior(&seq, seg, grid, min_post, 1e4, !parallel);
            prop_assert_eq!(format!("{:?}", again.islands), format!("{:?}", split.islands));
            let covered: u64 = whole.runs.iter().map(|r| r.end - r.start).sum();
            prop_assert_eq!(covered, seq.len() as u64);
        }

        /// The detector's output is the same for every chunk size and
        /// satisfies the output invariants.
        #[test]
        fn chunked_equals_whole(seq in mosaic(), chunk in 1u64..64, posterior in any::<bool>(), break_n in 0u64..40) {
            let det = HmmDetector::new(HmmParams {
                model: small_model(30.0, 200.0),
                decode: if posterior { Decode::Posterior } else { Decode::Viterbi },
                break_n,
                track: true,
                ..HmmParams::default()
            })
            .unwrap();
            let view = ContigView::whole("t", &seq);
            let whole = det.detect(&view).unwrap();
            prop_assert!(islands_are_valid(&whole.islands, seq.len() as u64));
            prop_assert_eq!(format!("{:?}", det.detect_chunked(&view, chunk).unwrap()), format!("{whole:?}"));
        }

        /// Expected counts are the same for every chunk size.
        #[test]
        fn expected_counts_ignore_chunking(seq in mosaic(), chunk in 1u64..64) {
            let m = small_model(30.0, 200.0);
            let a = m.expected_counts(&seq, 5, 0).unwrap();
            let b = m.expected_counts(&seq, 5, chunk).unwrap();
            prop_assert_eq!(format!("{a:?}"), format!("{b:?}"));
        }
    }
}
