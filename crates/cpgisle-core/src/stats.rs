//! Composition counting and observed/expected CpG formulas (DESIGN §5).

use std::ops::Range;

use crate::chunk::{map_pieces, pieces};

/// Formula for the observed/expected CpG ratio.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ObsExpFormula {
    /// `cpg * length / (c * g)`: Gardiner-Garden & Frommer 1987 (used by UCSC).
    #[default]
    Ggf,
    /// `cpg / (((c + g) / 2)^2 / length)`: Saxonov, Berg & Brutlag 2006.
    Saxonov,
}

impl ObsExpFormula {
    /// Observed/expected ratio for a region; `0.0` when the expected count is 0.
    ///
    /// Both formulas are evaluated as one division of exact integer products
    /// (`cpg·L / (c·g)` and `4·cpg·L / (c+g)²`), so the result is the correctly
    /// rounded double of the exact rational value. A ratio of exactly 3/5 is
    /// therefore *not* `> 0.6`.
    #[allow(clippy::cast_precision_loss)] // exact below 2^53, correctly rounded above
    pub fn compute(self, length: u64, c: u64, g: u64, cpg: u64) -> f64 {
        let (num, den) = match self {
            Self::Ggf => (
                u128::from(cpg) * u128::from(length),
                u128::from(c) * u128::from(g),
            ),
            Self::Saxonov => (
                4 * u128::from(cpg) * u128::from(length),
                u128::from(c + g) * u128::from(c + g),
            ),
        };
        if den == 0 {
            0.0
        } else {
            num as f64 / den as f64
        }
    }
}

/// Raw base and CpG counts of a region.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Composition {
    /// Region length (`end - start`, N included).
    pub length: u64,
    /// Number of `C`.
    pub c: u64,
    /// Number of `G`.
    pub g: u64,
    /// Number of `N`.
    pub n: u64,
    /// CpG dinucleotides with both bases inside the region.
    pub cpg: u64,
}

impl Composition {
    /// Count bases and CpGs of a normalized slice.
    pub fn count(seq: &[u8]) -> Self {
        let mut counts = [0u64; 256];
        let mut cpg = 0u64;
        let mut prev = 0u8;
        for &b in seq {
            counts[b as usize] += 1;
            cpg += u64::from(prev == b'C' && b == b'G');
            prev = b;
        }
        Self {
            length: seq.len() as u64,
            c: counts[b'C' as usize],
            g: counts[b'G' as usize],
            n: counts[b'N' as usize],
            cpg,
        }
    }

    /// [`Self::count`] over pieces of `chunk_size` bases in parallel
    /// (`0` = one piece), adding the CpGs that span piece boundaries.
    pub fn count_chunked(seq: &[u8], chunk_size: u64) -> Self {
        let parts = pieces(seq.len(), chunk_size);
        let counts = map_pieces(&parts, |r| Self::count(&seq[r]));
        let mut k = Self::default();
        for (r, part) in parts.iter().zip(&counts) {
            k.merge(part);
            k.cpg += u64::from(r.start > 0 && seq[r.start - 1] == b'C' && seq[r.start] == b'G');
        }
        k
    }

    /// Add another region's counts (CpGs spanning the junction are not added).
    pub fn merge(&mut self, other: &Self) {
        self.length += other.length;
        self.c += other.c;
        self.g += other.g;
        self.n += other.n;
        self.cpg += other.cpg;
    }

    /// Counts of `[left_start, right_end)` from the counts of
    /// `left = [left_start, left_end)` and `right = [right_start, right_end)`
    /// (`left_end ≤ right_start`): adds the gap between them and the CpGs
    /// spanning either junction. Costs `O(right_start − left_end)`.
    pub fn join(
        left: &Self,
        right: &Self,
        seq: &[u8],
        left_end: usize,
        right_start: usize,
    ) -> Self {
        let (a, b) = (left_end, right_start);
        debug_assert!(0 < a && a <= b && b < seq.len());
        let mut k = *left;
        k.merge(&Self::count(&seq[a..b]));
        k.merge(right);
        k.cpg += u64::from(seq[a - 1] == b'C' && seq[a] == b'G');
        k.cpg += u64::from(b > a && seq[b - 1] == b'C' && seq[b] == b'G');
        k
    }
}

/// Distribution of distances between neighbouring CpGs (CpGcluster,
/// ALGORITHMS §3): `d = x_{i+1} − x_i − 1` with `x` the positions of the C's.
/// Integer counts, so merging is exact and order-independent. The scanners
/// leave out distances with an `N` between the two CpGs (never measured).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct DistanceHistogram {
    /// Counts of distances below `SMALL`, indexed by distance.
    small: Vec<u64>,
    /// Counts of larger distances.
    large: std::collections::BTreeMap<u64, u64>,
    total: u64,
}

impl DistanceHistogram {
    const SMALL: u64 = 4096;

    /// Record one distance.
    pub fn add(&mut self, d: u64) {
        if d < Self::SMALL {
            let i = crate::region::to_usize(d);
            if self.small.len() <= i {
                self.small.resize(i + 1, 0);
            }
            self.small[i] += 1;
        } else {
            *self.large.entry(d).or_default() += 1;
        }
        self.total += 1;
    }

    /// Number of recorded distances.
    pub fn total(&self) -> u64 {
        self.total
    }

    /// Add `other`'s counts.
    pub fn merge(&mut self, other: &Self) {
        if self.small.len() < other.small.len() {
            self.small.resize(other.small.len(), 0);
        }
        for (a, b) in self.small.iter_mut().zip(&other.small) {
            *a += b;
        }
        for (&d, &n) in &other.large {
            *self.large.entry(d).or_default() += n;
        }
        self.total += other.total;
    }

    /// The `k`-th smallest distance (0-based).
    fn nth(&self, k: u64) -> u64 {
        let mut seen = 0;
        for (d, &n) in self.small.iter().enumerate() {
            seen += n;
            if seen > k {
                return d as u64;
            }
        }
        for (&d, &n) in &self.large {
            seen += n;
            if seen > k {
                return d;
            }
        }
        unreachable!("k < total")
    }

    /// `p`-th percentile (0–100) with linear interpolation between order
    /// statistics (the median of an even-sized list is the mean of the two
    /// middle values); `None` if empty.
    #[allow(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss
    )] // counts are far below 2^52; h is in [0, total-1]
    pub fn percentile(&self, p: f64) -> Option<f64> {
        if self.total == 0 {
            return None;
        }
        let h = (self.total - 1) as f64 * p.clamp(0.0, 100.0) / 100.0;
        let lo = h.floor() as u64;
        let a = self.nth(lo) as f64;
        if lo + 1 >= self.total {
            return Some(a);
        }
        let b = self.nth(lo + 1) as f64;
        Some(a + (h - h.floor()) * (b - a))
    }
}

/// Background CpG statistics for CpGcluster (ALGORITHMS §3): distance
/// histogram, CpG count `N_s` and independent dinucleotides `n_is`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CpgBackground {
    /// Distances between neighbouring CpGs without an `N` between them.
    pub distances: DistanceHistogram,
    /// CpG dinucleotides.
    pub cpg: u64,
    /// Dinucleotides without `N`, minus the forced non-CpG that follows each
    /// CpG.
    pub independent: u64,
}

impl CpgBackground {
    /// Scan a normalized sequence.
    pub fn scan(seq: &[u8]) -> Self {
        Self::scan_chunked(seq, 0)
    }

    /// [`Self::scan`] over pieces of `chunk_size` dinucleotide positions in
    /// parallel (`0` = one piece). Counts add up; the distance from the last
    /// CpG of the pieces so far to the first CpG of the next piece is added
    /// when they are merged (unless an `N` lies between them), so the result
    /// is identical.
    pub fn scan_chunked(seq: &[u8], chunk_size: u64) -> Self {
        let positions = seq.len().saturating_sub(1);
        let parts = map_pieces(&pieces(positions, chunk_size), |r| ScanPart::scan(seq, r));
        let mut bg = Self::default();
        let (mut valid, mut forced) = (0u64, 0u64);
        let (mut last_c, mut last_n): (Option<usize>, Option<usize>) = (None, None);
        for part in parts {
            if let (Some(prev), Some(first)) = (last_c, part.first_c) {
                let gap =
                    last_n.is_some_and(|j| j > prev) || part.first_n.is_some_and(|j| j < first);
                if !gap {
                    bg.distances.add((first - prev - 1) as u64);
                }
            }
            last_c = part.last_c.or(last_c);
            last_n = part.last_n.or(last_n);
            bg.distances.merge(&part.distances);
            bg.cpg += part.cpg;
            valid += part.valid;
            forced += part.forced;
        }
        bg.independent = valid - forced;
        bg
    }

    /// Add `other`'s counts.
    pub fn merge(&mut self, other: &Self) {
        self.distances.merge(&other.distances);
        self.cpg += other.cpg;
        self.independent += other.independent;
    }

    /// CpG success probability `p = N_s / n_is`; `None` without CpGs.
    #[allow(clippy::cast_precision_loss)] // counts are far below 2^52
    pub fn cpg_probability(&self) -> Option<f64> {
        (self.cpg > 0 && self.independent > 0).then_some(self.cpg as f64 / self.independent as f64)
    }
}

/// Background counts of the dinucleotide positions of one piece.
struct ScanPart {
    distances: DistanceHistogram,
    cpg: u64,
    /// Dinucleotides without `N`.
    valid: u64,
    /// CpGs followed by a base other than `N`.
    forced: u64,
    first_c: Option<usize>,
    last_c: Option<usize>,
    /// First and last `N` among the bases starting the piece's dinucleotides.
    first_n: Option<usize>,
    last_n: Option<usize>,
}

impl ScanPart {
    /// Count the dinucleotides starting at `positions` (the bases after them
    /// may lie outside the range).
    fn scan(seq: &[u8], positions: Range<usize>) -> Self {
        let mut distances = DistanceHistogram::default();
        // Counters in locals (not fields next to the histogram), so they
        // stay in registers.
        let (mut cpg, mut valid, mut forced) = (0u64, 0u64, 0u64);
        let (mut first_c, mut last_c) = (None, None::<usize>);
        let (mut first_n, mut last_n) = (None, None::<usize>);
        if !positions.is_empty() {
            let base = positions.start;
            for (j, w) in seq[base..=positions.end].windows(2).enumerate() {
                if w[0] == b'N' {
                    first_n.get_or_insert(base + j);
                    last_n = Some(base + j);
                }
                valid += u64::from(w[0] != b'N' && w[1] != b'N');
                if w == b"CG" {
                    let i = base + j;
                    cpg += 1;
                    forced += u64::from(seq.get(i + 2).is_some_and(|&b| b != b'N'));
                    // An N after the previous CpG lies between the two.
                    if let Some(prev) = last_c.filter(|&p| last_n.is_none_or(|n| n < p)) {
                        distances.add((i - prev - 1) as u64);
                    }
                    first_c.get_or_insert(i);
                    last_c = Some(i);
                }
            }
        }
        Self {
            distances,
            cpg,
            valid,
            forced,
            first_c,
            last_c,
            first_n,
            last_n,
        }
    }
}

/// Composition of one contig, as gathered by the genome-stats pre-pass.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ContigStats {
    /// Contig name.
    pub name: String,
    /// Base and CpG counts over the whole contig.
    pub composition: Composition,
    /// CpGcluster background over the whole contig.
    pub background: CpgBackground,
}

impl ContigStats {
    /// Count everything over a normalized sequence.
    pub fn compute(name: &str, seq: &[u8]) -> Self {
        Self::compute_chunked(name, seq, 0)
    }

    /// [`Self::compute`] over pieces of `chunk_size` bases in parallel
    /// (identical result).
    pub fn compute_chunked(name: &str, seq: &[u8], chunk_size: u64) -> Self {
        Self {
            name: name.to_owned(),
            composition: Composition::count_chunked(seq, chunk_size),
            background: CpgBackground::scan_chunked(seq, chunk_size),
        }
    }
}

/// Whole-sequence summary for `cpgisle stats` (DESIGN §11): fractions over the
/// non-N bases, so assembly gaps do not dilute them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CompositionSummary {
    /// Bases other than `N` (`length − n`).
    pub acgt: u64,
    /// `(C + G) / acgt`; `None` without ACGT bases.
    pub gc_fraction: Option<f64>,
    /// `CpG / acgt`; `None` without ACGT bases.
    pub cpg_fraction: Option<f64>,
    /// Obs/exp over the ACGT bases (`0.0` when C or G is absent); `None`
    /// without ACGT bases.
    pub obs_exp: Option<f64>,
    /// Median distance between neighbouring CpGs (CpGcluster's default
    /// threshold); `None` with fewer than two CpGs.
    pub median_cpg_distance: Option<f64>,
}

impl CompositionSummary {
    /// Summarize counts and CpG distances.
    #[allow(clippy::cast_precision_loss)] // counts are far below 2^52
    pub fn new(k: &Composition, distances: &DistanceHistogram, formula: ObsExpFormula) -> Self {
        let acgt = k.length - k.n;
        let frac = |x: u64| (acgt > 0).then_some(x as f64 / acgt as f64);
        Self {
            acgt,
            gc_fraction: frac(k.c + k.g),
            cpg_fraction: frac(k.cpg),
            obs_exp: (acgt > 0).then(|| formula.compute(acgt, k.c, k.g, k.cpg)),
            median_cpg_distance: distances.percentile(50.0),
        }
    }
}

/// Genome-wide statistics for detectors that need them (`needs_genome_stats`).
///
/// Mergeable: per-contig stats are computed in parallel and folded in input
/// order (all sums are integers, so the result does not depend on the order).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct GenomeStats {
    /// Total length of all contigs.
    pub total_len: u64,
    /// Total number of `N`.
    pub n: u64,
    /// Total number of `C`.
    pub c: u64,
    /// Total number of `G`.
    pub g: u64,
    /// Total number of CpG dinucleotides.
    pub cpg: u64,
    /// CpGcluster background over all contigs.
    pub background: CpgBackground,
    /// Per-contig statistics, in input order.
    pub per_contig: Vec<ContigStats>,
}

impl GenomeStats {
    /// Append the statistics of one more contig.
    pub fn push(&mut self, contig: ContigStats) {
        let k = &contig.composition;
        self.total_len += k.length;
        self.n += k.n;
        self.c += k.c;
        self.g += k.g;
        self.cpg += k.cpg;
        self.background.merge(&contig.background);
        self.per_contig.push(contig);
    }

    /// Base and CpG counts over all contigs (CpGs spanning two contigs do
    /// not exist).
    pub fn composition(&self) -> Composition {
        Composition {
            length: self.total_len,
            c: self.c,
            g: self.g,
            n: self.n,
            cpg: self.cpg,
        }
    }

    /// Fold `other` (covering later contigs) into `self`.
    pub fn merge(&mut self, other: Self) {
        self.total_len += other.total_len;
        self.n += other.n;
        self.c += other.c;
        self.g += other.g;
        self.cpg += other.cpg;
        self.background.merge(&other.background);
        self.per_contig.extend(other.per_contig);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn summary_uses_acgt_bases() {
        // 10 bp, 4 N: ACGT bases = 6 (C=2, G=2, CpG=2 at 1 and 8).
        let seq = b"ACGNNNNTCG";
        let k = Composition::count(seq);
        let bg = CpgBackground::scan(seq);
        let s = CompositionSummary::new(&k, &bg.distances, ObsExpFormula::Ggf);
        assert_eq!(s.acgt, 6);
        assert_eq!(s.gc_fraction, Some(4.0 / 6.0));
        assert_eq!(s.cpg_fraction, Some(2.0 / 6.0));
        assert_eq!(s.obs_exp, Some(2.0 * 6.0 / 4.0));
        // The only distance (8 − 1 − 1 = 6) crosses the N run: left out.
        assert_eq!(s.median_cpg_distance, None);
        let none = CompositionSummary::new(
            &Composition::count(b"NNN"),
            &DistanceHistogram::default(),
            ObsExpFormula::Ggf,
        );
        assert_eq!(
            (
                none.acgt,
                none.gc_fraction,
                none.obs_exp,
                none.median_cpg_distance
            ),
            (0, None, None, None)
        );
    }

    #[test]
    fn count_basic() {
        let c = Composition::count(b"ACGCGNNTCG");
        assert_eq!(
            c,
            Composition {
                length: 10,
                c: 3,
                g: 3,
                n: 2,
                cpg: 3
            }
        );
    }

    #[test]
    fn obs_exp_ggf() {
        // length 10, c=3, g=3, cpg=3 → 3*10/9
        let v = ObsExpFormula::Ggf.compute(10, 3, 3, 3);
        assert!((v - 30.0 / 9.0).abs() < 1e-12);
        assert!(ObsExpFormula::Ggf.compute(10, 0, 3, 0).abs() < f64::EPSILON);
    }

    #[test]
    fn obs_exp_saxonov() {
        // cpg / (((c+g)/2)^2 / L) = 3 / (9/10)
        let v = ObsExpFormula::Saxonov.compute(10, 3, 3, 3);
        assert!((v - 10.0 / 3.0).abs() < 1e-12);
        assert!(ObsExpFormula::Saxonov.compute(10, 0, 0, 0).abs() < f64::EPSILON);
    }

    #[test]
    fn obs_exp_exact_ratio() {
        // hg38 chr12:9569741-9570065: 26*324/(117*120) is exactly 3/5, so it
        // does not pass a strict `> 0.6` filter (UCSC keeps it because it
        // evaluates the ratio in single precision).
        assert!(ObsExpFormula::Ggf.compute(324, 117, 120, 26) <= 0.6);
        // hg38 chr22:32443223-32443459: exactly 0.885.
        assert!((ObsExpFormula::Ggf.compute(236, 80, 60, 18) - 0.885).abs() < f64::EPSILON);
        assert!(ObsExpFormula::Ggf.compute(10, 0, 3, 1).abs() < f64::EPSILON);
        // Large counts: the integer products exceed 2^53 without overflow.
        let big = 3_000_000_000;
        assert!((ObsExpFormula::Ggf.compute(4 * big, big, big, big) - 4.0).abs() < 1e-12);
        assert!((ObsExpFormula::Saxonov.compute(4 * big, big, big, big) - 4.0).abs() < 1e-12);
    }

    #[test]
    fn genome_stats_merge() {
        let mk = ContigStats::compute;
        let mut a = GenomeStats::default();
        a.push(mk("a", b"CG"));
        let mut b = GenomeStats::default();
        b.push(mk("b", b"CGCG"));
        a.merge(b);
        assert_eq!(a.cpg, 3);
        assert_eq!(a.total_len, 6);
        assert_eq!(a.per_contig.len(), 2);
        assert_eq!(a.background.cpg, 3);
        assert_eq!(a.background.distances.total(), 1);
    }

    #[test]
    fn cpg_background_counts() {
        // CpGs (C at) 0, 2, 7: distances 1 and 4.
        let bg = CpgBackground::scan(b"CGCGATACGNA");
        assert_eq!(bg.cpg, 3);
        assert_eq!(bg.distances.percentile(0.0), Some(1.0));
        assert_eq!(bg.distances.percentile(100.0), Some(4.0));
        assert_eq!(bg.distances.percentile(50.0), Some(2.5));
        // 10 dinucleotides, 2 contain N (GN, NA) → 8 valid; forced non-CpGs
        // after the CpGs at 0 and 2 (GC, GA); the one at 7 is followed by GN.
        assert_eq!(bg.independent, 8 - 2);
        assert_eq!(CpgBackground::scan(b"ATAT").cpg_probability(), None);
    }

    #[test]
    fn histogram_percentiles_and_merge() {
        let mut a = DistanceHistogram::default();
        for d in [5, 1, 9_000_000, 3] {
            a.add(d);
        }
        assert_eq!(a.percentile(50.0), Some(4.0));
        assert_eq!(a.percentile(100.0), Some(9_000_000.0));
        let mut b = DistanceHistogram::default();
        b.add(2);
        a.merge(&b);
        assert_eq!(a.total(), 5);
        assert_eq!(a.percentile(50.0), Some(3.0));
        assert_eq!(DistanceHistogram::default().percentile(50.0), None);
    }

    #[test]
    fn distances_across_n_are_left_out() {
        // CpGs at 0, 3, 9, 12: distances 2, 5 (across the N), 2.
        let bg = CpgBackground::scan(b"CGACGANAACGACG");
        assert_eq!(bg.cpg, 4);
        assert_eq!(bg.distances.total(), 2);
        assert_eq!(bg.distances.percentile(100.0), Some(2.0));
        // Same across every piece boundary.
        for chunk in 1..14 {
            assert_eq!(CpgBackground::scan_chunked(b"CGACGANAACGACG", chunk), bg);
        }
        // An N right before or after a CpG still lies between the two.
        assert_eq!(CpgBackground::scan(b"CGNCG").distances.total(), 0);
        assert_eq!(CpgBackground::scan(b"CGCGNNCGCG").distances.total(), 2);
    }

    proptest::proptest! {
        #![proptest_config(proptest::prelude::ProptestConfig::with_cases(512))]

        /// The distance histogram holds exactly the distances between
        /// neighbouring CpGs with no N between them (brute force).
        #[test]
        fn distances_match_brute_force(seq in crate::chunk::mosaic()) {
            let xs: Vec<usize> = (0..seq.len().saturating_sub(1))
                .filter(|&i| &seq[i..i + 2] == b"CG")
                .collect();
            let mut want = DistanceHistogram::default();
            for w in xs.windows(2) {
                if !seq[w[0]..w[1]].contains(&b'N') {
                    want.add((w[1] - w[0] - 1) as u64);
                }
            }
            proptest::prop_assert_eq!(CpgBackground::scan(&seq).distances, want);
        }

        /// Chunked counting equals whole-sequence counting.
        #[test]
        fn chunked_counts_equal_whole(seq in crate::chunk::mosaic(), chunk in 1u64..50) {
            proptest::prop_assert_eq!(Composition::count_chunked(&seq, chunk), Composition::count(&seq));
            proptest::prop_assert_eq!(
                ContigStats::compute_chunked("t", &seq, chunk),
                ContigStats::compute("t", &seq)
            );
        }
    }
}
