//! Composition counting and observed/expected CpG formulas (DESIGN §5).

/// Formula for the observed/expected CpG ratio.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ObsExpFormula {
    /// `cpg * length / (c * g)` — Gardiner-Garden & Frommer 1987 (used by UCSC).
    #[default]
    Ggf,
    /// `cpg / (((c + g) / 2)^2 / length)` — Saxonov, Berg & Brutlag 2006.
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

    /// Add another region's counts (CpGs spanning the junction are not added).
    pub fn merge(&mut self, other: &Self) {
        self.length += other.length;
        self.c += other.c;
        self.g += other.g;
        self.n += other.n;
        self.cpg += other.cpg;
    }
}

/// Composition of one contig, as gathered by the genome-stats pre-pass.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ContigStats {
    /// Contig name.
    pub name: String,
    /// Base and CpG counts over the whole contig.
    pub composition: Composition,
}

/// Genome-wide statistics for detectors that need them (`needs_genome_stats`).
///
/// Mergeable: per-contig stats are computed in parallel and folded in input
/// order. The CpG distance histogram used by `cpgcluster` is added in M3.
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
        self.per_contig.push(contig);
    }

    /// Fold `other` (covering later contigs) into `self`.
    pub fn merge(&mut self, other: Self) {
        self.total_len += other.total_len;
        self.n += other.n;
        self.c += other.c;
        self.g += other.g;
        self.cpg += other.cpg;
        self.per_contig.extend(other.per_contig);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
        let mk = |name: &str, s: &[u8]| ContigStats {
            name: name.into(),
            composition: Composition::count(s),
        };
        let mut a = GenomeStats::default();
        a.push(mk("a", b"CG"));
        let mut b = GenomeStats::default();
        b.push(mk("b", b"CGCG"));
        a.merge(b);
        assert_eq!(a.cpg, 3);
        assert_eq!(a.total_len, 6);
        assert_eq!(a.per_contig.len(), 2);
    }
}
