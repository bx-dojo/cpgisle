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
    #[allow(clippy::cast_precision_loss)] // counts are far below 2^52
    pub fn compute(self, length: u64, c: u64, g: u64, cpg: u64) -> f64 {
        match self {
            Self::Ggf => {
                if c == 0 || g == 0 {
                    0.0
                } else {
                    (cpg as f64 * length as f64) / (c as f64 * g as f64)
                }
            }
            Self::Saxonov => {
                if c + g == 0 || length == 0 {
                    0.0
                } else {
                    let half = (c + g) as f64 / 2.0;
                    cpg as f64 / (half * half / length as f64)
                }
            }
        }
    }
}

/// Gardiner-Garden & Frommer obs/exp evaluated in single precision as
/// `cpg / ((c * g) / length)` — the arithmetic behind the UCSC `cpgIslandExt`
/// values (reproduces every published hg38 `obsExp` and the islands kept at an
/// exact ratio of 0.6; ALGORITHMS §1). Used by the `ucsc` detector's filter
/// and the `ucsc` writer; reported statistics use [`ObsExpFormula::compute`].
/// Returns 0 when `c` or `g` is 0.
#[allow(clippy::cast_precision_loss)] // single precision is the point
pub fn ggf_obs_exp_f32(cpg: u64, length: u64, c: u64, g: u64) -> f32 {
    if c == 0 || g == 0 {
        return 0.0;
    }
    let expected = (c as f32 * g as f32) / length as f32;
    cpg as f32 / expected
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
    fn obs_exp_ggf_single_precision() {
        // hg38 chr12:9569741-9570065: exact ratio 26*324/(117*120) = 0.6.
        let exact = ObsExpFormula::Ggf.compute(324, 117, 120, 26);
        assert!(exact <= 0.6);
        assert!(f64::from(ggf_obs_exp_f32(26, 324, 117, 120)) > 0.6);
        assert!(ggf_obs_exp_f32(1, 10, 0, 3).abs() < f32::EPSILON);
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
