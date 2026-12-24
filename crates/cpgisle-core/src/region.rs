//! Feature model (DESIGN §5): islands, flanks and clusters with their
//! statistics, the output sort order, and deterministic ID assignment.

use std::fmt;

use smallvec::SmallVec;

use crate::measures::IslandMeasures;
use crate::stats::{Composition, ObsExpFormula};

/// Kind of a reported feature. The declaration order is the tie-breaking
/// order in output sorting (DESIGN §3).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FeatureKind {
    /// CpG island.
    Island,
    /// CpG shore (flank adjacent to an island).
    Shore,
    /// CpG shelf (flank beyond a shore).
    Shelf,
    /// Open sea (outside islands, shores and shelves).
    OpenSea,
    /// Group of nearby islands.
    Cluster,
}

impl FeatureKind {
    /// All kinds, in sort order.
    pub const ALL: [Self; 5] = [
        Self::Island,
        Self::Shore,
        Self::Shelf,
        Self::OpenSea,
        Self::Cluster,
    ];

    /// Name used in `kind` columns (`island`, `shore`, `shelf`, `open_sea`, `cluster`).
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Island => "island",
            Self::Shore => "shore",
            Self::Shelf => "shelf",
            Self::OpenSea => "open_sea",
            Self::Cluster => "cluster",
        }
    }

    /// Prefix of feature IDs (`cgi_000001`, `shore_000001`, …).
    pub fn id_prefix(self) -> &'static str {
        match self {
            Self::Island => "cgi",
            Self::Shore => "shore",
            Self::Shelf => "shelf",
            Self::OpenSea => "opensea",
            Self::Cluster => "cluster",
        }
    }

    fn index(self) -> usize {
        self as usize
    }
}

/// Side of a flank relative to its island: north = lower coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Side {
    /// Lower-coordinate side.
    North,
    /// Higher-coordinate side.
    South,
}

impl Side {
    /// `north` or `south`.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::North => "north",
            Self::South => "south",
        }
    }
}

/// Statistics of a region, always recomputed from the sequence by
/// [`IslandStats::compute`], the single source of truth (invariant 4).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IslandStats {
    /// `end - start` (N included).
    pub length: u64,
    /// CpG dinucleotides with both bases inside.
    pub cpg: u64,
    /// Number of `C`.
    pub c: u64,
    /// Number of `G`.
    pub g: u64,
    /// Number of `N`.
    pub n: u64,
    /// `(c + g) / length`.
    pub gc_fraction: f64,
    /// `2 * cpg / length` (UCSC `perCpg` / 100).
    pub cpg_fraction: f64,
    /// Observed/expected CpG ratio per the chosen formula.
    pub obs_exp: f64,
}

impl IslandStats {
    /// Count statistics of `seq[start..end]` (coordinates relative to `seq`).
    ///
    /// # Panics
    /// If `start > end` or `end > seq.len()`.
    pub fn compute(seq: &[u8], start: u64, end: u64, formula: ObsExpFormula) -> Self {
        Self::compute_chunked(seq, start, end, formula, 0)
    }

    /// [`Self::compute`] with the bases counted in parallel pieces of
    /// `chunk_size` (`0` = one piece); identical result.
    ///
    /// # Panics
    /// If `start > end` or `end > seq.len()`.
    pub fn compute_chunked(
        seq: &[u8],
        start: u64,
        end: u64,
        formula: ObsExpFormula,
        chunk_size: u64,
    ) -> Self {
        let region = &seq[to_usize(start)..to_usize(end)];
        Self::from_composition(&Composition::count_chunked(region, chunk_size), formula)
    }

    /// Derive statistics from raw counts.
    #[allow(clippy::cast_precision_loss)] // counts are far below 2^52
    pub fn from_composition(k: &Composition, formula: ObsExpFormula) -> Self {
        let len = k.length as f64;
        let (gc_fraction, cpg_fraction) = if k.length == 0 {
            (0.0, 0.0)
        } else {
            ((k.c + k.g) as f64 / len, 2.0 * k.cpg as f64 / len)
        };
        Self {
            length: k.length,
            cpg: k.cpg,
            c: k.c,
            g: k.g,
            n: k.n,
            gc_fraction,
            cpg_fraction,
            obs_exp: formula.compute(k.length, k.c, k.g, k.cpg),
        }
    }
}

/// One reported feature, in contig coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct Feature {
    /// Index into the run's contig table (input order).
    pub contig_idx: u32,
    /// Start (0-based, inclusive).
    pub start: u64,
    /// End (exclusive).
    pub end: u64,
    /// Feature kind.
    pub kind: FeatureKind,
    /// Side, for shores and shelves.
    pub side: Option<Side>,
    /// Island indices (within the contig) this flank/cluster derives from.
    pub parents: SmallVec<[u32; 2]>,
    /// Number of member islands (clusters).
    pub members: u32,
    /// Sequence statistics (islands; optionally other kinds).
    pub stats: Option<IslandStats>,
    /// Algorithm score (UCSC segment score, −log10 p, mean posterior).
    pub score: Option<f64>,
    /// p-value (CpGcluster).
    pub p_value: Option<f64>,
    /// Quality measures (islands, when requested).
    pub measures: IslandMeasures,
    /// Name of the detector that produced the islands.
    pub algorithm: &'static str,
}

impl Feature {
    /// Output sort key: contig order → start → end → kind (invariant 7).
    pub fn sort_key(&self) -> (u32, u64, u64, FeatureKind) {
        (self.contig_idx, self.start, self.end, self.kind)
    }
}

/// Sort features into output order.
pub fn sort_features(features: &mut [Feature]) {
    features.sort_by_key(Feature::sort_key);
}

/// A deterministic feature identifier such as `cgi_000001`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct FeatureId {
    /// Kind (selects the prefix).
    pub kind: FeatureKind,
    /// 1-based ordinal within the kind, over the whole run.
    pub ordinal: u64,
}

impl fmt::Display for FeatureId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}_{:06}", self.kind.id_prefix(), self.ordinal)
    }
}

/// IDs of a feature and of its parent islands.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FeatureLabels {
    /// The feature's own ID.
    pub id: FeatureId,
    /// IDs of the parent islands.
    pub parents: SmallVec<[FeatureId; 2]>,
}

/// Assigns run-wide feature IDs. Used only by the collector, after features
/// are in output order, so IDs do not depend on scheduling (invariant 6).
#[derive(Debug, Clone, Default)]
pub struct IdAssigner {
    next: [u64; FeatureKind::ALL.len()],
}

impl IdAssigner {
    /// Create an assigner with all counters at zero.
    pub fn new() -> Self {
        Self::default()
    }

    /// Label the (sorted) features of one contig. Contigs must be passed in
    /// output order.
    pub fn assign(&mut self, features: &[Feature]) -> Vec<FeatureLabels> {
        let island_base = self.next[FeatureKind::Island.index()];
        features
            .iter()
            .map(|f| {
                let slot = &mut self.next[f.kind.index()];
                *slot += 1;
                FeatureLabels {
                    id: FeatureId {
                        kind: f.kind,
                        ordinal: *slot,
                    },
                    parents: f
                        .parents
                        .iter()
                        .map(|&p| FeatureId {
                            kind: FeatureKind::Island,
                            ordinal: island_base + u64::from(p) + 1,
                        })
                        .collect(),
                }
            })
            .collect()
    }
}

/// Convert a coordinate to an index. Coordinates always originate from
/// in-memory sequence lengths, so this cannot fail on supported platforms.
///
/// # Panics
/// If `x` does not fit in `usize`.
#[inline]
pub fn to_usize(x: u64) -> usize {
    usize::try_from(x).expect("coordinate exceeds address space")
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;
    use smallvec::smallvec;

    fn feat(contig_idx: u32, start: u64, end: u64, kind: FeatureKind) -> Feature {
        Feature {
            contig_idx,
            start,
            end,
            kind,
            side: None,
            parents: SmallVec::new(),
            members: 0,
            stats: None,
            score: None,
            p_value: None,
            measures: IslandMeasures::default(),
            algorithm: "test",
        }
    }

    #[test]
    fn stats_hand_computed() {
        //            0123456789
        let seq = b"AACGCGTTNG";
        let s = IslandStats::compute(seq, 2, 10, ObsExpFormula::Ggf);
        assert_eq!((s.length, s.cpg, s.c, s.g, s.n), (8, 2, 2, 3, 1));
        assert!((s.gc_fraction - 5.0 / 8.0).abs() < 1e-12);
        assert!((s.cpg_fraction - 4.0 / 8.0).abs() < 1e-12);
        assert!((s.obs_exp - 2.0 * 8.0 / 6.0).abs() < 1e-12);
        // A CpG is inside only if both bases are: [3, 5) contains G C, no CpG.
        assert_eq!(IslandStats::compute(seq, 3, 5, ObsExpFormula::Ggf).cpg, 0);
        assert_eq!(IslandStats::compute(seq, 2, 4, ObsExpFormula::Ggf).cpg, 1);
    }

    proptest! {
        #[test]
        #[allow(clippy::naive_bytecount)] // deliberately simple reference
        fn stats_match_brute_force(
            seq in proptest::collection::vec(prop_oneof![Just(b'A'), Just(b'C'), Just(b'G'), Just(b'T'), Just(b'N')], 0..300),
            a in 0usize..300, b in 0usize..300,
        ) {
            let (s, e) = (a.min(b).min(seq.len()), a.max(b).min(seq.len()));
            let st = IslandStats::compute(&seq, s as u64, e as u64, ObsExpFormula::Ggf);
            let cnt = |x: u8| seq[s..e].iter().filter(|&&y| y == x).count() as u64;
            let cpg = (s..e.saturating_sub(1)).filter(|&i| seq[i] == b'C' && seq[i + 1] == b'G').count() as u64;
            prop_assert_eq!(st.length, (e - s) as u64);
            prop_assert_eq!(st.c, cnt(b'C'));
            prop_assert_eq!(st.g, cnt(b'G'));
            prop_assert_eq!(st.n, cnt(b'N'));
            prop_assert_eq!(st.cpg, cpg);
        }
    }

    #[test]
    fn sort_order() {
        let mut v = vec![
            feat(1, 0, 10, FeatureKind::Island),
            feat(0, 5, 10, FeatureKind::Shore),
            feat(0, 5, 10, FeatureKind::Island),
            feat(0, 5, 8, FeatureKind::Cluster),
            feat(0, 1, 100, FeatureKind::Shelf),
        ];
        sort_features(&mut v);
        let keys: Vec<_> = v
            .iter()
            .map(|f| (f.contig_idx, f.start, f.end, f.kind))
            .collect();
        assert_eq!(
            keys,
            vec![
                (0, 1, 100, FeatureKind::Shelf),
                (0, 5, 8, FeatureKind::Cluster),
                (0, 5, 10, FeatureKind::Island),
                (0, 5, 10, FeatureKind::Shore),
                (1, 0, 10, FeatureKind::Island),
            ]
        );
    }

    #[test]
    fn ids_are_run_wide_and_parents_resolve() {
        let mut ids = IdAssigner::new();
        let c0 = vec![
            feat(0, 0, 10, FeatureKind::Island),
            feat(0, 20, 30, FeatureKind::Island),
        ];
        let l0 = ids.assign(&c0);
        assert_eq!(l0[1].id.to_string(), "cgi_000002");

        let mut shore = feat(1, 0, 5, FeatureKind::Shore);
        shore.parents = smallvec![0, 1];
        let c1 = vec![
            shore,
            feat(1, 5, 10, FeatureKind::Island),
            feat(1, 50, 60, FeatureKind::Island),
        ];
        let l1 = ids.assign(&c1);
        assert_eq!(l1[0].id.to_string(), "shore_000001");
        let parents: Vec<String> = l1[0].parents.iter().map(ToString::to_string).collect();
        assert_eq!(parents, vec!["cgi_000003", "cgi_000004"]);
        assert_eq!(l1[2].id.to_string(), "cgi_000004");
    }

    #[test]
    fn id_widens_past_six_digits() {
        let id = FeatureId {
            kind: FeatureKind::Cluster,
            ordinal: 1_234_567,
        };
        assert_eq!(id.to_string(), "cluster_1234567");
    }
}
