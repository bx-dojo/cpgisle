//! Per-contig pipeline (DESIGN §7): detect → merge → statistics → flanks →
//! clusters → sorted features.

use rayon::prelude::*;
use smallvec::SmallVec;

use crate::annotate::{
    ClusterParams, FlankParams, MergeParams, Region, clusters, flanks, merge_islands,
};
use crate::detect::{Detector, Evaluator, RawIsland, ScoreTrack};
use crate::error::CoreError;
use crate::interval::Interval;
use crate::measures::{IslandMeasures, MeasureSet, flank_contrast};
use crate::region::{Feature, FeatureKind, IslandStats, sort_features};
use crate::seq::ContigView;
use crate::stats::ObsExpFormula;

/// Options of the per-contig pipeline.
#[derive(Debug, Clone, Copy, Default)]
pub struct PipelineOptions {
    /// Obs/exp formula for reported statistics.
    pub formula: ObsExpFormula,
    /// Merge nearby islands (`--merge-gap`, `--merge-refilter`).
    pub merge: Option<MergeParams>,
    /// Shores, shelves and open sea.
    pub flanks: FlankParams,
    /// Island clusters (`--cluster-gap`, `--cluster-min-members`).
    pub cluster: Option<ClusterParams>,
    /// Island measures (`--measures`). The pipeline computes the flank
    /// contrast; the k-mer copy numbers need the whole input and are set by
    /// the runner (DESIGN §8.6).
    pub measures: MeasureSet,
    /// Split the work on a contig into pieces of this many positions run in
    /// parallel (`--chunk-size`, DESIGN §8.4; `0` = no split). Performance
    /// only: results are identical for every value.
    pub chunk_size: u64,
}

impl PipelineOptions {
    /// Whether anything is derived from the islands: flanks, open sea or
    /// clusters.
    pub fn annotates(&self) -> bool {
        self.flanks.shores || self.flanks.shelves || self.flanks.open_sea || self.cluster.is_some()
    }

    /// These options without flanks, open sea and clusters, which
    /// [`annotate_islands`] can add later.
    #[must_use]
    pub fn islands_only(self) -> Self {
        Self {
            flanks: FlankParams::default(),
            cluster: None,
            ..self
        }
    }
}

/// Features (and optional track) of one contig, in output order.
#[derive(Debug, Clone, Default)]
pub struct ContigResult {
    /// Sorted features, coordinates in contig space.
    pub features: Vec<Feature>,
    /// Score track, if the detector produced one.
    pub track: Option<ScoreTrack>,
}

/// Run detection and post-processing on one contig.
///
/// # Errors
/// Propagates detector errors.
pub fn process_contig(
    view: &ContigView,
    contig_idx: u32,
    detector: &dyn Detector,
    opts: &PipelineOptions,
) -> Result<ContigResult, CoreError> {
    let out = detector.detect_chunked(view, opts.chunk_size)?;
    let eval = opts.merge.is_some().then(|| detector.evaluator(view.seq));
    let target = Target {
        contig_idx,
        len: view.seq.len() as u64,
        seq: Some(view.seq),
        algorithm: detector.name(),
    };
    // Coordinates are relative to the view until here (chunking, M6).
    let mut features = annotate_contig(&target, &out.islands, eval.as_ref(), opts);
    for f in &mut features {
        f.start += view.offset;
        f.end += view.offset;
    }
    Ok(ContigResult {
        features,
        track: out.track.map(|t| t.shifted(view.offset)),
    })
}

/// The contig being annotated.
#[derive(Debug, Clone, Copy)]
pub struct Target<'a> {
    /// Index into the run's contig table.
    pub contig_idx: u32,
    /// Contig length (bp).
    pub len: u64,
    /// Normalized sequence, if known; without it features have no statistics.
    pub seq: Option<&'a [u8]>,
    /// Name of the algorithm that produced the islands.
    pub algorithm: &'static str,
}

/// Merge, flank and cluster `islands` (sorted by start; non-overlapping
/// unless `opts.merge` is set) of one contig, and return all features in
/// output order. `eval` rescores merged islands (and is needed for
/// `refilter`); without it merged islands have no score.
pub fn annotate_contig(
    target: &Target,
    islands: &[RawIsland],
    eval: Option<&Evaluator<'_>>,
    opts: &PipelineOptions,
) -> Vec<Feature> {
    let merged;
    let islands = match opts.merge {
        Some(p) => {
            merged = merge_islands(islands, p, target.seq, eval);
            &merged[..]
        }
        None => islands,
    };
    debug_assert!(crate::detect::islands_are_valid(islands, target.len));
    let mut features: Vec<Feature> = islands
        .iter()
        .map(|isl| Feature {
            contig_idx: target.contig_idx,
            start: isl.start,
            end: isl.end,
            kind: FeatureKind::Island,
            side: None,
            parents: SmallVec::new(),
            members: 0,
            stats: None,
            score: isl.score,
            p_value: isl.p_value,
            measures: IslandMeasures::default(),
            algorithm: target.algorithm,
        })
        .collect();
    fill_statistics(target, &mut features, opts);
    annotate_islands(target, features, opts)
}

/// Add the flanks, open sea and clusters of `islands` (island features of one
/// contig, sorted by start, not overlapping), and return all features in
/// output order. The islands themselves are left as they are.
pub fn annotate_islands(
    target: &Target,
    islands: Vec<Feature>,
    opts: &PipelineOptions,
) -> Vec<Feature> {
    let spans: Vec<Interval> = islands.iter().map(|i| (i.start, i.end)).collect();
    let mut regions: Vec<Region> = flanks(&spans, target.len, &opts.flanks);
    if let Some(p) = opts.cluster {
        regions.extend(clusters(&spans, p));
    }
    let mut added: Vec<Feature> = regions
        .into_iter()
        .map(|r| Feature {
            contig_idx: target.contig_idx,
            start: r.start,
            end: r.end,
            kind: r.kind,
            side: r.side,
            stats: None,
            parents: r.parents,
            members: r.members,
            score: None,
            p_value: None,
            measures: IslandMeasures::default(),
            algorithm: target.algorithm,
        })
        .collect();
    fill_statistics(target, &mut added, opts);
    let mut features = islands;
    features.extend(added);
    sort_features(&mut features);
    features
}

/// Statistics of `features` and, on request, the islands' flank contrast, if
/// the sequence is known.
fn fill_statistics(target: &Target, features: &mut [Feature], opts: &PipelineOptions) {
    let Some(seq) = target.seq else { return };
    let chunk = opts.chunk_size;
    let fill = |f: &mut Feature| {
        f.stats = Some(IslandStats::compute_chunked(
            seq,
            f.start,
            f.end,
            opts.formula,
            chunk,
        ));
        if opts.measures.flank_contrast && f.kind == FeatureKind::Island {
            f.measures.flank_contrast = flank_contrast(seq, f.start, f.end);
        }
    };
    if chunk == 0 {
        features.iter_mut().for_each(fill);
    } else {
        features.par_iter_mut().for_each(fill);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::detect::ucsc::{UcscDetector, UcscParams};

    #[test]
    fn island_features_carry_stats_and_offset() {
        let mut seq = vec![b'A'; 10];
        seq.extend(b"CG".repeat(150));
        let det = UcscDetector::new(UcscParams::default()).unwrap();
        let mut view = ContigView::whole("c", &seq);
        view.offset = 1000;
        let r = process_contig(&view, 3, &det, &PipelineOptions::default()).unwrap();
        assert_eq!(r.features.len(), 1);
        let f = &r.features[0];
        assert_eq!((f.contig_idx, f.start, f.end), (3, 1010, 1310));
        assert_eq!(f.kind, FeatureKind::Island);
        assert_eq!(f.algorithm, "ucsc");
        let st = f.stats.unwrap();
        assert_eq!((st.length, st.cpg), (300, 150));
    }
}

#[cfg(test)]
mod annotate_tests {
    use super::*;
    use crate::annotate::FlankParams;
    use crate::detect::ucsc::{UcscDetector, UcscParams};

    #[test]
    fn annotation_features_are_sorted_with_parents_and_stats() {
        // Two CpG-rich islands 100 bp apart on 1000 bp.
        let mut seq = vec![b'A'; 300];
        seq.extend(b"CG".repeat(150));
        seq.extend(vec![b'T'; 100]);
        seq.extend(b"CG".repeat(150));
        seq.extend(vec![b'A'; 1000 - seq.len()]);
        let det = UcscDetector::new(UcscParams::default()).unwrap();
        let islands = [(300, 600), (700, 1000)].map(|(start, end)| RawIsland {
            start,
            end,
            score: Some(1.0),
            p_value: None,
        });
        let target = Target {
            contig_idx: 0,
            len: 1000,
            seq: Some(&seq),
            algorithm: "ucsc",
        };
        let opts = PipelineOptions {
            flanks: FlankParams {
                shore_width: 200,
                shelf_width: 100,
                shores: true,
                shelves: true,
                open_sea: true,
            },
            cluster: Some(ClusterParams {
                gap: 100,
                min_members: 2,
            }),
            ..PipelineOptions::default()
        };
        let features = annotate_contig(&target, &islands, None, &opts);
        let got: Vec<_> = features
            .iter()
            .map(|f| (f.start, f.end, f.kind.as_str(), f.parents.to_vec()))
            .collect();
        assert_eq!(
            got,
            vec![
                (0, 100, "shelf", vec![0]),
                (100, 300, "shore", vec![0]),
                (300, 600, "island", vec![]),
                (300, 1000, "cluster", vec![0, 1]),
                (600, 700, "shore", vec![0, 1]),
                (700, 1000, "island", vec![]),
            ]
        );
        assert!(features.iter().all(|f| f.stats.is_some()));
        let chunked = PipelineOptions {
            chunk_size: 7,
            ..opts
        };
        assert_eq!(
            format!("{:?}", annotate_contig(&target, &islands, None, &chunked)),
            format!("{features:?}")
        );
        // The flank contrast: islands only, and only when requested.
        assert!(
            features
                .iter()
                .all(|f| f.measures == IslandMeasures::default())
        );
        let measured = PipelineOptions {
            measures: MeasureSet {
                flank_contrast: true,
                kmer_copies: false,
            },
            ..opts
        };
        for f in annotate_contig(&target, &islands, None, &measured) {
            let want = (f.kind == FeatureKind::Island)
                .then(|| flank_contrast(&seq, f.start, f.end))
                .flatten();
            assert_eq!(f.measures.flank_contrast, want);
            assert_eq!(want.is_some(), f.kind == FeatureKind::Island);
        }
        // Merging the two islands: one island, rescored over the gap.
        let opts = PipelineOptions {
            merge: Some(MergeParams {
                gap: 100,
                refilter: true,
            }),
            ..PipelineOptions::default()
        };
        let eval = det.evaluator(&seq);
        let features = annotate_contig(&target, &islands, Some(&eval), &opts);
        assert_eq!(features.len(), 1);
        let f = &features[0];
        assert_eq!((f.start, f.end), (300, 1000));
        // 300 CpGs (17 each) and 699 − 300 other dinucleotides (−1 each).
        assert_eq!(f.score, Some(17.0 * 300.0 - 399.0));
        assert_eq!(f.stats.unwrap().cpg, 300);
        // Without the sequence: same coordinates, no statistics, no score.
        let bare = Target {
            seq: None,
            ..target
        };
        let features = annotate_contig(&bare, &islands, None, &opts);
        assert_eq!((features[0].start, features[0].end), (300, 1000));
        assert_eq!((features[0].stats, features[0].score), (None, None));
    }
}
