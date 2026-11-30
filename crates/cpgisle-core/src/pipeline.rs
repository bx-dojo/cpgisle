//! Per-contig pipeline (DESIGN §7): detect → statistics → features.
//!
//! Merging, flanks and clustering are added in M4.

use smallvec::SmallVec;

use crate::detect::{Detector, ScoreTrack};
use crate::error::CoreError;
use crate::region::{Feature, FeatureKind, IslandStats, sort_features};
use crate::seq::ContigView;
use crate::stats::ObsExpFormula;

/// Options of the per-contig pipeline.
#[derive(Debug, Clone, Copy, Default)]
pub struct PipelineOptions {
    /// Obs/exp formula for reported statistics.
    pub formula: ObsExpFormula,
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
    let out = detector.detect(view)?;
    let algorithm = detector.name();
    let mut features: Vec<Feature> = out
        .islands
        .iter()
        .map(|isl| Feature {
            contig_idx,
            start: view.offset + isl.start,
            end: view.offset + isl.end,
            kind: FeatureKind::Island,
            side: None,
            parents: SmallVec::new(),
            members: 0,
            stats: Some(IslandStats::compute(
                view.seq,
                isl.start,
                isl.end,
                opts.formula,
            )),
            score: isl.score,
            p_value: isl.p_value,
            algorithm,
        })
        .collect();
    sort_features(&mut features);
    Ok(ContigResult {
        features,
        track: out.track,
    })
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
