//! The [`Detector`] abstraction (DESIGN §6) and the shipped detectors.

pub mod cpgcluster;
pub mod hmm;
pub mod ucsc;
pub mod window;

use crate::error::CoreError;
use crate::seq::ContigView;
use crate::stats::{Composition, GenomeStats};

/// A CpG island detection algorithm.
pub trait Detector: Send + Sync {
    /// Short name (`ucsc`, `window`, …), reported in output.
    fn name(&self) -> &'static str;

    /// Detectors needing genome-wide statistics return true; the runner then
    /// performs a stats pre-pass and calls [`Detector::prepare`] once before
    /// any [`Detector::detect`].
    fn needs_genome_stats(&self) -> bool {
        false
    }

    /// Receive genome-wide statistics (only called if `needs_genome_stats`).
    ///
    /// # Errors
    /// If the statistics make detection impossible.
    fn prepare(&mut self, _stats: &GenomeStats) -> Result<(), CoreError> {
        Ok(())
    }

    /// Detect islands in one contig. Output coordinates are relative to
    /// `view.seq`; the pipeline adds `view.offset`.
    ///
    /// # Errors
    /// On invalid detector state.
    fn detect(&self, view: &ContigView) -> Result<DetectOutput, CoreError>;

    /// Exactly what [`Detector::detect`] returns, with the work split into
    /// pieces of `chunk_size` positions that run in parallel on the current
    /// `rayon` pool and are reconciled exactly (DESIGN §8.4). `0` = no split.
    /// The default does not split.
    ///
    /// # Errors
    /// As [`Detector::detect`].
    fn detect_chunked(
        &self,
        view: &ContigView,
        chunk_size: u64,
    ) -> Result<DetectOutput, CoreError> {
        let _ = chunk_size;
        self.detect(view)
    }

    /// Judge arbitrary regions of `seq` (one whole contig) by the detector's
    /// own score and acceptance filters, given the region's counts. Used to
    /// rescore merged islands and for `--merge-refilter` (ALGORITHMS §5).
    fn evaluator<'a>(&'a self, seq: &'a [u8]) -> Evaluator<'a>;
}

/// A region judged by a detector ([`Detector::evaluator`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Evaluation {
    /// The detector's score for the region.
    pub score: Option<f64>,
    /// The detector's p-value for the region.
    pub p_value: Option<f64>,
    /// Whether the region passes the detector's acceptance filters.
    pub passes: bool,
}

/// Judges a region from its counts.
pub type Evaluator<'a> = Box<dyn Fn(&Composition) -> Evaluation + 'a>;

/// Result of [`Detector::detect`].
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DetectOutput {
    /// Sorted, non-overlapping islands.
    pub islands: Vec<RawIsland>,
    /// Optional per-base / per-window score track.
    pub track: Option<ScoreTrack>,
}

/// An island as reported by a detector, before statistics and IDs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RawIsland {
    /// Start (relative to the detected sequence).
    pub start: u64,
    /// End (exclusive).
    pub end: u64,
    /// Algorithm score.
    pub score: Option<f64>,
    /// p-value.
    pub p_value: Option<f64>,
}

/// A score track over a sequence (e.g. HMM posterior).
#[derive(Debug, Clone, PartialEq)]
pub enum ScoreTrack {
    /// Regularly spaced values: value `k` covers `[start + k*step, start + (k+1)*step)`.
    Dense {
        /// First position.
        start: u64,
        /// Distance between values.
        step: u32,
        /// The values.
        values: Vec<f32>,
    },
    /// Piecewise-constant values: each run gives its value to
    /// `[start, end)`. Runs are sorted and non-overlapping; positions in no
    /// run have no value. Compact for tracks that are flat over long
    /// stretches (the HMM posterior, rounded to the printed precision).
    Runs(Vec<TrackRun>),
}

impl ScoreTrack {
    /// The same track with every position moved by `offset`.
    #[must_use]
    pub fn shifted(mut self, offset: u64) -> Self {
        match &mut self {
            Self::Dense { start, .. } => *start += offset,
            Self::Runs(runs) => {
                for r in runs {
                    r.start += offset;
                    r.end += offset;
                }
            }
        }
        self
    }
}

/// One run of a [`ScoreTrack::Runs`] track.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TrackRun {
    /// First position.
    pub start: u64,
    /// End (exclusive).
    pub end: u64,
    /// The value over the run.
    pub value: f32,
}

/// True if islands are sorted, non-overlapping and within `[0, len)` with
/// `start < end` (invariant 5).
pub fn islands_are_valid(islands: &[RawIsland], len: u64) -> bool {
    islands.iter().all(|i| i.start < i.end && i.end <= len)
        && islands.windows(2).all(|w| w[0].end <= w[1].start)
}
