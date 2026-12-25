//! Validation of `detect`, `annotate`, `stats` and `profile` arguments into run
//! configurations, the single place where option combinations are checked
//! (DESIGN §11).

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use clap::error::ErrorKind;
use cpgisle_core::CoreError;
use cpgisle_core::annotate::{ClusterParams, FlankParams, MergeParams};
use cpgisle_core::detect::Detector;
use cpgisle_core::detect::cpgcluster::{CpgclusterDetector, CpgclusterParams, StatsScope};
use cpgisle_core::detect::hmm::{Decode, HmmDetector, HmmParams};
use cpgisle_core::detect::ucsc::{SegmentMode, UcscDetector, UcscParams};
use cpgisle_core::detect::window::{
    Comparison, Criteria, GgfDetector, GgfParams, TakaiJonesDetector, TakaiJonesParams,
};
use cpgisle_core::measures::MeasureSet;
use cpgisle_core::pipeline::PipelineOptions;
use cpgisle_core::profile::{Metric, ProfileParams};
use cpgisle_core::region::FeatureKind;
use cpgisle_core::seq::MaskPolicy;
use cpgisle_core::stats::ObsExpFormula;
use cpgisle_io::input::{InputFormat, reads_once};
use cpgisle_io::output::{OutputFormat, WriterOptions, kind_file_part};
use regex::Regex;

use crate::cli::{
    self, AnnotateArgs, AnnotationOpts, CpgclusterArgs, DetectAlgorithm, GgfArgs, HmmArgs,
    HmmFitArgs, MeasureOpts, OutputOpts, ProfileArgs, SequenceOpts, StatsArgs, TakaiJonesArgs,
    UcscArgs,
};

/// Default `--chunk-size` (DESIGN §8.4, §11); also used by `stats` and
/// `annotate`, which have no such option.
pub const DEFAULT_CHUNK_SIZE: u64 = 10_000_000;

/// A usage error, reported like clap's own errors (exit code 2).
#[derive(Debug)]
pub struct UsageError {
    /// clap error category.
    pub kind: ErrorKind,
    /// Message.
    pub msg: String,
}

impl UsageError {
    fn conflict(msg: impl Into<String>) -> Self {
        Self {
            kind: ErrorKind::ArgumentConflict,
            msg: msg.into(),
        }
    }

    fn invalid(msg: impl Into<String>) -> Self {
        Self {
            kind: ErrorKind::ValueValidation,
            msg: msg.into(),
        }
    }
}

/// Which contigs to process (DESIGN §11, Sequence options). A contig is
/// processed if it is listed (when a list is given), does not match
/// `exclude`, and is at least `min_length` bp long.
#[derive(Debug, Clone, Default)]
pub struct ContigSelection {
    /// `--contigs`: names to process.
    pub names: Option<Vec<String>>,
    /// `--contigs-file`: file with names to process (read by the runner).
    pub names_file: Option<PathBuf>,
    /// `--exclude-regex`.
    pub exclude: Option<Regex>,
    /// `--min-contig-length` (0 = no limit).
    pub min_length: u64,
}

/// The selected algorithm and its parameters.
#[derive(Debug, Clone, PartialEq)]
pub enum AlgorithmParams {
    /// `detect ucsc`.
    Ucsc(UcscParams),
    /// `detect ggf`.
    Ggf(GgfParams),
    /// `detect takai-jones`.
    TakaiJones(TakaiJonesParams),
    /// `detect cpgcluster`.
    Cpgcluster(CpgclusterParams),
    /// `detect hmm`. The model is read from `model_file` (if any) by the
    /// runner ([`AlgorithmParams::with_model_file`]); until then
    /// `params.model` is the embedded model.
    Hmm {
        /// Detector parameters.
        params: Box<HmmParams>,
        /// `--params`.
        model_file: Option<PathBuf>,
    },
}

impl AlgorithmParams {
    /// Subcommand name.
    pub fn name(&self) -> &'static str {
        match self {
            Self::Ucsc(_) => "ucsc",
            Self::Ggf(_) => "ggf",
            Self::TakaiJones(_) => "takai-jones",
            Self::Cpgcluster(_) => "cpgcluster",
            Self::Hmm { .. } => "hmm",
        }
    }

    /// The parameters with the `hmm` model read from `--params`.
    ///
    /// # Errors
    /// If the parameter file cannot be read or is invalid.
    pub fn with_model_file(&self) -> Result<Self, cpgisle_io::IoError> {
        let mut out = self.clone();
        if let Self::Hmm {
            params,
            model_file: Some(path),
        } = &mut out
        {
            params.model = cpgisle_io::hmm_params::read_params(path)?;
        }
        Ok(out)
    }

    /// Build the detector.
    ///
    /// # Errors
    /// If a parameter is out of range.
    pub fn detector(&self) -> Result<Box<dyn Detector>, CoreError> {
        Ok(match self {
            Self::Ucsc(p) => Box::new(UcscDetector::new(*p)?),
            Self::Ggf(p) => Box::new(GgfDetector::new(*p)?),
            Self::TakaiJones(p) => Box::new(TakaiJonesDetector::new(*p)?),
            Self::Cpgcluster(p) => Box::new(CpgclusterDetector::new(*p)?),
            Self::Hmm { params, .. } => Box::new(HmmDetector::new(**params)?),
        })
    }

    /// `key=value` list of the parameters, for the provenance line.
    fn describe(&self) -> String {
        match self {
            Self::Ucsc(p) => format!(
                "min_length={} min_gc={} min_obs_exp={} cg_score={} non_cg_score={} \
                 min_score={} segment_mode={}",
                p.min_length,
                p.min_gc,
                p.min_obs_exp,
                p.cg_score,
                p.non_cg_score,
                p.min_score,
                match p.segment_mode {
                    SegmentMode::RuzzoTompa => "rt",
                    SegmentMode::Reset => "reset",
                },
            ),
            Self::Ggf(p) => format!(
                "min_length={} min_gc={} min_obs_exp={} window={} reevaluate={}",
                p.min_length, p.criteria.min_gc, p.criteria.min_obs_exp, p.window, p.reevaluate
            ),
            Self::TakaiJones(p) => format!(
                "min_length={} min_gc={} min_obs_exp={} window={} min_cpg={} join_gap={}",
                p.min_length,
                p.criteria.min_gc,
                p.criteria.min_obs_exp,
                p.window,
                p.min_window_cpg,
                p.join_gap
            ),
            Self::Cpgcluster(p) => format!(
                "distance_percentile={} max_p_value={:e} stats_scope={}",
                p.distance_percentile,
                p.max_p_value,
                match p.scope {
                    StatsScope::Contig => "contig",
                    StatsScope::Genome => "genome",
                },
            ),
            Self::Hmm { params, model_file } => format!(
                "min_length={} min_gc={} min_obs_exp={} params={} decode={} min_post={} \
                 break_n={}",
                params.min_length,
                params.min_gc,
                params.min_obs_exp,
                model_file
                    .as_ref()
                    .map_or_else(|| "embedded".to_owned(), |p| p.display().to_string()),
                match params.decode {
                    Decode::Viterbi => "viterbi",
                    Decode::Posterior => "posterior",
                },
                params.min_post,
                params.break_n,
            ),
        }
    }
}

/// `detect hmm --track`: where the posterior bedGraph goes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TrackOutput {
    /// File (`.gz`/`.bgz`: bgzip), or stdout (`None`, `-`).
    pub path: Option<PathBuf>,
    /// Decimals of the values.
    pub decimals: u8,
    /// The `track type=bedGraph` line to write first (`--track-line`).
    pub track_line: Option<String>,
}

/// Where features are written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OutputTarget {
    /// One stream: a file, or stdout (`None`).
    Single(Option<PathBuf>),
    /// One file per feature kind: `PREFIX.<kind>.<ext>` (`--prefix`).
    Prefix(String),
}

/// Validated output settings (shared by `detect` and `annotate`).
#[derive(Debug, Clone)]
pub struct OutputConfig {
    /// Output format.
    pub format: OutputFormat,
    /// Destination.
    pub target: OutputTarget,
    /// Writer options; `track_line` is filled per writer by
    /// [`OutputConfig::writer_options`].
    pub writer: WriterOptions,
    /// Feature kinds reported, in output kind order.
    pub kinds: Vec<FeatureKind>,
    /// Label for BED track lines (`--track-line`), e.g. the algorithm.
    pub track_label: Option<String>,
}

impl OutputConfig {
    /// The file of one kind with `--prefix`.
    pub fn prefix_file(&self, prefix: &str, kind: FeatureKind) -> PathBuf {
        PathBuf::from(format!(
            "{prefix}.{}.{}",
            kind_file_part(kind),
            self.format.extension()
        ))
    }

    /// Every file that is written.
    fn files(&self) -> Vec<PathBuf> {
        match &self.target {
            OutputTarget::Single(path) => path.iter().cloned().collect(),
            OutputTarget::Prefix(prefix) => self
                .kinds
                .iter()
                .map(|&kind| self.prefix_file(prefix, kind))
                .collect(),
        }
    }
    /// Writer options for the single stream (`None`) or one kind's file.
    pub fn writer_options(&self, kind: Option<FeatureKind>) -> WriterOptions {
        let track_line = self.track_label.as_ref().map(|label| match kind {
            None => format!("track name=\"cpgisle\" description=\"CpG islands (cpgisle {label})\""),
            Some(k) => format!(
                "track name=\"cpgisle_{}\" description=\"{} (cpgisle {label})\"",
                kind_file_part(k),
                match k {
                    FeatureKind::Island => "CpG islands",
                    FeatureKind::Shore => "CpG shores",
                    FeatureKind::Shelf => "CpG shelves",
                    FeatureKind::OpenSea => "Open sea",
                    FeatureKind::Cluster => "CpG island clusters",
                }
            ),
        });
        WriterOptions {
            track_line,
            ..self.writer.clone()
        }
    }
}

/// Counting the k-mers of the input for the islands' copy numbers
/// (DESIGN §8.6): for the column (`--measures kmer`), the filter, or both.
#[derive(Debug, Clone, Default)]
pub struct KmerCounting {
    /// Sequences left out of the counts (`--kmer-exclude-regex`).
    pub exclude: Option<Regex>,
    /// Keep only islands with at most this copy number (`--max-kmer-copies`).
    pub max_copies: Option<f64>,
}

/// Validated configuration of a `detect` run.
#[derive(Debug, Clone)]
pub struct RunConfig {
    /// Input files (`-` = stdin).
    pub inputs: Vec<PathBuf>,
    /// Input format.
    pub input_format: InputFormat,
    /// Soft-mask policy.
    pub mask: MaskPolicy,
    /// Contig selection.
    pub selection: ContigSelection,
    /// Algorithm and parameters.
    pub algorithm: AlgorithmParams,
    /// Statistics formula, merging, flanks and clusters.
    pub pipeline: PipelineOptions,
    /// K-mer counting, if the copy numbers are needed.
    pub kmer: Option<KmerCounting>,
    /// Output settings.
    pub output: OutputConfig,
    /// Score track output (`detect hmm --track`).
    pub track: Option<TrackOutput>,
    /// Worker threads (0 = all logical cores).
    pub threads: usize,
    /// Show a progress indicator on stderr.
    pub progress: bool,
}

impl RunConfig {
    /// Validate the arguments of `cpgisle detect <ALGORITHM>`.
    ///
    /// # Errors
    /// On invalid or not-yet-supported option combinations.
    pub fn from_detect(alg: &DetectAlgorithm) -> Result<Self, UsageError> {
        let c = alg.common();
        let formula = obs_exp_formula(c.statistics.obs_exp_formula);
        let algorithm = match alg {
            DetectAlgorithm::Ucsc(a) => AlgorithmParams::Ucsc(ucsc_params(a, formula)),
            DetectAlgorithm::Ggf(a) => AlgorithmParams::Ggf(ggf_params(a, formula)),
            DetectAlgorithm::Cpgcluster(a) => AlgorithmParams::Cpgcluster(cpgcluster_params(a)?),
            DetectAlgorithm::TakaiJones(a) => {
                AlgorithmParams::TakaiJones(takai_jones_params(a, formula))
            }
            DetectAlgorithm::Hmm(a) => hmm_params(a, formula),
        };
        // Parameter ranges are checked by the detector; surface them as usage errors.
        algorithm
            .detector()
            .map_err(|e| UsageError::invalid(e.to_string()))?;
        let s = &c.sequence;
        check_stdin(&c.inputs)?;
        let mut pipeline =
            pipeline_options(&c.annotation, formula, true, c.performance.chunk_size)?;
        let kmer;
        (pipeline.measures, kmer) = measures(&c.measures, &c.output)?;
        if kmer.is_some() {
            check_rereadable(&c.inputs)?;
        }
        let track = match alg {
            DetectAlgorithm::Hmm(a) => a.hmm.track.as_ref().map(|p| TrackOutput {
                path: output_path(Some(p)),
                decimals: a.hmm.track_decimals,
                track_line: c.output.track_line.then(|| {
                    "track type=bedGraph name=\"cpgisle_hmm\" \
                     description=\"P(CpG island), cpgisle hmm\""
                        .to_owned()
                }),
            }),
            _ => None,
        };
        if track.as_ref().is_some_and(|t| t.path.is_none())
            && output_path(c.output.output.as_ref()).is_none()
            && c.output.prefix.is_none()
        {
            return Err(UsageError::conflict(
                "--track - and the features cannot both go to standard output; use -o or --prefix",
            ));
        }
        let output = output_config(&c.output, &pipeline, alg.name(), track.is_some())?;
        let mut outputs = output.files();
        outputs.extend(track.iter().filter_map(|t| t.path.clone()));
        let mut read: Vec<&PathBuf> = c.inputs.iter().chain(&s.contigs_file).collect();
        if let AlgorithmParams::Hmm {
            model_file: Some(path),
            ..
        } = &algorithm
        {
            read.push(path);
        }
        check_files(&read, &outputs)?;
        let mut cfg = Self {
            inputs: c.inputs.clone(),
            input_format: input_format(s),
            mask: mask_policy(s),
            selection: contig_selection(s)?,
            algorithm,
            pipeline,
            kmer,
            output,
            track,
            threads: c.performance.threads,
            progress: false,
        };
        if !c.output.no_header {
            cfg.output.writer.provenance = Some(cfg.provenance());
        }
        Ok(cfg)
    }

    /// Tool version and every parameter that affects results. Performance
    /// options (threads, chunk size) and the output path are excluded so the
    /// output is byte-identical across them (invariant 6).
    pub fn provenance(&self) -> String {
        let mut s = format!(
            "cpgisle {} detect {} {}",
            env!("CARGO_PKG_VERSION"),
            self.algorithm.name(),
            self.algorithm.describe()
        );
        describe_annotation(&mut s, &self.pipeline);
        describe_measures(&mut s, self.pipeline.measures, self.kmer.as_ref());
        describe_inputs(&mut s, self.pipeline.formula, self.mask, &self.inputs);
        describe_selection(&mut s, &self.selection);
        s
    }
}

/// Sequence source of `annotate`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Reference {
    /// `--genome`: contig lengths and sequences (statistics).
    Genome {
        /// Sequence file (`-` = stdin).
        path: PathBuf,
        /// Input format.
        format: InputFormat,
        /// Soft-mask policy.
        mask: MaskPolicy,
    },
    /// `--chrom-sizes`: contig lengths only.
    ChromSizes(PathBuf),
}

/// Validated configuration of an `annotate` run.
#[derive(Debug, Clone)]
pub struct AnnotateConfig {
    /// Island BED file (`-` = stdin).
    pub islands: PathBuf,
    /// Genome or chrom sizes.
    pub reference: Reference,
    /// Contig selection.
    pub selection: ContigSelection,
    /// Statistics formula, merging, flanks and clusters.
    pub pipeline: PipelineOptions,
    /// K-mer counting, if the copy numbers are needed.
    pub kmer: Option<KmerCounting>,
    /// Output settings.
    pub output: OutputConfig,
    /// Worker threads (0 = all logical cores).
    pub threads: usize,
    /// Show a progress indicator on stderr.
    pub progress: bool,
}

impl AnnotateConfig {
    /// Validate the arguments of `cpgisle annotate`.
    ///
    /// # Errors
    /// On invalid or not-yet-supported option combinations.
    pub fn from_args(a: &AnnotateArgs) -> Result<Self, UsageError> {
        let s = &a.sequence;
        let stdin = [Some(&a.islands), a.genome.as_ref(), a.chrom_sizes.as_ref()]
            .into_iter()
            .flatten()
            .filter(|p| p.as_os_str() == "-")
            .count();
        if stdin > 1 {
            return Err(UsageError::invalid(
                "standard input (-) can be read only once",
            ));
        }
        let reference = match (&a.genome, &a.chrom_sizes) {
            (Some(path), _) => Reference::Genome {
                path: path.clone(),
                format: input_format(s),
                mask: mask_policy(s),
            },
            (None, Some(path)) => {
                if s.mask != cli::MaskPolicy::None || s.input_format != cli::InputFormat::Auto {
                    return Err(UsageError::conflict(
                        "--mask and --input-format apply only with --genome",
                    ));
                }
                Reference::ChromSizes(path.clone())
            }
            (None, None) => unreachable!("clap requires --genome or --chrom-sizes"),
        };
        let formula = obs_exp_formula(a.statistics.obs_exp_formula);
        let mut pipeline = pipeline_options(&a.annotation, formula, false, DEFAULT_CHUNK_SIZE)?;
        let kmer;
        (pipeline.measures, kmer) = measures(&a.measures, &a.output)?;
        match &reference {
            Reference::Genome { path, .. } if kmer.is_some() => {
                check_rereadable(std::slice::from_ref(path))?;
            }
            Reference::ChromSizes(_) if pipeline.measures.any() || kmer.is_some() => {
                return Err(UsageError::conflict(
                    "--measures and --max-kmer-copies need the sequence; use --genome",
                ));
            }
            _ => {}
        }
        if matches!(reference, Reference::ChromSizes(_))
            && a.output.format == cli::OutputFormat::Ucsc
        {
            return Err(UsageError::conflict(
                "-f ucsc holds statistics, which need the sequence; use --genome or another format",
            ));
        }
        let output = output_config(&a.output, &pipeline, "annotate", false)?;
        let read: Vec<&PathBuf> = std::iter::once(&a.islands)
            .chain(&a.genome)
            .chain(&a.chrom_sizes)
            .chain(&s.contigs_file)
            .collect();
        check_files(&read, &output.files())?;
        let mut cfg = Self {
            islands: a.islands.clone(),
            reference,
            selection: contig_selection(s)?,
            pipeline,
            kmer,
            output,
            threads: a.threads,
            progress: false,
        };
        if !a.output.no_header {
            cfg.output.writer.provenance = Some(cfg.provenance());
        }
        Ok(cfg)
    }

    /// Tool version, inputs and every parameter that affects results.
    pub fn provenance(&self) -> String {
        let mut s = format!(
            "cpgisle {} annotate islands={}",
            env!("CARGO_PKG_VERSION"),
            basename(&self.islands)
        );
        describe_annotation(&mut s, &self.pipeline);
        describe_measures(&mut s, self.pipeline.measures, self.kmer.as_ref());
        match &self.reference {
            Reference::Genome { path, mask, .. } => {
                describe_inputs(
                    &mut s,
                    self.pipeline.formula,
                    *mask,
                    std::slice::from_ref(path),
                );
            }
            Reference::ChromSizes(path) => {
                let _ = write!(s, " chrom_sizes={}", basename(path));
            }
        }
        describe_selection(&mut s, &self.selection);
        s
    }
}

/// Validated configuration of a `stats` run.
#[derive(Debug, Clone)]
pub struct StatsConfig {
    /// Input files (`-` = stdin).
    pub inputs: Vec<PathBuf>,
    /// Input format.
    pub input_format: InputFormat,
    /// Soft-mask policy.
    pub mask: MaskPolicy,
    /// Contig selection.
    pub selection: ContigSelection,
    /// Obs/exp formula.
    pub formula: ObsExpFormula,
    /// Output path; `None` = stdout.
    pub output: Option<PathBuf>,
    /// Provenance line; `None` with `--no-header`.
    pub provenance: Option<String>,
    /// Worker threads (0 = all cores).
    pub threads: usize,
    /// Bases per piece of parallel work on a contig (0 = whole contigs).
    pub chunk_size: u64,
}

impl StatsConfig {
    /// Validate the arguments of `cpgisle stats`.
    ///
    /// # Errors
    /// On invalid or not-yet-supported options.
    pub fn from_args(a: &StatsArgs) -> Result<Self, UsageError> {
        check_stdin(&a.inputs)?;
        let mut cfg = Self {
            inputs: a.inputs.clone(),
            input_format: input_format(&a.sequence),
            mask: mask_policy(&a.sequence),
            selection: contig_selection(&a.sequence)?,
            formula: obs_exp_formula(a.statistics.obs_exp_formula),
            output: output_path(a.output.as_ref()),
            provenance: None,
            threads: a.threads,
            chunk_size: DEFAULT_CHUNK_SIZE,
        };
        if !a.no_header {
            let mut s = format!("cpgisle {} stats", env!("CARGO_PKG_VERSION"));
            describe_inputs(&mut s, cfg.formula, cfg.mask, &cfg.inputs);
            describe_selection(&mut s, &cfg.selection);
            cfg.provenance = Some(s);
        }
        let read: Vec<&PathBuf> = a.inputs.iter().chain(&a.sequence.contigs_file).collect();
        check_files(&read, cfg.output.as_slice())?;
        Ok(cfg)
    }
}

/// How `hmm-fit` estimates the parameters.
#[derive(Debug, Clone, PartialEq)]
pub enum FitMethod {
    /// Counts inside and outside the islands of a BED file.
    Labelled(PathBuf),
    /// Baum–Welch.
    BaumWelch {
        /// Starting parameters (`None` = embedded).
        start: Option<PathBuf>,
        /// Iteration limit.
        max_iterations: u32,
        /// Minimum log-likelihood gain per base.
        tolerance: f64,
    },
}

/// Validated configuration of an `hmm-fit` run.
#[derive(Debug, Clone)]
pub struct HmmFitConfig {
    /// Genome sequence.
    pub genome: PathBuf,
    /// Input format.
    pub input_format: InputFormat,
    /// Soft-mask policy.
    pub mask: MaskPolicy,
    /// Contig selection.
    pub selection: ContigSelection,
    /// Estimation method.
    pub method: FitMethod,
    /// Added to every count.
    pub pseudocount: f64,
    /// `--break-n`.
    pub break_n: u64,
    /// Output file (`None` = stdout).
    pub output: Option<PathBuf>,
    /// Worker threads (0 = all logical cores).
    pub threads: usize,
    /// `--chunk-size`.
    pub chunk_size: u64,
}

impl HmmFitConfig {
    /// Validate the arguments of `cpgisle hmm-fit`.
    ///
    /// # Errors
    /// On invalid option values or combinations.
    pub fn from_args(a: &HmmFitArgs) -> Result<Self, UsageError> {
        if !(a.pseudocount.is_finite() && a.pseudocount >= 0.0) {
            return Err(UsageError::invalid(format!(
                "--pseudocount must be >= 0, got {}",
                a.pseudocount
            )));
        }
        let method = if let Some(bed) = &a.islands {
            FitMethod::Labelled(bed.clone())
        } else {
            {
                if reads_once(&a.genome) {
                    return Err(UsageError::invalid(
                        "--baum-welch reads the genome once per iteration; it cannot be \
                         standard input or a pipe",
                    ));
                }
                if !(a.tolerance.is_finite() && a.tolerance >= 0.0) {
                    return Err(UsageError::invalid(format!(
                        "--tolerance must be >= 0, got {}",
                        a.tolerance
                    )));
                }
                FitMethod::BaumWelch {
                    start: a.params.clone(),
                    max_iterations: a.max_iterations,
                    tolerance: a.tolerance,
                }
            }
        };
        if a.islands.as_ref().is_some_and(|p| p.as_os_str() == "-") && a.genome.as_os_str() == "-" {
            return Err(UsageError::invalid(
                "standard input (-) can be read only once",
            ));
        }
        let output = output_path(a.output.as_ref());
        let read: Vec<&PathBuf> = std::iter::once(&a.genome)
            .chain(&a.islands)
            .chain(&a.params)
            .chain(&a.sequence.contigs_file)
            .collect();
        check_files(&read, output.as_slice())?;
        Ok(Self {
            genome: a.genome.clone(),
            input_format: input_format(&a.sequence),
            mask: mask_policy(&a.sequence),
            selection: contig_selection(&a.sequence)?,
            method,
            pseudocount: a.pseudocount,
            break_n: a.break_n,
            output,
            threads: a.performance.threads,
            chunk_size: a.performance.chunk_size,
        })
    }

    /// The settings that affect the fit (for the parameter file's
    /// comments): method, inputs, mask, `break_n`, pseudocount, selection.
    pub fn describe(&self) -> String {
        let mut s = format!("cpgisle {} hmm-fit", env!("CARGO_PKG_VERSION"));
        match &self.method {
            FitMethod::Labelled(bed) => {
                let _ = write!(s, " islands={}", basename(bed));
            }
            FitMethod::BaumWelch {
                start,
                max_iterations,
                tolerance,
            } => {
                let _ = write!(
                    s,
                    " baum_welch params={} max_iterations={max_iterations} tolerance={tolerance:e}",
                    start
                        .as_ref()
                        .map_or_else(|| "embedded".to_owned(), |p| basename(p)),
                );
            }
        }
        let _ = write!(
            s,
            " genome={} mask={} break_n={} pseudocount={}",
            basename(&self.genome),
            match self.mask {
                MaskPolicy::Ignore => "none",
                MaskPolicy::SoftToN => "soft",
            },
            self.break_n,
            self.pseudocount
        );
        describe_selection(&mut s, &self.selection);
        s
    }
}

/// Where `profile` writes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ProfileOutput {
    /// TSV with every metric; `None` = stdout.
    Tsv(Option<PathBuf>),
    /// bedGraph of one metric; `None` = stdout.
    BedGraph(Option<PathBuf>),
    /// bedGraph, one file per metric: `PREFIX.<metric>.bedgraph`.
    BedGraphPrefix(String),
}

/// Validated configuration of a `profile` run.
#[derive(Debug, Clone)]
pub struct ProfileConfig {
    /// Input files (`-` = stdin).
    pub inputs: Vec<PathBuf>,
    /// Input format.
    pub input_format: InputFormat,
    /// Soft-mask policy.
    pub mask: MaskPolicy,
    /// Contig selection.
    pub selection: ContigSelection,
    /// Obs/exp formula.
    pub formula: ObsExpFormula,
    /// Window geometry.
    pub params: ProfileParams,
    /// Metrics, in the order given, without repeats.
    pub metrics: Vec<Metric>,
    /// Destination.
    pub output: ProfileOutput,
    /// TSV provenance line; `None` with `--no-header`.
    pub provenance: Option<String>,
    /// Write `track type=bedGraph` lines.
    pub track_line: bool,
    /// Worker threads (0 = all cores).
    pub threads: usize,
    /// Bases per piece of parallel work on a contig (`--chunk-size`; 0 =
    /// whole contigs).
    pub chunk_size: u64,
}

impl ProfileConfig {
    /// Validate the arguments of `cpgisle profile`.
    ///
    /// # Errors
    /// On invalid option values or combinations.
    pub fn from_args(a: &ProfileArgs) -> Result<Self, UsageError> {
        check_stdin(&a.inputs)?;
        let window = a.window;
        let step = a.step.unwrap_or(window);
        if window == 0 || u32::try_from(window).is_err() {
            return Err(UsageError::invalid(format!(
                "--window must be between 1 and {} (got {window})",
                u32::MAX
            )));
        }
        if step == 0 || step > window {
            return Err(UsageError::invalid(format!(
                "--step must be between 1 and the window length {window} (got {step})"
            )));
        }
        let mut metrics: Vec<Metric> = Vec::new();
        for m in &a.metric {
            let m = match m {
                cli::ProfileMetric::Gc => Metric::Gc,
                cli::ProfileMetric::ObsExp => Metric::ObsExp,
                cli::ProfileMetric::CpgDensity => Metric::CpgDensity,
                cli::ProfileMetric::CpgCount => Metric::CpgCount,
            };
            if !metrics.contains(&m) {
                metrics.push(m);
            }
        }
        let output = match (a.format, &a.prefix) {
            (cli::ProfileFormat::Tsv, Some(_)) => {
                return Err(UsageError::conflict(
                    "--prefix applies to -f bedgraph (one file per metric); TSV holds all metrics in one file",
                ));
            }
            (cli::ProfileFormat::Tsv, None) => ProfileOutput::Tsv(output_path(a.output.as_ref())),
            (cli::ProfileFormat::Bedgraph, Some(p)) if p.is_empty() => {
                return Err(UsageError::invalid("--prefix must not be empty"));
            }
            (cli::ProfileFormat::Bedgraph, Some(p)) => ProfileOutput::BedGraphPrefix(p.clone()),
            (cli::ProfileFormat::Bedgraph, None) => {
                if metrics.len() > 1 {
                    return Err(UsageError::conflict(format!(
                        "bedGraph holds one metric ({} requested); choose one with --metric, or \
                         write one file per metric with --prefix",
                        metrics.len()
                    )));
                }
                ProfileOutput::BedGraph(output_path(a.output.as_ref()))
            }
        };
        if a.track_line && a.format != cli::ProfileFormat::Bedgraph {
            return Err(UsageError::conflict(
                "--track-line only applies to -f bedgraph",
            ));
        }
        let mut cfg = Self {
            inputs: a.inputs.clone(),
            input_format: input_format(&a.sequence),
            mask: mask_policy(&a.sequence),
            selection: contig_selection(&a.sequence)?,
            formula: obs_exp_formula(a.statistics.obs_exp_formula),
            params: ProfileParams { window, step },
            metrics,
            output,
            provenance: None,
            track_line: a.track_line,
            threads: a.threads,
            chunk_size: a.chunk_size,
        };
        let read: Vec<&PathBuf> = a.inputs.iter().chain(&a.sequence.contigs_file).collect();
        check_files(&read, &cfg.output_files())?;
        if !a.no_header {
            cfg.provenance = Some(cfg.describe());
        }
        Ok(cfg)
    }

    /// Tool version and every parameter that affects results.
    pub fn describe(&self) -> String {
        let names: Vec<&str> = self.metrics.iter().map(|m| m.cli_name()).collect();
        let mut s = format!(
            "cpgisle {} profile window={} step={} metrics={}",
            env!("CARGO_PKG_VERSION"),
            self.params.window,
            self.params.step,
            names.join(",")
        );
        describe_inputs(&mut s, self.formula, self.mask, &self.inputs);
        describe_selection(&mut s, &self.selection);
        s
    }

    /// The file of one metric with `--prefix`.
    pub fn prefix_file(prefix: &str, metric: Metric) -> PathBuf {
        PathBuf::from(format!("{prefix}.{}.bedgraph", metric.cli_name()))
    }

    /// Every file that is written.
    fn output_files(&self) -> Vec<PathBuf> {
        match &self.output {
            ProfileOutput::Tsv(path) | ProfileOutput::BedGraph(path) => {
                path.iter().cloned().collect()
            }
            ProfileOutput::BedGraphPrefix(prefix) => self
                .metrics
                .iter()
                .map(|&m| Self::prefix_file(prefix, m))
                .collect(),
        }
    }

    /// The `track` line of a metric's bedGraph.
    pub fn track_line(&self, metric: Metric) -> String {
        let what = match metric {
            Metric::Gc => "GC fraction",
            Metric::ObsExp => "CpG obs/exp",
            Metric::CpgDensity => "CpGs per bp",
            Metric::CpgCount => "CpG count",
        };
        let ProfileParams { window, step } = self.params;
        let geometry = if step == window {
            format!("{window}-bp windows")
        } else {
            format!("{window}-bp windows, step {step}")
        };
        format!(
            "track type=bedGraph name=\"cpgisle_{}\" description=\"{what}, {geometry} (cpgisle profile)\"",
            metric.column()
        )
    }
}

/// Provenance: merging, flanks and clusters (only those enabled).
fn describe_annotation(s: &mut String, p: &PipelineOptions) {
    if let Some(m) = p.merge {
        let _ = write!(s, " merge_gap={} merge_refilter={}", m.gap, m.refilter);
    }
    let f = &p.flanks;
    if f.any() {
        let kinds: Vec<&str> = [
            (f.shores, "shores"),
            (f.shelves, "shelves"),
            (f.open_sea, "open_sea"),
        ]
        .into_iter()
        .filter_map(|(on, name)| on.then_some(name))
        .collect();
        let _ = write!(
            s,
            " flanks={} shore_width={} shelf_width={}",
            kinds.join(","),
            f.shore_width,
            f.shelf_width
        );
    }
    if let Some(c) = p.cluster {
        let _ = write!(
            s,
            " cluster_gap={} cluster_min_members={}",
            c.gap, c.min_members
        );
    }
}

/// Provenance: island measures and the filter on the copy number.
fn describe_measures(s: &mut String, set: MeasureSet, kmer: Option<&KmerCounting>) {
    let names: Vec<&str> = [(set.kmer_copies, "kmer"), (set.flank_contrast, "flank")]
        .into_iter()
        .filter_map(|(on, name)| on.then_some(name))
        .collect();
    if !names.is_empty() {
        let _ = write!(s, " measures={}", names.join(","));
    }
    if let Some(re) = kmer.and_then(|k| k.exclude.as_ref()) {
        let _ = write!(s, " kmer_exclude_regex={}", re.as_str());
    }
    if let Some(max) = kmer.and_then(|k| k.max_copies) {
        let _ = write!(s, " max_kmer_copies={max}");
    }
}

/// Provenance: statistics, masking and inputs.
fn describe_inputs(s: &mut String, formula: ObsExpFormula, mask: MaskPolicy, inputs: &[PathBuf]) {
    let _ = write!(
        s,
        " obs_exp_formula={} mask={} inputs=",
        match formula {
            ObsExpFormula::Ggf => "ggf",
            ObsExpFormula::Saxonov => "saxonov",
        },
        match mask {
            MaskPolicy::Ignore => "none",
            MaskPolicy::SoftToN => "soft",
        },
    );
    let names: Vec<String> = inputs.iter().map(|p| basename(p)).collect();
    s.push_str(&names.join(","));
}

/// Provenance: contig selection.
fn describe_selection(s: &mut String, sel: &ContigSelection) {
    if let Some(list) = &sel.names {
        let _ = write!(s, " contigs={}", list.join(","));
    }
    if let Some(path) = &sel.names_file {
        let _ = write!(s, " contigs_file={}", basename(path));
    }
    if let Some(re) = &sel.exclude {
        let _ = write!(s, " exclude_regex={}", re.as_str());
    }
    if sel.min_length > 0 {
        let _ = write!(s, " min_contig_length={}", sel.min_length);
    }
}

fn obs_exp_formula(f: cli::ObsExpFormula) -> ObsExpFormula {
    match f {
        cli::ObsExpFormula::Ggf => ObsExpFormula::Ggf,
        cli::ObsExpFormula::Saxonov => ObsExpFormula::Saxonov,
    }
}

fn mask_policy(s: &SequenceOpts) -> MaskPolicy {
    match s.mask {
        cli::MaskPolicy::None => MaskPolicy::Ignore,
        cli::MaskPolicy::Soft => MaskPolicy::SoftToN,
    }
}

fn input_format(s: &SequenceOpts) -> InputFormat {
    match s.input_format {
        cli::InputFormat::Auto => InputFormat::Auto,
        cli::InputFormat::Fasta => InputFormat::Fasta,
        cli::InputFormat::TwoBit => InputFormat::TwoBit,
    }
}

fn basename(p: &Path) -> String {
    p.file_name().map_or_else(
        || p.display().to_string(),
        |n| n.to_string_lossy().into_owned(),
    )
}

/// Compile the regular expression of `option`.
fn regex(option: &str, re: Option<&str>) -> Result<Option<Regex>, UsageError> {
    re.map(|re| Regex::new(re).map_err(|e| UsageError::invalid(format!("invalid {option}: {e}"))))
        .transpose()
}

/// `--measures`, `--kmer-exclude-regex` and `--max-kmer-copies`.
fn measures(
    m: &MeasureOpts,
    o: &OutputOpts,
) -> Result<(MeasureSet, Option<KmerCounting>), UsageError> {
    let set = MeasureSet {
        kmer_copies: m.measures.contains(&cli::Measure::Kmer),
        flank_contrast: m.measures.contains(&cli::Measure::Flank),
    };
    let fixed_columns = match o.format {
        cli::OutputFormat::Bed => !o.bed_extra,
        cli::OutputFormat::Ucsc => true,
        _ => false,
    };
    if set.any() && fixed_columns {
        return Err(UsageError::conflict(
            "--measures adds columns, which this format does not have; use -f tsv, gff3, json \
             or ndjson, or -f bed with --bed-extra",
        ));
    }
    let max_copies = m.max_kmer_copies;
    if max_copies.is_some_and(|n| !n.is_finite() || n < 0.0) {
        return Err(UsageError::invalid(
            "--max-kmer-copies must be a number of at least 0",
        ));
    }
    let counting = set.kmer_copies || max_copies.is_some();
    if m.kmer_exclude_regex.is_some() && !counting {
        return Err(UsageError::conflict(
            "--kmer-exclude-regex only applies with --measures kmer or --max-kmer-copies",
        ));
    }
    let exclude = regex("--kmer-exclude-regex", m.kmer_exclude_regex.as_deref())?;
    Ok((
        set,
        counting.then_some(KmerCounting {
            exclude,
            max_copies,
        }),
    ))
}

/// The sequence is read again to count its k-mers (DESIGN §8.6).
fn check_rereadable(inputs: &[PathBuf]) -> Result<(), UsageError> {
    if inputs.iter().any(|p| reads_once(p)) {
        return Err(UsageError::conflict(
            "--measures kmer and --max-kmer-copies read the sequence more than once, which \
             standard input and pipes do not allow; use a file",
        ));
    }
    Ok(())
}

/// Contig selection options; the regular expression is compiled here so a
/// bad pattern is a usage error.
fn contig_selection(s: &SequenceOpts) -> Result<ContigSelection, UsageError> {
    let exclude = regex("--exclude-regex", s.exclude_regex.as_deref())?;
    let names = s.contigs.as_ref().map(|list| {
        list.iter()
            .map(|n| n.trim().to_owned())
            .filter(|n| !n.is_empty())
            .collect::<Vec<_>>()
    });
    if names.as_ref().is_some_and(Vec::is_empty) {
        return Err(UsageError::invalid("--contigs needs at least one name"));
    }
    Ok(ContigSelection {
        names,
        names_file: s.contigs_file.clone(),
        exclude,
        min_length: s.min_contig_length.unwrap_or(0),
    })
}

/// Merging, flank and cluster options. `--merge-refilter` needs the
/// detector's filters, so only `detect` (`has_detector`) accepts it.
fn pipeline_options(
    an: &AnnotationOpts,
    formula: ObsExpFormula,
    has_detector: bool,
    chunk_size: u64,
) -> Result<PipelineOptions, UsageError> {
    if an.shores && an.shore_width == 0 {
        return Err(UsageError::invalid(
            "--shore-width must be at least 1 with --shores",
        ));
    }
    if an.shelves && an.shelf_width == 0 {
        return Err(UsageError::invalid(
            "--shelf-width must be at least 1 with --shelves",
        ));
    }
    if an.cluster_min_members == 0 {
        return Err(UsageError::invalid(
            "--cluster-min-members must be at least 1",
        ));
    }
    if an.merge_refilter && !has_detector {
        return Err(UsageError::conflict(
            "--merge-refilter re-applies a detector's filters and is only available with `detect`",
        ));
    }
    Ok(PipelineOptions {
        formula,
        merge: an.merge_gap.map(|gap| MergeParams {
            gap,
            refilter: an.merge_refilter,
        }),
        flanks: FlankParams {
            shore_width: an.shore_width,
            shelf_width: an.shelf_width,
            shores: an.shores,
            shelves: an.shelves,
            open_sea: an.open_sea,
        },
        cluster: an.cluster_gap.map(|gap| ClusterParams {
            gap,
            min_members: an.cluster_min_members,
        }),
        measures: MeasureSet::default(),
        chunk_size,
    })
}

/// Output format, destination and the reported feature kinds.
fn output_config(
    o: &OutputOpts,
    pipeline: &PipelineOptions,
    label: &str,
    bedgraph_track: bool,
) -> Result<OutputConfig, UsageError> {
    let format = match o.format {
        cli::OutputFormat::Bed => OutputFormat::Bed,
        cli::OutputFormat::Ucsc => OutputFormat::Ucsc,
        cli::OutputFormat::Tsv => OutputFormat::Tsv,
        cli::OutputFormat::Gff3 => OutputFormat::Gff3,
        cli::OutputFormat::Json => OutputFormat::Json,
        cli::OutputFormat::Ndjson => OutputFormat::Ndjson,
    };
    if format != OutputFormat::Bed && o.bed_extra {
        return Err(UsageError::conflict("--bed-extra only applies to -f bed"));
    }
    if format != OutputFormat::Bed && o.track_line && !bedgraph_track {
        return Err(UsageError::conflict(
            "--track-line only applies to -f bed (and to the bedGraph of detect hmm --track)",
        ));
    }
    let f = &pipeline.flanks;
    let kinds: Vec<FeatureKind> = [
        (true, FeatureKind::Island),
        (f.shores, FeatureKind::Shore),
        (f.shelves, FeatureKind::Shelf),
        (f.open_sea, FeatureKind::OpenSea),
        (pipeline.cluster.is_some(), FeatureKind::Cluster),
    ]
    .into_iter()
    .filter_map(|(on, k)| on.then_some(k))
    .collect();
    if format == OutputFormat::Ucsc && kinds.len() > 1 {
        return Err(UsageError::conflict(
            "-f ucsc writes islands only; use another format with --shores, --shelves, \
             --open-sea or --cluster-gap",
        ));
    }
    let target = match &o.prefix {
        Some(prefix) if prefix.is_empty() => {
            return Err(UsageError::invalid("--prefix must not be empty"));
        }
        Some(prefix) => OutputTarget::Prefix(prefix.clone()),
        None => OutputTarget::Single(output_path(o.output.as_ref())),
    };
    Ok(OutputConfig {
        format,
        target,
        writer: WriterOptions {
            bed_extra: o.bed_extra,
            provenance: None,
            track_line: None,
            measures: pipeline.measures,
        },
        kinds,
        track_label: (o.track_line && format == OutputFormat::Bed).then(|| label.to_owned()),
    })
}

/// `-o`: `-` is stdout.
fn output_path(path: Option<&PathBuf>) -> Option<PathBuf> {
    path.filter(|p| p.as_os_str() != "-").cloned()
}

fn check_stdin(inputs: &[PathBuf]) -> Result<(), UsageError> {
    if inputs.iter().filter(|p| p.as_os_str() == "-").count() > 1 {
        return Err(UsageError::invalid(
            "standard input (-) can be read only once",
        ));
    }
    Ok(())
}

/// No output file may be one of the files that are read (creating it would
/// destroy the input), and no two outputs may go to the same file.
fn check_files(read: &[&PathBuf], outputs: &[PathBuf]) -> Result<(), UsageError> {
    for (i, out) in outputs.iter().enumerate() {
        if let Some(input) = read.iter().find(|p| same_file(p, out)) {
            return Err(UsageError::conflict(format!(
                "the output file {} is also read as {}; writing it would destroy the input",
                out.display(),
                input.display()
            )));
        }
        if let Some(other) = outputs[..i].iter().find(|p| same_file(p, out)) {
            return Err(UsageError::conflict(format!(
                "two outputs would be written to the same file ({} and {}); choose different names",
                other.display(),
                out.display()
            )));
        }
    }
    Ok(())
}

/// True if both paths name the same regular file, whether or not it exists
/// yet. Devices and pipes (`/dev/null`) can be shared. Hard links are not
/// recognised on Windows, where the standard library cannot identify files.
fn same_file(a: &Path, b: &Path) -> bool {
    if a.as_os_str() == "-" || b.as_os_str() == "-" {
        return false;
    }
    if let (Ok(ma), Ok(mb)) = (std::fs::metadata(a), std::fs::metadata(b)) {
        if !ma.is_file() || !mb.is_file() {
            return false;
        }
        // Hard links are one file with several paths.
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            return (ma.dev(), ma.ino()) == (mb.dev(), mb.ino());
        }
    }
    resolved(a) == resolved(b)
}

/// The path without symbolic links, `.` and `..`, as far as it exists.
fn resolved(path: &Path) -> PathBuf {
    if let Ok(p) = path.canonicalize() {
        return p;
    }
    let dir = match path.parent() {
        Some(d) if !d.as_os_str().is_empty() => d,
        _ => Path::new("."),
    };
    match (dir.canonicalize(), path.file_name()) {
        (Ok(dir), Some(name)) => dir.join(name),
        // Compares component by component, so `./x` and `x` are still equal.
        _ => path
            .components()
            .filter(|c| !matches!(c, std::path::Component::CurDir))
            .collect(),
    }
}

/// `hmm` detector parameters (filters inclusive; ALGORITHMS §4.2).
fn hmm_params(a: &HmmArgs, formula: ObsExpFormula) -> AlgorithmParams {
    let t = a.thresholds.values();
    let h = &a.hmm;
    AlgorithmParams::Hmm {
        params: Box::new(HmmParams {
            decode: match h.decode {
                cli::HmmDecode::Viterbi => Decode::Viterbi,
                cli::HmmDecode::Posterior => Decode::Posterior,
            },
            min_post: h.min_post,
            break_n: h.break_n,
            min_length: t.min_length,
            min_gc: t.min_gc,
            min_obs_exp: t.min_obs_exp,
            formula,
            track: h.track.is_some(),
            track_decimals: h.track_decimals,
            ..HmmParams::default()
        }),
        model_file: h.params.clone(),
    }
}

/// `ucsc` detector parameters.
fn ucsc_params(a: &UcscArgs, formula: ObsExpFormula) -> UcscParams {
    let t = a.thresholds.values();
    let u = &a.ucsc;
    UcscParams {
        cg_score: u.cg_score,
        non_cg_score: u.non_cg_score,
        min_score: u.min_score,
        segment_mode: match u.segment_mode {
            cli::SegmentMode::Rt => SegmentMode::RuzzoTompa,
            cli::SegmentMode::Reset => SegmentMode::Reset,
        },
        min_length: t.min_length,
        min_gc: t.min_gc,
        min_obs_exp: t.min_obs_exp,
        formula,
    }
}

/// `ggf` detector parameters (comparisons as published; ALGORITHMS §2).
fn ggf_params(a: &GgfArgs, formula: ObsExpFormula) -> GgfParams {
    let t = a.thresholds.values();
    GgfParams {
        window: a.window.window,
        min_length: t.min_length,
        length_cmp: Comparison::AtLeast,
        criteria: Criteria {
            min_gc: t.min_gc,
            gc_cmp: Comparison::AtLeast,
            min_obs_exp: t.min_obs_exp,
            obs_exp_cmp: Comparison::Greater,
            formula,
        },
        reevaluate: a.window.reevaluate,
    }
}

/// `takai-jones` detector parameters (comparisons as published; ALGORITHMS §2).
fn takai_jones_params(a: &TakaiJonesArgs, formula: ObsExpFormula) -> TakaiJonesParams {
    let t = a.thresholds.values();
    TakaiJonesParams {
        window: a.window.window,
        min_length: t.min_length,
        criteria: Criteria {
            min_gc: t.min_gc,
            min_obs_exp: t.min_obs_exp,
            formula,
            ..TakaiJonesParams::default().criteria
        },
        min_window_cpg: a.window.min_cpg,
        join_gap: a.window.join_gap,
        ..TakaiJonesParams::default()
    }
}

/// `cpgcluster` detector parameters. Genome-scope statistics need a second
/// pass over the input, which standard input cannot provide.
fn cpgcluster_params(a: &CpgclusterArgs) -> Result<CpgclusterParams, UsageError> {
    let o = &a.cluster;
    let scope = match o.stats_scope {
        cli::StatsScope::Contig => StatsScope::Contig,
        cli::StatsScope::Genome => StatsScope::Genome,
    };
    if scope == StatsScope::Genome && a.common.inputs.iter().any(|p| reads_once(p)) {
        return Err(UsageError::conflict(
            "--stats-scope genome reads the input twice and cannot be used with standard \
             input (-) or a pipe; use a file or --stats-scope contig",
        ));
    }
    Ok(CpgclusterParams {
        distance_percentile: o.distance_percentile,
        max_p_value: o.max_p_value,
        scope,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::{Cli, Command};
    use clap::Parser;

    fn cfg_for(algorithm: &str, args: &[&str]) -> Result<RunConfig, UsageError> {
        let mut v = vec!["cpgisle", "detect", algorithm];
        v.extend_from_slice(args);
        v.push("in.fa");
        let Command::Detect { algorithm } = Cli::try_parse_from(v).unwrap().command else {
            unreachable!("parsed `detect`")
        };
        RunConfig::from_detect(&algorithm)
    }

    fn cfg(args: &[&str]) -> Result<RunConfig, UsageError> {
        cfg_for("ucsc", args)
    }

    #[test]
    fn defaults() {
        let c = cfg(&[]).unwrap();
        assert_eq!(c.algorithm, AlgorithmParams::Ucsc(UcscParams::default()));
        assert_eq!(c.output.format, OutputFormat::Bed);
        assert_eq!(c.mask, MaskPolicy::Ignore);
        assert_eq!(c.output.target, OutputTarget::Single(None));
        assert_eq!(c.output.kinds, vec![FeatureKind::Island]);
        assert!(c.output.writer.provenance.is_some());
        assert!(c.pipeline.merge.is_none() && c.pipeline.cluster.is_none());
        assert!(!c.pipeline.flanks.any());
    }

    #[test]
    fn thresholds_override_defaults() {
        let c = cfg(&[
            "--min-length",
            "499",
            "--min-gc",
            "0.55",
            "--min-obs-exp",
            "0.65",
        ])
        .unwrap();
        let AlgorithmParams::Ucsc(u) = c.algorithm else {
            panic!()
        };
        assert_eq!((u.min_length, u.min_gc, u.min_obs_exp), (499, 0.55, 0.65));
    }

    #[test]
    fn provenance_ignores_performance_options() {
        let a = cfg(&["-t", "1", "--chunk-size", "5"]).unwrap();
        let b = cfg(&["-t", "8"]).unwrap();
        assert_eq!(a.provenance(), b.provenance());
        assert!(a.provenance().contains("detect ucsc min_length=200"));
        assert!(a.provenance().ends_with("inputs=in.fa"));
    }

    #[test]
    fn hmm_parameters_and_track() {
        let c = cfg_for("hmm", &[]).unwrap();
        assert_eq!(
            c.algorithm,
            AlgorithmParams::Hmm {
                params: Box::new(HmmParams::default()),
                model_file: None
            }
        );
        assert!(c.track.is_none());
        assert!(c.provenance().contains(
            "detect hmm min_length=0 min_gc=0 min_obs_exp=0 params=embedded decode=viterbi \
             min_post=0.5 break_n=1000"
        ));
        let c = cfg_for(
            "hmm",
            &[
                "--decode",
                "posterior",
                "--min-post",
                "0.9",
                "--track",
                "t.bedgraph",
                "--params",
                "m.toml",
                "-f",
                "tsv",
                "--track-line",
                "--min-length",
                "200",
            ],
        )
        .unwrap();
        let AlgorithmParams::Hmm { params, model_file } = &c.algorithm else {
            panic!()
        };
        assert_eq!(
            (
                params.decode,
                params.min_post,
                params.track,
                params.min_length
            ),
            (Decode::Posterior, 0.9, true, 200)
        );
        assert_eq!(model_file.as_deref(), Some(Path::new("m.toml")));
        let t = c.track.clone().unwrap();
        assert_eq!(t.path.as_deref(), Some(Path::new("t.bedgraph")));
        assert!(t.track_line.unwrap().starts_with("track type=bedGraph"));
        assert!(c.output.track_label.is_none());
        assert!(
            c.provenance()
                .contains("params=m.toml decode=posterior min_post=0.9")
        );
        assert!(cfg_for("hmm", &["--min-post", "0"]).is_err());
        assert!(cfg_for("hmm", &["--track", "-"]).is_err());
        assert!(cfg_for("hmm", &["--track", "-", "-o", "x.bed"]).is_ok());
        assert!(cfg_for("ucsc", &["-f", "tsv", "--track-line"]).is_err());
    }

    #[test]
    fn per_algorithm_parameters() {
        let g = cfg_for("ggf", &["--window", "100", "--reevaluate"]).unwrap();
        assert_eq!(
            g.algorithm,
            AlgorithmParams::Ggf(GgfParams {
                window: 100,
                reevaluate: true,
                ..GgfParams::default()
            })
        );
        assert!(
            g.provenance()
                .contains("detect ggf min_length=200 min_gc=0.5 min_obs_exp=0.6 window=100")
        );
        let t = cfg_for("takai-jones", &["--min-cpg", "0", "--join-gap", "0"]).unwrap();
        assert_eq!(
            t.algorithm,
            AlgorithmParams::TakaiJones(TakaiJonesParams {
                min_window_cpg: 0,
                join_gap: 0,
                ..TakaiJonesParams::default()
            })
        );
        assert!(t.provenance().contains(
            "detect takai-jones min_length=500 min_gc=0.55 min_obs_exp=0.65 window=200 min_cpg=0 join_gap=0"
        ));
        let t = cfg_for("takai-jones", &[]).unwrap();
        assert_eq!(
            t.algorithm,
            AlgorithmParams::TakaiJones(TakaiJonesParams::default())
        );
        assert!(cfg_for("takai-jones", &["--window", "1"]).is_err());
        let c = cfg_for("cpgcluster", &[]).unwrap();
        assert_eq!(
            c.algorithm,
            AlgorithmParams::Cpgcluster(CpgclusterParams::default())
        );
        assert!(c.provenance().contains(
            "detect cpgcluster distance_percentile=50 max_p_value=1e-5 stats_scope=contig"
        ));
        assert!(cfg_for("cpgcluster", &["--max-p-value", "0"]).is_err());
        assert!(cfg_for("ggf", &["--window", "1"]).is_err());
    }

    #[test]
    fn genome_scope_rejects_stdin() {
        let mut v = vec![
            "cpgisle",
            "detect",
            "cpgcluster",
            "--stats-scope",
            "genome",
            "-",
        ];
        let Command::Detect { algorithm } = Cli::try_parse_from(v.clone()).unwrap().command else {
            unreachable!("parsed `detect`")
        };
        let e = RunConfig::from_detect(&algorithm).unwrap_err();
        assert!(e.msg.contains("standard input"), "{}", e.msg);
        v[4] = "contig";
        let Command::Detect { algorithm } = Cli::try_parse_from(v).unwrap().command else {
            unreachable!("parsed `detect`")
        };
        assert!(RunConfig::from_detect(&algorithm).is_ok());
    }

    #[test]
    fn bed_only_options() {
        assert!(cfg(&["-f", "tsv", "--bed-extra"]).is_err());
        assert!(cfg(&["-f", "bed", "--track-line"]).is_ok());
    }

    #[test]
    fn parameter_ranges() {
        assert!(cfg(&["--min-gc", "1.2"]).is_err());
        assert!(cfg(&["--cg-score", "0"]).is_err());
    }

    #[test]
    fn contig_selection_options() {
        let c = cfg(&[
            "--contigs",
            "chr1, chr2",
            "--exclude-regex",
            "_alt$",
            "--min-contig-length",
            "1000",
        ])
        .unwrap();
        let sel = &c.selection;
        assert_eq!(sel.names, Some(vec!["chr1".to_owned(), "chr2".to_owned()]));
        assert!(
            sel.exclude
                .as_ref()
                .unwrap()
                .is_match("chr1_KI270762v1_alt")
        );
        assert_eq!(sel.min_length, 1000);
        assert!(c.provenance().ends_with(
            "inputs=in.fa contigs=chr1,chr2 exclude_regex=_alt$ min_contig_length=1000"
        ));
        let e = cfg(&["--exclude-regex", "("]).unwrap_err();
        assert!(e.msg.contains("invalid --exclude-regex"), "{}", e.msg);
    }

    #[test]
    fn no_header_drops_provenance() {
        assert!(
            cfg(&["--no-header"])
                .unwrap()
                .output
                .writer
                .provenance
                .is_none()
        );
    }

    #[test]
    fn annotation_options() {
        let c = cfg(&[
            "--shores",
            "--shelves",
            "--shelf-width",
            "1000",
            "--merge-gap",
            "50",
            "--merge-refilter",
            "--cluster-gap",
            "300",
            "--prefix",
            "out/p",
        ])
        .unwrap();
        let p = &c.pipeline;
        assert_eq!(
            p.merge,
            Some(MergeParams {
                gap: 50,
                refilter: true
            })
        );
        assert_eq!(
            (p.flanks.shores, p.flanks.shelves, p.flanks.open_sea),
            (true, true, false)
        );
        assert_eq!((p.flanks.shore_width, p.flanks.shelf_width), (2000, 1000));
        assert_eq!(
            p.cluster,
            Some(ClusterParams {
                gap: 300,
                min_members: 2
            })
        );
        assert_eq!(
            c.output.kinds,
            vec![
                FeatureKind::Island,
                FeatureKind::Shore,
                FeatureKind::Shelf,
                FeatureKind::Cluster
            ]
        );
        assert_eq!(c.output.target, OutputTarget::Prefix("out/p".into()));
        assert!(c.provenance().contains(
            "detect ucsc min_length=200 min_gc=0.5 min_obs_exp=0.6 cg_score=17 non_cg_score=-1 \
             min_score=0 segment_mode=rt merge_gap=50 merge_refilter=true flanks=shores,shelves \
             shore_width=2000 shelf_width=1000 cluster_gap=300 cluster_min_members=2 obs_exp_formula=ggf"
        ));
        for (args, msg) in [
            (
                &["--shores", "--shore-width", "0"][..],
                "--shore-width must be at least 1",
            ),
            (
                &["--cluster-gap", "5", "--cluster-min-members", "0"],
                "at least 1",
            ),
            (&["-f", "ucsc", "--open-sea"], "-f ucsc writes islands only"),
            (&["--prefix", ""], "--prefix must not be empty"),
        ] {
            let e = cfg(args).unwrap_err();
            assert!(e.msg.contains(msg), "{args:?}: {}", e.msg);
        }
        assert!(cfg(&["-f", "ucsc", "--merge-gap", "5"]).is_ok());
        let t = cfg(&["--track-line", "--shores", "--prefix", "p"]).unwrap();
        assert_eq!(
            t.output
                .writer_options(Some(FeatureKind::Shore))
                .track_line
                .unwrap(),
            "track name=\"cpgisle_shores\" description=\"CpG shores (cpgisle ucsc)\""
        );
    }

    fn annotate_cfg(args: &[&str]) -> Result<AnnotateConfig, UsageError> {
        let mut v = vec!["cpgisle", "annotate", "--islands", "isl.bed"];
        v.extend_from_slice(args);
        let Command::Annotate(a) = Cli::try_parse_from(v).unwrap().command else {
            unreachable!("parsed `annotate`")
        };
        AnnotateConfig::from_args(&a)
    }

    #[test]
    fn annotate_options() {
        let c = annotate_cfg(&["--genome", "g.fa", "--mask", "soft", "--shores"]).unwrap();
        assert_eq!(
            c.reference,
            Reference::Genome {
                path: "g.fa".into(),
                format: InputFormat::Auto,
                mask: MaskPolicy::SoftToN
            }
        );
        assert!(c.provenance().ends_with(
            "annotate islands=isl.bed flanks=shores shore_width=2000 shelf_width=2000 \
             obs_exp_formula=ggf mask=soft inputs=g.fa"
        ));
        let c = annotate_cfg(&["--chrom-sizes", "s.txt", "--contigs", "chr1"]).unwrap();
        assert_eq!(c.reference, Reference::ChromSizes("s.txt".into()));
        assert!(
            c.provenance()
                .ends_with("annotate islands=isl.bed chrom_sizes=s.txt contigs=chr1")
        );
        for (args, msg) in [
            (
                &["--chrom-sizes", "s", "--mask", "soft"][..],
                "only with --genome",
            ),
            (
                &["--genome", "g", "--merge-gap", "0", "--merge-refilter"],
                "only available with `detect`",
            ),
        ] {
            let e = annotate_cfg(args).unwrap_err();
            assert!(e.msg.contains(msg), "{args:?}: {}", e.msg);
        }
        let mut v = vec!["cpgisle", "annotate", "--islands", "-", "--genome", "-"];
        let Command::Annotate(a) = Cli::try_parse_from(v.clone()).unwrap().command else {
            unreachable!()
        };
        assert!(AnnotateConfig::from_args(&a).is_err());
        v.truncate(4);
        assert!(
            Cli::try_parse_from(v).is_err(),
            "--genome or --chrom-sizes is required"
        );
    }
}
