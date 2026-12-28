//! Command-line interface definition (clap derive). See `docs/DESIGN.md` §11.
//!
//! `cpgisle detect <ALGORITHM> [OPTIONS] <INPUT>...`: each algorithm is a
//! subcommand with its own options, and every parameter's default is the value
//! of the algorithm's original publication. Options shared by all algorithms
//! (sequence handling, annotation, output, performance) live in
//! [`CommonArgs`].

// CLI option structs are naturally made of independent on/off flags.
#![allow(clippy::struct_excessive_bools)]
// Doc comments are clap help text: placeholders such as `PREFIX.<ext>` are
// meant literally, not as HTML.
#![allow(rustdoc::invalid_html_tags)]

use std::path::PathBuf;

use clap::{ArgAction, Args, Parser, Subcommand, ValueEnum};

/// CpG island detection with pluggable algorithms.
#[derive(Debug, Parser)]
#[command(
    name = "cpgisle",
    // Usage lines say `cpgisle` on every platform (not `cpgisle.exe`).
    bin_name = "cpgisle",
    version,
    propagate_version = true,
    after_help = "Documentation: https://github.com/bx-dojo/cpgisle/blob/main/docs/USAGE.md\n\
                  Citing: CITATION.cff in the repository; each `detect` algorithm's --help lists its references."
)]
pub struct Cli {
    /// Options shared by all subcommands.
    #[command(flatten)]
    pub general: GeneralOpts,

    /// The subcommand to run.
    #[command(subcommand)]
    pub command: Command,
}

/// Subcommands.
#[derive(Debug, Subcommand)]
pub enum Command {
    /// Find CpG islands with the chosen algorithm (and optionally annotate
    /// shores, shelves, clusters).
    #[command(arg_required_else_help = true)]
    Detect {
        /// Detection algorithm and its options.
        #[command(subcommand)]
        algorithm: DetectAlgorithm,
    },
    /// Per-contig composition: base counts, CpGs, GC and CpG fractions,
    /// obs/exp (over non-N bases) and the median CpG distance.
    #[command(arg_required_else_help = true)]
    Stats(Box<StatsArgs>),
    /// Shores, shelves, open sea, merging and clusters for existing islands
    /// (a BED file), with statistics when the genome sequence is given.
    #[command(arg_required_else_help = true)]
    Annotate(Box<AnnotateArgs>),
    /// Sliding-window GC fraction, CpG obs/exp, CpG density and CpG count,
    /// as TSV or bedGraph.
    #[command(arg_required_else_help = true)]
    Profile(Box<ProfileArgs>),
    /// Fit `detect hmm` parameters: counts inside and outside known islands,
    /// or Baum–Welch; writes a TOML parameter file.
    #[command(name = "hmm-fit", arg_required_else_help = true)]
    HmmFit(Box<HmmFitArgs>),
}

/// `cpgisle hmm-fit`.
#[derive(Debug, Args)]
#[command(group(
    clap::ArgGroup::new("method")
        .required(true)
        .args(["islands", "baum_welch"])
))]
pub struct HmmFitArgs {
    /// Genome sequence.
    #[arg(long, value_name = "SEQ", help_heading = "Input")]
    pub genome: PathBuf,

    /// Supervised fit: island BED file (`chrom start end`, further columns
    /// ignored); positions inside are the island state.
    #[arg(long, value_name = "BED", help_heading = "Input")]
    pub islands: Option<PathBuf>,

    /// Unsupervised fit: Baum–Welch (expectation–maximization), reading the
    /// genome once per iteration.
    #[arg(long, help_heading = "Fitting")]
    pub baum_welch: bool,

    /// Baum–Welch: starting parameters [default: embedded parameters].
    #[arg(
        long,
        value_name = "TOML",
        conflicts_with = "islands",
        help_heading = "Fitting"
    )]
    pub params: Option<PathBuf>,

    /// Baum–Welch: maximum number of iterations.
    #[arg(
        long,
        value_name = "N",
        default_value_t = 100,
        conflicts_with = "islands",
        help_heading = "Fitting"
    )]
    pub max_iterations: u32,

    /// Baum–Welch: stop when the log-likelihood improves by less than this
    /// per base (natural log).
    #[arg(
        long,
        value_name = "X",
        default_value_t = 1e-7,
        conflicts_with = "islands",
        help_heading = "Fitting"
    )]
    pub tolerance: f64,

    /// Added to every dinucleotide and transition count.
    #[arg(
        long,
        value_name = "X",
        default_value_t = 1.0,
        help_heading = "Fitting"
    )]
    pub pseudocount: f64,

    /// Split the sequence at runs of N longer than this (bp), as in
    /// `detect hmm`.
    #[arg(
        long,
        value_name = "BP",
        default_value_t = 1000,
        help_heading = "Fitting"
    )]
    pub break_n: u64,

    /// Sequence handling and contig selection.
    #[command(flatten)]
    pub sequence: SequenceOpts,

    /// Parameter file to write (`-` = stdout) [default: stdout].
    #[arg(short, long, value_name = "PATH|-", help_heading = "Output")]
    pub output: Option<PathBuf>,

    /// Threading and chunking.
    #[command(flatten)]
    pub performance: PerformanceOpts,
}

/// `cpgisle profile`.
#[derive(Debug, Args)]
pub struct ProfileArgs {
    /// Input sequence file(s); `-` reads standard input.
    #[arg(value_name = "INPUT", required = true, num_args = 1.., help_heading = None)]
    pub inputs: Vec<PathBuf>,

    /// Window length.
    #[arg(
        long,
        value_name = "BP",
        default_value_t = 200,
        help_heading = "Profile"
    )]
    pub window: u64,

    /// Distance between window starts (at most the window length); bedGraph
    /// gives each window's value to its central STEP bases [default: the
    /// window length].
    #[arg(long, value_name = "BP", help_heading = "Profile")]
    pub step: Option<u64>,

    /// Metrics, comma-separated. All but cpg-count are computed over the
    /// window's ACGT bases and left empty if fewer than half are ACGT.
    #[arg(
        long,
        value_name = "LIST",
        value_enum,
        value_delimiter = ',',
        default_values_t = [ProfileMetric::Gc, ProfileMetric::ObsExp, ProfileMetric::CpgDensity, ProfileMetric::CpgCount],
        help_heading = "Profile"
    )]
    pub metric: Vec<ProfileMetric>,

    /// Statistics options.
    #[command(flatten)]
    pub statistics: StatisticsOpts,

    /// Sequence handling and contig selection.
    #[command(flatten)]
    pub sequence: SequenceOpts,

    /// Output format.
    #[arg(short, long, value_enum, default_value_t = ProfileFormat::Tsv, help_heading = "Output")]
    pub format: ProfileFormat,

    /// Output file (`-` = stdout); a `.gz` extension writes bgzip [default: stdout].
    #[arg(
        short,
        long,
        value_name = "PATH|-",
        conflicts_with = "prefix",
        help_heading = "Output"
    )]
    pub output: Option<PathBuf>,

    /// bedGraph: write one file per metric, PREFIX.<metric>.bedgraph.
    #[arg(long, value_name = "PREFIX", help_heading = "Output")]
    pub prefix: Option<String>,

    /// Do not write the provenance header line (TSV).
    #[arg(long, help_heading = "Output")]
    pub no_header: bool,

    /// Write a UCSC `track type=bedGraph` line at the top of bedGraph output.
    #[arg(long, help_heading = "Output")]
    pub track_line: bool,

    /// Worker threads (0 = all logical cores).
    #[arg(
        short,
        long,
        value_name = "N",
        default_value_t = 0,
        help_heading = "Performance"
    )]
    pub threads: usize,

    /// Split the work on each contig into chunks of this many bases (0 = off).
    #[arg(
        long,
        value_name = "BP",
        default_value_t = crate::config::DEFAULT_CHUNK_SIZE,
        help_heading = "Performance"
    )]
    pub chunk_size: u64,
}

/// A `profile` metric (`--metric`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ProfileMetric {
    /// (C + G) / ACGT bases.
    Gc,
    /// Observed/expected CpG ratio (--obs-exp-formula).
    ObsExp,
    /// CpGs per ACGT base.
    CpgDensity,
    /// Number of CpGs.
    CpgCount,
}

/// `profile` output format.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ProfileFormat {
    /// Tab-separated: one row per window, one column per metric.
    Tsv,
    /// bedGraph of one metric (several with --prefix).
    Bedgraph,
}

/// `cpgisle annotate`.
#[derive(Debug, Args)]
#[command(group(
    clap::ArgGroup::new("reference")
        .required(true)
        .args(["genome", "chrom_sizes"])
))]
pub struct AnnotateArgs {
    /// Island BED file (`chrom start end`, further columns ignored); `-`
    /// reads standard input.
    #[arg(long, value_name = "BED", help_heading = "Input")]
    pub islands: PathBuf,

    /// Genome sequence: features get statistics, contigs their lengths.
    #[arg(long, value_name = "SEQ", help_heading = "Input")]
    pub genome: Option<PathBuf>,

    /// Contig lengths (`name size` per line, or a `.fai` index); no
    /// statistics.
    #[arg(long, value_name = "FILE", help_heading = "Input")]
    pub chrom_sizes: Option<PathBuf>,

    /// Statistics options.
    #[command(flatten)]
    pub statistics: StatisticsOpts,

    /// Sequence handling and contig selection.
    #[command(flatten)]
    pub sequence: SequenceOpts,

    /// Shores, shelves, merging and clustering.
    #[command(flatten)]
    pub annotation: AnnotationOpts,

    /// Island quality measures.
    #[command(flatten)]
    pub measures: MeasureOpts,

    /// Output format and destination.
    #[command(flatten)]
    pub output: OutputOpts,

    /// Worker threads (0 = all logical cores).
    #[arg(
        short,
        long,
        value_name = "N",
        default_value_t = 0,
        help_heading = "Performance"
    )]
    pub threads: usize,
}

/// `cpgisle stats`.
#[derive(Debug, Args)]
pub struct StatsArgs {
    /// Input sequence file(s); `-` reads standard input.
    #[arg(value_name = "INPUT", required = true, num_args = 1.., help_heading = None)]
    pub inputs: Vec<PathBuf>,

    /// Statistics options.
    #[command(flatten)]
    pub statistics: StatisticsOpts,

    /// Sequence handling and contig selection.
    #[command(flatten)]
    pub sequence: SequenceOpts,

    /// Output file (`-` = stdout) [default: stdout].
    #[arg(short, long, value_name = "PATH|-", help_heading = "Output")]
    pub output: Option<PathBuf>,

    /// Do not write the provenance header line.
    #[arg(long, help_heading = "Output")]
    pub no_header: bool,

    /// Worker threads (0 = all logical cores).
    #[arg(
        short,
        long,
        value_name = "N",
        default_value_t = 0,
        help_heading = "Performance"
    )]
    pub threads: usize,
}

/// `cpgisle detect <ALGORITHM>`. Defaults follow each original publication.
#[derive(Debug, Subcommand)]
pub enum DetectAlgorithm {
    /// UCSC running score (+17 CpG / −1 otherwise, maximal scoring segments),
    /// then length > 200 bp, GC > 50%, obs/exp > 0.6.
    #[command(arg_required_else_help = true, after_long_help = REFS_UCSC)]
    Ucsc(Box<UcscArgs>),
    /// Gardiner-Garden & Frommer 1987: 200-bp windows with GC ≥ 50% and
    /// obs/exp > 0.6, united.
    #[command(arg_required_else_help = true, after_long_help = REFS_GGF)]
    Ggf(Box<GgfArgs>),
    /// Takai & Jones 2002: stepwise 200-bp window search (≥ 7 CpGs per
    /// window), then length ≥ 500 bp, GC ≥ 55%, obs/exp ≥ 0.65.
    #[command(
        name = "takai-jones",
        arg_required_else_help = true,
        after_long_help = REFS_TAKAI_JONES
    )]
    TakaiJones(Box<TakaiJonesArgs>),
    /// CpGcluster (Hackenberg et al. 2006): CpGs closer than the median
    /// distance form clusters, kept if p < 1e-5.
    #[command(arg_required_else_help = true, after_long_help = REFS_CPGCLUSTER)]
    Cpgcluster(Box<CpgclusterArgs>),
    /// Two-state hidden Markov model (Durbin et al. 1998, Table 3.1):
    /// islands from the Viterbi path or the posterior probability.
    #[command(arg_required_else_help = true, after_long_help = REFS_HMM)]
    Hmm(Box<HmmArgs>),
}

// References shown by `cpgisle detect <ALGORITHM> --help` (checked against
// Crossref; the full list is in docs/USAGE.md and CITATION.cff). Macros, so
// that `concat!` can share them.
macro_rules! ggf_1987 {
    () => {
        "Gardiner-Garden M, Frommer M (1987). CpG islands in vertebrate genomes. \
         J Mol Biol 196:261–282. doi:10.1016/0022-2836(87)90689-9"
    };
}
macro_rules! saxonov_2006 {
    () => {
        "Saxonov S, Berg P, Brutlag DL (2006). A genome-wide analysis of CpG dinucleotides \
         in the human genome distinguishes two distinct classes of promoters. \
         PNAS 103:1412–1417. doi:10.1073/pnas.0510310103 (--obs-exp-formula saxonov)"
    };
}
macro_rules! takai_jones_2002 {
    () => {
        "Takai D, Jones PA (2002). Comprehensive analysis of CpG islands in human \
         chromosomes 21 and 22. PNAS 99:3740–3745. doi:10.1073/pnas.052410099"
    };
}
const REFS_UCSC: &str = concat!(
    "References:\n  ",
    "Larsen F, Gundersen G, Lopez R, Prydz H (1992). CpG islands as gene markers in the \
     human genome. Genomics 13:1095–1107. doi:10.1016/0888-7543(92)90024-M\n  ",
    "UCSC Genome Browser, CpG Islands track (cpgIslandExt): track description.\n  ",
    "Ruzzo WL, Tompa M (1999). A linear time algorithm for finding all maximal scoring \
     subsequences. Proc Int Conf Intell Syst Mol Biol (ISMB) 1999:234–241.\n  ",
    ggf_1987!(),
    " (obs/exp)\n  ",
    saxonov_2006!(),
);
const REFS_GGF: &str = concat!(
    "References:\n  ",
    ggf_1987!(),
    "\n  ",
    takai_jones_2002!(),
    " (the GGF criteria as quoted there)\n  ",
    saxonov_2006!(),
);
const REFS_TAKAI_JONES: &str = concat!(
    "References:\n  ",
    takai_jones_2002!(),
    "\n  ",
    ggf_1987!(),
    " (obs/exp)\n  ",
    saxonov_2006!(),
);
const REFS_CPGCLUSTER: &str = concat!(
    "References:\n  ",
    "Hackenberg M, Previti C, Luque-Escamilla PL, Carpena P, Martínez-Aroza J, Oliver JL \
     (2006). CpGcluster: a distance-based algorithm for CpG-island detection. \
     BMC Bioinformatics 7:446. doi:10.1186/1471-2105-7-446\n  ",
    ggf_1987!(),
    " (obs/exp)\n  ",
    saxonov_2006!(),
);
const REFS_HMM: &str = concat!(
    "References:\n  ",
    "Durbin R, Eddy SR, Krogh A, Mitchison G (1998). Biological Sequence Analysis: \
     Probabilistic Models of Proteins and Nucleic Acids, ch. 3. Cambridge University Press. \
     doi:10.1017/CBO9780511790492\n  ",
    ggf_1987!(),
    " (obs/exp)\n  ",
    saxonov_2006!(),
);

impl DetectAlgorithm {
    /// Subcommand name, as typed on the command line.
    pub fn name(&self) -> &'static str {
        match self {
            Self::Ucsc(_) => "ucsc",
            Self::Ggf(_) => "ggf",
            Self::TakaiJones(_) => "takai-jones",
            Self::Cpgcluster(_) => "cpgcluster",
            Self::Hmm(_) => "hmm",
        }
    }

    /// Options shared by every algorithm.
    pub fn common(&self) -> &CommonArgs {
        match self {
            Self::Ucsc(a) => &a.common,
            Self::Ggf(a) => &a.common,
            Self::TakaiJones(a) => &a.common,
            Self::Cpgcluster(a) => &a.common,
            Self::Hmm(a) => &a.common,
        }
    }
}

/// Logging and progress options (global).
#[derive(Debug, Args)]
#[command(next_help_heading = "General")]
pub struct GeneralOpts {
    /// Increase log verbosity (repeatable: -v, -vv, -vvv).
    #[arg(short, long, action = ArgAction::Count, global = true)]
    pub verbose: u8,

    /// Only print errors.
    #[arg(short, long, global = true, conflicts_with = "verbose")]
    pub quiet: bool,

    /// Show a progress bar on stderr.
    #[arg(long, global = true)]
    pub progress: bool,
}

/// Island filter thresholds, as plain values.
#[derive(Debug, Clone, Copy, PartialEq)]
#[allow(clippy::struct_field_names)] // `min_*` mirrors the option names
pub struct Thresholds {
    /// Minimum island length in bp.
    pub min_length: u64,
    /// Minimum GC fraction.
    pub min_gc: f64,
    /// Minimum observed/expected CpG ratio.
    pub min_obs_exp: f64,
}

/// Defines a thresholds option group whose defaults (and comparison wording in
/// `--help`) are those of one algorithm.
macro_rules! thresholds {
    ($name:ident, $algo:literal, $len:literal, $len_cmp:literal,
     $gc:literal, $gc_cmp:literal, $oe:literal, $oe_cmp:literal) => {
        #[doc = concat!("Island filter thresholds of `", $algo, "`.")]
        #[derive(Debug, Args)]
        #[command(next_help_heading = "Thresholds")]
        #[allow(clippy::struct_field_names)] // `min_*` mirrors the option names
        pub struct $name {
            /// `--min-length`. (`help` below is the help text.)
            #[arg(long, value_name = "BP", default_value_t = $len,
                          help = concat!("Island length must be ", $len_cmp, " this (bp)"))]
            pub min_length: u64,

            /// `--min-gc`. (`help` below is the help text.)
            #[arg(long, value_name = "FRAC", default_value_t = $gc,
                          help = concat!("GC fraction (0–1) must be ", $gc_cmp, " this"))]
            pub min_gc: f64,

            /// `--min-obs-exp`. (`help` below is the help text.)
            #[arg(long, value_name = "RATIO", default_value_t = $oe,
                          help = concat!("Observed/expected CpG ratio must be ", $oe_cmp, " this"))]
            pub min_obs_exp: f64,
        }

        impl $name {
            /// The threshold values.
            pub fn values(&self) -> Thresholds {
                Thresholds {
                    min_length: self.min_length,
                    min_gc: self.min_gc,
                    min_obs_exp: self.min_obs_exp,
                }
            }
        }
    };
}

thresholds!(
    UcscThresholds,
    "ucsc",
    200,
    "greater than",
    0.5,
    "greater than",
    0.6,
    "greater than"
);
thresholds!(
    GgfThresholds,
    "ggf",
    200,
    "at least",
    0.5,
    "at least",
    0.6,
    "greater than"
);
thresholds!(
    TakaiJonesThresholds,
    "takai-jones",
    500,
    "at least",
    0.55,
    "at least",
    0.65,
    "at least"
);

thresholds!(
    HmmThresholds,
    "hmm",
    0,
    "at least",
    0.0,
    "at least",
    0.0,
    "at least"
);

/// `cpgisle detect ucsc`.
#[derive(Debug, Args)]
pub struct UcscArgs {
    /// Filter thresholds.
    #[command(flatten)]
    pub thresholds: UcscThresholds,

    /// Running-score options.
    #[command(flatten)]
    pub ucsc: UcscOpts,

    /// Options shared by all algorithms.
    #[command(flatten)]
    pub common: CommonArgs,
}

/// Running-score options of `ucsc`.
#[derive(Debug, Args)]
#[command(next_help_heading = "Algorithm")]
pub struct UcscOpts {
    /// Score of a CpG dinucleotide.
    #[arg(
        hide_short_help = true,
        long,
        value_name = "INT",
        default_value_t = 17,
        allow_negative_numbers = true
    )]
    pub cg_score: i64,

    /// Score of any other dinucleotide.
    #[arg(hide_short_help = true, long, value_name = "INT", default_value_t = -1, allow_negative_numbers = true)]
    pub non_cg_score: i64,

    /// Drop segments with total score <= this value.
    #[arg(
        hide_short_help = true,
        long,
        value_name = "INT",
        default_value_t = 0,
        allow_negative_numbers = true
    )]
    pub min_score: i64,

    /// Maximal-segment procedure.
    #[arg(hide_short_help = true, long, value_enum, default_value_t = SegmentMode::Rt)]
    pub segment_mode: SegmentMode,
}

/// `cpgisle detect ggf`.
#[derive(Debug, Args)]
pub struct GgfArgs {
    /// Filter thresholds.
    #[command(flatten)]
    pub thresholds: GgfThresholds,

    /// Window options.
    #[command(flatten)]
    pub window: GgfOpts,

    /// Options shared by all algorithms.
    #[command(flatten)]
    pub common: CommonArgs,
}

/// Window options of `ggf`.
#[derive(Debug, Args)]
#[command(next_help_heading = "Algorithm")]
pub struct GgfOpts {
    /// Window length in bp.
    #[arg(hide_short_help = true, long, value_name = "BP", default_value_t = 200)]
    pub window: u64,

    /// Re-evaluate united windows as a whole and trim them until they pass.
    #[arg(hide_short_help = true, long)]
    pub reevaluate: bool,
}

/// `cpgisle detect takai-jones`.
#[derive(Debug, Args)]
pub struct TakaiJonesArgs {
    /// Filter thresholds.
    #[command(flatten)]
    pub thresholds: TakaiJonesThresholds,

    /// Window options.
    #[command(flatten)]
    pub window: TakaiJonesOpts,

    /// Options shared by all algorithms.
    #[command(flatten)]
    pub common: CommonArgs,
}

/// Window options of `takai-jones`.
#[derive(Debug, Args)]
#[command(next_help_heading = "Algorithm")]
pub struct TakaiJonesOpts {
    /// Window length in bp.
    #[arg(hide_short_help = true, long, value_name = "BP", default_value_t = 200)]
    pub window: u64,

    /// Minimum CpGs in a window (0 = no minimum).
    #[arg(hide_short_help = true, long, value_name = "N", default_value_t = 7)]
    pub min_cpg: u64,

    /// Join islands separated by fewer than BP bp when the joined region
    /// still passes the thresholds (0 = never join).
    #[arg(hide_short_help = true, long, value_name = "BP", default_value_t = 100)]
    pub join_gap: u64,
}

/// `cpgisle detect cpgcluster`.
#[derive(Debug, Args)]
pub struct CpgclusterArgs {
    /// Clustering options.
    #[command(flatten)]
    pub cluster: CpgclusterOpts,

    /// Options shared by all algorithms.
    #[command(flatten)]
    pub common: CommonArgs,
}

/// Clustering options of `cpgcluster`.
#[derive(Debug, Args)]
#[command(next_help_heading = "Algorithm")]
pub struct CpgclusterOpts {
    /// Percentile of the CpG distance distribution used as the distance threshold.
    #[arg(hide_short_help = true, long, value_name = "P", default_value_t = 50.0)]
    pub distance_percentile: f64,

    /// Maximum cluster p-value.
    #[arg(hide_short_help = true, long, value_name = "P", default_value_t = 1e-5)]
    pub max_p_value: f64,

    /// Scope of the background statistics.
    #[arg(long, value_enum, default_value_t = StatsScope::Contig)]
    pub stats_scope: StatsScope,
}

/// `cpgisle detect hmm`.
#[derive(Debug, Args)]
pub struct HmmArgs {
    /// Optional filters (0 = none).
    #[command(flatten)]
    pub thresholds: HmmThresholds,

    /// Model and decoding options.
    #[command(flatten)]
    pub hmm: HmmOpts,

    /// Options shared by all algorithms.
    #[command(flatten)]
    pub common: CommonArgs,
}

/// Model and decoding options of `hmm`.
#[derive(Debug, Args)]
#[command(next_help_heading = "Algorithm")]
pub struct HmmOpts {
    /// Model parameter file [default: embedded parameters].
    #[arg(hide_short_help = true, long, value_name = "TOML")]
    pub params: Option<PathBuf>,

    /// Decoding method.
    #[arg(long, value_enum, default_value_t = HmmDecode::Viterbi)]
    pub decode: HmmDecode,

    /// Minimum posterior probability of the island state (posterior decoding).
    #[arg(hide_short_help = true, long, value_name = "P", default_value_t = 0.5)]
    pub min_post: f64,

    /// Split the sequence at runs of N longer than this (bp).
    #[arg(
        hide_short_help = true,
        long,
        value_name = "BP",
        default_value_t = 1000
    )]
    pub break_n: u64,

    /// Write the posterior probability of the island state as bedGraph to
    /// this file (`.gz`/`.bgz`: bgzip), with either decoding.
    #[arg(long, value_name = "PATH", help_heading = "Output")]
    pub track: Option<PathBuf>,

    /// Decimals of the --track values (1–4); touching bases with equal
    /// rounded values share one bedGraph line.
    #[arg(hide_short_help = true, long, value_name = "N", default_value_t = 2, value_parser = clap::value_parser!(u8).range(1..=4), requires = "track", help_heading = "Output")]
    pub track_decimals: u8,
}

/// Options shared by every `detect` algorithm.
#[derive(Debug, Args)]
pub struct CommonArgs {
    /// Input sequence file(s); `-` reads standard input.
    #[arg(value_name = "INPUT", required = true, num_args = 1.., help_heading = None)]
    pub inputs: Vec<PathBuf>,

    /// Statistics options.
    #[command(flatten)]
    pub statistics: StatisticsOpts,

    /// Sequence handling and contig selection.
    #[command(flatten)]
    pub sequence: SequenceOpts,

    /// Shores, shelves, merging and clustering.
    #[command(flatten)]
    pub annotation: AnnotationOpts,

    /// Island quality measures.
    #[command(flatten)]
    pub measures: MeasureOpts,

    /// Output format and destination.
    #[command(flatten)]
    pub output: OutputOpts,

    /// Threading and chunking.
    #[command(flatten)]
    pub performance: PerformanceOpts,
}

/// Statistics options.
#[derive(Debug, Args)]
#[command(next_help_heading = "Statistics")]
pub struct StatisticsOpts {
    /// Formula for the observed/expected CpG ratio (filters and reported values).
    #[arg(hide_short_help = true, long, value_enum, default_value_t = ObsExpFormula::Ggf)]
    pub obs_exp_formula: ObsExpFormula,
}

/// Sequence normalization and contig selection.
#[derive(Debug, Args)]
#[command(next_help_heading = "Sequence")]
pub struct SequenceOpts {
    /// Soft-mask handling: `soft` turns lowercase (repeat-masked) bases into N.
    #[arg(long, value_enum, default_value_t = MaskPolicy::None)]
    pub mask: MaskPolicy,

    /// Only process these contigs (comma-separated).
    #[arg(
        hide_short_help = true,
        long,
        value_name = "LIST",
        value_delimiter = ','
    )]
    pub contigs: Option<Vec<String>>,

    /// Only process contigs listed in this file (one name per line).
    #[arg(hide_short_help = true, long, value_name = "FILE")]
    pub contigs_file: Option<PathBuf>,

    /// Skip contigs whose name matches this regular expression.
    #[arg(hide_short_help = true, long, value_name = "RE")]
    pub exclude_regex: Option<String>,

    /// Skip contigs shorter than this many bp.
    #[arg(hide_short_help = true, long, value_name = "BP")]
    pub min_contig_length: Option<u64>,

    /// Input format (`auto` sniffs the content).
    #[arg(hide_short_help = true, long, value_enum, default_value_t = InputFormat::Auto)]
    pub input_format: InputFormat,
}

/// Flank annotation, merging and clustering.
#[derive(Debug, Args)]
#[command(next_help_heading = "Annotation")]
pub struct AnnotationOpts {
    /// Report CpG shores (flanks adjacent to islands).
    #[arg(long)]
    pub shores: bool,

    /// Shore width in bp.
    #[arg(
        hide_short_help = true,
        long,
        value_name = "BP",
        default_value_t = 2000
    )]
    pub shore_width: u64,

    /// Report CpG shelves (flanks beyond the shores).
    #[arg(long)]
    pub shelves: bool,

    /// Shelf width in bp.
    #[arg(
        hide_short_help = true,
        long,
        value_name = "BP",
        default_value_t = 2000
    )]
    pub shelf_width: u64,

    /// Report open sea (everything outside islands, shores and shelves).
    #[arg(long)]
    pub open_sea: bool,

    /// Merge islands separated by at most this many bp.
    #[arg(hide_short_help = true, long, value_name = "BP")]
    pub merge_gap: Option<u64>,

    /// Keep a merged island only if it still passes the detector's filters.
    #[arg(hide_short_help = true, long, requires = "merge_gap")]
    pub merge_refilter: bool,

    /// Group islands separated by at most this many bp into clusters.
    #[arg(hide_short_help = true, long, value_name = "BP")]
    pub cluster_gap: Option<u64>,

    /// Minimum number of islands in a reported cluster.
    #[arg(
        hide_short_help = true,
        long,
        value_name = "K",
        default_value_t = 2,
        requires = "cluster_gap"
    )]
    pub cluster_min_members: u32,
}

/// Island quality measures.
#[derive(Debug, Args)]
#[command(next_help_heading = "Measures")]
pub struct MeasureOpts {
    /// Add quality measures as extra columns, comma-separated; needs -f tsv,
    /// gff3, json or ndjson, or --bed-extra.
    #[arg(long, value_name = "LIST", value_enum, value_delimiter = ',')]
    pub measures: Vec<Measure>,

    /// Leave sequences whose name matches this regular expression out of the
    /// k-mer counts, e.g. alternative haplotypes. Everything else in the input
    /// is counted, whatever the contig selection.
    #[arg(hide_short_help = true, long, value_name = "RE")]
    pub kmer_exclude_regex: Option<String>,

    /// Keep only islands with a k-mer copy number (see --measures kmer) of at
    /// most N. Whether this helps depends on the species; where it does, 3 to
    /// 5 is a good start (see the user guide). Shores, shelves, open sea and
    /// clusters follow from the islands kept. Works with every output format;
    /// the copy numbers are written only with --measures kmer.
    #[arg(long, value_name = "N", allow_negative_numbers = true)]
    pub max_kmer_copies: Option<f64>,
}

/// An island quality measure (`--measures`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Measure {
    /// `kmer_copies`: median number of times the island's k-mers occur in the
    /// whole input; high in repeats. Reads the input twice.
    Kmer,
    /// `flank_contrast`: log2 of the island's CpG density over that of the
    /// 2,000 bp on each side.
    Flank,
}

/// Output format and destination.
#[derive(Debug, Args)]
#[command(next_help_heading = "Output")]
pub struct OutputOpts {
    /// Output format.
    #[arg(short, long, value_enum, default_value_t = OutputFormat::Bed)]
    pub format: OutputFormat,

    /// Output file (`-` = stdout); a `.gz` extension writes bgzip [default: stdout].
    #[arg(short, long, value_name = "PATH|-", conflicts_with = "prefix")]
    pub output: Option<PathBuf>,

    /// Write one file per feature kind: PREFIX.islands.<ext>, PREFIX.shores.<ext>, …
    #[arg(hide_short_help = true, long, value_name = "PREFIX")]
    pub prefix: Option<String>,

    /// Append extra columns to BED output.
    #[arg(hide_short_help = true, long)]
    pub bed_extra: bool,

    /// Do not write the provenance header line.
    #[arg(hide_short_help = true, long)]
    pub no_header: bool,

    /// Write a UCSC `track` line at the top of BED output (and of the
    /// `detect hmm --track` bedGraph).
    #[arg(hide_short_help = true, long)]
    pub track_line: bool,
}

/// Threading and chunking.
#[derive(Debug, Args)]
#[command(next_help_heading = "Performance")]
pub struct PerformanceOpts {
    /// Worker threads (0 = all logical cores).
    #[arg(short, long, value_name = "N", default_value_t = 0)]
    pub threads: usize,

    /// Split the work on each contig into chunks of this many bases (0 = off).
    #[arg(hide_short_help = true, long, value_name = "BP", default_value_t = crate::config::DEFAULT_CHUNK_SIZE)]
    pub chunk_size: u64,
}

/// Observed/expected CpG formula (`--obs-exp-formula`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ObsExpFormula {
    /// cpg * length / (c * g) (Gardiner-Garden & Frommer 1987).
    Ggf,
    /// cpg / (((c + g) / 2)^2 / length) (Saxonov et al. 2006).
    Saxonov,
}

/// Maximal-segment procedure for `ucsc` (`--segment-mode`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum SegmentMode {
    /// All maximal scoring subsequences (Ruzzo & Tompa 1999).
    Rt,
    /// Reset when the running sum drops to zero or below.
    Reset,
}

/// Scope of background statistics (`--stats-scope`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum StatsScope {
    /// Statistics per contig (as in the paper).
    Contig,
    /// Statistics over all input contigs (reads the input twice).
    Genome,
}

/// HMM decoding (`--decode`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum HmmDecode {
    /// Most likely state path.
    Viterbi,
    /// Posterior state probabilities.
    Posterior,
}

/// Soft-mask handling (`--mask`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum MaskPolicy {
    /// Treat lowercase bases like uppercase.
    None,
    /// Turn lowercase bases into N.
    Soft,
}

/// Input format (`--input-format`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum InputFormat {
    /// Detect from file content.
    Auto,
    /// FASTA, optionally compressed.
    Fasta,
    /// UCSC 2bit.
    #[value(name = "2bit")]
    TwoBit,
}

/// Output format (`--format`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum OutputFormat {
    /// BED6 (optionally with extra columns).
    Bed,
    /// UCSC `cpgIslandExt` table layout (islands only).
    Ucsc,
    /// Tab-separated with header, all fields.
    Tsv,
    /// GFF3.
    Gff3,
    /// A single JSON document.
    Json,
    /// One JSON object per line.
    Ndjson,
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::CommandFactory;
    use clap::error::ErrorKind;

    fn parse(args: &[&str]) -> Result<DetectAlgorithm, clap::Error> {
        let mut v = vec!["cpgisle", "detect"];
        v.extend_from_slice(args);
        Cli::try_parse_from(v).map(|c| {
            let Command::Detect { algorithm } = c.command else {
                unreachable!("parsed `detect`")
            };
            algorithm
        })
    }

    #[test]
    fn cli_definition_is_valid() {
        Cli::command().debug_assert();
    }

    #[test]
    fn per_algorithm_defaults() {
        let DetectAlgorithm::Ucsc(u) = parse(&["ucsc", "in.fa"]).unwrap() else {
            panic!()
        };
        assert_eq!(
            u.thresholds.values(),
            Thresholds {
                min_length: 200,
                min_gc: 0.5,
                min_obs_exp: 0.6
            }
        );
        assert_eq!((u.ucsc.cg_score, u.ucsc.non_cg_score), (17, -1));
        let DetectAlgorithm::TakaiJones(t) = parse(&["takai-jones", "in.fa"]).unwrap() else {
            panic!()
        };
        assert_eq!(
            t.thresholds.values(),
            Thresholds {
                min_length: 500,
                min_gc: 0.55,
                min_obs_exp: 0.65
            }
        );
    }

    #[test]
    fn negative_scores_parse() {
        let DetectAlgorithm::Ucsc(u) =
            parse(&["ucsc", "--non-cg-score", "-2", "--min-score", "-5", "in.fa"]).unwrap()
        else {
            panic!()
        };
        assert_eq!((u.ucsc.non_cg_score, u.ucsc.min_score), (-2, -5));
    }

    #[test]
    fn options_of_other_algorithms_are_rejected() {
        let e = parse(&["ucsc", "--window", "300", "in.fa"]).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::UnknownArgument);
        let e = parse(&["ggf", "--cg-score", "10", "in.fa"]).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::UnknownArgument);
    }

    #[test]
    fn algorithm_is_required() {
        let e = parse(&["in.fa"]).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::InvalidSubcommand);
    }

    #[test]
    fn contigs_are_comma_separated() {
        let a = parse(&["ucsc", "--contigs", "chr1,chr2", "in.fa"]).unwrap();
        assert_eq!(
            a.common().sequence.contigs,
            Some(vec!["chr1".to_owned(), "chr2".to_owned()])
        );
    }

    #[test]
    fn two_bit_value_name() {
        let a = parse(&["ucsc", "--input-format", "2bit", "in.2bit"]).unwrap();
        assert_eq!(a.common().sequence.input_format, InputFormat::TwoBit);
    }

    #[test]
    fn output_conflicts_with_prefix() {
        let e = parse(&["ucsc", "-o", "x.bed", "--prefix", "p", "in.fa"]).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::ArgumentConflict);
    }
}
