//! Command-line interface definition (clap derive). See `docs/DESIGN.md` §11.
//!
//! Algorithm-specific options are `Option<_>` so that validation (done once,
//! when building the run configuration) can tell whether the user set them
//! explicitly — e.g. `--preset` together with `--algorithm ucsc` is an error.
//! Their effective defaults are shown in the help text.

// CLI option structs are naturally made of independent on/off flags.
#![allow(clippy::struct_excessive_bools)]

use std::path::PathBuf;

use clap::{ArgAction, Args, Parser, Subcommand, ValueEnum};

/// CpG island detection with pluggable algorithms.
#[derive(Debug, Parser)]
#[command(name = "cpgisle", version, propagate_version = true)]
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
    /// Find CpG islands (and optionally annotate shores, shelves, clusters).
    Detect(Box<DetectArgs>),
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

/// Arguments of `cpgisle detect`.
#[derive(Debug, Args)]
pub struct DetectArgs {
    /// Input sequence file(s); `-` reads standard input.
    #[arg(value_name = "INPUT", required = true, num_args = 1..)]
    pub inputs: Vec<PathBuf>,

    /// Detection algorithm options.
    #[command(flatten)]
    pub algorithm: AlgorithmOpts,

    /// Sequence handling and contig selection.
    #[command(flatten)]
    pub sequence: SequenceOpts,

    /// Shores, shelves, merging and clustering.
    #[command(flatten)]
    pub annotation: AnnotationOpts,

    /// Output format and destination.
    #[command(flatten)]
    pub output: OutputOpts,

    /// Threading and chunking.
    #[command(flatten)]
    pub performance: PerformanceOpts,
}

/// Algorithm selection and parameters.
#[derive(Debug, Args)]
#[command(next_help_heading = "Algorithm")]
pub struct AlgorithmOpts {
    /// Detection algorithm.
    #[arg(short, long, value_enum, default_value_t = Algorithm::Ucsc)]
    pub algorithm: Algorithm,

    /// Threshold preset for `--algorithm window`.
    #[arg(long, value_enum)]
    pub preset: Option<Preset>,

    /// Minimum island length in bp [default: depends on algorithm/preset].
    #[arg(long, value_name = "BP")]
    pub min_length: Option<u64>,

    /// Minimum GC fraction, 0–1 [default: depends on algorithm/preset].
    #[arg(long, value_name = "FRAC")]
    pub min_gc: Option<f64>,

    /// Minimum observed/expected CpG ratio [default: depends on algorithm/preset].
    #[arg(long, value_name = "RATIO")]
    pub min_obs_exp: Option<f64>,

    /// Formula for the observed/expected CpG ratio.
    #[arg(long, value_enum, default_value_t = ObsExpFormula::Ggf)]
    pub obs_exp_formula: ObsExpFormula,

    /// Window length in bp (window) [default: 200].
    #[arg(long, value_name = "BP")]
    pub window: Option<u64>,

    /// Window procedure (window) [default: from preset].
    #[arg(long, value_enum)]
    pub window_mode: Option<WindowMode>,

    /// Re-evaluate and trim united window regions as a whole (window, union mode).
    #[arg(long)]
    pub reevaluate: bool,

    /// Score of a CpG dinucleotide (ucsc) [default: 17].
    #[arg(long, value_name = "INT", allow_negative_numbers = true)]
    pub cg_score: Option<i64>,

    /// Score of any other dinucleotide (ucsc) [default: -1].
    #[arg(long, value_name = "INT", allow_negative_numbers = true)]
    pub non_cg_score: Option<i64>,

    /// Drop segments with total score <= this value (ucsc) [default: 0].
    #[arg(long, value_name = "INT", allow_negative_numbers = true)]
    pub min_score: Option<i64>,

    /// Maximal-segment procedure (ucsc) [default: rt].
    #[arg(long, value_enum)]
    pub segment_mode: Option<SegmentMode>,

    /// Percentile of the CpG distance distribution used as threshold (cpgcluster) [default: 50].
    #[arg(long, value_name = "P")]
    pub distance_percentile: Option<f64>,

    /// Maximum cluster p-value (cpgcluster) [default: 1e-5].
    #[arg(long, value_name = "P")]
    pub max_p_value: Option<f64>,

    /// Scope of background statistics (cpgcluster) [default: genome].
    #[arg(long, value_enum)]
    pub stats_scope: Option<StatsScope>,

    /// HMM parameter file (hmm) [default: embedded parameters].
    #[arg(long, value_name = "TOML")]
    pub hmm_params: Option<PathBuf>,

    /// HMM decoding method (hmm) [default: viterbi].
    #[arg(long, value_enum)]
    pub hmm_decode: Option<HmmDecode>,

    /// Minimum posterior probability of the island state (hmm, posterior) [default: 0.5].
    #[arg(long, value_name = "P")]
    pub hmm_min_post: Option<f64>,

    /// Split the sequence at runs of N longer than this (hmm) [default: 1000].
    #[arg(long, value_name = "BP")]
    pub hmm_break_n: Option<u64>,
}

/// Sequence normalization and contig selection.
#[derive(Debug, Args)]
#[command(next_help_heading = "Sequence")]
pub struct SequenceOpts {
    /// Soft-mask handling: `soft` turns lowercase bases into N.
    #[arg(long, value_enum, default_value_t = MaskPolicy::None)]
    pub mask: MaskPolicy,

    /// Only process these contigs (comma-separated).
    #[arg(long, value_name = "LIST", value_delimiter = ',')]
    pub contigs: Option<Vec<String>>,

    /// Only process contigs listed in this file (one name per line).
    #[arg(long, value_name = "FILE")]
    pub contigs_file: Option<PathBuf>,

    /// Skip contigs whose name matches this regular expression.
    #[arg(long, value_name = "RE")]
    pub exclude_regex: Option<String>,

    /// Skip contigs shorter than this many bp.
    #[arg(long, value_name = "BP")]
    pub min_contig_length: Option<u64>,

    /// Input format (`auto` sniffs the content).
    #[arg(long, value_enum, default_value_t = InputFormat::Auto)]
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
    #[arg(long, value_name = "BP", default_value_t = 2000)]
    pub shore_width: u64,

    /// Report CpG shelves (flanks beyond the shores).
    #[arg(long)]
    pub shelves: bool,

    /// Shelf width in bp.
    #[arg(long, value_name = "BP", default_value_t = 2000)]
    pub shelf_width: u64,

    /// Report open sea (everything outside islands, shores and shelves).
    #[arg(long)]
    pub open_sea: bool,

    /// Merge islands separated by at most this many bp.
    #[arg(long, value_name = "BP")]
    pub merge_gap: Option<u64>,

    /// Keep a merged island only if it still passes the detector's filters.
    #[arg(long, requires = "merge_gap")]
    pub merge_refilter: bool,

    /// Group islands separated by at most this many bp into clusters.
    #[arg(long, value_name = "BP")]
    pub cluster_gap: Option<u64>,

    /// Minimum number of islands in a reported cluster.
    #[arg(long, value_name = "K", default_value_t = 2, requires = "cluster_gap")]
    pub cluster_min_members: u32,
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
    #[arg(long, value_name = "PREFIX")]
    pub prefix: Option<String>,

    /// Append extra columns to BED output.
    #[arg(long)]
    pub bed_extra: bool,

    /// Do not write the provenance header line.
    #[arg(long)]
    pub no_header: bool,

    /// Write a UCSC `track` line at the top of BED output.
    #[arg(long)]
    pub track_line: bool,

    /// Write the per-base score track as bedGraph to this file (hmm).
    #[arg(long, value_name = "PATH")]
    pub track: Option<PathBuf>,
}

/// Threading and chunking.
#[derive(Debug, Args)]
#[command(next_help_heading = "Performance")]
pub struct PerformanceOpts {
    /// Worker threads (0 = all logical cores).
    #[arg(short, long, value_name = "N", default_value_t = 0)]
    pub threads: usize,

    /// Split contigs longer than this into chunks (0 = off).
    #[arg(long, value_name = "BP", default_value_t = 10_000_000)]
    pub chunk_size: u64,
}

/// Detection algorithm (`--algorithm`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Algorithm {
    /// UCSC-style running score with maximal scoring segments.
    Ucsc,
    /// Threshold / sliding window (Gardiner-Garden & Frommer, Takai & Jones).
    Window,
    /// Distance-based CpG clustering (Hackenberg et al. 2006).
    Cpgcluster,
    /// Hidden Markov model.
    Hmm,
}

/// Window threshold preset (`--preset`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Preset {
    /// Gardiner-Garden & Frommer 1987.
    Ggf,
    /// Takai & Jones 2002.
    TakaiJones,
}

/// Observed/expected CpG formula (`--obs-exp-formula`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ObsExpFormula {
    /// cpg * length / (c * g) (Gardiner-Garden & Frommer 1987).
    Ggf,
    /// cpg / (((c + g) / 2)^2 / length) (Saxonov et al. 2006).
    Saxonov,
}

/// Window procedure (`--window-mode`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum WindowMode {
    /// Union of all passing windows.
    Union,
    /// Takai & Jones 2002 procedure.
    TakaiJones,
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
    /// Statistics over all input contigs.
    Genome,
    /// Statistics per contig.
    Contig,
}

/// HMM decoding (`--hmm-decode`).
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

    #[test]
    fn cli_definition_is_valid() {
        Cli::command().debug_assert();
    }

    #[test]
    fn negative_scores_parse() {
        let cli = Cli::try_parse_from([
            "cpgisle",
            "detect",
            "--non-cg-score",
            "-2",
            "--min-score",
            "-5",
            "in.fa",
        ])
        .unwrap();
        let Command::Detect(args) = cli.command;
        assert_eq!(args.algorithm.non_cg_score, Some(-2));
        assert_eq!(args.algorithm.min_score, Some(-5));
    }

    #[test]
    fn contigs_are_comma_separated() {
        let cli =
            Cli::try_parse_from(["cpgisle", "detect", "--contigs", "chr1,chr2", "in.fa"]).unwrap();
        let Command::Detect(args) = cli.command;
        assert_eq!(
            args.sequence.contigs,
            Some(vec!["chr1".to_owned(), "chr2".to_owned()])
        );
    }

    #[test]
    fn two_bit_value_name() {
        let cli = Cli::try_parse_from(["cpgisle", "detect", "--input-format", "2bit", "in.2bit"])
            .unwrap();
        let Command::Detect(args) = cli.command;
        assert_eq!(args.sequence.input_format, InputFormat::TwoBit);
    }

    #[test]
    fn output_conflicts_with_prefix() {
        let err =
            Cli::try_parse_from(["cpgisle", "detect", "-o", "x.bed", "--prefix", "p", "in.fa"])
                .unwrap_err();
        assert_eq!(err.kind(), clap::error::ErrorKind::ArgumentConflict);
    }
}
