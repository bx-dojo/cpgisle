//! Validation of `detect` arguments into a [`RunConfig`] — the single place
//! where option combinations are checked (DESIGN §11).

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use clap::error::ErrorKind;
use cpgisle_core::CoreError;
use cpgisle_core::detect::Detector;
use cpgisle_core::detect::cpgcluster::{CpgclusterDetector, CpgclusterParams, StatsScope};
use cpgisle_core::detect::ucsc::{SegmentMode, UcscDetector, UcscParams};
use cpgisle_core::detect::window::{
    Comparison, Criteria, GgfDetector, GgfParams, TakaiJonesDetector, TakaiJonesParams,
};
use cpgisle_core::seq::MaskPolicy;
use cpgisle_core::stats::ObsExpFormula;
use cpgisle_io::input::InputFormat;
use cpgisle_io::output::{OutputFormat, WriterOptions};
use regex::Regex;

use crate::cli::{
    self, CommonArgs, CpgclusterArgs, DetectAlgorithm, GgfArgs, SequenceOpts, StatsArgs,
    TakaiJonesArgs, UcscArgs,
};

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

    fn unsupported(msg: impl Into<String>) -> Self {
        Self {
            kind: ErrorKind::InvalidValue,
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
}

impl AlgorithmParams {
    /// Subcommand name.
    pub fn name(&self) -> &'static str {
        match self {
            Self::Ucsc(_) => "ucsc",
            Self::Ggf(_) => "ggf",
            Self::TakaiJones(_) => "takai-jones",
            Self::Cpgcluster(_) => "cpgcluster",
        }
    }

    /// Build the detector.
    ///
    /// # Errors
    /// If a parameter is out of range.
    pub fn detector(&self) -> Result<Box<dyn Detector>, CoreError> {
        Ok(match *self {
            Self::Ucsc(p) => Box::new(UcscDetector::new(p)?),
            Self::Ggf(p) => Box::new(GgfDetector::new(p)?),
            Self::TakaiJones(p) => Box::new(TakaiJonesDetector::new(p)?),
            Self::Cpgcluster(p) => Box::new(CpgclusterDetector::new(p)?),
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
        }
    }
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
    /// Obs/exp formula for reported statistics.
    pub formula: ObsExpFormula,
    /// Output path; `None` = stdout.
    pub output: Option<PathBuf>,
    /// Output format.
    pub format: OutputFormat,
    /// Writer options (provenance, BED extras, track line).
    pub writer: WriterOptions,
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
            DetectAlgorithm::Hmm(_) => {
                return Err(UsageError::unsupported(
                    "`detect hmm` is not implemented yet (planned for M7)",
                ));
            }
        };
        // Parameter ranges are checked by the detector; surface them as usage errors.
        algorithm
            .detector()
            .map_err(|e| UsageError::invalid(e.to_string()))?;
        check_implemented(c)?;
        let (format, output) = output_target(c)?;
        let s = &c.sequence;
        let o = &c.output;
        let mask = mask_policy(s);
        let selection = contig_selection(s)?;
        let input_format = input_format(s);

        let mut cfg = Self {
            inputs: c.inputs.clone(),
            input_format,
            mask,
            selection,
            algorithm,
            formula,
            output,
            format,
            writer: WriterOptions {
                bed_extra: o.bed_extra,
                provenance: None,
                track_line: o.track_line.then(|| {
                    format!(
                        "track name=\"cpgisle\" description=\"CpG islands (cpgisle {})\"",
                        alg.name()
                    )
                }),
            },
            threads: c.performance.threads,
            progress: false,
        };
        if !o.no_header {
            cfg.writer.provenance = Some(cfg.provenance());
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
        describe_inputs(
            &mut s,
            self.formula,
            self.mask,
            &self.inputs,
            &self.selection,
        );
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
            output: output_path(a.output.as_ref())?,
            provenance: None,
            threads: a.threads,
        };
        if !a.no_header {
            let mut s = format!("cpgisle {} stats", env!("CARGO_PKG_VERSION"));
            describe_inputs(&mut s, cfg.formula, cfg.mask, &cfg.inputs, &cfg.selection);
            cfg.provenance = Some(s);
        }
        Ok(cfg)
    }
}

/// Provenance: statistics, masking, inputs and contig selection.
fn describe_inputs(
    s: &mut String,
    formula: ObsExpFormula,
    mask: MaskPolicy,
    inputs: &[PathBuf],
    sel: &ContigSelection,
) {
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

/// Contig selection options; the regular expression is compiled here so a
/// bad pattern is a usage error.
fn contig_selection(s: &SequenceOpts) -> Result<ContigSelection, UsageError> {
    let exclude = s
        .exclude_regex
        .as_deref()
        .map(|re| {
            Regex::new(re).map_err(|e| UsageError::invalid(format!("invalid --exclude-regex: {e}")))
        })
        .transpose()?;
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

/// Options planned for later milestones are reported, not silently ignored.
fn check_implemented(c: &CommonArgs) -> Result<(), UsageError> {
    let s = &c.sequence;
    let an = &c.annotation;
    let o = &c.output;
    let later: [(&str, bool, &str); 5] = [
        (
            "--shores/--shelves/--open-sea",
            an.shores || an.shelves || an.open_sea,
            "M4",
        ),
        ("--merge-gap", an.merge_gap.is_some(), "M4"),
        ("--cluster-gap", an.cluster_gap.is_some(), "M4"),
        ("--prefix", o.prefix.is_some(), "M4"),
        (
            "--input-format 2bit",
            s.input_format == cli::InputFormat::TwoBit,
            "M5",
        ),
    ];
    if let Some((flag, _, m)) = later.iter().find(|(_, set, _)| *set) {
        return Err(UsageError::unsupported(format!(
            "{flag} is not implemented yet (planned for {m})"
        )));
    }
    Ok(())
}

/// Output format and destination (`None` = stdout).
fn output_target(c: &CommonArgs) -> Result<(OutputFormat, Option<PathBuf>), UsageError> {
    let o = &c.output;
    let format = match o.format {
        cli::OutputFormat::Bed => OutputFormat::Bed,
        cli::OutputFormat::Ucsc => OutputFormat::Ucsc,
        cli::OutputFormat::Tsv => OutputFormat::Tsv,
        cli::OutputFormat::Gff3 | cli::OutputFormat::Json | cli::OutputFormat::Ndjson => {
            return Err(UsageError::unsupported(
                "-f gff3/json/ndjson is not implemented yet (planned for M5)",
            ));
        }
    };
    if format != OutputFormat::Bed && (o.bed_extra || o.track_line) {
        return Err(UsageError::conflict(
            "--bed-extra and --track-line only apply to -f bed",
        ));
    }
    let output = output_path(o.output.as_ref())?;
    check_stdin(&c.inputs)?;
    Ok((format, output))
}

/// `-o`: `-` is stdout; bgzip output comes in M5.
fn output_path(path: Option<&PathBuf>) -> Result<Option<PathBuf>, UsageError> {
    let output = path.filter(|p| p.as_os_str() != "-").cloned();
    if output
        .as_deref()
        .and_then(Path::extension)
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"))
    {
        return Err(UsageError::unsupported(
            "bgzip output (.gz) is not implemented yet (planned for M5)",
        ));
    }
    Ok(output)
}

fn check_stdin(inputs: &[PathBuf]) -> Result<(), UsageError> {
    if inputs.iter().filter(|p| p.as_os_str() == "-").count() > 1 {
        return Err(UsageError::invalid(
            "standard input (-) can be read only once",
        ));
    }
    Ok(())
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
    if scope == StatsScope::Genome && a.common.inputs.iter().any(|p| p.as_os_str() == "-") {
        return Err(UsageError::conflict(
            "--stats-scope genome reads the input twice and cannot be used with standard \
             input (-); use a file or --stats-scope contig",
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
        assert_eq!(c.format, OutputFormat::Bed);
        assert_eq!(c.mask, MaskPolicy::Ignore);
        assert!(c.output.is_none());
        assert!(c.writer.provenance.is_some());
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
    fn later_milestones_are_reported() {
        for args in [
            &["--shores"][..],
            &["-f", "gff3"],
            &["-o", "x.bed.gz"],
            &["--input-format", "2bit"],
        ] {
            let e = cfg(args).unwrap_err();
            assert!(e.msg.contains("not implemented yet"), "{args:?}: {}", e.msg);
        }
        let e = cfg_for("hmm", &[]).unwrap_err();
        assert!(e.msg.contains("not implemented yet"), "hmm: {}", e.msg);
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
        assert!(cfg(&["--no-header"]).unwrap().writer.provenance.is_none());
    }
}
