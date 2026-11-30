//! Validation of `detect` arguments into a [`RunConfig`] — the single place
//! where option combinations are checked (DESIGN §11).

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use clap::error::ErrorKind;
use cpgisle_core::detect::ucsc::{SegmentMode, UcscParams};
use cpgisle_core::seq::MaskPolicy;
use cpgisle_core::stats::ObsExpFormula;
use cpgisle_io::input::InputFormat;
use cpgisle_io::output::{OutputFormat, WriterOptions};

use crate::cli::{self, Algorithm, DetectArgs};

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

/// Validated configuration of a `detect` run.
#[derive(Debug, Clone)]
pub struct RunConfig {
    /// Input files (`-` = stdin).
    pub inputs: Vec<PathBuf>,
    /// Input format.
    pub input_format: InputFormat,
    /// Soft-mask policy.
    pub mask: MaskPolicy,
    /// `ucsc` detector parameters.
    pub ucsc: UcscParams,
    /// Obs/exp formula for reported statistics.
    pub formula: ObsExpFormula,
    /// Output path; `None` = stdout.
    pub output: Option<PathBuf>,
    /// Output format.
    pub format: OutputFormat,
    /// Writer options (provenance, BED extras, track line).
    pub writer: WriterOptions,
    /// Requested worker threads (0 = all cores). M1 runs single-threaded.
    pub threads: usize,
}

impl RunConfig {
    /// Validate `detect` arguments.
    ///
    /// # Errors
    /// On invalid or not-yet-supported option combinations.
    pub fn from_detect(a: &DetectArgs) -> Result<Self, UsageError> {
        check_algorithm(a)?;
        check_implemented(a)?;
        let (format, output) = output_target(a)?;
        let (ucsc, formula) = ucsc_params(a)?;
        let s = &a.sequence;
        let o = &a.output;
        let mask = match s.mask {
            cli::MaskPolicy::None => MaskPolicy::Ignore,
            cli::MaskPolicy::Soft => MaskPolicy::SoftToN,
        };
        let input_format = match s.input_format {
            cli::InputFormat::Auto => InputFormat::Auto,
            cli::InputFormat::Fasta => InputFormat::Fasta,
            cli::InputFormat::TwoBit => InputFormat::TwoBit,
        };

        let mut cfg = Self {
            inputs: a.inputs.clone(),
            input_format,
            mask,
            ucsc,
            formula,
            output,
            format,
            writer: WriterOptions {
                bed_extra: o.bed_extra,
                provenance: None,
                track_line: o.track_line.then(|| {
                    "track name=\"cpgisle\" description=\"CpG islands (cpgisle ucsc)\" useScore=1"
                        .to_owned()
                }),
            },
            threads: a.performance.threads,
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
        let p = &self.ucsc;
        let mut s = format!("cpgisle {} detect", env!("CARGO_PKG_VERSION"));
        let _ = write!(
            s,
            " algorithm=ucsc cg_score={} non_cg_score={} min_score={} segment_mode={} \
             min_length={} min_gc={} min_obs_exp={} obs_exp_formula={} mask={} inputs=",
            p.cg_score,
            p.non_cg_score,
            p.min_score,
            match p.segment_mode {
                SegmentMode::RuzzoTompa => "rt",
                SegmentMode::Reset => "reset",
            },
            p.min_length,
            p.min_gc,
            p.min_obs_exp,
            match self.formula {
                ObsExpFormula::Ggf => "ggf",
                ObsExpFormula::Saxonov => "saxonov",
            },
            match self.mask {
                MaskPolicy::Ignore => "none",
                MaskPolicy::SoftToN => "soft",
            },
        );
        let names: Vec<String> = self
            .inputs
            .iter()
            .map(|p| {
                p.file_name().map_or_else(
                    || p.display().to_string(),
                    |n| n.to_string_lossy().into_owned(),
                )
            })
            .collect();
        s.push_str(&names.join(","));
        s
    }
}

/// Only `ucsc` exists in M1; options of other algorithms are errors.
fn check_algorithm(a: &DetectArgs) -> Result<(), UsageError> {
    let alg = &a.algorithm;
    match alg.algorithm {
        Algorithm::Ucsc => {}
        Algorithm::Window | Algorithm::Cpgcluster => {
            return Err(UsageError::unsupported(format!(
                "--algorithm {} is not implemented yet (planned for M3)",
                algorithm_name(alg.algorithm)
            )));
        }
        Algorithm::Hmm => {
            return Err(UsageError::unsupported(
                "--algorithm hmm is not implemented yet (planned for M7)",
            ));
        }
    }

    // Options of other algorithms are errors with --algorithm ucsc.
    let foreign: [(&str, bool); 10] = [
        ("--preset", alg.preset.is_some()),
        ("--window", alg.window.is_some()),
        ("--window-mode", alg.window_mode.is_some()),
        ("--reevaluate", alg.reevaluate),
        ("--distance-percentile", alg.distance_percentile.is_some()),
        ("--max-p-value", alg.max_p_value.is_some()),
        ("--stats-scope", alg.stats_scope.is_some()),
        ("--hmm-params", alg.hmm_params.is_some()),
        ("--hmm-decode", alg.hmm_decode.is_some()),
        (
            "--hmm-min-post/--hmm-break-n",
            alg.hmm_min_post.is_some() || alg.hmm_break_n.is_some(),
        ),
    ];
    if let Some((flag, _)) = foreign.iter().find(|(_, set)| *set) {
        return Err(UsageError::conflict(format!(
            "{flag} does not apply to --algorithm ucsc"
        )));
    }
    Ok(())
}

/// Options planned for later milestones are reported, not silently ignored.
fn check_implemented(a: &DetectArgs) -> Result<(), UsageError> {
    // Options of later milestones.
    let s = &a.sequence;
    let an = &a.annotation;
    let o = &a.output;
    let later: [(&str, bool, &str); 10] = [
        ("--contigs", s.contigs.is_some(), "M2"),
        ("--contigs-file", s.contigs_file.is_some(), "M2"),
        ("--exclude-regex", s.exclude_regex.is_some(), "M2"),
        ("--min-contig-length", s.min_contig_length.is_some(), "M2"),
        (
            "--shores/--shelves/--open-sea",
            an.shores || an.shelves || an.open_sea,
            "M4",
        ),
        ("--merge-gap", an.merge_gap.is_some(), "M4"),
        ("--cluster-gap", an.cluster_gap.is_some(), "M4"),
        ("--prefix", o.prefix.is_some(), "M4"),
        ("--track", o.track.is_some(), "M7"),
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
fn output_target(a: &DetectArgs) -> Result<(OutputFormat, Option<PathBuf>), UsageError> {
    let o = &a.output;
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
    let output = o.output.clone().filter(|p| p.as_os_str() != "-");
    if output
        .as_deref()
        .and_then(Path::extension)
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"))
    {
        return Err(UsageError::unsupported(
            "bgzip output (.gz) is not implemented yet (planned for M5)",
        ));
    }
    if a.inputs.iter().filter(|p| p.as_os_str() == "-").count() > 1 {
        return Err(UsageError::invalid(
            "standard input (-) can be read only once",
        ));
    }
    Ok((format, output))
}

/// `ucsc` detector parameters (defaults filled in, ranges checked) and the
/// reporting formula.
fn ucsc_params(a: &DetectArgs) -> Result<(UcscParams, ObsExpFormula), UsageError> {
    let alg = &a.algorithm;
    let defaults = UcscParams::default();
    let formula = match alg.obs_exp_formula {
        cli::ObsExpFormula::Ggf => ObsExpFormula::Ggf,
        cli::ObsExpFormula::Saxonov => ObsExpFormula::Saxonov,
    };
    let ucsc = UcscParams {
        cg_score: alg.cg_score.unwrap_or(defaults.cg_score),
        non_cg_score: alg.non_cg_score.unwrap_or(defaults.non_cg_score),
        min_score: alg.min_score.unwrap_or(defaults.min_score),
        segment_mode: match alg.segment_mode {
            None | Some(cli::SegmentMode::Rt) => SegmentMode::RuzzoTompa,
            Some(cli::SegmentMode::Reset) => SegmentMode::Reset,
        },
        min_length: alg.min_length.unwrap_or(defaults.min_length),
        min_gc: alg.min_gc.unwrap_or(defaults.min_gc),
        min_obs_exp: alg.min_obs_exp.unwrap_or(defaults.min_obs_exp),
        formula,
    };
    // Parameter ranges are checked by the detector; surface them as usage errors.
    cpgisle_core::detect::ucsc::UcscDetector::new(ucsc)
        .map_err(|e| UsageError::invalid(e.to_string()))?;
    Ok((ucsc, formula))
}

fn algorithm_name(a: Algorithm) -> &'static str {
    match a {
        Algorithm::Ucsc => "ucsc",
        Algorithm::Window => "window",
        Algorithm::Cpgcluster => "cpgcluster",
        Algorithm::Hmm => "hmm",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::{Cli, Command};
    use clap::Parser;

    fn cfg(args: &[&str]) -> Result<RunConfig, UsageError> {
        let mut v = vec!["cpgisle", "detect"];
        v.extend_from_slice(args);
        v.push("in.fa");
        let Command::Detect(d) = Cli::try_parse_from(v).unwrap().command;
        RunConfig::from_detect(&d)
    }

    #[test]
    fn defaults() {
        let c = cfg(&[]).unwrap();
        assert_eq!(c.ucsc, UcscParams::default());
        assert_eq!(c.format, OutputFormat::Bed);
        assert!(c.output.is_none());
        assert!(c.writer.provenance.is_some());
    }

    #[test]
    fn provenance_ignores_performance_options() {
        let a = cfg(&["-t", "1", "--chunk-size", "5"]).unwrap();
        let b = cfg(&["-t", "8"]).unwrap();
        assert_eq!(a.provenance(), b.provenance());
        assert!(a.provenance().contains("min_length=200"));
        assert!(a.provenance().ends_with("inputs=in.fa"));
    }

    #[test]
    fn foreign_options_conflict() {
        let e = cfg(&["--preset", "ggf"]).unwrap_err();
        assert_eq!(e.kind, ErrorKind::ArgumentConflict);
        assert!(e.msg.contains("--preset"));
        assert!(cfg(&["--max-p-value", "0.01"]).is_err());
    }

    #[test]
    fn later_milestones_are_reported() {
        for args in [
            &["--shores"][..],
            &["--contigs", "chr1"],
            &["-f", "gff3"],
            &["-o", "x.bed.gz"],
            &["--algorithm", "window"],
            &["--input-format", "2bit"],
        ] {
            let e = cfg(args).unwrap_err();
            assert!(e.msg.contains("not implemented yet"), "{args:?}: {}", e.msg);
        }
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
    fn no_header_drops_provenance() {
        assert!(cfg(&["--no-header"]).unwrap().writer.provenance.is_none());
    }
}
