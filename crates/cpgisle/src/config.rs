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

use crate::cli::{self, CommonArgs, DetectAlgorithm, UcscArgs};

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
    /// Validate the arguments of `cpgisle detect <ALGORITHM>`.
    ///
    /// # Errors
    /// On invalid or not-yet-supported option combinations.
    pub fn from_detect(alg: &DetectAlgorithm) -> Result<Self, UsageError> {
        let c = alg.common();
        let a = match alg {
            DetectAlgorithm::Ucsc(a) => a,
            DetectAlgorithm::Ggf(_)
            | DetectAlgorithm::TakaiJones(_)
            | DetectAlgorithm::Cpgcluster(_) => {
                return Err(UsageError::unsupported(format!(
                    "`detect {}` is not implemented yet (planned for M3)",
                    alg.name()
                )));
            }
            DetectAlgorithm::Hmm(_) => {
                return Err(UsageError::unsupported(
                    "`detect hmm` is not implemented yet (planned for M7)",
                ));
            }
        };
        check_implemented(c)?;
        let (format, output) = output_target(c)?;
        let formula = match c.statistics.obs_exp_formula {
            cli::ObsExpFormula::Ggf => ObsExpFormula::Ggf,
            cli::ObsExpFormula::Saxonov => ObsExpFormula::Saxonov,
        };
        let ucsc = ucsc_params(a, formula)?;
        let s = &c.sequence;
        let o = &c.output;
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
            inputs: c.inputs.clone(),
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
                    "track name=\"cpgisle\" description=\"CpG islands (cpgisle ucsc)\"".to_owned()
                }),
            },
            threads: c.performance.threads,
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
        let mut s = format!("cpgisle {} detect ucsc", env!("CARGO_PKG_VERSION"));
        let _ = write!(
            s,
            " min_length={} min_gc={} min_obs_exp={} cg_score={} non_cg_score={} min_score={} \
             segment_mode={} obs_exp_formula={} mask={} inputs=",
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

/// Options planned for later milestones are reported, not silently ignored.
fn check_implemented(c: &CommonArgs) -> Result<(), UsageError> {
    let s = &c.sequence;
    let an = &c.annotation;
    let o = &c.output;
    let later: [(&str, bool, &str); 9] = [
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
    if c.inputs.iter().filter(|p| p.as_os_str() == "-").count() > 1 {
        return Err(UsageError::invalid(
            "standard input (-) can be read only once",
        ));
    }
    Ok((format, output))
}

/// `ucsc` detector parameters, with ranges checked.
fn ucsc_params(a: &UcscArgs, formula: ObsExpFormula) -> Result<UcscParams, UsageError> {
    let t = a.thresholds.values();
    let u = &a.ucsc;
    let ucsc = UcscParams {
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
    };
    // Parameter ranges are checked by the detector; surface them as usage errors.
    cpgisle_core::detect::ucsc::UcscDetector::new(ucsc)
        .map_err(|e| UsageError::invalid(e.to_string()))?;
    Ok(ucsc)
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
        let Command::Detect { algorithm } = Cli::try_parse_from(v).unwrap().command;
        RunConfig::from_detect(&algorithm)
    }

    fn cfg(args: &[&str]) -> Result<RunConfig, UsageError> {
        cfg_for("ucsc", args)
    }

    #[test]
    fn defaults() {
        let c = cfg(&[]).unwrap();
        assert_eq!(c.ucsc, UcscParams::default());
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
        assert_eq!(
            (c.ucsc.min_length, c.ucsc.min_gc, c.ucsc.min_obs_exp),
            (499, 0.55, 0.65)
        );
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
            &["--contigs", "chr1"],
            &["-f", "gff3"],
            &["-o", "x.bed.gz"],
            &["--input-format", "2bit"],
        ] {
            let e = cfg(args).unwrap_err();
            assert!(e.msg.contains("not implemented yet"), "{args:?}: {}", e.msg);
        }
        for algorithm in ["ggf", "takai-jones", "cpgcluster", "hmm"] {
            let e = cfg_for(algorithm, &[]).unwrap_err();
            assert!(
                e.msg.contains("not implemented yet"),
                "{algorithm}: {}",
                e.msg
            );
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
