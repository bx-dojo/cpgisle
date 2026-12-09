//! `cpgisle` — CpG island detection command-line tool.
//!
//! Exit codes: `0` success, `1` runtime/data error, `2` usage error.

mod cli;
mod config;
mod feed;
mod progress;
mod run;

use std::io::{self, IsTerminal};
use std::process::ExitCode;

use clap::{CommandFactory, Parser};
use tracing::Level;

use crate::cli::{Cli, Command, GeneralOpts};
use crate::config::{AnnotateConfig, HmmFitConfig, ProfileConfig, RunConfig, StatsConfig};

fn main() -> ExitCode {
    let cli = Cli::parse();
    init_logging(&cli.general);
    let result = match &cli.command {
        Command::Detect { algorithm } => {
            let mut cfg = match RunConfig::from_detect(algorithm) {
                Ok(cfg) => cfg,
                Err(e) => Cli::command().error(e.kind, e.msg).exit(),
            };
            cfg.progress = cli.general.progress;
            run::detect(&cfg)
        }
        Command::Stats(args) => match StatsConfig::from_args(args) {
            Ok(cfg) => run::stats(&cfg),
            Err(e) => Cli::command().error(e.kind, e.msg).exit(),
        },
        Command::Annotate(args) => match AnnotateConfig::from_args(args) {
            Ok(mut cfg) => {
                cfg.progress = cli.general.progress;
                run::annotate(&cfg)
            }
            Err(e) => Cli::command().error(e.kind, e.msg).exit(),
        },
        Command::Profile(args) => match ProfileConfig::from_args(args) {
            Ok(cfg) => run::profile_run(&cfg),
            Err(e) => Cli::command().error(e.kind, e.msg).exit(),
        },
        Command::HmmFit(args) => match HmmFitConfig::from_args(args) {
            Ok(cfg) => run::hmm_fit(&cfg),
            Err(e) => Cli::command().error(e.kind, e.msg).exit(),
        },
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) if is_broken_pipe(&err) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("error: {err:#}");
            ExitCode::FAILURE
        }
    }
}

/// stderr logging: errors only with `-q`, warnings by default, more with `-v`.
fn init_logging(g: &GeneralOpts) {
    let level = if g.quiet {
        Level::ERROR
    } else {
        match g.verbose {
            0 => Level::WARN,
            1 => Level::INFO,
            2 => Level::DEBUG,
            _ => Level::TRACE,
        }
    };
    tracing_subscriber::fmt()
        .with_writer(progress::StderrLog)
        .with_max_level(level)
        .with_ansi(io::stderr().is_terminal())
        .with_target(false)
        .without_time()
        .init();
}

/// A closed downstream pipe (e.g. `| head`) is not an error.
fn is_broken_pipe(err: &anyhow::Error) -> bool {
    err.chain().any(|e| {
        e.downcast_ref::<io::Error>()
            .is_some_and(|e| e.kind() == io::ErrorKind::BrokenPipe)
    })
}
