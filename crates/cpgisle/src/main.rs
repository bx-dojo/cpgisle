//! `cpgisle` — CpG island detection command-line tool.
//!
//! Exit codes: `0` success, `1` runtime/data error, `2` usage error.

mod cli;

use std::process::ExitCode;

use anyhow::bail;
use clap::Parser;

use crate::cli::{Cli, Command};

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("error: {err:#}");
            ExitCode::FAILURE
        }
    }
}

fn run(cli: Cli) -> anyhow::Result<()> {
    match cli.command {
        Command::Detect(_args) => bail!("`detect` is not implemented yet (milestone M1)"),
    }
}
