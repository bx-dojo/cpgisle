//! A JSON description of the command line, generated from the binary's clap
//! definition, from which the page builds its form (DESIGN §16). Names,
//! help texts, defaults and choices are therefore always those of the CLI.

use clap::{Arg, ArgAction, Command, CommandFactory};
use cpgisle::cli::Cli;
use serde_json::{Value, json};

/// The subcommands the web version runs, with their arguments.
pub fn schema() -> Value {
    let mut cli = Cli::command();
    cli.build();
    let mut commands = Vec::new();
    if let Some(detect) = cli.find_subcommand("detect") {
        // (`help` is clap's own subcommand.)
        for alg in detect.get_subcommands().filter(|c| c.get_name() != "help") {
            commands.push(command(&["detect", alg.get_name()], alg));
        }
    }
    if let Some(annotate) = cli.find_subcommand("annotate") {
        commands.push(command(&["annotate"], annotate));
    }
    json!({
        "version": env!("CARGO_PKG_VERSION"),
        "commands": commands,
    })
}

fn text(s: Option<&clap::builder::StyledStr>) -> Option<String> {
    s.map(ToString::to_string)
}

fn command(path: &[&str], cmd: &Command) -> Value {
    let args: Vec<Value> = cmd
        .get_arguments()
        .filter(|a| !a.is_global_set() && !matches!(a.get_id().as_str(), "help" | "version"))
        .map(argument)
        .collect();
    json!({
        "path": path,
        "about": text(cmd.get_about()),
        "references": text(cmd.get_after_long_help()),
        "args": args,
    })
}

fn argument(a: &Arg) -> Value {
    let action = a.get_action();
    let choices: Vec<Value> = a
        .get_possible_values()
        .iter()
        .filter(|p| !p.is_hide_set())
        .map(|p| json!({ "name": p.get_name(), "help": text(p.get_help()) }))
        .collect();
    let defaults: Vec<String> = a
        .get_default_values()
        .iter()
        .map(|v| v.to_string_lossy().into_owned())
        .collect();
    let multiple =
        matches!(action, ArgAction::Append) || a.get_num_args().is_some_and(|r| r.max_values() > 1);
    json!({
        "id": a.get_id().as_str(),
        "long": a.get_long(),
        "short": a.get_short().map(String::from),
        "help": text(a.get_help()),
        "heading": a.get_help_heading(),
        "positional": a.is_positional(),
        "flag": matches!(action, ArgAction::SetTrue | ArgAction::SetFalse | ArgAction::Count),
        "required": a.is_required_set(),
        "multiple": multiple,
        "value_name": a.get_value_names().and_then(|v| v.first()).map(ToString::to_string),
        "default": defaults,
        "choices": choices,
        "hidden": a.is_hide_set(),
        // Hidden from `-h` (shown by `--help`): an advanced option.
        "advanced": a.is_hide_short_help_set(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_algorithm_and_annotate() {
        let s = schema();
        let paths: Vec<String> = s["commands"]
            .as_array()
            .unwrap()
            .iter()
            .map(|c| {
                c["path"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|p| p.as_str().unwrap())
                    .collect::<Vec<_>>()
                    .join(" ")
            })
            .collect();
        for want in [
            "detect ucsc",
            "detect ggf",
            "detect takai-jones",
            "detect cpgcluster",
            "detect hmm",
            "annotate",
        ] {
            assert!(paths.iter().any(|p| p == want), "{want}: {paths:?}");
        }
        assert_eq!(paths.len(), 6, "{paths:?}");
        let ucsc = &s["commands"][0];
        let min_gc = ucsc["args"]
            .as_array()
            .unwrap()
            .iter()
            .find(|a| a["long"] == "min-gc")
            .unwrap();
        assert_eq!(min_gc["default"][0], "0.5");
        assert_eq!(min_gc["advanced"], false);
        let cg_score = ucsc["args"]
            .as_array()
            .unwrap()
            .iter()
            .find(|a| a["long"] == "cg-score")
            .unwrap();
        assert_eq!(cg_score["advanced"], true);
        assert!(ucsc["references"].as_str().unwrap().contains("doi:"));
    }
}
