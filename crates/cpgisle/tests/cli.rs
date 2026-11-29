//! End-to-end tests of the `cpgisle` binary.

use std::path::PathBuf;

use assert_cmd::Command;
use predicates::prelude::*;

fn cpgisle() -> Command {
    Command::cargo_bin("cpgisle").unwrap()
}

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name)
}

#[test]
fn version_prints_crate_version() {
    cpgisle()
        .arg("--version")
        .assert()
        .success()
        .stdout(format!("cpgisle {}\n", env!("CARGO_PKG_VERSION")));
}

#[test]
fn detect_help_lists_option_groups() {
    let assert = cpgisle().args(["detect", "--help"]).assert().success();
    let mut out = predicate::str::contains("Usage: cpgisle detect").boxed();
    for heading in [
        "Algorithm:",
        "Sequence:",
        "Annotation:",
        "Output:",
        "Performance:",
        "General:",
    ] {
        out = out.and(predicate::str::contains(heading)).boxed();
    }
    assert.stdout(out);
}

#[test]
fn detect_is_not_implemented_yet() {
    cpgisle()
        .arg("detect")
        .arg(fixture("planted.fa"))
        .assert()
        .code(1)
        .stderr(predicate::str::contains("not implemented"));
}

#[test]
fn unknown_algorithm_is_a_usage_error() {
    cpgisle()
        .args(["detect", "-a", "nope", "in.fa"])
        .assert()
        .code(2);
}

#[test]
fn detect_requires_input() {
    cpgisle().arg("detect").assert().code(2);
}

#[test]
fn fixtures_exist() {
    for name in [
        "planted.fa",
        "all_n.fa",
        "lowercase.fa",
        "crlf.fa",
        "multi.fa",
    ] {
        assert!(fixture(name).is_file(), "missing fixture {name}");
    }
}
