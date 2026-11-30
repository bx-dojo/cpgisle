//! End-to-end tests of the `cpgisle` binary.

use std::fs;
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

const FIXTURES: [&str; 6] = [
    "planted.fa",
    "planted.fa.gz",
    "all_n.fa",
    "lowercase.fa",
    "crlf.fa",
    "multi.fa",
];

/// Run `detect ucsc` with `args` on `inputs`, expect success, return stdout.
fn detect(inputs: &[&str], args: &[&str]) -> String {
    let out = cpgisle()
        .args(["detect", "ucsc"])
        .args(inputs.iter().map(|f| fixture(f)))
        .args(args)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "detect {inputs:?} {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn without_version(s: &str) -> String {
    s.replace(env!("CARGO_PKG_VERSION"), "[VERSION]")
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
fn detect_help_lists_algorithms() {
    let mut out = predicate::str::contains("Usage: cpgisle detect").boxed();
    for algorithm in ["ucsc", "ggf", "takai-jones", "cpgcluster", "hmm"] {
        out = out.and(predicate::str::contains(algorithm)).boxed();
    }
    cpgisle()
        .args(["detect", "--help"])
        .assert()
        .success()
        .stdout(out);
}

#[test]
fn algorithm_help_lists_option_groups_and_defaults() {
    let assert = cpgisle()
        .args(["detect", "ucsc", "--help"])
        .assert()
        .success();
    let mut out = predicate::str::contains("Usage: cpgisle detect ucsc").boxed();
    for text in [
        "Thresholds:",
        "Algorithm:",
        "Statistics:",
        "Sequence:",
        "Annotation:",
        "Output:",
        "Performance:",
        "General:",
        "[default: 17]",
        "[default: 0.6]",
    ] {
        out = out.and(predicate::str::contains(text)).boxed();
    }
    // Options of other algorithms are not listed.
    out = out.and(predicate::str::contains("--window").not()).boxed();
    assert.stdout(out);
    cpgisle()
        .args(["detect", "takai-jones", "--help"])
        .assert()
        .success()
        .stdout(
            predicate::str::contains("[default: 500]")
                .and(predicate::str::contains("[default: 0.55]")),
        );
}

#[test]
fn planted_island_is_found() {
    let bed = detect(&["planted.fa"], &[]);
    let fields: Vec<&str> = bed.trim_end().split('\t').collect();
    assert_eq!(fields.len(), 6, "{bed}");
    assert_eq!(fields[0], "planted");
    assert_eq!(fields[3], "cgi_000001");
    let (s, e): (u64, u64) = (fields[1].parse().unwrap(), fields[2].parse().unwrap());
    // Planted at [1200, 1800); detected boundaries sit on the first/last CpG.
    assert!(
        (1200..1300).contains(&s) && (1700..=1800).contains(&e),
        "{s}-{e}"
    );
}

#[test]
fn snapshot_multi_tsv() {
    insta::assert_snapshot!(without_version(&detect(&["multi.fa"], &["-f", "tsv"])));
}

#[test]
fn snapshot_multi_ucsc() {
    insta::assert_snapshot!(detect(&["multi.fa", "planted.fa"], &["-f", "ucsc"]));
}

#[test]
fn snapshot_multi_bed_extra() {
    insta::assert_snapshot!(detect(&["multi.fa"], &["--bed-extra", "--track-line"]));
}

#[test]
fn output_is_identical_across_thread_counts() {
    for f in FIXTURES {
        for fmt in ["bed", "ucsc", "tsv"] {
            let one = detect(&[f], &["-f", fmt, "--threads", "1"]);
            let eight = detect(&[f], &["-f", fmt, "--threads", "8"]);
            assert_eq!(one, eight, "{f} -f {fmt}");
        }
    }
}

#[test]
fn gzip_input_equals_plain() {
    assert_eq!(
        detect(&["planted.fa.gz"], &["-f", "ucsc"]),
        detect(&["planted.fa"], &["-f", "ucsc"])
    );
}

#[test]
fn stdin_input_equals_file() {
    let from_stdin = cpgisle()
        .args(["detect", "ucsc", "-", "-f", "ucsc"])
        .pipe_stdin(fixture("multi.fa"))
        .unwrap()
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    assert_eq!(
        String::from_utf8(from_stdin).unwrap(),
        detect(&["multi.fa"], &["-f", "ucsc"])
    );
}

#[test]
fn soft_mask_removes_lowercase_island() {
    assert_eq!(detect(&["lowercase.fa"], &[]).lines().count(), 1);
    assert_eq!(detect(&["lowercase.fa"], &["--mask", "soft"]), "");
}

#[test]
fn ids_continue_across_inputs() {
    let bed = detect(&["multi.fa", "planted.fa"], &[]);
    let ids: Vec<&str> = bed.lines().map(|l| l.split('\t').nth(3).unwrap()).collect();
    assert_eq!(
        ids,
        ["cgi_000001", "cgi_000002", "cgi_000003", "cgi_000004"]
    );
}

#[test]
fn all_n_contig_warns_and_outputs_nothing() {
    cpgisle()
        .args(["detect", "ucsc"])
        .arg(fixture("all_n.fa"))
        .assert()
        .success()
        .stdout("")
        .stderr(predicate::str::contains("only of N"));
}

#[test]
fn quiet_suppresses_warnings() {
    cpgisle()
        .args(["detect", "ucsc", "-q"])
        .arg(fixture("all_n.fa"))
        .assert()
        .success()
        .stderr("");
}

#[test]
fn output_file() {
    let dir = std::env::temp_dir().join(format!("cpgisle-test-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let path = dir.join("out.bed");
    cpgisle()
        .args(["detect", "ucsc"])
        .arg(fixture("planted.fa"))
        .arg("-o")
        .arg(&path)
        .assert()
        .success()
        .stdout("");
    assert_eq!(
        fs::read_to_string(&path).unwrap(),
        detect(&["planted.fa"], &[])
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn custom_thresholds_change_results() {
    // A huge minimum length removes every island.
    assert_eq!(detect(&["multi.fa"], &["--min-length", "100000"]), "");
    // The reset segment mode runs and finds the same planted islands here.
    assert_eq!(
        detect(&["multi.fa"], &["--segment-mode", "reset"]),
        detect(&["multi.fa"], &[])
    );
}

#[test]
fn usage_errors_exit_2() {
    for args in [
        &["ucsc", "--window", "300"][..],
        &["ucsc", "-f", "gff3"],
        &["ucsc", "--shores"],
        &["ucsc", "-f", "tsv", "--bed-extra"],
        &["ucsc", "--min-gc", "2"],
        &["ggf"],
        &["takai-jones"],
        &["nope"],
    ] {
        cpgisle()
            .arg("detect")
            .args(args)
            .arg(fixture("planted.fa"))
            .assert()
            .code(2);
    }
    cpgisle().arg("detect").assert().code(2);
    cpgisle().args(["detect", "ucsc"]).assert().code(2);
    cpgisle()
        .arg("detect")
        .arg(fixture("planted.fa"))
        .assert()
        .code(2);
}

#[test]
fn missing_file_exits_1() {
    cpgisle()
        .args(["detect", "ucsc", "/nonexistent/x.fa"])
        .assert()
        .code(1)
        .stderr(predicate::str::contains("cannot open"));
}

#[test]
fn duplicate_contig_names_exit_1() {
    cpgisle()
        .args(["detect", "ucsc"])
        .arg(fixture("planted.fa"))
        .arg(fixture("planted.fa.gz"))
        .assert()
        .code(1)
        .stderr(predicate::str::contains("duplicate contig name 'planted'"));
}

#[test]
fn non_fasta_input_exits_1() {
    cpgisle()
        .args(["detect", "ucsc"])
        .arg(fixture("README.md"))
        .assert()
        .code(1)
        .stderr(predicate::str::contains("not a FASTA file"));
}
