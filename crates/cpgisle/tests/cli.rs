//! End-to-end tests of the `cpgisle` binary.

use std::fmt::Write as _;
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
fn algorithm_help_cites_the_publication() {
    for (algorithm, doi) in [
        ("ucsc", "doi:10.1016/0888-7543(92)90024-M"),
        ("ggf", "doi:10.1016/0022-2836(87)90689-9"),
        ("takai-jones", "doi:10.1073/pnas.052410099"),
        ("cpgcluster", "doi:10.1186/1471-2105-7-446"),
        ("hmm", "doi:10.1017/CBO9780511790492"),
    ] {
        cpgisle()
            .args(["detect", algorithm, "--help"])
            .assert()
            .success()
            .stdout(predicate::str::contains("References:").and(predicate::str::contains(doi)));
    }
}

/// `-h` lists the regular options; `--help` adds the advanced ones (the web
/// form shows the same split).
#[test]
fn short_help_hides_advanced_options() {
    let short = cpgisle().args(["detect", "ucsc", "-h"]).output().unwrap();
    let short = String::from_utf8(short.stdout).unwrap();
    for regular in ["--min-gc", "--mask", "--shores", "--format", "--output"] {
        assert!(
            short.contains(regular),
            "{regular} missing from -h:\n{short}"
        );
    }
    for advanced in [
        "--cg-score",
        "--shore-width",
        "--contigs",
        "--chunk-size",
        "--prefix",
    ] {
        assert!(!short.contains(advanced), "{advanced} in -h:\n{short}");
    }
    assert!(short.contains("see more with '--help'"), "{short}");
    let long = cpgisle()
        .args(["detect", "ucsc", "--help"])
        .output()
        .unwrap();
    let long = String::from_utf8(long.stdout).unwrap();
    for any in [
        "--min-gc",
        "--cg-score",
        "--shore-width",
        "--contigs",
        "--chunk-size",
    ] {
        assert!(long.contains(any), "{any} missing from --help");
    }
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
                .and(predicate::str::contains("[default: 0.55]"))
                .and(predicate::str::contains("--join-gap <BP>")),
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
        &["ucsc", "-f", "ucsc", "--shores"],
        &["ucsc", "-f", "gff3", "--track-line"],
        &["ucsc", "--shores", "--shore-width", "0"],
        &["ucsc", "-f", "tsv", "--bed-extra"],
        &["ucsc", "--min-gc", "2"],
        &["ggf", "--cg-score", "3"],
        &["takai-jones", "--reevaluate"],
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

/// Many contigs of very different sizes (largest first, then tiny ones), each
/// with planted islands, so workers finish out of order and the collector
/// must reorder.
fn many_contigs_fasta() -> tempfile::NamedTempFile {
    let mut state = 0x2545_F491_4F6C_DD1D_u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut fa = String::new();
    for i in 0..300u64 {
        let len = if i == 0 {
            400_000
        } else {
            500 + next() % 6_000
        };
        writeln!(fa, ">ctg{i:03} test").unwrap();
        let mut seq = Vec::new();
        while (seq.len() as u64) < len {
            let in_island = (seq.len() % 3_000) < 700;
            let r = next() % 100;
            let b = if in_island {
                b"CGAT"[usize::from(r >= 40) + usize::from(r >= 80) + usize::from(r >= 90)]
            } else {
                b"ATCG"[usize::from(r >= 30) + usize::from(r >= 60) + usize::from(r >= 80)]
            };
            seq.push(b);
        }
        for line in seq.chunks(60) {
            fa.push_str(std::str::from_utf8(line).unwrap());
            fa.push('\n');
        }
    }
    let mut file = tempfile::Builder::new().suffix(".fa").tempfile().unwrap();
    std::io::Write::write_all(&mut file, fa.as_bytes()).unwrap();
    file
}

fn detect_path(path: &std::path::Path, args: &[&str]) -> String {
    let out = cpgisle()
        .args(["detect", "ucsc"])
        .arg(path)
        .args(args)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn many_contigs_identical_across_thread_counts() {
    let fa = many_contigs_fasta();
    let one = detect_path(fa.path(), &["-f", "tsv", "-t", "1"]);
    assert!(one.lines().count() > 300, "expected many islands");
    for t in ["2", "3", "8", "16"] {
        assert_eq!(
            one,
            detect_path(fa.path(), &["-f", "tsv", "-t", t]),
            "-t {t}"
        );
    }
    // Contig order is input order.
    let chroms: Vec<&str> = one
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    let mut sorted = chroms.clone();
    sorted.sort_unstable();
    assert_eq!(chroms, sorted);
}

#[test]
fn contigs_option_selects_in_input_order() {
    let all = detect(&["multi.fa"], &[]);
    let pick = |c: &str| -> String {
        all.lines()
            .filter(|l| l.starts_with(&format!("{c}\t")))
            .fold(String::new(), |mut acc, l| {
                writeln!(acc, "{l}").unwrap();
                acc
            })
    };
    // IDs are assigned to the selected features only, so compare coordinates.
    let coords = |s: &str| -> Vec<String> {
        s.lines()
            .map(|l| l.split('\t').take(3).collect::<Vec<_>>().join("\t"))
            .collect()
    };
    let sel = detect(&["multi.fa"], &["--contigs", "chrD,chrA"]);
    assert_eq!(coords(&sel), coords(&(pick("chrA") + &pick("chrD"))));
    assert!(sel.starts_with("chrA\t") && sel.contains("cgi_000001"));
}

#[test]
fn contigs_file_and_missing_names() {
    let mut list = tempfile::NamedTempFile::new().unwrap();
    std::io::Write::write_all(&mut list, b"# wanted\nchrD\t2500\n\nchrZ\n").unwrap();
    cpgisle()
        .args(["detect", "ucsc"])
        .arg(fixture("multi.fa"))
        .arg("--contigs-file")
        .arg(list.path())
        .assert()
        .success()
        .stdout(predicate::str::starts_with("chrD\t"))
        .stderr(predicate::str::contains(
            "requested contigs not found: chrZ",
        ));
}

#[test]
fn exclude_regex_and_min_contig_length() {
    let only_a = detect(&["multi.fa"], &["--exclude-regex", "^chr[B-D]$"]);
    assert!(only_a.lines().all(|l| l.starts_with("chrA\t")) && !only_a.is_empty());
    // chrA is 2000 bp, chrD 2500 bp.
    let long = detect(&["multi.fa"], &["--min-contig-length", "2001"]);
    assert!(long.lines().all(|l| l.starts_with("chrD\t")) && !long.is_empty());
    cpgisle()
        .args(["detect", "ucsc", "--exclude-regex", "("])
        .arg(fixture("multi.fa"))
        .assert()
        .code(2);
}

#[test]
fn missing_contigs_file_exits_1() {
    cpgisle()
        .args(["detect", "ucsc", "--contigs-file", "/nonexistent/list.txt"])
        .arg(fixture("multi.fa"))
        .assert()
        .code(1)
        .stderr(predicate::str::contains("--contigs-file"));
}

#[test]
fn progress_is_silent_when_stderr_is_not_a_terminal() {
    cpgisle()
        .args(["detect", "ucsc", "--progress"])
        .arg(fixture("multi.fa"))
        .assert()
        .success()
        .stderr("");
}

#[test]
fn error_after_partial_output_keeps_earlier_contigs() {
    // The duplicate is detected after planted.fa was processed and written.
    cpgisle()
        .args(["detect", "ucsc", "-t", "4"])
        .arg(fixture("planted.fa"))
        .arg(fixture("planted.fa.gz"))
        .assert()
        .code(1)
        .stdout(predicate::str::starts_with("planted\t"));
}

fn detect_path_with(algorithm: &str, path: &std::path::Path, args: &[&str]) -> String {
    let out = cpgisle()
        .args(["detect", algorithm])
        .arg(path)
        .args(args)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "detect {algorithm} {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

/// 60 kb of CpG-depleted background (about 1 CpG per 100 bp, like the human
/// genome) with a 600-bp island at [1200, 1800) and more islands every 10 kb.
fn genome_like_fasta() -> tempfile::NamedTempFile {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut seq: Vec<u8> = Vec::new();
    while seq.len() < 60_000 {
        let pos = seq.len();
        let island = (1200..1800).contains(&pos) || (pos % 10_000 < 500 && pos > 5_000);
        let r = next() % 100;
        let b = if island {
            b"CGAT"[usize::from(r >= 35) + usize::from(r >= 70) + usize::from(r >= 85)]
        } else {
            b"ATCG"[usize::from(r >= 30) + usize::from(r >= 60) + usize::from(r >= 80)]
        };
        // CpG depletion outside islands.
        let b = if !island && b == b'G' && seq.last() == Some(&b'C') && r % 5 != 0 {
            b'A'
        } else {
            b
        };
        seq.push(b);
    }
    let mut fa = String::from(">genome_like\n");
    for line in seq.chunks(60) {
        fa.push_str(std::str::from_utf8(line).unwrap());
        fa.push('\n');
    }
    let mut file = tempfile::Builder::new().suffix(".fa").tempfile().unwrap();
    std::io::Write::write_all(&mut file, fa.as_bytes()).unwrap();
    file
}

#[test]
fn every_algorithm_finds_the_planted_island() {
    // planted.fa has no CpGs outside the island, so CpGcluster's median
    // distance would be the island's own; it gets a genome-like sequence.
    let genome_like = genome_like_fasta();
    for algorithm in ["ucsc", "ggf", "takai-jones", "cpgcluster"] {
        let out = cpgisle()
            .args(["detect", algorithm])
            .arg(if algorithm == "cpgcluster" {
                genome_like.path().to_path_buf()
            } else {
                fixture("planted.fa")
            })
            .output()
            .unwrap();
        assert!(out.status.success());
        let bed = String::from_utf8(out.stdout).unwrap();
        let hits: Vec<(u64, u64)> = bed
            .lines()
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[1].parse().unwrap(), f[2].parse().unwrap())
            })
            .collect();
        // Planted at [1200, 1800); CpGcluster may split it at a long CpG gap.
        let covered: u64 = hits
            .iter()
            .map(|&(s, e)| e.min(1800).saturating_sub(s.max(1200)))
            .sum();
        assert!(covered >= 300, "{algorithm}: {hits:?}");
    }
}

#[test]
fn every_algorithm_is_identical_across_thread_counts() {
    let fa = many_contigs_fasta();
    for algorithm in ["ggf", "takai-jones", "cpgcluster"] {
        let run = |t: &str| {
            let out = cpgisle()
                .args(["detect", algorithm, "-f", "tsv", "-t", t])
                .arg(fa.path())
                .output()
                .unwrap();
            assert!(out.status.success());
            String::from_utf8(out.stdout).unwrap()
        };
        let one = run("1");
        assert!(one.lines().count() > 100, "{algorithm}: too few islands");
        assert_eq!(one, run("8"), "{algorithm}");
    }
}

#[test]
fn cpgcluster_reports_p_values_and_genome_scope_runs() {
    let fa = genome_like_fasta();
    let tsv = detect_path_with("cpgcluster", fa.path(), &["-f", "tsv"]);
    let rows: Vec<Vec<&str>> = tsv
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    assert_ne!(rows.len(), 0);
    for r in &rows {
        let p: f64 = r[17].parse().unwrap();
        assert!(p < 1e-5, "{r:?}");
        assert_eq!(r[18], "cpgcluster");
    }
    let genome = detect_path_with("cpgcluster", fa.path(), &["--stats-scope", "genome"]);
    assert_ne!(genome, "");
    assert!(tsv.contains("stats_scope=contig"));
}

/// Regression (cpgisle-analyses DEFECTS `cpgcluster-n-runs`): the records
/// differ only in 10 A vs 10 N between the fifth and sixth CpG (distances 5,
/// 8, 5, 8, 30). The distance across the N run is left out of the median
/// (threshold 8 → 6.5), so `gap_N` splits into two clusters.
#[test]
fn cpgcluster_leaves_distances_across_n_out_of_the_median() {
    let records = [
        (
            "gap_A",
            "AAAAAAAAAAAAAAAAAAAACGAAAACGAAAAAAACGAAAACGAAAAAAACGAAAAAAAAAAAAAAAAAAAAAAAAAAAAACGAAAAAAAAAAAAAAAAAAAA",
            vec![(20, 52)],
        ),
        (
            "gap_N",
            "AAAAAAAAAAAAAAAAAAAACGAAAACGAAAAAAACGAAAACGAAAAAAACGAAAAAAAAAANNNNNNNNNNAAAAAAAAACGAAAAAAAAAAAAAAAAAAAA",
            vec![(20, 28), (35, 43)],
        ),
    ];
    for (name, seq, want) in records {
        let mut fa = tempfile::Builder::new().suffix(".fa").tempfile().unwrap();
        std::io::Write::write_all(&mut fa, format!(">{name}\n{seq}\n").as_bytes()).unwrap();
        let run = |threads: &str| {
            detect_path_with(
                "cpgcluster",
                fa.path(),
                &[
                    "-q",
                    "--max-p-value",
                    "1",
                    "-f",
                    "bed",
                    "--threads",
                    threads,
                ],
            )
        };
        let bed = run("1");
        assert_eq!(bed, run("8"));
        let got: Vec<(u64, u64)> = bed
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                assert_eq!(f[0], name);
                (f[1].parse().unwrap(), f[2].parse().unwrap())
            })
            .collect();
        assert_eq!(got, want, "{name}");
    }
}

/// Run `stats` with `args`, expect success, return stdout.
fn stats(args: &[&str]) -> String {
    let out = cpgisle().arg("stats").args(args).output().unwrap();
    assert!(
        out.status.success(),
        "stats {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn stats_table_snapshot() {
    let inputs = [fixture("multi.fa"), fixture("all_n.fa")];
    let args: Vec<&str> = inputs.iter().map(|p| p.to_str().unwrap()).collect();
    insta::assert_snapshot!(without_version(&stats(&args)));
}

#[test]
fn stats_is_identical_across_thread_counts_and_selects_contigs() {
    let fa = many_contigs_fasta();
    let path = fa.path().to_str().unwrap();
    let one = stats(&[path, "-t", "1"]);
    assert!(one.lines().count() > 300);
    assert_eq!(one, stats(&[path, "-t", "8"]));

    let multi = fixture("multi.fa");
    let multi = multi.to_str().unwrap();
    let sel = stats(&[multi, "--contigs", "chrD,chrA,chrZ", "--no-header"]);
    let names: Vec<&str> = sel.lines().map(|l| l.split('\t').next().unwrap()).collect();
    assert_eq!(names, ["#chrom", "chrA", "chrD", "#total"]);
    // Soft masking turns lowercase into N, which the fractions exclude.
    let lower = fixture("lowercase.fa");
    let masked = stats(&[lower.to_str().unwrap(), "--mask", "soft", "--no-header"]);
    let row: Vec<&str> = masked.lines().nth(1).unwrap().split('\t').collect();
    assert_ne!(row[3], "0", "{masked}");
}

#[test]
fn stats_rejects_duplicate_contig_names() {
    cpgisle()
        .arg("stats")
        .args([fixture("planted.fa"), fixture("planted.fa.gz")])
        .assert()
        .code(1)
        .stderr(predicate::str::contains("duplicate contig name 'planted'"));
}

/// Annotation flags used by the tests below (widths fit the small fixtures).
const ANNOTATION: [&str; 10] = [
    "--shores",
    "--shore-width",
    "150",
    "--shelves",
    "--shelf-width",
    "200",
    "--open-sea",
    "--cluster-gap",
    "900",
    "--bed-extra",
];

#[test]
fn annotation_snapshot() {
    let mut args = ANNOTATION.to_vec();
    args.push("--track-line");
    insta::assert_snapshot!(detect(&["multi.fa"], &args));
    // Statistics for every kind in TSV.
    let tsv = detect(&["multi.fa"], &[&ANNOTATION[..9], &["-f", "tsv"]].concat());
    for row in tsv.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = row.split('\t').collect();
        assert_ne!(f[9], ".", "cpg missing: {row}");
    }
}

#[test]
fn merging_rescores_and_refilters() {
    // chrD has islands [306, 700) and [1501, 1891): 801 bp apart.
    let merged = detect(
        &["multi.fa"],
        &["--merge-gap", "801", "-f", "tsv", "--no-header"],
    );
    let chrd: Vec<Vec<&str>> = merged
        .lines()
        .filter(|l| l.starts_with("chrD"))
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(chrd.len(), 1);
    assert_eq!((chrd[0][1], chrd[0][2]), ("306", "1891"));
    assert!(merged.contains("merge_gap=801") || !merged.starts_with("##"));
    // Too far apart to merge with a smaller gap.
    let apart = detect(&["multi.fa"], &["--merge-gap", "800"]);
    assert_eq!(apart, detect(&["multi.fa"], &[]));
    // The merged chrD region (GC 0.54) passes the default filters but not
    // GC > 0.6, which each island alone does (GC 0.71).
    let strict = ["--min-gc", "0.6", "--no-header"];
    let refilter = detect(
        &["multi.fa"],
        &[&strict[..], &["--merge-gap", "801", "--merge-refilter"]].concat(),
    );
    assert_eq!(refilter, detect(&["multi.fa"], &strict));
    // With the default GC threshold the merge is kept.
    let kept = detect(
        &["multi.fa"],
        &["--no-header", "--merge-gap", "801", "--merge-refilter"],
    );
    assert!(kept.contains("chrD\t306\t1891\t"), "{kept}");
    // Merged islands are rescored: 109 CpGs × 17 − 1475 other dinucleotides.
    assert!(
        merged
            .lines()
            .any(|l| l.starts_with("chrD\t306\t1891\t") && l.contains("\t378\t"))
    );
}

#[test]
fn annotation_is_identical_across_thread_counts() {
    let fa = many_contigs_fasta();
    for algorithm in ["takai-jones", "cpgcluster"] {
        let run = |t: &str| {
            detect_path_with(
                algorithm,
                fa.path(),
                &[
                    &ANNOTATION[..7],
                    &[
                        "--cluster-gap",
                        "2500",
                        "--merge-gap",
                        "50",
                        "--merge-refilter",
                        "-f",
                        "tsv",
                        "-t",
                        t,
                    ],
                ]
                .concat(),
            )
        };
        let one = run("1");
        let count = |k: &str| one.matches(&format!("\t{k}\t")).count();
        assert!(
            count("shore") > 0 && count("cluster") > 0,
            "{algorithm}: {} shores, {} clusters",
            count("shore"),
            count("cluster")
        );
        assert_eq!(one, run("8"), "{algorithm}");
    }
}

#[test]
fn prefix_splits_by_kind() {
    let dir = tempfile::tempdir().unwrap();
    let prefix = dir.path().join("out");
    let prefix_str = prefix.to_str().unwrap();
    let single = detect(&["multi.fa"], &ANNOTATION);
    let none = detect(
        &["multi.fa"],
        &[&ANNOTATION[..], &["--prefix", prefix_str]].concat(),
    );
    assert_eq!(none, "", "nothing on stdout");
    let mut joined: Vec<String> = Vec::new();
    for (part, id) in [
        ("islands", "cgi_"),
        ("shores", "shore_"),
        ("shelves", "shelf_"),
        ("opensea", "opensea_"),
        ("clusters", "cluster_"),
    ] {
        let text = fs::read_to_string(format!("{prefix_str}.{part}.bed")).unwrap();
        let expected: Vec<&str> = single
            .lines()
            .filter(|l| l.split('\t').nth(3).unwrap().starts_with(id))
            .collect();
        assert_eq!(text.lines().collect::<Vec<_>>(), expected, "{part}");
        assert!(!expected.is_empty(), "{part}");
        joined.extend(text.lines().map(str::to_owned));
    }
    assert_eq!(joined.len(), single.lines().count());
    // -o and --prefix conflict.
    cpgisle()
        .args(["detect", "ucsc", "-o", "x", "--prefix", prefix_str])
        .arg(fixture("multi.fa"))
        .assert()
        .code(2);
}

/// Run `annotate` with `args`, expect success, return stdout.
fn annotate(args: &[&str]) -> String {
    let out = cpgisle().arg("annotate").args(args).output().unwrap();
    assert!(
        out.status.success(),
        "annotate {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

/// Write `text` to a temporary file.
fn temp_file(text: &str) -> tempfile::NamedTempFile {
    let mut f = tempfile::NamedTempFile::new().unwrap();
    std::io::Write::write_all(&mut f, text.as_bytes()).unwrap();
    f
}

#[test]
fn annotate_reproduces_detect_annotation() {
    let multi = fixture("multi.fa");
    let multi = multi.to_str().unwrap();
    // Islands found by `detect`, as plain BED.
    let islands = temp_file(&detect(&["multi.fa"], &[]));
    let isl = islands.path().to_str().unwrap();
    let sizes_text: String = stats(&[multi, "--no-header"])
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').take(2).collect::<Vec<_>>().join("\t") + "\n")
        .collect();
    let sizes = temp_file(&sizes_text);
    let flags = &ANNOTATION[..9];
    let from_detect = detect(&["multi.fa"], flags);
    let with_genome = annotate(&[&["--islands", isl, "--genome", multi], flags].concat());
    let with_sizes = annotate(
        &[
            &[
                "--islands",
                isl,
                "--chrom-sizes",
                sizes.path().to_str().unwrap(),
            ],
            flags,
        ]
        .concat(),
    );
    assert_eq!(with_genome, from_detect);
    assert_eq!(with_sizes, from_detect);
    // Statistics only with the genome.
    let tsv_genome =
        annotate(&[&["--islands", isl, "--genome", multi, "-f", "tsv"], flags].concat());
    let tsv_detect = detect(&["multi.fa"], &[flags, &["-f", "tsv"]].concat());
    let stats_cols = |t: &str| -> Vec<String> {
        t.lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').take(16).collect::<Vec<_>>().join("\t"))
            .collect()
    };
    assert_eq!(stats_cols(&tsv_genome), stats_cols(&tsv_detect));
    assert!(tsv_genome.contains("## cpgisle ") && tsv_genome.contains(" annotate islands="));
    let tsv_sizes = annotate(
        &[
            &[
                "--islands",
                isl,
                "--chrom-sizes",
                sizes.path().to_str().unwrap(),
                "-f",
                "tsv",
            ],
            flags,
        ]
        .concat(),
    );
    let row: Vec<&str> = tsv_sizes.lines().nth(2).unwrap().split('\t').collect();
    assert_eq!(
        (row[9], row[18]),
        (".", "."),
        "no stats, no algorithm: {row:?}"
    );
    // Thread counts do not matter.
    let t1 = annotate(&[&["--islands", isl, "--genome", multi, "-t", "1"], flags].concat());
    assert_eq!(
        t1,
        annotate(&[&["--islands", isl, "--genome", multi, "-t", "8"], flags].concat())
    );
}

#[test]
fn annotate_errors() {
    let multi = fixture("multi.fa");
    let multi = multi.to_str().unwrap();
    let run = |bed: &str, extra: &[&str]| {
        let f = temp_file(bed);
        cpgisle()
            .args(["annotate", "--islands", f.path().to_str().unwrap()])
            .args(extra)
            .assert()
    };
    run("chrA\t10\t100\nchrA\t50\t200\n", &["--genome", multi])
        .code(1)
        .stderr(predicate::str::contains(
            "overlapping islands chrA:10-100 and chrA:50-200; merge them with --merge-gap 0",
        ));
    // Merging resolves the overlap.
    run(
        "chrA\t10\t100\nchrA\t50\t200\n",
        &["--genome", multi, "--merge-gap", "0"],
    )
    .success()
    .stdout(predicate::str::contains("chrA\t10\t200\tcgi_000001"));
    run("chrB\t700\t900\n", &["--genome", multi])
        .code(1)
        .stderr(predicate::str::contains(
            "extends past the end of contig chrB (800 bp)",
        ));
    run("chrX\t1\t5\n", &["--genome", multi])
        .code(1)
        .stderr(predicate::str::contains(
            "islands on contig chrX not in the genome",
        ));
    // Unless the contig is not selected.
    run("chrX\t1\t5\n", &["--genome", multi, "--exclude-regex", "X"]).success();
    run("chrX\t1\t5\n", &["--chrom-sizes", multi])
        .code(1)
        .stderr(predicate::str::contains("size 'first' is not"));
    run("chrA\t1\t5\n", &[]).code(2);
    run(
        "chrA\t1\t5\n",
        &["--genome", multi, "--merge-gap", "1", "--merge-refilter"],
    )
    .code(2);
}

// --- M5: input formats ----------------------------------------------------

/// The `genome.*` fixtures: one sequence set in every input format.
const GENOME_FORMATS: [&str; 7] = [
    "genome.fa",
    "genome.fa.gz",
    "genome.2bit",
    "genome.fa.bz2",
    "genome.fa.xz",
    "genome.fa.zst",
    "-",
];

/// Run `cpgisle args…`, feeding `genome.fa` on stdin; return (success,
/// stdout, stderr).
fn run_genome(args: &[String]) -> (bool, String, String) {
    let out = cpgisle()
        .args(args)
        .write_stdin(fs::read(fixture("genome.fa")).unwrap())
        .output()
        .unwrap();
    (
        out.status.success(),
        String::from_utf8(out.stdout).unwrap(),
        String::from_utf8(out.stderr).unwrap(),
    )
}

fn genome_input(name: &str) -> String {
    if name == "-" {
        "-".to_owned()
    } else {
        fixture(name).to_str().unwrap().to_owned()
    }
}

#[test]
fn every_input_format_gives_identical_output() {
    let runs: [&[&str]; 7] = [
        &["detect", "ucsc"],
        &["detect", "ucsc", "--mask", "soft"],
        &["detect", "takai-jones", "--min-length", "300"],
        &["detect", "cpgcluster", "--stats-scope", "genome"],
        &["stats"],
        &["profile", "--window", "150", "--step", "50"],
        &[
            "profile", "-f", "bedgraph", "--metric", "obs-exp", "--mask", "soft",
        ],
    ];
    for base in runs {
        let mut reference = None;
        for format in GENOME_FORMATS {
            if format == "-" && base.contains(&"genome") {
                continue; // reads the input twice: not from stdin
            }
            for threads in ["1", "8"] {
                let mut args: Vec<String> = base.iter().map(|s| (*s).to_owned()).collect();
                args.extend(["--no-header", "-t", threads].map(str::to_owned));
                if base[0] == "detect" {
                    args.extend(["-f", "tsv"].map(str::to_owned));
                    args.extend(ANNOTATION[..7].iter().map(|s| (*s).to_owned()));
                }
                args.push(genome_input(format));
                let (ok, out, err) = run_genome(&args);
                assert!(ok, "{args:?}: {err}");
                // `detect` reports the empty contig for every format.
                assert!(
                    base[0] != "detect" || err.contains("contig empty is empty"),
                    "{args:?}: {err}"
                );
                match &reference {
                    None => reference = Some(out),
                    Some(r) => assert_eq!(&out, r, "{base:?} {format} -t {threads}"),
                }
            }
        }
        let reference = reference.unwrap();
        assert!(reference.lines().count() > 3, "{base:?}: {reference}");
    }
}

#[test]
fn soft_mask_applies_to_2bit() {
    let soft = |input: &str| {
        let args: Vec<String> = ["detect", "ucsc", "--mask", "soft", "--contigs", "masked"]
            .iter()
            .map(|s| (*s).to_owned())
            .chain([genome_input(input)])
            .collect();
        run_genome(&args).1
    };
    let (fa, tb) = (soft("genome.fa"), soft("genome.2bit"));
    assert_eq!(fa, tb);
    // The lowercase island at [1200, 1800) is gone; the one at [2300, 2700) stays.
    assert_eq!(fa.lines().count(), 1, "{fa}");
    let unmasked = detect(&["genome.2bit"], &["--contigs", "masked"]);
    assert_eq!(unmasked.lines().count(), 2, "{unmasked}");
}

#[test]
fn indexed_selection_and_warnings_match_sequential() {
    for args in [
        &["--contigs", "g3,nope,g1"][..],
        &["--exclude-regex", "^g", "--min-contig-length", "1"],
    ] {
        let mut outputs = Vec::new();
        for format in ["genome.fa", "genome.2bit", "genome.fa.xz"] {
            let mut a: Vec<String> = ["detect", "ucsc", "-v"].map(str::to_owned).to_vec();
            a.extend(args.iter().map(|s| (*s).to_owned()));
            a.push(genome_input(format));
            let (ok, out, err) = run_genome(&a);
            assert!(ok, "{a:?}: {err}");
            let notes: Vec<&str> = err
                .lines()
                .filter(|l| l.contains("not found") || l.contains("skipped"))
                .collect();
            outputs.push((out, notes.join("\n")));
        }
        assert!(
            outputs.windows(2).all(|w| w[0] == w[1]),
            "{args:?}: {outputs:?}"
        );
    }
}

#[test]
fn mixed_indexed_and_sequential_inputs() {
    // A 2bit file followed by plain FASTA (read sequentially) gives the same
    // output, IDs included, as two plain FASTA files.
    let mixed = detect(&["genome.2bit", "multi.fa"], &["-f", "tsv", "--no-header"]);
    let plain = cpgisle()
        .args(["detect", "ucsc", "-f", "tsv", "--no-header", "-"])
        .arg(fixture("multi.fa"))
        .write_stdin(fs::read(fixture("genome.fa")).unwrap())
        .output()
        .unwrap();
    assert_eq!(mixed, String::from_utf8(plain.stdout).unwrap());
    assert!(mixed.contains("chrD\t"), "{mixed}");
}

#[test]
fn duplicate_names_across_indexed_inputs_exit_1() {
    cpgisle()
        .args(["detect", "ucsc"])
        .arg(fixture("genome.fa"))
        .arg(fixture("genome.2bit"))
        .assert()
        .code(1)
        .stdout("")
        .stderr(predicate::str::contains("duplicate contig name 'g1'"));
}

#[test]
fn stale_fai_index_exits_1() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("g.fa");
    // One base added to g2 after indexing.
    let text = fs::read_to_string(fixture("genome.fa")).unwrap();
    let edited = text.replacen(">g2\n", ">g2\nA", 1);
    fs::write(&fa, edited).unwrap();
    fs::copy(fixture("genome.fa.fai"), dir.path().join("g.fa.fai")).unwrap();
    cpgisle()
        .args(["detect", "ucsc"])
        .arg(&fa)
        .assert()
        .code(1)
        .stderr(
            predicate::str::contains("does not match the index")
                .and(predicate::str::contains("rebuild the index")),
        );
}

#[test]
fn twobit_errors() {
    cpgisle()
        .args(["detect", "ucsc", "--input-format", "2bit"])
        .arg(fixture("genome.fa"))
        .assert()
        .code(1)
        .stderr(predicate::str::contains("not a 2bit file"));
    cpgisle()
        .args(["detect", "ucsc", "-"])
        .write_stdin(fs::read(fixture("genome.2bit")).unwrap())
        .assert()
        .code(1)
        .stderr(predicate::str::contains("standard input is not supported"));
}

// --- M5: output formats ---------------------------------------------------

#[test]
fn gff3_json_ndjson_agree_with_bed() {
    let args = |format: &'static str| {
        let mut a = vec!["-f", format];
        a.extend(&ANNOTATION[..9]);
        a
    };
    let bed = detect(&["multi.fa"], &args("bed"));
    let rows: Vec<Vec<&str>> = bed.lines().map(|l| l.split('\t').collect()).collect();
    assert!(rows.len() > 10, "{bed}");

    let gff = detect(&["multi.fa"], &args("gff3"));
    assert!(gff.starts_with("##gff-version 3\n# cpgisle "), "{gff}");
    let features: Vec<&str> = gff.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(features.len(), rows.len());
    for (g, b) in features.iter().zip(&rows) {
        let g: Vec<&str> = g.split('\t').collect();
        let start: u64 = g[3].parse().unwrap();
        assert_eq!(
            (
                g[0],
                (start - 1).to_string(),
                g[4],
                g[8].split(';').next().unwrap()
            ),
            (b[0], b[1].to_owned(), b[2], format!("ID={}", b[3]).as_str())
        );
    }

    let ndjson = detect(&["multi.fa"], &args("ndjson"));
    let json = detect(&["multi.fa"], &args("json"));
    let doc: serde_json::Value = serde_json::from_str(&json).unwrap();
    let from_doc = doc["features"].as_array().unwrap();
    assert!(
        doc["tool"]["provenance"]
            .as_str()
            .unwrap()
            .contains("detect ucsc")
    );
    assert_eq!(from_doc.len(), rows.len());
    for ((line, obj), b) in ndjson.lines().zip(from_doc).zip(&rows) {
        let v: serde_json::Value = serde_json::from_str(line).unwrap();
        assert_eq!(&v, obj);
        assert_eq!(v["chrom"], b[0]);
        assert_eq!(v["start"].as_u64().unwrap().to_string(), b[1]);
        assert_eq!(v["id"], b[3]);
    }
    for format in ["gff3", "json", "ndjson"] {
        let one = detect(&["multi.fa"], &[&args(format)[..], &["-t", "1"]].concat());
        let eight = detect(&["multi.fa"], &[&args(format)[..], &["-t", "8"]].concat());
        assert_eq!(one, eight, "{format} across threads");
    }
}

/// Decompress BGZF and check its block structure: every block has the `BC`
/// extra field with the right size, and the stream ends with the EOF block.
fn read_bgzf(bytes: &[u8]) -> String {
    const EOF: [u8; 28] = [
        0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0,
        0, 0, 0, 0,
    ];
    let mut pos = 0;
    let mut blocks = 0;
    while pos < bytes.len() {
        let b = &bytes[pos..];
        assert_eq!(
            &b[..4],
            &[0x1f, 0x8b, 8, 4],
            "block {blocks}: gzip header with FEXTRA"
        );
        assert_eq!(
            &b[12..16],
            &[b'B', b'C', 2, 0],
            "block {blocks}: BC subfield"
        );
        let size = usize::from(u16::from_le_bytes([b[16], b[17]])) + 1;
        pos += size;
        blocks += 1;
    }
    assert_eq!(pos, bytes.len());
    assert!(bytes.ends_with(&EOF), "EOF block");
    let mut text = String::new();
    std::io::Read::read_to_string(&mut noodles_bgzf::io::Reader::new(bytes), &mut text).unwrap();
    text
}

#[test]
fn gz_output_is_bgzip() {
    let dir = tempfile::tempdir().unwrap();
    let plain = detect(&["multi.fa"], &["-f", "tsv", "--shores"]);
    for name in ["out.tsv.gz", "out.tsv.bgz"] {
        let path = dir.path().join(name);
        cpgisle()
            .args(["detect", "ucsc", "-f", "tsv", "--shores", "-o"])
            .arg(&path)
            .arg(fixture("multi.fa"))
            .assert()
            .success()
            .stdout("");
        assert_eq!(read_bgzf(&fs::read(&path).unwrap()), plain, "{name}");
    }
    // stats too
    let path = dir.path().join("stats.tsv.gz");
    cpgisle()
        .args(["stats", "-o"])
        .arg(&path)
        .arg(fixture("multi.fa"))
        .assert()
        .success();
    let multi = fixture("multi.fa");
    assert_eq!(
        read_bgzf(&fs::read(&path).unwrap()),
        stats(&[multi.to_str().unwrap()])
    );
}

// --- M5: profile ------------------------------------------------------------

fn profile(args: &[&str]) -> String {
    let out = cpgisle()
        .arg("profile")
        .args(args)
        .arg(fixture("genome.fa"))
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "profile {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn profile_bedgraph_agrees_with_tsv() {
    let geometry = ["--window", "120", "--step", "40"];
    let tsv = profile(&[&geometry[..], &["--no-header", "--metric", "gc,cpg-count"]].concat());
    let rows: Vec<Vec<&str>> = tsv
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert!(
        tsv.starts_with("#chrom\tstart\tend\tgc\tcpg_count\n"),
        "{tsv}"
    );
    let dir = tempfile::tempdir().unwrap();
    let prefix = dir.path().join("p");
    cpgisle()
        .args([
            "profile",
            "-f",
            "bedgraph",
            "--metric",
            "gc,cpg-count",
            "--prefix",
        ])
        .arg(&prefix)
        .args(geometry)
        .arg(fixture("genome.fa"))
        .assert()
        .success()
        .stdout("");
    for (col, metric) in [(3, "gc"), (4, "cpg-count")] {
        let bg = fs::read_to_string(dir.path().join(format!("p.{metric}.bedgraph"))).unwrap();
        // Same as a single-metric run to stdout.
        assert_eq!(
            bg,
            profile(&[&geometry[..], &["-f", "bedgraph", "--metric", metric]].concat())
        );
        // Expand the merged tiles back to one value per window: window
        // [s, s + 120) owns the tile [s + 40, s + 80).
        let mut expanded: Vec<(String, u64, String)> = Vec::new();
        for line in bg.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            let (s, e): (u64, u64) = (f[1].parse().unwrap(), f[2].parse().unwrap());
            assert_eq!((e - s) % 40, 0, "{line}");
            for t in (s..e).step_by(40) {
                expanded.push((f[0].to_owned(), t - 40, f[3].to_owned()));
            }
        }
        let want: Vec<(String, u64, String)> = rows
            .iter()
            .filter(|r| r[col] != ".")
            .map(|r| (r[0].to_owned(), r[1].parse().unwrap(), r[col].to_owned()))
            .collect();
        assert_eq!(expanded, want, "{metric}");
    }
    // The N run in `masked` ([400, 500)) leaves windows without a GC value
    // but with a CpG count.
    assert!(
        rows.iter()
            .any(|r| r[0] == "masked" && r[3] == "." && r[4] != ".")
    );
}

#[test]
fn profile_usage_errors() {
    for (args, msg) in [
        (&["--window", "0"][..], "--window must be between 1"),
        (
            &["--step", "300"],
            "--step must be between 1 and the window length 200",
        ),
        (&["--step", "0"], "--step must be between 1"),
        (
            &["-f", "bedgraph"],
            "bedGraph holds one metric (4 requested)",
        ),
        (&["--prefix", "x"], "--prefix applies to -f bedgraph"),
        (
            &["--track-line"],
            "--track-line only applies to -f bedgraph",
        ),
        (&["--metric", "gc,nope"], "invalid value 'nope'"),
    ] {
        cpgisle()
            .arg("profile")
            .args(args)
            .arg(fixture("genome.fa"))
            .assert()
            .code(2)
            .stderr(predicate::str::contains(msg));
    }
}

// --- M6: intra-contig chunking ---------------------------------------------

/// Runs whose output must not depend on `--chunk-size` (invariant 6).
const CHUNKED_RUNS: [&[&str]; 11] = [
    &["detect", "ucsc"],
    &[
        "detect",
        "ucsc",
        "--segment-mode",
        "reset",
        "--mask",
        "soft",
    ],
    &["detect", "ggf"],
    &["detect", "ggf", "--reevaluate", "--window", "50"],
    &["detect", "takai-jones", "--min-length", "300"],
    &[
        "detect",
        "takai-jones",
        "--window",
        "40",
        "--min-cpg",
        "3",
        "--join-gap",
        "0",
    ],
    &["detect", "cpgcluster"],
    &["detect", "cpgcluster", "--stats-scope", "genome"],
    &["profile", "--window", "150", "--step", "50"],
    &["detect", "hmm"],
    &["detect", "hmm", "--decode", "posterior", "--break-n", "10"],
];

/// `path` plus a `.fai` next to it (records wrapped at 60 bases), so it is
/// read with random access.
fn indexed_copy(dir: &std::path::Path, path: &std::path::Path) -> PathBuf {
    let text = fs::read_to_string(path).unwrap();
    let fa = dir.join("indexed.fa");
    fs::write(&fa, &text).unwrap();
    let mut fai = String::new();
    let mut offset = 0usize;
    let mut record: Option<(String, usize, usize)> = None; // name, len, first base
    for line in text.split_inclusive('\n') {
        if let Some(header) = line.strip_prefix('>') {
            if let Some((name, len, at)) = record.take() {
                writeln!(fai, "{name}\t{len}\t{at}\t60\t61").unwrap();
            }
            let name = header.split_whitespace().next().unwrap().to_owned();
            record = Some((name, 0, offset + line.len()));
        } else if let Some(r) = record.as_mut() {
            r.1 += line.trim_end().len();
        }
        offset += line.len();
    }
    let (name, len, at) = record.unwrap();
    writeln!(fai, "{name}\t{len}\t{at}\t60\t61").unwrap();
    fs::write(dir.join("indexed.fa.fai"), fai).unwrap();
    fa
}

#[test]
fn output_is_identical_across_chunk_sizes() {
    let dir = tempfile::tempdir().unwrap();
    let genome_like = genome_like_fasta();
    let inputs: Vec<String> = ["genome.fa", "genome.fa.gz", "genome.2bit", "genome.fa.bz2"]
        .iter()
        .map(|f| genome_input(f))
        .chain([
            genome_like.path().to_str().unwrap().to_owned(),
            indexed_copy(dir.path(), genome_like.path())
                .to_str()
                .unwrap()
                .to_owned(),
        ])
        .collect();
    for base in CHUNKED_RUNS {
        for input in &inputs {
            let run = |chunk: &str| {
                let mut args: Vec<String> = base.iter().map(|s| (*s).to_owned()).collect();
                args.extend(["--no-header", "-t", "8", "--chunk-size", chunk].map(str::to_owned));
                if base[0] == "detect" {
                    args.extend(["-f", "tsv"].map(str::to_owned));
                    args.extend(ANNOTATION[..9].iter().map(|s| (*s).to_owned()));
                }
                args.push(input.clone());
                let out = cpgisle().args(&args).output().unwrap();
                assert!(
                    out.status.success(),
                    "{args:?}: {}",
                    String::from_utf8_lossy(&out.stderr)
                );
                String::from_utf8(out.stdout).unwrap()
            };
            let whole = run("0");
            assert!(whole.lines().count() > 3, "{base:?} {input}: {whole}");
            for chunk in ["1", "7", "100", "4096"] {
                assert_eq!(run(chunk), whole, "{base:?} {input} --chunk-size {chunk}");
            }
        }
    }
}

#[test]
fn chunk_size_is_not_in_the_provenance() {
    let header = |chunk: &str| {
        detect(&["planted.fa"], &["-f", "tsv", "--chunk-size", chunk])
            .lines()
            .next()
            .unwrap()
            .to_owned()
    };
    assert_eq!(header("0"), header("1000"));
}

// --- M7: hmm ------------------------------------------------------------------

/// Run `cpgisle` with `args`, expect success, return stdout.
fn run_ok(args: &[&str]) -> String {
    let out = cpgisle().args(args).output().unwrap();
    assert!(
        out.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn hmm_track_is_identical_across_threads_and_chunk_sizes() {
    let dir = tempfile::tempdir().unwrap();
    let genome = genome_like_fasta();
    let input = genome.path().to_str().unwrap();
    let mut want: Option<(String, String)> = None;
    for (threads, chunk) in [("1", "0"), ("8", "0"), ("8", "7"), ("3", "1000")] {
        for decode in ["viterbi", "posterior"] {
            let track = dir
                .path()
                .join(format!("t.{threads}.{chunk}.{decode}.bedgraph"));
            let islands = run_ok(&[
                "detect",
                "hmm",
                "--decode",
                decode,
                "--track",
                track.to_str().unwrap(),
                "--track-line",
                "-t",
                threads,
                "--chunk-size",
                chunk,
                input,
            ]);
            let text = fs::read_to_string(&track).unwrap();
            assert!(text.starts_with("track type=bedGraph name=\"cpgisle_hmm\""));
            if decode == "viterbi" {
                match &want {
                    None => want = Some((islands, text)),
                    Some((i, t)) => {
                        assert_eq!(&islands, i, "-t {threads} --chunk-size {chunk}");
                        assert_eq!(&text, t, "-t {threads} --chunk-size {chunk}");
                    }
                }
            } else {
                // The track does not depend on the decoding.
                assert_eq!(Some(&text), want.as_ref().map(|w| &w.1));
            }
        }
    }
    // The track tiles each contig without gaps, in input order, values in [0, 1].
    let (_, text) = want.unwrap();
    let mut end = 0u64;
    for line in text.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let (s, e): (u64, u64) = (f[1].parse().unwrap(), f[2].parse().unwrap());
        assert_eq!(s, end, "{line}");
        assert!(s < e);
        let v: f64 = f[3].parse().unwrap();
        assert!((0.0..=1.0).contains(&v) && f[3].len() == 4, "{line}");
        end = e;
    }
    assert_eq!(end, 60_000);
}

#[test]
fn hmm_track_can_be_bgzipped_or_on_stdout() {
    let dir = tempfile::tempdir().unwrap();
    let gz = dir.path().join("t.bedgraph.gz");
    let plain = dir.path().join("t.bedgraph");
    let bed = dir.path().join("i.bed");
    let input = fixture("planted.fa");
    let input = input.to_str().unwrap();
    run_ok(&["detect", "hmm", "--track", plain.to_str().unwrap(), input]);
    run_ok(&["detect", "hmm", "--track", gz.to_str().unwrap(), input]);
    let raw = fs::read(&gz).unwrap();
    assert_eq!(&raw[..4], &[0x1f, 0x8b, 8, 4], "BGZF header");
    let stdout = run_ok(&[
        "detect",
        "hmm",
        "--track",
        "-",
        "-o",
        bed.to_str().unwrap(),
        input,
    ]);
    assert_eq!(stdout, fs::read_to_string(&plain).unwrap());
    cpgisle()
        .args(["detect", "hmm", "--track", "-", input])
        .assert()
        .code(2)
        .stderr(predicate::str::contains("standard output"));
}

#[test]
fn hmm_finds_the_planted_island() {
    for decode in ["viterbi", "posterior"] {
        let tsv = run_ok(&[
            "detect",
            "hmm",
            "--decode",
            decode,
            "-f",
            "tsv",
            "--no-header",
            fixture("planted.fa").to_str().unwrap(),
        ]);
        let lines: Vec<&str> = tsv.lines().skip(1).collect();
        assert_eq!(lines.len(), 1, "{decode}: {tsv}");
        let f: Vec<&str> = lines[0].split('\t').collect();
        let (s, e): (u64, u64) = (f[1].parse().unwrap(), f[2].parse().unwrap());
        assert!(
            s.abs_diff(1200) < 20 && e.abs_diff(1800) < 20,
            "{decode}: {s}-{e}"
        );
        assert_eq!(f[18], "hmm");
    }
}

#[test]
fn hmm_fit_supervised_and_baum_welch() {
    let dir = tempfile::tempdir().unwrap();
    let genome = fixture("genome.fa");
    let genome = genome.to_str().unwrap();
    let bed = dir.path().join("islands.bed");
    fs::write(&bed, run_ok(&["detect", "ucsc", genome])).unwrap();
    let fit = dir.path().join("fit.toml");
    run_ok(&[
        "hmm-fit",
        "--genome",
        genome,
        "--islands",
        bed.to_str().unwrap(),
        "-o",
        fit.to_str().unwrap(),
    ]);
    let text = fs::read_to_string(&fit).unwrap();
    assert!(text.starts_with("# cpgisle "), "{text}");
    assert!(text.contains("hmm-fit islands=islands.bed genome=genome.fa"));
    assert!(text.contains("[transitions]") && text.contains("[background]"));
    // The fitted file drives detection.
    let with_fit = run_ok(&[
        "detect",
        "hmm",
        "--params",
        fit.to_str().unwrap(),
        "-f",
        "tsv",
        genome,
    ]);
    assert!(with_fit.contains(&format!("params={}", fit.display())));
    assert!(with_fit.lines().count() > 3);
    // Baum–Welch: identical for any thread count and chunk size.
    let bw = |threads: &str, chunk: &str| {
        run_ok(&[
            "hmm-fit",
            "--genome",
            genome,
            "--baum-welch",
            "--max-iterations",
            "4",
            "-t",
            threads,
            "--chunk-size",
            chunk,
        ])
    };
    let a = bw("1", "0");
    assert!(a.contains("Baum–Welch"), "{a}");
    assert_eq!(bw("8", "7"), a);
    assert_eq!(bw("3", "100"), a);
}

#[test]
fn hmm_errors() {
    let dir = tempfile::tempdir().unwrap();
    let bad = dir.path().join("bad.toml");
    fs::write(&bad, "[transitions]\nisland_length = 1000\n").unwrap();
    let genome = fixture("genome.fa");
    let genome = genome.to_str().unwrap();
    cpgisle()
        .args(["detect", "hmm", "--params", bad.to_str().unwrap(), genome])
        .assert()
        .code(1)
        .stderr(
            predicate::str::contains("bad.toml")
                .and(predicate::str::contains("missing table [island]")),
        );
    cpgisle()
        .args(["detect", "hmm", "--min-post", "1.5", genome])
        .assert()
        .code(2)
        .stderr(predicate::str::contains("posterior"));
    cpgisle()
        .args(["hmm-fit", "--genome", genome])
        .assert()
        .code(2);
    cpgisle()
        .args(["hmm-fit", "--genome", "-", "--baum-welch"])
        .assert()
        .code(2)
        .stderr(predicate::str::contains("once per iteration"));
    cpgisle()
        .args([
            "hmm-fit",
            "--genome",
            genome,
            "--islands",
            "x.bed",
            "--params",
            "p.toml",
        ])
        .assert()
        .code(2);
}

// ------------------------------------------------- island measures (M10)

/// Sequences of a FASTA file, uppercased.
fn read_fasta(path: &std::path::Path) -> Vec<(String, Vec<u8>)> {
    let mut out: Vec<(String, Vec<u8>)> = Vec::new();
    for line in fs::read_to_string(path).unwrap().lines() {
        if let Some(name) = line.strip_prefix('>') {
            let name = name.split_whitespace().next().unwrap_or("").to_owned();
            out.push((name, Vec::new()));
        } else {
            out.last_mut()
                .unwrap()
                .1
                .extend(line.trim().to_ascii_uppercase().bytes());
        }
    }
    out
}

/// The canonical k-mers of `s`, straight from the definition.
fn canonical_kmers(s: &[u8], k: usize) -> Vec<Vec<u8>> {
    s.windows(k)
        .filter(|w| w.iter().all(|b| b"ACGT".contains(b)))
        .map(|w| {
            let rc: Vec<u8> = w
                .iter()
                .rev()
                .map(|b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'A',
                })
                .collect();
            w.to_vec().min(rc)
        })
        .collect()
}

/// Check the `kmer_copies` column of a TSV against a recount over `counted`;
/// returns the number of islands with a value.
fn check_kmer_copies(tsv: &str, all: &[(String, Vec<u8>)], counted: &[(String, Vec<u8>)]) -> usize {
    let len: usize = counted.iter().map(|(_, s)| s.len()).sum();
    let k = (1..32).find(|&k| 4usize.pow(k) >= len).unwrap() as usize;
    let mut counts = std::collections::HashMap::<Vec<u8>, u32>::new();
    for (_, s) in counted {
        for w in canonical_kmers(s, k) {
            *counts.entry(w).or_default() += 1;
        }
    }
    let mut checked = 0;
    let mut lines = tsv.lines().filter(|l| !l.starts_with("##"));
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let column = header.iter().position(|c| *c == "kmer_copies").unwrap();
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        if f[4] != "island" {
            assert_eq!(f[column], ".", "{line}");
            continue;
        }
        let seq = &all.iter().find(|(n, _)| n == f[0]).unwrap().1;
        let island = &seq[f[1].parse().unwrap()..f[2].parse().unwrap()];
        let mut v: Vec<f64> = canonical_kmers(island, k)
            .iter()
            .map(|w| f64::from(counts.get(w).copied().unwrap_or(0)))
            .collect();
        v.sort_by(f64::total_cmp);
        let want = f64::midpoint(v[(v.len() - 1) / 2], v[v.len() / 2]);
        assert_eq!(f[column], want.to_string(), "{line}");
        checked += 1;
    }
    checked
}

const BOTH_MEASURES: [&str; 4] = ["-f", "tsv", "--measures", "kmer,flank"];

#[test]
fn measures_match_a_recount_and_leave_the_rest_unchanged() {
    let genome = read_fasta(&fixture("genome.fa"));
    let mut args = BOTH_MEASURES.to_vec();
    args.extend(["--shores", "--cluster-gap", "5000", "--no-header"]);
    let out = detect(&["genome.fa"], &args);
    assert!(check_kmer_copies(&out, &genome, &genome) >= 2, "{out}");
    // The order of the list does not matter, and the other columns are those
    // of a run without measures.
    args[3] = "flank,kmer";
    assert_eq!(detect(&["genome.fa"], &args), out);
    args.drain(2..4);
    let plain = detect(&["genome.fa"], &args);
    let cut: String = out
        .lines()
        .map(|l| l.rsplitn(3, '\t').last().unwrap().to_owned() + "\n")
        .collect();
    assert_eq!(cut, plain);
    assert!(
        out.starts_with('#')
            && out
                .lines()
                .next()
                .unwrap()
                .ends_with("\talgorithm\tkmer_copies\tflank_contrast")
    );
}

#[test]
fn kmer_counts_cover_the_whole_input() {
    let genome = read_fasta(&fixture("genome.fa"));
    // Selecting contigs, or masking, changes the islands but not the counts;
    // the indexed and the streamed file agree.
    for selection in [
        &["--contigs", "g1"][..],
        &["--exclude-regex", "^g1$"],
        &["--min-contig-length", "2600"],
        &["--mask", "soft"],
    ] {
        let args = [&BOTH_MEASURES[..], selection, &["--no-header"]].concat();
        let out = detect(&["genome.fa"], &args);
        assert!(
            check_kmer_copies(&out, &genome, &genome) >= 1,
            "{selection:?}\n{out}"
        );
        assert_eq!(detect(&["genome.fa.bz2"], &args), out, "{selection:?}");
        assert_eq!(detect(&["genome.2bit"], &args), out, "{selection:?}");
    }
    // Except the sequences left out by name, whose own islands remain.
    let args = [&BOTH_MEASURES[..], &["--kmer-exclude-regex", "^g1$"]].concat();
    let out = detect(&["genome.fa"], &args);
    let counted: Vec<_> = genome.iter().filter(|(n, _)| n != "g1").cloned().collect();
    assert!(check_kmer_copies(&out, &genome, &counted) >= 2);
    assert!(out.lines().any(|l| l.starts_with("g1\t")), "{out}");
    let header = out.lines().next().unwrap();
    assert!(
        header.contains(" measures=kmer,flank kmer_exclude_regex=^g1$ "),
        "{header}"
    );
}

#[test]
fn measures_are_identical_across_threads_and_chunk_sizes() {
    let file = many_contigs_fasta();
    for algorithm in ["ucsc", "ggf", "hmm"] {
        let run = |extra: &[&str]| {
            detect_path_with(
                algorithm,
                file.path(),
                &[&BOTH_MEASURES[..], extra].concat(),
            )
        };
        let want = run(&["--threads", "1"]);
        assert!(want.lines().count() > 3, "{algorithm}: {want}");
        for extra in [
            &["--threads", "8"][..],
            &["--threads", "8", "--chunk-size", "100"],
            &["--threads", "3", "--chunk-size", "7"],
            &["--threads", "1", "--chunk-size", "0"],
        ] {
            assert_eq!(run(extra), want, "{algorithm} {extra:?}");
        }
    }
}

#[test]
fn annotate_measures_equal_detect_measures() {
    let bed = temp_file(&detect(&["genome.fa"], &[]));
    let args = [&BOTH_MEASURES[..], &["--no-header"]].concat();
    let from_detect = detect(&["genome.fa"], &args);
    let genome = fixture("genome.fa");
    let mut a = vec![
        "--islands",
        bed.path().to_str().unwrap(),
        "--genome",
        genome.to_str().unwrap(),
    ];
    a.extend(&args);
    let last_two = |s: &str| -> Vec<String> {
        s.lines()
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                [f[0], f[1], f[2], f[f.len() - 2], f[f.len() - 1]].join("\t")
            })
            .collect()
    };
    let from_annotate = annotate(&a);
    assert_eq!(last_two(&from_annotate), last_two(&from_detect));
    assert!(from_annotate.lines().count() > 2);
}

#[test]
fn measures_usage_errors() {
    let genome = fixture("genome.fa");
    let genome = genome.to_str().unwrap();
    let bed = temp_file("g1\t100\t600\n");
    let bed = bed.path().to_str().unwrap();
    let sizes = fixture("genome.fa.fai");
    let sizes = sizes.to_str().unwrap();
    for (args, message) in [
        (
            vec!["detect", "ucsc", "--measures", "flank", genome],
            "--measures adds columns",
        ),
        (
            vec![
                "detect",
                "ucsc",
                "--measures",
                "flank",
                "-f",
                "ucsc",
                genome,
            ],
            "--measures adds columns",
        ),
        (
            vec!["detect", "ucsc", "--measures", "kmer", "-f", "tsv", "-"],
            "read the sequence more than once",
        ),
        (
            vec!["detect", "ucsc", "--measures", "dust", "-f", "tsv", genome],
            "invalid value 'dust'",
        ),
        (
            vec![
                "detect",
                "ucsc",
                "--measures",
                "flank",
                "--kmer-exclude-regex",
                "x",
                "-f",
                "tsv",
                genome,
            ],
            "only applies with --measures kmer",
        ),
        (
            vec![
                "detect",
                "ucsc",
                "--measures",
                "kmer",
                "--kmer-exclude-regex",
                "(",
                "-f",
                "tsv",
                genome,
            ],
            "invalid --kmer-exclude-regex",
        ),
        (
            vec![
                "annotate",
                "--islands",
                bed,
                "--chrom-sizes",
                sizes,
                "--measures",
                "flank",
                "-f",
                "tsv",
            ],
            "use --genome",
        ),
        (
            vec![
                "annotate",
                "--islands",
                bed,
                "--genome",
                "-",
                "--measures",
                "kmer",
                "-f",
                "tsv",
            ],
            "read the sequence more than once",
        ),
    ] {
        cpgisle()
            .args(&args)
            .assert()
            .code(2)
            .stderr(predicate::str::contains(message));
    }
}

/// The flank contrast alone needs one pass, so stdin works; `--bed-extra`
/// has room for the column.
#[test]
fn flank_contrast_works_on_stdin_and_in_bed_extra() {
    let out = cpgisle()
        .args(["detect", "ucsc", "--measures", "flank", "--bed-extra", "-"])
        .write_stdin(fs::read(fixture("genome.fa")).unwrap())
        .assert()
        .success();
    let out = String::from_utf8(out.get_output().stdout.clone()).unwrap();
    assert_eq!(
        out.lines().next().unwrap().split('\t').count(),
        6 + 8 + 1,
        "{out}"
    );
}

// ------------------------------------- filter on the copy number (M11)

/// Contigs with unique islands and copies of four repeated ones, some close
/// enough for their shores, shelves and clusters to interact.
fn repeats_fasta() -> tempfile::NamedTempFile {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut random = |n: usize, island: bool| -> Vec<u8> {
        (0..n)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                let r = usize::try_from(state % 100).unwrap();
                if island {
                    b"CGAT"[usize::from(r >= 40) + usize::from(r >= 80) + usize::from(r >= 90)]
                } else {
                    b"ATCG"[usize::from(r >= 35) + usize::from(r >= 70) + usize::from(r >= 85)]
                }
            })
            .collect()
    };
    let repeats: Vec<Vec<u8>> = (0..4).map(|i| random(400 + 100 * i, true)).collect();
    let mut fa = String::new();
    for contig in 0..12 {
        writeln!(fa, ">r{contig:02}").unwrap();
        let mut seq = random(900, false);
        for i in 0..8 {
            // Alternate, with different patterns per contig; 12 * 8 / 2 / 4
            // copies of each repeat.
            if (contig + i) % 2 == 0 {
                seq.extend(&repeats[(contig + i) % 8 / 2]);
            } else {
                seq.extend(random(500, true));
            }
            seq.extend(random([700, 2_500, 5_000, 12_000][(contig * i) % 4], false));
        }
        for line in seq.chunks(60) {
            fa.push_str(std::str::from_utf8(line).unwrap());
            fa.push('\n');
        }
    }
    let mut file = tempfile::Builder::new().suffix(".fa").tempfile().unwrap();
    std::io::Write::write_all(&mut file, fa.as_bytes()).unwrap();
    file
}

/// Rows of a TSV without the columns `drop`, header included.
fn without_columns(tsv: &str, drop: &[&str]) -> Vec<String> {
    let mut lines = tsv.lines().filter(|l| !l.starts_with("##")).peekable();
    let keep: Vec<bool> = lines
        .peek()
        .unwrap()
        .trim_start_matches('#')
        .split('\t')
        .map(|c| !drop.contains(&c))
        .collect();
    lines
        .map(|l| {
            let fields = l.split('\t').zip(&keep);
            let kept: Vec<&str> = fields.filter(|(_, k)| **k).map(|(f, _)| f).collect();
            kept.join("\t")
        })
        .collect()
}

const REGIONS: [&str; 5] = [
    "--shores",
    "--shelves",
    "--open-sea",
    "--cluster-gap",
    "3000",
];

#[test]
fn max_kmer_copies_equals_filtering_the_table_and_annotating() {
    let file = repeats_fasta();
    let genome = file.path().to_str().unwrap();
    for (algorithm, extra) in [
        ("ucsc", &[][..]),
        ("ucsc", &["--merge-gap", "800"]),
        ("ucsc", &["--mask", "soft", "--exclude-regex", "^r0[37]$"]),
        ("ggf", &["--kmer-exclude-regex", "^r0[1-4]$"]),
        ("takai-jones", &[]),
        ("cpgcluster", &[]),
        ("hmm", &[]),
    ] {
        let kmer = ["-f", "tsv", "--no-header", "--measures", "kmer"];
        let all = detect_path_with(algorithm, file.path(), &[&kmer[..], extra].concat());
        let column = all.lines().next().unwrap().split('\t').count() - 1;
        let (mut bed, mut given) = (String::new(), String::new());
        for l in all.lines().skip(1) {
            let f: Vec<&str> = l.split('\t').collect();
            writeln!(given, "{}\t{}\t{}", f[0], f[1], f[2]).unwrap();
            if f[column].parse::<f64>().is_ok_and(|v| v <= 3.0) {
                writeln!(bed, "{}\t{}\t{}", f[0], f[1], f[2]).unwrap();
            }
        }
        let kept = bed.lines().count();
        let islands = all.lines().count() - 1;
        assert!(0 < kept && kept < islands, "{algorithm}: {kept}/{islands}");
        let bed = temp_file(&bed);
        // The merging was done before the filter.
        let extra_annotate = if extra.first() == Some(&"--merge-gap") {
            &[][..]
        } else {
            extra
        };
        let isl = bed.path().to_str().unwrap();
        let recipe = [
            &["--islands", isl, "--genome", genome][..],
            &kmer,
            &REGIONS,
            extra_annotate,
        ]
        .concat();
        let filter = ["--max-kmer-copies", "3"];
        let filtered = detect_path_with(
            algorithm,
            file.path(),
            &[&kmer[..], &REGIONS, &filter, extra].concat(),
        );
        // IDs, parents and statistics included; `annotate` knows no scores.
        let drop = ["score", "p_value", "algorithm"];
        assert_eq!(
            without_columns(&filtered, &drop),
            without_columns(&annotate(&recipe), &drop),
            "{algorithm} {extra:?}"
        );
        // Without shores etc. (no third pass) the islands are the same rows
        // as in the unfiltered table, but for their IDs.
        let plain = detect_path_with(
            algorithm,
            file.path(),
            &[&kmer[..], &filter, extra].concat(),
        );
        let rows = without_columns(&plain, &["id"]);
        assert_eq!(rows.len(), kept + 1);
        let table = without_columns(&all, &["id"]);
        assert!(rows.iter().all(|r| table.contains(r)), "{algorithm}");
        // `annotate` filters like `detect`.
        let given = temp_file(&given);
        let given = given.path().to_str().unwrap();
        let from_annotate = annotate(
            &[
                &["--islands", given, "--genome", genome][..],
                &kmer,
                &REGIONS,
                &filter,
                extra_annotate,
            ]
            .concat(),
        );
        assert_eq!(
            without_columns(&from_annotate, &drop),
            without_columns(&filtered, &drop),
            "{algorithm} {extra:?}"
        );
    }
}

#[test]
fn max_kmer_copies_is_identical_across_threads_and_chunk_sizes() {
    let file = repeats_fasta();
    let run = |extra: &[&str]| {
        let args = ["-f", "tsv", "--max-kmer-copies", "3.5"];
        detect_path_with("ucsc", file.path(), &[&args[..], &REGIONS, extra].concat())
    };
    let want = run(&["--threads", "1"]);
    assert!(want.lines().count() > 20, "{want}");
    // No column unless --measures asks for it, but the cut-off is recorded.
    assert!(!want.contains("kmer_copies\t") && !want.contains("\tkmer_copies"));
    assert!(
        want.lines()
            .next()
            .unwrap()
            .contains(" max_kmer_copies=3.5 ")
    );
    for extra in [
        &["--threads", "8"][..],
        &["--threads", "8", "--chunk-size", "100"],
        &["--threads", "3", "--chunk-size", "7"],
        &["--threads", "1", "--chunk-size", "0"],
    ] {
        assert_eq!(run(extra), want, "{extra:?}");
    }
}

#[test]
fn max_kmer_copies_works_with_every_format_and_reports_what_it_drops() {
    let file = repeats_fasta();
    let genome = file.path().to_str().unwrap();
    let lines = |extra: &[&str]| -> usize {
        detect_path_with("ucsc", file.path(), &[&["--no-header"][..], extra].concat())
            .lines()
            .filter(|l| !l.starts_with('#'))
            .count()
    };
    let (all, kept) = (lines(&[]), lines(&["--max-kmer-copies", "3"]));
    assert!(0 < kept && kept < all);
    for format in ["bed", "ucsc", "tsv", "gff3", "ndjson"] {
        assert_eq!(
            lines(&["--max-kmer-copies", "3", "-f", format]),
            kept,
            "{format}"
        );
    }
    // IDs have no gaps.
    let bed = detect_path_with("ucsc", file.path(), &["--max-kmer-copies", "3"]);
    for (i, l) in bed.lines().enumerate() {
        assert_eq!(l.split('\t').nth(3).unwrap(), format!("cgi_{:06}", i + 1));
    }
    // The message, also without -v; an island shorter than k has no value.
    let out = cpgisle()
        .args(["detect", "ucsc", "--max-kmer-copies", "3", genome])
        .output()
        .unwrap();
    let message = format!("{} of {all} islands dropped, 0 of them", all - kept);
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(stderr.contains(&message), "{stderr}");
    let short = temp_file("r00\t100\t104\n");
    let islands = short.path().to_str().unwrap();
    let args = ["annotate", "--islands", islands, "--genome", genome];
    cpgisle()
        .args(args)
        .args(["--max-kmer-copies", "1000000"])
        .assert()
        .success()
        .stdout("")
        .stderr(predicate::str::contains(
            "1 of 1 islands dropped, 1 of them",
        ));
    // Open sea is all that is left of a contig without islands.
    let out = annotate(
        &[
            &args[1..],
            &["--max-kmer-copies", "9", "--open-sea", "--contigs", "r00"],
        ]
        .concat(),
    );
    assert_eq!(out.lines().count(), 1, "{out}");
    assert!(out.starts_with("r00\t0\t"), "{out}");
}

#[test]
fn quiet_does_not_change_what_max_kmer_copies_keeps() {
    let file = repeats_fasta();
    let genome = file.path().to_str().unwrap();
    let run = |args: &[&str]| -> String {
        let out = cpgisle().args(args).output().unwrap();
        assert!(out.status.success());
        String::from_utf8(out.stdout).unwrap()
    };
    let all = run(&["detect", "ucsc", genome]);
    let bed = temp_file(&all);
    let islands = bed.path().to_str().unwrap();
    let filter = ["--max-kmer-copies", "3", "--shores"];
    for command in [
        &["detect", "ucsc", genome][..],
        &["annotate", "--islands", islands, "--genome", genome][..],
    ] {
        let loud = run(&[command, &filter[..]].concat());
        let quiet = run(&[command, &filter[..], &["-q"][..]].concat());
        assert_eq!(quiet, loud, "{command:?}");
        let kept = loud.lines().filter(|l| l.contains("cgi_")).count();
        assert!(0 < kept && kept < all.lines().count());
    }
}

#[test]
fn max_kmer_copies_usage_errors() {
    let genome = fixture("genome.fa");
    let genome = genome.to_str().unwrap();
    let bed = temp_file("g1\t100\t600\n");
    let bed = bed.path().to_str().unwrap();
    let sizes = fixture("genome.fa.fai");
    let sizes = sizes.to_str().unwrap();
    for (args, message) in [
        (
            vec!["detect", "ucsc", "--max-kmer-copies", "5", "-"],
            "read the sequence more than once",
        ),
        (
            vec!["detect", "ucsc", "--max-kmer-copies", "-1", genome],
            "must be a number of at least 0",
        ),
        (
            vec!["detect", "ucsc", "--max-kmer-copies", "nan", genome],
            "must be a number of at least 0",
        ),
        (
            vec!["detect", "ucsc", "--max-kmer-copies", "few", genome],
            "invalid value 'few'",
        ),
        (
            vec![
                "annotate",
                "--islands",
                bed,
                "--chrom-sizes",
                sizes,
                "--max-kmer-copies",
                "5",
            ],
            "use --genome",
        ),
    ] {
        cpgisle()
            .args(&args)
            .assert()
            .code(2)
            .stderr(predicate::str::contains(message));
    }
}

// --- input and output files -----------------------------------------------

/// A directory with `g.fa` (and its index), `i.bed` and `sizes`.
fn file_dir() -> tempfile::TempDir {
    let dir = tempfile::tempdir().unwrap();
    fs::copy(fixture("genome.fa"), dir.path().join("g.fa")).unwrap();
    fs::copy(fixture("genome.fa.fai"), dir.path().join("sizes")).unwrap();
    fs::write(dir.path().join("i.bed"), "g1\t100\t400\n").unwrap();
    fs::write(dir.path().join("names"), "g1\n").unwrap();
    dir
}

/// Every file of a directory with its content.
fn snapshot(dir: &std::path::Path) -> Vec<(PathBuf, Vec<u8>)> {
    let mut files: Vec<_> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.is_file())
        .map(|p| (p.clone(), fs::read(&p).unwrap()))
        .collect();
    files.sort();
    files
}

/// An output that is also an input, or two outputs in one file: a usage
/// error, and no file is touched.
#[test]
fn outputs_must_not_overwrite_inputs_or_each_other() {
    let dir = file_dir();
    let at = |name: &str| dir.path().join(name);
    fs::write(at("p.gc.bedgraph"), fs::read(at("g.fa")).unwrap()).unwrap();
    fs::write(at("p.islands.bed"), fs::read(at("g.fa")).unwrap()).unwrap();
    fs::hard_link(at("g.fa"), at("hard.fa")).unwrap();
    fs::create_dir(at("sub")).unwrap();
    #[cfg(unix)]
    std::os::unix::fs::symlink(at("g.fa"), at("link.fa")).unwrap();
    let before = snapshot(dir.path());
    let read = "is also read as";
    let twice = "two outputs would be written to the same file";
    for (args, msg) in [
        ("detect ucsc g.fa -o g.fa", read),
        ("detect ucsc g.fa -o ./sub/../g.fa", read),
        #[cfg(unix)]
        ("detect ucsc g.fa -o hard.fa", read),
        #[cfg(unix)]
        ("detect ucsc link.fa -o g.fa", read),
        ("detect ucsc sizes g.fa -o g.fa", read),
        ("detect ucsc p.islands.bed --prefix p", read),
        ("detect ucsc g.fa --contigs-file names -o names", read),
        ("detect hmm g.fa -o o.bed --track g.fa", read),
        ("detect hmm g.fa --params names -o names", read),
        ("annotate --islands i.bed --genome g.fa -o i.bed", read),
        ("annotate --islands i.bed --genome g.fa -o g.fa", read),
        (
            "annotate --islands i.bed --chrom-sizes sizes -o sizes",
            read,
        ),
        ("stats g.fa -o g.fa", read),
        ("profile g.fa -o g.fa", read),
        (
            "profile p.gc.bedgraph --metric gc -f bedgraph --prefix p",
            read,
        ),
        ("hmm-fit --genome g.fa --islands i.bed -o i.bed", read),
        ("detect hmm g.fa -o t.bed --track t.bed", twice),
        ("detect hmm g.fa -o t.bed --track ./sub/../t.bed", twice),
        (
            "detect hmm g.fa --shores --prefix t --track t.shores.bed",
            twice,
        ),
    ] {
        cpgisle()
            .current_dir(dir.path())
            .args(args.split(' '))
            .assert()
            .code(2)
            .stdout("")
            .stderr(predicate::str::contains(msg));
        assert!(snapshot(dir.path()) == before, "{args} changed a file");
    }
    // Different files in the same run, and shared devices, are fine.
    cpgisle()
        .current_dir(dir.path())
        .args(["detect", "hmm", "g.fa", "-o", "t.bed", "--track", "t.bg"])
        .assert()
        .success();
    #[cfg(unix)]
    cpgisle()
        .current_dir(dir.path())
        .args([
            "detect",
            "hmm",
            "g.fa",
            "-o",
            "/dev/null",
            "--track",
            "/dev/null",
        ])
        .assert()
        .success();
}

/// A mistyped or unreadable input must not empty the results of an earlier
/// run.
#[test]
fn existing_results_survive_an_input_that_cannot_be_opened() {
    let dir = file_dir();
    fs::write(dir.path().join("res.bed"), "earlier results\n").unwrap();
    fs::write(dir.path().join("res.gc.bedgraph"), "earlier results\n").unwrap();
    fs::write(dir.path().join("res.islands.bed"), "earlier results\n").unwrap();
    let before = snapshot(dir.path());
    for args in [
        "detect ucsc typo.fa -o res.bed",
        "detect ucsc g.fa typo.fa --prefix res",
        "detect ucsc names -o res.bed",
        "detect hmm typo.fa -o new.bed --track res.bed",
        "detect ucsc --max-kmer-copies 3 typo.fa -o res.bed",
        "detect cpgcluster --stats-scope genome typo.fa -o res.bed",
        "annotate --islands i.bed --genome typo.fa -o res.bed",
        "annotate --islands typo.bed --genome g.fa -o res.bed",
        "annotate --islands i.bed --chrom-sizes typo -o res.bed",
        "stats typo.fa -o res.bed",
        "profile typo.fa -o res.bed",
        "profile typo.fa -f bedgraph --metric gc --prefix res",
        "hmm-fit --genome typo.fa --islands i.bed -o res.bed",
    ] {
        cpgisle()
            .current_dir(dir.path())
            .args(args.split(' '))
            .assert()
            .code(1)
            .stdout("");
        assert!(snapshot(dir.path()) == before, "{args} changed a file");
    }
}

#[test]
fn annotate_ucsc_format_needs_the_genome() {
    let dir = file_dir();
    let run = |args: &str| {
        cpgisle()
            .current_dir(dir.path())
            .args(["annotate", "--islands", "i.bed", "-f", "ucsc"])
            .args(args.split(' '))
            .assert()
    };
    run("--chrom-sizes sizes")
        .code(2)
        .stderr(predicate::str::contains("need the sequence; use --genome"));
    run("--genome g.fa")
        .success()
        .stdout(predicate::str::contains("\tg1\t100\t400\tCpG: "));
}

/// An index made before the file changed: added and renamed sequences.
#[test]
fn outdated_fai_index_exits_1() {
    let dir = file_dir();
    fs::copy(fixture("genome.fa.fai"), dir.path().join("g.fa.fai")).unwrap();
    let text = fs::read_to_string(fixture("genome.fa")).unwrap();
    for (edited, why) in [
        (format!("{text}>new\nACGT\n"), "not in the index"),
        (
            text.replacen(">g2", ">h2", 1),
            "its name in the file is 'h2'",
        ),
    ] {
        fs::write(dir.path().join("g.fa"), edited).unwrap();
        for threads in ["1", "8"] {
            cpgisle()
                .current_dir(dir.path())
                .args(["detect", "ucsc", "g.fa", "--threads", threads])
                .assert()
                .code(1)
                .stderr(
                    predicate::str::contains(why)
                        .and(predicate::str::contains("rebuild the index")),
                );
        }
    }
}

/// Input through a pipe path (`<(…)`, `/dev/stdin`) equals the file's, and
/// runs that read more than once refuse it.
#[cfg(unix)]
#[test]
fn pipe_paths_are_read_like_files() {
    let pipe = |args: &[&str], file: &str| {
        cpgisle()
            .args(args)
            .write_stdin(fs::read(fixture(file)).unwrap())
            .assert()
    };
    let args = |input: &str, threads: &str| {
        let a = [
            "detect",
            "ucsc",
            "--no-header",
            "-f",
            "tsv",
            "--threads",
            threads,
            input,
        ];
        a.map(str::to_owned)
    };
    let want = cpgisle()
        .args(args(fixture("genome.fa").to_str().unwrap(), "1"))
        .output()
        .unwrap()
        .stdout;
    assert!(want.contains(&b'\n'), "no islands found");
    for threads in ["1", "8"] {
        let a = args("/dev/stdin", threads);
        let a: Vec<&str> = a.iter().map(String::as_str).collect();
        for file in ["genome.fa", "genome.fa.gz", "genome.fa.bz2", "genome.fa.xz"] {
            pipe(&a, file).success().stdout(want.clone());
        }
    }
    pipe(&["detect", "ucsc", "/dev/stdin"], "genome.2bit")
        .code(1)
        .stderr(predicate::str::contains("a pipe is not supported"));
    for a in [
        &["detect", "ucsc", "--max-kmer-copies", "3", "/dev/stdin"][..],
        &[
            "detect",
            "cpgcluster",
            "--stats-scope",
            "genome",
            "/dev/stdin",
        ],
        &["hmm-fit", "--baum-welch", "--genome", "/dev/stdin"],
    ] {
        pipe(a, "genome.fa")
            .code(2)
            .stderr(predicate::str::contains("pipe"));
    }
}

/// A last record without sequence is an empty contig, as anywhere else in the
/// file.
#[test]
fn empty_last_record_is_a_contig() {
    let text = fs::read_to_string(fixture("multi.fa")).unwrap();
    for threads in ["1", "8"] {
        cpgisle()
            .args(["stats", "--no-header", "--threads", threads, "-"])
            .write_stdin(format!("{text}>last\n"))
            .assert()
            .success()
            .stdout(predicate::str::contains("\nlast\t0\t"));
    }
}
