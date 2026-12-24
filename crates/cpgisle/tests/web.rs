//! The web version (`cpgisle-web`, DESIGN §16) writes exactly the bytes the
//! CLI writes: every command line below runs through both, in a directory
//! holding the fixtures, and every output file must be identical. The CLI
//! reads `genome.fa` through its `.fai` index (random access, threads); the
//! web runner streams it on one thread.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;
use cpgisle_core::detect::hmm::HmmParams;
use cpgisle_io::hmm_params::format_params;
use cpgisle_web::files::DirFiles;
use cpgisle_web::run::run;

fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/data")
}

/// A directory with every fixture and a few extra input files.
fn workdir() -> tempfile::TempDir {
    let dir = tempfile::tempdir().unwrap();
    for entry in fs::read_dir(fixtures()).unwrap() {
        let path = entry.unwrap().path();
        fs::copy(&path, dir.path().join(path.file_name().unwrap())).unwrap();
    }
    let model = HmmParams::default().model;
    fs::write(dir.path().join("model.toml"), format_params(&model, &[])).unwrap();
    fs::write(dir.path().join("names.txt"), "# selected\ng3\ng1 2600\n").unwrap();
    fs::write(
        dir.path().join("islands.bed"),
        "g1\t100\t600\tcgi\ng1\t700\t900\tcgi\ng3\t0\t300\tcgi\n",
    )
    .unwrap();
    dir
}

fn files_in(dir: &Path) -> BTreeSet<String> {
    fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect()
}

/// Run `cmd` through the CLI and the web runner; compare every output.
fn same_output(cmd: &str) {
    let dir = workdir();
    let args: Vec<String> = cmd.split_whitespace().map(str::to_owned).collect();
    let before = files_in(dir.path());
    Command::cargo_bin("cpgisle")
        .unwrap()
        .current_dir(dir.path())
        .args(&args)
        .assert()
        .success();
    let written: BTreeSet<String> = files_in(dir.path()).difference(&before).cloned().collect();
    let web = run(&args, &DirFiles(dir.path().to_owned()), &mut |_| {})
        .unwrap_or_else(|f| panic!("{cmd}: web run failed: {}", f.error));
    let names: BTreeSet<String> = web.outputs.iter().map(|o| o.name.clone()).collect();
    assert_eq!(names, written, "{cmd}: output files");
    assert!(!written.is_empty(), "{cmd}: no output");
    for o in &web.outputs {
        let cli = fs::read(dir.path().join(&o.name)).unwrap();
        assert!(cli == o.data, "{cmd}: {} differs", o.name);
    }
}

#[test]
fn every_algorithm() {
    for alg in ["ucsc", "ggf", "takai-jones", "cpgcluster", "hmm"] {
        for input in ["genome.fa", "genome.2bit", "planted.fa.gz", "multi.fa"] {
            same_output(&format!("detect {alg} -f tsv -o out.tsv {input}"));
        }
    }
}

#[test]
fn every_format_and_bgzip() {
    for (format, ext) in [
        ("bed", "bed"),
        ("ucsc", "txt"),
        ("tsv", "tsv"),
        ("gff3", "gff3"),
        ("json", "json"),
        ("ndjson", "ndjson"),
    ] {
        same_output(&format!(
            "detect ucsc -f {format} -o out.{ext} genome.fa planted.fa"
        ));
    }
    same_output("detect ucsc --bed-extra --track-line -o out.bed.gz genome.fa.bz2");
}

#[test]
fn annotation_options() {
    same_output(
        "detect ucsc --shores --shelves --open-sea --cluster-gap 5000 -f tsv --prefix p genome.fa",
    );
    same_output("detect ggf --merge-gap 300 --merge-refilter --shores -o m.tsv -f tsv multi.fa");
    same_output("detect takai-jones --mask soft --shores --shore-width 500 -o l.bed lowercase.fa");
}

#[test]
fn algorithm_options() {
    same_output("detect cpgcluster --stats-scope genome -f tsv -o c.tsv genome.fa multi.fa");
    same_output(
        "detect hmm --params model.toml --decode posterior --track t.bedGraph.gz -o h.bed genome.fa",
    );
    same_output(
        "detect hmm --chunk-size 1000 --track-line --track t.bedGraph -o h.tsv -f tsv planted.fa",
    );
    same_output("detect ucsc --obs-exp-formula saxonov -f tsv -o s.tsv genome.2bit");
}

#[test]
fn contig_selection() {
    same_output("detect ucsc --contigs-file names.txt -f tsv -o sel.tsv genome.fa");
    same_output("detect ucsc --contigs g3,nope --exclude-regex ^m -o sel.bed genome.2bit multi.fa");
    same_output("detect ucsc --min-contig-length 1000 -o sel.bed genome.fa");
}

#[test]
fn annotate() {
    same_output(
        "annotate --islands islands.bed --genome genome.fa --shores --shelves -f tsv -o a.tsv",
    );
    same_output("annotate --islands islands.bed --chrom-sizes genome.fa.fai --open-sea -o a.bed");
    same_output(
        "annotate --islands islands.bed --genome genome.2bit --merge-gap 200 --cluster-gap 1000 -f gff3 -o a.gff3",
    );
}

/// Failures read the same as the CLI's `error: …` line.
#[test]
fn same_errors() {
    for cmd in [
        "detect ucsc -o x.bed genome.fa multi.fa genome.2bit",
        "annotate --islands islands.bed --chrom-sizes names.txt -o a.bed",
        "detect ucsc --contigs-file absent.txt -o x.bed genome.fa",
    ] {
        let dir = workdir();
        let args: Vec<String> = cmd.split_whitespace().map(str::to_owned).collect();
        let out = Command::cargo_bin("cpgisle")
            .unwrap()
            .current_dir(dir.path())
            .args(&args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1), "{cmd}");
        let stderr = String::from_utf8(out.stderr).unwrap();
        let web = run(&args, &DirFiles(dir.path().to_owned()), &mut |_| {}).unwrap_err();
        assert!(!web.usage, "{cmd}");
        let cli_error = stderr
            .lines()
            .find_map(|l| l.strip_prefix("error: "))
            .unwrap_or_default();
        // Opening a missing file: the CLI reports the OS error, the web
        // version asks for the file.
        if cmd.contains("absent.txt") {
            assert!(cli_error.contains("absent.txt"), "{stderr}");
            assert!(
                web.error.contains("absent.txt: no such file"),
                "{}",
                web.error
            );
        } else {
            assert_eq!(web.error, cli_error, "{cmd}");
        }
    }
}

#[test]
fn measures() {
    for (format, ext) in [
        ("tsv", "tsv"),
        ("gff3", "gff3"),
        ("json", "json"),
        ("bed --bed-extra", "bed"),
    ] {
        same_output(&format!(
            "detect ucsc --measures kmer,flank --shores -f {format} -o m.{ext} genome.fa planted.fa"
        ));
    }
    same_output(
        "detect ggf --measures kmer --mask soft --contigs g1,g2 --prefix p -f tsv genome.fa",
    );
    same_output(
        "detect cpgcluster --stats-scope genome --measures kmer --kmer-exclude-regex ^g1$ --mask soft -f tsv -o m.tsv genome.2bit",
    );
    same_output(
        "annotate --islands islands.bed --genome genome.fa.gz --measures kmer,flank --shores -f tsv -o a.tsv",
    );
}

#[test]
fn max_kmer_copies() {
    for cmd in [
        "detect ucsc --max-kmer-copies 2.5 -o f.bed genome.fa planted.fa multi.fa",
        "detect ucsc --max-kmer-copies 1.5 --kmer-exclude-regex ^g1$ --shores --shelves --open-sea --cluster-gap 3000 --measures kmer,flank -f tsv -o f.tsv genome.fa planted.fa",
        "detect hmm --max-kmer-copies 1 --kmer-exclude-regex ^g1$ --mask soft --shores --prefix p -f json genome.2bit",
        "detect ggf --max-kmer-copies 2 --contigs g1,g3 --open-sea -f gff3 -o f.gff3 genome.fa",
        "annotate --islands islands.bed --genome genome.fa.gz --max-kmer-copies 1 --shores -f tsv -o a.tsv",
    ] {
        same_output(cmd);
    }
}
