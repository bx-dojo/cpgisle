# cpgisle

[![CI](https://github.com/bx-dojo/cpgisle/actions/workflows/ci.yml/badge.svg)](https://github.com/bx-dojo/cpgisle/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/cpgisle.svg)](https://crates.io/crates/cpgisle)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/cpgisle.svg)](https://bioconda.github.io/recipes/cpgisle/README.html)
[![docs.rs](https://img.shields.io/docsrs/cpgisle-core?label=docs.rs)](https://docs.rs/cpgisle-core)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25026125.svg)](https://doi.org/10.5281/zenodo.25026125)

**▶ Try it in your browser: <https://bx-dojo.github.io/cpgisle/app/>**
(nothing to install; your files are not uploaded)

Website and documentation: <https://bx-dojo.github.io/cpgisle/>

Fast, multithreaded CpG island detection with several published algorithms
behind one command line: the UCSC running score, the Gardiner-Garden &
Frommer and Takai & Jones window criteria, CpGcluster and a two-state hidden
Markov model. It also annotates CpG shores, shelves and open sea, merges and
clusters islands, profiles GC/CpG content along the genome, and reads and
writes the common genomics formats.

- **Exact implementations** of the published methods, written from the papers
  (clean room). `detect ucsc` reproduces the UCSC hg38 `cpgIslandExt` track and
  the islands of UCSC's `cpg_lh` program, except where UCSC's single-precision
  arithmetic keeps islands at obs/exp exactly 0.6.
- **Fast**: the whole human genome (hg38, 3.1 Gb) takes 1.5 s with `ucsc` on
  16 threads, or 15 s on one thread.
- **Deterministic**: output is byte-identical for any thread count and chunk
  size.
- **Quality measures** for any detector's islands, without a repeat
  annotation: how often an island's sequence recurs in the genome, and its CpG
  density against its flanks (`--measures`). Repeated islands can be filtered
  out (`--max-kmer-copies`).
- **Formats**: FASTA (plain, gzip, bgzip, bzip2, xz, zstd, stdin), indexed
  FASTA (`.fai`, `.gzi`), 2bit. Output as BED, UCSC table, TSV, GFF3,
  JSON/NDJSON or bedGraph, optionally bgzip-compressed for tabix.
- **Web version**: `detect` and `annotate` in the browser (WebAssembly), with
  the same command line and byte-identical output; files stay on your
  computer.
- **Library**: the algorithms live in [`cpgisle-core`](https://docs.rs/cpgisle-core)
  (no I/O) and the readers/writers in [`cpgisle-io`](https://docs.rs/cpgisle-io).

## Install

```bash
cargo install cpgisle                 # from crates.io (Rust ≥ 1.85)
conda install -c bioconda cpgisle     # Bioconda
```

> **Note:** the Bioconda package of version 0.3.1 is missing for Linux x86_64
> (`linux-64`); its upload failed. It is available for Linux aarch64 and
> macOS (x86_64, arm64), and Linux x86_64 will be included from the next
> release. Until then, on Linux x86_64 use `cargo install` or a prebuilt
> binary.

Prebuilt binaries for Linux (x86_64, aarch64), macOS (x86_64, arm64) and
Windows (x86_64) are attached to each
[GitHub release](https://github.com/bx-dojo/cpgisle/releases). To build from
source: `cargo build --release` (the binary is `target/release/cpgisle`).

## Quick start

```bash
# UCSC-style islands on a soft-masked genome, repeats excluded (as cpgIslandExt)
cpgisle detect ucsc --mask soft hg38.fa.gz -o islands.bed

# All statistics as a table
cpgisle detect ucsc -f tsv hg38.fa.gz -o islands.tsv

# Islands plus shores and shelves (2 kb each), one file per kind
cpgisle detect ucsc --shores --shelves --prefix hg38 hg38.fa.gz
#   -> hg38.islands.bed, hg38.shores.bed, hg38.shelves.bed

# Takai & Jones (stricter) islands as GFF3, bgzip-compressed and tabix-ready
cpgisle detect takai-jones -f gff3 genome.2bit -o islands.gff3.gz

# HMM islands with a per-base posterior track for genome browsers
cpgisle detect hmm --mask soft hg38.fa --track posterior.bedgraph -o hmm.bed

# Shores/shelves/clusters for islands you already have
cpgisle annotate --islands islands.bed --genome hg38.fa --shores --cluster-gap 500 -f tsv

# Composition per contig, and sliding-window GC / obs/exp as bedGraph
cpgisle stats hg38.fa
cpgisle profile --metric gc -f bedgraph --window 1000 hg38.fa -o gc.bedgraph
```

The full guide is in [docs/USAGE.md](docs/USAGE.md). Every subcommand has
`--help`; `cpgisle detect <ALGORITHM> --help` also lists the references.

## Algorithms

| `detect …` | method | defaults | reference |
|---|---|---|---|
| `ucsc` | running score +17 per CpG, −1 otherwise; all maximal scoring segments; then filters | length > 200 bp, GC > 50%, obs/exp > 0.6 | Larsen et al. 1992; UCSC `cpgIslandExt`; Ruzzo & Tompa 1999 |
| `ggf` | union of 200-bp windows passing the criteria | ≥ 200 bp, GC ≥ 50%, obs/exp > 0.6 | Gardiner-Garden & Frommer 1987 |
| `takai-jones` | stepwise window search, trimming and joining | ≥ 500 bp, GC ≥ 55%, obs/exp ≥ 0.65, ≥ 7 CpGs per window | Takai & Jones 2002 |
| `cpgcluster` | CpGs closer than the median CpG distance form clusters; negative-binomial p-value | p < 1e-5 | Hackenberg et al. 2006 |
| `hmm` | two-state HMM over dinucleotides; Viterbi path or posterior ≥ threshold | Durbin et al. tables, mean lengths 300 / 30 000 bp | Durbin et al. 1998 |

Every threshold is an option. The observed/expected ratio uses the
Gardiner-Garden & Frommer formula by default (`--obs-exp-formula saxonov` for
Saxonov et al. 2006). `cpgisle hmm-fit` fits HMM parameters to your own
genome, either from known islands or by Baum–Welch. How the methods differ
on simulated and real data is shown in
[docs/validation/hmm_m7.md](docs/validation/hmm_m7.md), and exact definitions
are in [docs/ALGORITHMS.md](docs/ALGORITHMS.md).

## Performance

hg38 (`hg38.fa` with `.fai`, 3.1 Gb), Intel Core Ultra 7 255H, 16 threads:

| command | wall time | peak memory |
|---|---:|---:|
| `detect ucsc` | 1.5 s | 2.2 GB |
| `detect takai-jones` | 2.5 s | 2.4 GB |
| `detect cpgcluster` | 1.3 s | 2.3 GB |
| `detect ggf` | 3.9 s | 2.5 GB |
| `detect hmm` (Viterbi) | 4.3 s | 2.6 GB |

Memory is bounded by about (threads + 2) × the largest contig; one thread
needs 250 MB for hg38. Gzip input is limited by single-threaded
decompression (17 s for `hg38.fa.gz`); bgzip with a `.gzi` index or 2bit is
read in parallel. Compared with other tools on hg38, one thread is 2.7×
faster than UCSC's `cpg_lh` (15 s vs 42 s, 243 MB vs 3.2 GB), and on chr21
60–125× faster than marceelrf/cpg, EMBOSS `newcpgreport` and
`CpGcluster.pl` ([docs/BENCHMARKS.md](docs/BENCHMARKS.md)).

Comparisons with the original tools on hg38, mm39 and danRer11, and scores
against reference sets of non-methylated regions:
<https://bx-dojo.github.io/cpgisle-analyses/>.

## Validation

- `ucsc` reproduces the coordinates of the UCSC hg38 `cpgIslandExt` track on
  every contig of `hg38.fa.gz`, except 3 islands at obs/exp exactly 0.6
  that UCSC keeps only through single-precision rounding
  ([report](docs/validation/ucsc_m1.md)). Against UCSC's `cpg_lh` program on
  all of hg38, all 55 147 cpgisle islands are identical; `cpg_lh` has 2 more
  at obs/exp exactly 0.6 ([benchmarks](docs/BENCHMARKS.md)).
- `cpgcluster` matches the authors' `CpGcluster.pl` on every cluster of hg38
  chr21 and chr22 ([report](docs/validation/cpgcluster_m3.md)).
- Shores and shelves equal the usual `bedtools slop | merge | subtract` recipe
  ([report](docs/validation/flanks_m4.md)).
- Every algorithm is property-tested against a brute-force implementation of
  its definition.

## Citing

If you use cpgisle, please cite the software and the paper of the algorithm
you used (table above; full references in
[docs/USAGE.md](docs/USAGE.md#references)). The software is archived on
Zenodo: [doi:10.5281/zenodo.25026125](https://doi.org/10.5281/zenodo.25026125)
covers all versions (each version also has its own DOI there), and
[CITATION.cff](CITATION.cff) has the full citation.

## License

MIT ([LICENSE](LICENSE)). The algorithms were implemented from their
published descriptions; no code from other CpG island tools was used.
