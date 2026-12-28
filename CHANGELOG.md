# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed
- Documentation: `kmer_copies` is presented as an annotation of the sequence
  (likely a repeat or not), and `--max-kmer-copies` as one use of it. The user
  guide and the help text no longer recommend the filter in general: it helps
  clearly in human, zebrafish and frog, hardly in chicken, and at a cost in
  platypus. The earlier advice, based on three species, was too general.

## [0.5.1] - 2026-12-25

Fixes from a review of the whole source code. Two of them concern lost data:
part of a compressed file could be left out, and an input file could be
overwritten.

### Fixed
- FASTA files compressed with bzip2 or xz that consist of several compressed
  parts (written by `pbzip2`, or joined with `cat`) were read only up to the end
  of the first part, without a warning. They are now read whole. **If you used
  such files, run the analysis again.** gzip, bgzip and zstd files were not
  affected.
- An output file that is also an input (`detect ucsc a.fa -o a.fa`) emptied the
  input. It is now a usage error, as is writing two outputs to one file
  (`detect hmm -o t.bed --track t.bed`).
- An input that cannot be opened, such as a mistyped name, no longer empties an
  existing output file.
- An outdated `.fai` index: sequences added to the FASTA file after it was
  indexed were left out, and renamed sequences kept their old names, without a
  warning. Both are now errors that ask to rebuild the index.
- `annotate --chrom-sizes -f ucsc` wrote no islands and reported success. It is
  now a usage error: the format holds statistics, which need `--genome`.
- A FASTA file whose last record has no sequence was refused; the record is now
  an empty contig, as anywhere else in the file.
- An indexed FASTA file without a line break at its end was refused if its last
  line was full.
- Pipe paths such as `<(zcat x.fa.gz)` and `/dev/stdin` were refused.
- Web version: after a crash of the WebAssembly module, such as running out of
  memory, later runs could fail until the page was reloaded.

### Changed
- `serde_json` 1.0.157, which fixes security advisories about reading JSON.
  `cpgisle` only writes JSON and was not affected.

## [0.5.0] - 2026-12-25

Optional filter on the k-mer copy number, to drop islands in repeats.

### Added
- `--max-kmer-copies N` for `detect` and `annotate --genome`: keep only islands
  with a k-mer copy number of at most `N` (3 to 5 is a good start). Off by
  default. Shores, shelves, open sea and clusters are made from the islands that
  are left. It works with every output format and without `--measures kmer`
  (DESIGN §7.5). Output without the option is unchanged.
- User guide: how to choose the cut-off, what it does for each detector, its
  limits, and what to state in a paper.

### Changed
- Library: `RunConfig` and `AnnotateConfig` have a field `kmer` (exclusion
  pattern and cut-off) in place of `kmer_exclude`.

## [0.4.0] - 2026-12-24

Optional quality measures per island: how often its sequence recurs in the
genome, and its CpG density against its flanks.

### Added
- `--measures kmer,flank` for `detect` and `annotate --genome`: two optional
  island columns (ALGORITHMS §8). `kmer_copies` is the median number of times
  the island's k-mers occur in the whole input, high in repeats, and needs no
  repeat annotation; it reads the input twice. `flank_contrast` is the log2
  ratio of the island's CpG density to that of its 2 kb flanks. Both are in
  TSV, JSON, NDJSON, GFF3 and `--bed-extra`. Output without the option is
  unchanged.
- `--kmer-exclude-regex`: sequences to leave out of the k-mer counts, e.g.
  alternative haplotypes.

### Changed
- Library: `cpgisle_core::region::Feature` has a new field `measures`,
  `PipelineOptions` and `cpgisle_io::output::WriterOptions` have a new field
  `measures`. Code that builds these structs field by field must add it.

## [0.3.2] - 2026-12-18

`detect cpgcluster` and `stats`: CpG distances across an `N` are left out of
the distance threshold and the median.

### Fixed
- `detect cpgcluster`: distances between two CpGs with an `N` between them
  are left out of the list the distance threshold (`--distance-percentile`,
  the median by default) is taken from, with `--stats-scope contig` and
  `genome` alike. An assembly gap has a conventional length, so such a
  distance was never measured. Output changes only for contigs with such
  distances: on danRer11 chr9 the median goes from 25 to 24 and the default
  run reports 6 453 clusters instead of 6 585, the same as `CpGcluster.pl`.
  The hg38 primary chromosomes are unchanged. CpGs with an `N` between them
  are still joined when their distance is within the threshold
  (ALGORITHMS §3, §7).
- `cpgisle stats`: `cpg_median_distance` leaves out the same distances.

### Added
- Releases are published to crates.io automatically when the GitHub release
  is published (`crates.yml`, crates.io Trusted Publishing; no stored token).

## [0.3.1] - 2026-12-10

Documentation, packaging and a debug-build fix; detection output is unchanged.

### Added
- Zenodo archive: doi:10.5281/zenodo.25026125 (all versions) in
  `CITATION.cff`, the README (badge, Citing) and the user guide.

### Changed
- README: the web app link on its own line, first and in bold.
- Documentation, comments and help texts no longer use em dashes or dashes
  between clauses; version headings here use ` - ` (Keep a Changelog).

### Fixed
- `cpgcluster`: a contig whose independent dinucleotides are all CpGs (for
  example `CGCG`) has CpG probability 1, which tripped a debug assertion
  (`cargo test`, debug builds of the library). Release builds already gave
  such clusters p-value 1 and do not change.
- Bioconda recipe: `stdlib('c')` (required by Bioconda's linter), a shorter
  summary, macOS 11.0 as the minimum, and on osx-64 the runner's Xcode SDK
  instead of Bioconda's macOS 10.9 SDK, which lacks symbols the Rust standard
  library needs.

## [0.3.0] - 2026-12-09

The web version: `detect` and `annotate` in the browser, and the project
website.

### Added
- Web version (M9): `detect` and `annotate` in the browser at
  `/cpgisle/app/` of the website, compiled to WebAssembly (`cpgisle-web`,
  not published). Same command line (parsed by the CLI's own definition),
  byte-identical output (tested against the CLI natively and in Node);
  files are read in slices and never uploaded; feature table, per-contig
  plot, downloads; FASTA (plain, gzip, bgzip, bzip2) and 2bit.
- `cpgisle-io`: features `xz` and `zstd` (default on; the C codecs);
  `ByteSource` / `PathSource` and `open_byte_source` for inputs that are not
  files on disk; `TwoBitFile::from_source`.
- `cpgisle` package: a library target with the command-line definition and
  validation (`cli`, `config`, `select`, `report`), shared with the web
  version; not a stable API.
- Project website (mdBook, `book/`), built from README, CHANGELOG and the user
  docs and deployed to GitHub Pages from `main` (`pages.yml`); CI builds it and
  checks its internal links (`scripts/build_site.sh`).

### Changed
- `-h` lists the common options only; `--help` lists all of them. Advanced
  options (detector internals, flank widths, merging and clusters, contig
  selection, output details, `--chunk-size`) are marked in the CLI
  definition, which the web form also uses.
- README: badges (CI, crates.io, Bioconda, docs.rs, license), a link to the
  website, and the library crates linked to docs.rs.
- Crate metadata: `homepage` is the website.

## [0.2.0] - 2026-12-09

Everything since 0.1.0: four more detectors, annotation, all planned formats,
intra-contig parallelism, user documentation and release tooling.

### Added
- Detectors: `ggf` (Gardiner-Garden & Frommer 1987, union of 200-bp windows;
  `--reevaluate`), `takai-jones` (Takai & Jones 2002 stepwise procedure,
  `--min-cpg`, `--join-gap`), `cpgcluster` (Hackenberg et al. 2006, identical
  to the authors' `CpGcluster.pl` on hg38 chr21/chr22; `--stats-scope`) and
  `hmm` (two-state HMM with Durbin et al. 1998 tables; Viterbi or posterior
  decoding, `--min-post`, `--break-n`, `--params`, per-base posterior track
  `--track` as bedGraph with `--track-decimals`).
- `cpgisle hmm-fit`: HMM parameters from known islands (`--islands`) or by
  Baum–Welch (`--baum-welch`); TOML parameter files.
- Annotation (`detect` and the new `annotate` subcommand for existing island
  BEDs): CpG shores, shelves and open sea (`--shores`, `--shelves`,
  `--open-sea`, widths), merging (`--merge-gap`, `--merge-refilter`),
  clusters (`--cluster-gap`, `--cluster-min-members`); identical to the
  bedtools `slop | merge | subtract` recipe on hg38.
- `cpgisle stats` (per-contig composition) and `cpgisle profile`
  (sliding-window GC, obs/exp, CpG density, CpG count; TSV or bedGraph).
- Input: FASTA with `.fai` (random access, largest contig first), bgzip FASTA
  with `.fai` + `.gzi`, 2bit (versions 0 and 1), bzip2/xz/zstd FASTA, several
  input files.
- Output: `gff3`, `json`, `ndjson`, `bedgraph`; bgzip output for `.gz`/`.bgz`
  names (tabix-ready); `--prefix` (one file per feature kind); provenance
  header line (`--no-header`).
- Intra-contig chunking (`--chunk-size`, default 10 Mb): long contigs are
  split across threads with exact reconciliation; output is byte-identical for
  every chunk size and thread count. hg38 `ucsc`: 1.45 s at 16 threads.
- Documentation: `README.md`, `docs/USAGE.md`, references in
  `cpgisle detect <ALGORITHM> --help`, `CITATION.cff`; comparison with
  `cpg_lh`, CpGIScan, marceelrf/cpg, EMBOSS and `CpGcluster.pl` in
  `docs/BENCHMARKS.md`.
- Release tooling: binaries for Linux (x86_64, aarch64), macOS (arm64,
  x86_64) and Windows (x86_64) built on version tags; cross-platform test
  workflow; Bioconda recipe (`packaging/`); `docs/RELEASING.md`.

## [0.1.0] - 2026-11-30

First release: UCSC-style CpG island detection with contig-level
multithreading.

### Added
- `cpgisle detect ucsc`: running score (+17 CpG / −1 otherwise), Ruzzo–Tompa
  maximal scoring segments (linear time, bounded memory), filters length > 200,
  GC > 0.5, obs/exp > 0.6; all parameters overridable; `--segment-mode reset`.
  Reproduces the UCSC hg38 `cpgIslandExt` / `cpgIslandExtUnmasked` island
  coordinates exactly on every contig present in `hg38.fa.gz`, except 3 islands
  with an obs/exp of exactly 0.6 that UCSC keeps only through single-precision
  arithmetic (`docs/validation/ucsc_m1.md`).
- Input: FASTA, gzip/bgzip FASTA, standard input; format sniffed from content;
  `--mask none|soft`; IUPAC codes and other characters treated as N.
- Output: `bed` (BED6, score 0; `--bed-extra`, `--track-line`), `ucsc`
  (`cpgIslandExt` layout with bin), `tsv` (19 columns with a provenance line).
- `--obs-exp-formula ggf|saxonov`.
- Multithreading (`-t/--threads`): reader → rayon workers → ordered collector;
  output byte-identical for any thread count. Whole hg38 in 5.3 s
  (uncompressed, 8 threads), peak memory ≈ 1 GB (`docs/BENCHMARKS.md`).
- Contig selection: `--contigs`, `--contigs-file`, `--exclude-regex`,
  `--min-contig-length`; `--progress`.

[Unreleased]: https://github.com/bx-dojo/cpgisle/compare/v0.5.1...HEAD
[0.5.1]: https://github.com/bx-dojo/cpgisle/releases/tag/v0.5.1
[0.5.0]: https://github.com/bx-dojo/cpgisle/releases/tag/v0.5.0
[0.4.0]: https://github.com/bx-dojo/cpgisle/releases/tag/v0.4.0
[0.3.2]: https://github.com/bx-dojo/cpgisle/releases/tag/v0.3.2
[0.3.1]: https://github.com/bx-dojo/cpgisle/releases/tag/v0.3.1
[0.3.0]: https://github.com/bx-dojo/cpgisle/releases/tag/v0.3.0
[0.2.0]: https://github.com/bx-dojo/cpgisle/releases/tag/v0.2.0
[0.1.0]: https://github.com/bx-dojo/cpgisle/releases/tag/v0.1.0
