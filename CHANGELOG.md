# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] — 2026-11-30

First release: UCSC-style CpG island detection with contig-level
multithreading.

### Added
- `cpgisle detect ucsc`: running score (+17 CpG / −1 otherwise), Ruzzo–Tompa
  maximal scoring segments (linear time, bounded memory), filters length > 200,
  GC > 0.5, obs/exp > 0.6 — all parameters overridable; `--segment-mode reset`.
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

[0.1.0]: https://github.com/bx-dojo/cpgisle/releases/tag/v0.1.0
