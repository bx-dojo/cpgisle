# cpgisle — Milestones

Each milestone ends with: all tests green (`cargo test --workspace`),
`cargo clippy --workspace --all-targets -- -D warnings` clean, `cargo fmt --check`
clean, docs updated (this file's checkboxes, ALGORITHMS VERIFY log), and a short
report to the user. **Stop for user review at the end of each milestone.**

Legend: `[ ]` todo · `[x]` done · `(opt)` optional within milestone.

---

## M0 — Scaffold
Goal: an empty but fully wired workspace.

- [ ] Cargo workspace with `cpgisle-core`, `cpgisle-io`, `cpgisle` (bin); edition 2024; MSRV pinned in `Cargo.toml` (`rust-version`)
- [ ] Shared lints (`[workspace.lints]`: `unsafe_code = "forbid"`, clippy pedantic as warn where reasonable)
- [ ] License files (proposed: MIT OR Apache-2.0 — **confirm with user**)
- [ ] `cpgisle --version`, `cpgisle detect --help` skeleton via clap derive
- [ ] CI workflow (GitHub Actions): fmt, clippy, test on Linux + macOS
- [ ] `tests/data/`: tiny synthetic FASTA fixtures (one with a planted island, one all-N, one lowercase, one CRLF, one multi-record)
- [ ] `release` profile: `lto = "thin"`, `codegen-units = 1`

**Acceptance:** CI green; `cargo run -- detect --help` prints grouped options.

---

## M1 — First full path (UCSC mode, FASTA, BED/UCSC output)
Goal: a usable, single-threaded tool with one validated algorithm.

- [ ] `core::seq`: normalization + `MaskPolicy` (`none`, `soft`)
- [ ] `core::stats`: `IslandStats::compute`, both obs/exp formulas
- [ ] `core::region`: `Feature`, `FeatureKind`, sorting
- [ ] `Detector` trait + `DetectOutput` exactly as in DESIGN §6 (including `track`, `needs_genome_stats`, `chunk_overlap` — future-proofing for HMM/M6)
- [ ] `ucsc` detector: scoring, Ruzzo–Tompa maximal segments, filters
- [ ] (opt) `reset` segment variant for comparison
- [ ] `io::input`: FASTA plain + gzip + stdin via sniffing
- [ ] `io::output`: `bed` (+ `--bed-extra`), `ucsc` (with bin), `tsv`
- [ ] CLI `detect` with algorithm/sequence/output options relevant to M1
- [ ] Unit tests: scoring, RT segments vs brute-force O(n²) on random short sequences (proptest), stats vs brute force, bin function
- [ ] Snapshot tests for each writer
- [ ] `scripts/fetch_validation_data.sh` (hg38 chr21/chr22 FASTA + `cpgIslandExt` + `cpgIslandExtUnmasked`), `scripts/validate_ucsc.sh` (reciprocal-overlap report)
- [ ] Resolve UCSC [VERIFY] items, record in ALGORITHMS §7

**Acceptance:** ≥ 95% reciprocal-overlap (≥ 0.9) agreement with UCSC on chr21+chr22
both directions (target: exact); differences documented.

---

## M2 — Contig-level parallelism
- [ ] Runner: reader → bounded channel → rayon workers → ordered collector (DESIGN §8.1)
- [ ] `--threads`, `--progress`, `--contigs`, `--exclude-regex`, `--min-contig-length`
- [ ] ID assignment in collector
- [ ] Determinism test: every e2e fixture with `--threads 1` vs `--threads 8` → identical bytes
- [ ] Memory: verify resident sequences bounded (log peak RSS in benchmark)
- [ ] Benchmarks: `criterion` for detector inner loop; `hyperfine` whole-genome (hg38) at 1/2/4/8 threads; record results in `docs/BENCHMARKS.md`

**Acceptance:** identical output across thread counts; whole-hg38 run completes;
benchmark table committed; performance targets (DESIGN §14) checked and revised.

---

## M3 — More detectors
- [ ] Incremental window engine + brute-force cross-check
- [ ] `window` detector: `union` and `takai-jones` modes, presets `ggf`, `takai-jones`
- [ ] Genome-stats pre-pass (DESIGN §8.3) with mergeable `GenomeStats` / `DistanceHistogram`
- [ ] `cpgcluster` detector with p-values (`statrs`), `--stats-scope`
- [ ] `stats` subcommand (per-contig composition)
- [ ] Validation: window vs EMBOSS `newcpgreport` / `marceelrf/cpg`; cpgcluster vs CpGislandDB hg38
- [ ] Resolve Takai–Jones and CpGcluster [VERIFY] items

**Acceptance:** each detector has unit + property tests; validation reports
committed under `docs/validation/`.

---

## M4 — Annotation: shores, shelves, merge, cluster
- [ ] Interval utilities (subtract, merge, clip) with property tests
- [ ] Flanks: shores, shelves, open sea, precedence, north/south, parents (DESIGN §7.1)
- [ ] Merge with optional refilter (DESIGN §7.2, ALGORITHMS §5)
- [ ] Cluster (single linkage, min members) (DESIGN §7.3)
- [ ] `annotate` subcommand for external island BEDs (`--genome` or `--chrom-sizes`)
- [ ] `--prefix` split outputs
- [ ] Property tests: flanks ∩ islands = ∅; shores ∩ shelves = ∅; all within contig; merge idempotent; cluster spans cover members
- [ ] Cross-check flanks against the bedtools recipe (`slop` → `merge` → `subtract`) on UCSC islands

**Acceptance:** cpgisle flanks for UCSC hg38 islands equal the bedtools recipe
(as merged intervals).

---

## M5 — Format breadth
- [ ] Inputs: FASTA + `.fai` random access, bgzip + `.fai/.gzi`, 2bit; bz2/xz/zstd compression; multiple input files; duplicate-name detection
- [ ] LPT scheduling for random-access inputs (DESIGN §8.2)
- [ ] Outputs: `gff3`, `json`, `ndjson`, `bedgraph`; bgzip output by extension; provenance header; `--track-line`
- [ ] `profile` subcommand (bedGraph/TSV)
- [ ] (opt) bigBed/bigWig via `bigtools`
- [ ] (opt) GenBank/EMBL input via `gb-io`

**Acceptance:** round-trip tests (e.g. bgzipped BED readable by tabix-compatible
reader); same islands from FASTA, bgzip FASTA and 2bit of the same genome.

---

## M6 — Intra-contig chunking
- [ ] Design note for chunk ownership and edge reconciliation (append to DESIGN §8.4)
- [ ] `chunk_overlap()` implementations for `ucsc`, `window`, `cpgcluster` (genome scope)
- [ ] `--chunk-size`
- [ ] Equality tests: chunked vs unchunked, byte-identical, on hg38 and adversarial synthetic sequences (islands straddling every chunk boundary, very long islands > chunk size)
- [ ] Benchmark update

**Acceptance:** byte-identical output for all chunk sizes tested; measurable
wall-time improvement on hg38 at ≥ 8 threads.

---

## M7 — HMM
- [ ] Two-state Durbin-style model, embedded default parameters (verified)
- [ ] Viterbi with compact backpointers
- [ ] Posterior decoding (checkpointed or chunked), `ScoreTrack` → `--track` bedGraph
- [ ] TOML parameter files; (opt) `hmm-fit` supervised fitting from an island BED
- [ ] Simulation harness (planted islands) + sensitivity/specificity report
- [ ] (stretch) Baum–Welch; Wu & Irizarry model scoping document

**Acceptance:** simulation report committed; HMM runs on whole hg38 within memory
bounds; tracks load in IGV/UCSC.

---

## M8 — Release
- [ ] User documentation (README with examples per algorithm/format; `docs/USAGE.md`)
- [ ] Benchmarks vs `cpg_lh`, CpGIScan, `marceelrf/cpg` where runnable
- [ ] `cargo publish` readiness, binary releases (Linux x86_64/aarch64, macOS), Bioconda recipe
- [ ] Citation file (`CITATION.cff`) and algorithm citations in `--help`/docs
