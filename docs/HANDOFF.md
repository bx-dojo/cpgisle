# Handoff — planning session → implementation session

Date: 2026-11-23 · Planning done in a separate Claude session (no code written).

## 1. What the user wants
A Rust program for **CpG island detection** with:
- **Flexible input formats** (FASTA in various compressions, indexed FASTA, 2bit, …).
- **Flexible algorithms** (several detection methods selectable at runtime).
- **Flexible output formats** (BED, UCSC table, TSV, GFF3, JSON, bedGraph, …).
- **CpG shores and shelves** identification.
- **Merging and clustering** of neighbouring islands (nice to have, planned in M4).
- **Multithreading** — contig/chromosome-level parallelism, more granular later.
- **HMM** methods: wanted eventually, explicitly *not* required at the start (M7).

## 2. Key decisions (agreed)
| Topic | Decision |
|---|---|
| Language / layout | Rust, Cargo workspace: `cpgisle-core` (pure logic), `cpgisle-io`, `cpgisle` (bin) |
| v1 algorithms | `ucsc` (running score, UCSC-compatible), `ggf` and `takai-jones` (window; all thresholds overridable), `cpgcluster` (distance-based) |
| HMM | Deferred to M7, but the `Detector` trait already supports per-base score tracks and genome-stat pre-passes so it slots in without refactoring |
| Validation oracle | UCSC hg38 `cpgIslandExt` for `ucsc` mode; CpGislandDB for `cpgcluster`; EMBOSS / `marceelrf/cpg` for `ggf`/`takai-jones` |
| Clean room | Implement from papers; never copy other tools' code (UCSC/EMBOSS licensing) |
| Coordinates | 0-based half-open internally |
| Merging | Off by default (window methods can wrongly merge distinct islands — Hackenberg 2010) |
| Clustering vs merging | Separate features: CpG→island clustering is a *detector* (`cpgcluster`); island→cluster grouping is *post-processing* that does not alter islands |
| Shores/shelves | Defaults 2 kb / 2 kb; precedence island > shore > shelf > open sea; overlapping flanks merged with parent attribution |
| Parallelism | M2: one contig per task, bounded memory, ordered collector, deterministic output. M6: intra-contig chunking with byte-identical results |
| Formats | Sniff by content; plug-in readers/writers; bgzip output by `.gz` extension |
| Accuracy over compatibility (M1 review, 2026-11-30) | Implement the published method with the most accurate arithmetic; never emulate other tools' artefacts or bugs (e.g. UCSC single-precision obs/exp, derived `gcNum`); document differences in validation reports |
| CLI (M1 review) | `cpgisle detect <ALGORITHM> [OPTIONS] <INPUT>...`; defaults from each algorithm's original publication, all thresholds overridable, comparisons fixed per algorithm (DESIGN §11) |
| Outputs (M1 review) | BED score always 0; TSV keeps the fixed 19-column layout (0-based); whole-number scores printed without decimals; IDs `cgi_000001` numbered globally in output order; default `--mask none`; duplicate contig names are an error |

Full details: `docs/DESIGN.md`, `docs/ALGORITHMS.md`.

## 3. Prior-art findings that shaped the plan
- Four algorithm families exist: threshold/window, UCSC running score,
  distance clustering (CpGcluster), HMM (Durbin; Wu & Irizarry).
- One Rust tool exists (`marceelrf/cpg`): early-stage, FASTA-only, GGF/Takai
  presets, no license file seen, no parallelism/shores/merging mentioned. The gap is real.
- Shores/shelves are usually made by hand with bedtools — native support is a
  genuine convenience.
- See `docs/PRIOR_ART.md`.

## 4. Open questions (ask the user when relevant; defaults in parentheses)
1. ~~**Project name**~~ — **resolved 2026-11-29: `cpgisle`.** `cpgisle`, `cpgisle-core`, `cpgisle-io` were all unregistered on crates.io at that date (Bioconda still to check before M8). Re-checked 2026-12-09: still free on crates.io and Bioconda.
2. ~~**License**~~ — **resolved 2026-11-29: MIT.**
3. ~~**UCSC masking convention**~~ — **resolved 2026-11-30 (M1):** `cpgIslandExt` is computed on hard-masked sequence (reproduced by `--mask soft` on UCSC's soft-masked FASTA), `cpgIslandExtUnmasked` on unmasked sequence (`--mask none`). Both reproduced exactly; see `docs/validation/ucsc_m1.md`.
4. ~~**BED score column**~~ — **resolved 2026-11-30: always 0** (no arbitrary scaling; statistics are in `--bed-extra` and the other formats).
5. ~~**GFF3 types**~~ — **resolved 2026-12-08:** custom types with a `Note` (DESIGN §10.4).
6. **Overlapping flank attribution** (default: merge + list parents; optional midpoint split).
7. **N bases and length** — count N in length (default, UCSC-like) or offer exclusion.
8. ~~**HMM default transition lengths**~~ — **resolved 2026-12-09 (M7):** mean island 300 bp, background 30 000 bp, chosen on planted-island simulations (ALGORITHMS §4.1).
9. ~~**Environment**~~ — **resolved 2026-11-29:** the implementation environment has network access; crates.io fetches and validation downloads run there.

## 5. Where to start
1. Read `CLAUDE.md`, then `docs/DESIGN.md` and `docs/MILESTONES.md` (M0, M1).
2. Confirm open questions 1, 2 and 9 with the user.
3. Implement **M0**, report, wait for review.
4. Implement **M1**, including the UCSC validation report; resolve the UCSC
   [VERIFY] items and record outcomes in `docs/ALGORITHMS.md` §7.

## 6. Suggested first prompt for the implementation session
> Read CLAUDE.md and docs/HANDOFF.md, then docs/DESIGN.md and docs/MILESTONES.md.
> Summarize the plan back to me in a few bullets, ask me the open questions
> marked for M0 (name, license, network), then implement milestone M0. Stop
> after M0 for my review.
