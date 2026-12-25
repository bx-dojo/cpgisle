# CLAUDE.md: cpgisle

Rust CLI + library for **CpG island detection** with pluggable algorithms,
flexible input/output formats, CpG shore/shelf annotation, island merging and
clustering, and multithreaded (contig-level, later intra-contig) processing.
`cpgisle` is a working name.

## Read first
| File | What it holds |
|---|---|
| `docs/HANDOFF.md` | Context from the planning session, decisions, open questions, where to start |
| `docs/DESIGN.md` | Architecture, data model, traits, pipeline, parallelism, formats, CLI; **the contract** |
| `docs/ALGORITHMS.md` | Clean-room algorithm specs + `[VERIFY]` log |
| `docs/MILESTONES.md` | Ordered milestones with checklists and acceptance criteria |
| `docs/PRIOR_ART.md` | Existing tools, papers, validation oracles |

If code and DESIGN.md disagree, stop and ask, then update whichever is wrong.

## Workflow rules
- Work **one milestone at a time** (MILESTONES.md order). Tick checkboxes as you go.
  At the end of each milestone: run the full check suite, update docs, summarize
  for the user, and **wait for review** before starting the next milestone.
- Before starting a task, re-read the relevant DESIGN/ALGORITHMS section.
- Resolve `[VERIFY]` items against primary sources (papers, published track
  files) and record the outcome in `docs/ALGORITHMS.md` §7. Never guess silently.
- Small, focused commits (`feat(core): …`, `fix(io): …`, `test: …`, `docs: …`).
- **Gitflow** branching (prefixes configured in `.git/config`):
  - `main` = released versions only (tagged); `develop` = integration branch.
  - Work happens on `feature/<topic>` branched from `develop` (one per
    milestone, e.g. `feature/m2-parallelism`, or per smaller change) and is
    merged back into `develop` with `git merge --no-ff` after the user's review.
  - Releases: `release/<x.y.z>` from `develop` → merged into `main`, tagged
    `v<x.y.z>` (e.g. `v0.1.0`), and merged back into `develop`. Urgent fixes: `hotfix/<x.y.z>` from `main`, merged
    into both.
  - Never commit directly to `main`; push only when the user asks.
- CI runs on Linux only (fmt, clippy, tests, MSRV). macOS/Windows/aarch64 are
  tested when cutting a major release (M8).
- Ask before: adding a dependency not in DESIGN §15, changing a public type or
  CLI flag defined in DESIGN, changing output column order, or changing the
  license.

## Commands
```bash
cargo build --workspace
cargo test --workspace                       # all tests
cargo test -p cpgisle-core detect::ucsc      # one module
cargo clippy --workspace --all-targets -- -D warnings
cargo fmt --all -- --check
cargo bench -p cpgisle-core                  # criterion: normalize + ucsc detector, 10 Mb
cargo run --release -- detect ucsc tests/data/planted.fa -f tsv
scripts/make_fixtures.py                     # regenerate tests/data fixtures (deterministic)
scripts/fetch_validation_data.sh [genome]    # needs network; data → validation/ (gitignored)
scripts/validate_ucsc.sh [genome]            # M1 acceptance report (chr21+22, or whole hg38)
scripts/validate_cpgcluster.sh [CHROM...]    # M3: cpgcluster vs CpGcluster.pl (perl, git)
EMBOSS_BIN=… scripts/validate_window.sh [CHROM]  # M3: ggf/takai-jones vs EMBOSS, marceelrf/cpg
scripts/validate_flanks.sh                   # M4: annotate flanks vs the bedtools recipe (hg38)
scripts/validate_formats.sh                  # M5: FASTA/bgzip/2bit identical, tabix, profile vs Python (hg38)
scripts/validate_chunking.sh                 # M6: identical output for every --chunk-size, scaling (hg38)
scripts/validate_hmm.sh                      # M7: planted-island simulations, HMM on hg38, track → bigWig
scripts/validate_measures.sh [ALGORITHM...]   # M10: --measures vs our Python prototype (cpgisle-analyses), hg38
scripts/validate_kmer_filter.sh [ALGORITHM...] # M11: --max-kmer-copies vs reference counts and the annotate recipe, hg38
scripts/simulate_islands.py markov|genome …  # M7: synthetic genome + truth BED; score_islands.py scores calls
scripts/bench_genome.sh [THREADS...]         # hg38 wall time (hyperfine) + peak RSS + determinism
scripts/build_web.sh                         # M9: web app (wasm32 + wasm-bindgen CLI, pinned version) → target/web
node crates/cpgisle-web/tests/smoke.mjs target/web target/release/cpgisle  # wasm output == CLI output
node crates/cpgisle-web/tests/worker_crash.mjs target/web  # the page's worker reports a crash of the module
scripts/build_site.sh                        # website (mdBook) → target/book (+ app/ from target/web) + link check
EMBOSS_BIN=… scripts/bench_tools.sh          # M8: speed/agreement vs cpg_lh, CpGIScan, marceelrf/cpg, EMBOSS, CpGcluster.pl
```

## Architecture (short)
- `crates/cpgisle-core`: pure logic on `&[u8]`: sequence normalization, stats,
  `Detector` trait + algorithms (`ucsc`, `ggf`/`takai-jones` window, `cpgcluster`, `hmm`),
  annotation (flanks, merge, cluster), island measures (`measures`: k-mer
  copy number, flank contrast), per-contig pipeline, chunking
  (exact per-detector reconciliation, `rayon` on the caller's pool).
  **No file I/O, no clap.**
- `crates/cpgisle-io`: format sniffing, readers (FASTA/gz/…, indexed FASTA,
  2bit), writers (bed, ucsc, tsv, gff3, json/ndjson, bedgraph), HMM
  parameter files (TOML).
- `crates/cpgisle`: binary: CLI, config validation, threaded runner
  (reader → bounded channel → rayon workers → ordered collector). Its
  library target (`cli`, `config`, `select`, `held`, `report`) is shared with the web
  version.
- `crates/cpgisle-web`: the browser version (DESIGN §16): same command line,
  sequential runner, wasm bindings, page in `www/`. Its output must stay
  byte-identical to the CLI's (`crates/cpgisle/tests/web.rs`).
- Dependency direction: `cpgisle-web` → `cpgisle` → `cpgisle-io` → `cpgisle-core`. Never reverse.

## Invariants (do not break)
1. Coordinates are **0-based half-open `[start, end)`, `u64`** everywhere
   internally; convert only in writers (GFF3 = 1-based closed).
2. CpG at `i` ⇔ `seq[i]=='C' && seq[i+1]=='G'`; inside `[s,e)` iff both bases inside.
3. Sequences are normalized to `A C G T N` before any detector sees them
   (IUPAC → N; lowercase → uppercase, or → N with `--mask soft`).
4. All island statistics come from **one function**: `IslandStats::compute`.
5. Detector output is sorted, non-overlapping, within bounds (debug-asserted,
   property-tested).
6. **Output is byte-identical for any `--threads` and `--chunk-size`.** Feature IDs
   are assigned only in the collector after ordering.
7. Output order: input contig order → start → end → kind.
8. `core` has no I/O; algorithms are testable on byte slices.

## Code conventions
- Edition 2024, `unsafe_code = "forbid"`, clippy clean with `-D warnings`.
- Errors: `thiserror` in libraries, `anyhow` (with context) in the binary. No
  `unwrap()`/`expect()` on user data paths; fine in tests.
- Hot loops: operate on `&[u8]`, avoid per-base allocation and `dyn` calls inside
  loops; benchmark before micro-optimizing.
- Public items get doc comments; algorithm modules start with a doc comment
  citing the paper and linking the ALGORITHMS.md section.
- Logging via `tracing` to stderr; stdout is reserved for data output.
- Writing (docs, comments, help texts, the web page, commit messages): **never
  use em dashes (U+2014)**. Do not join clauses or sentences with a dash of any kind;
  use a colon, a comma, parentheses, a semicolon or two sentences. En dashes
  (–) only for ranges (`60–125×`, `chr7:27,090,001–27,260,000`) and joint
  names (Takai–Jones, Baum–Welch).

## Testing expectations
- Every algorithm: hand-computed unit tests + property test vs a brute-force
  reference implementation (in `#[cfg(test)]`).
- Every writer: `insta` snapshot tests.
- End-to-end: `assert_cmd` tests, each run with `--threads 1` and `--threads 8`
  and compared byte-for-byte.
- Large external data never goes in git; validation scripts download it.

## Licensing / clean-room rule
Implement algorithms from the published descriptions in `docs/ALGORITHMS.md`.
**Do not read, copy, or port source code** from UCSC kent (`cpg_lh.c`), EMBOSS
(GPL), CpGcluster, CpGIScan, `marceelrf/cpg`, or makeCGI. Running those tools as
black-box oracles for validation is fine. Only permissively licensed
dependencies (MIT/Apache-2.0/BSD/Zlib).

## Environment notes
- Network may be unavailable in the implementation environment. If `cargo` cannot
  fetch crates or scripts cannot download validation data, say so and continue
  with what works offline (fixtures, unit tests); don't work around the sandbox.
