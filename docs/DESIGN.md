# cpgisle: design

Status: **agreed in planning session (2026-11-23)**. Items marked **[OPEN]** are
listed in `docs/HANDOFF.md` → *Open questions*. Items marked **[VERIFY]** must be
checked against the cited primary source before implementation.

`cpgisle` is the project name (decided 2026-11-29, HANDOFF; free on crates.io
and Bioconda when checked on 2026-12-09).

---

## 1. Goals and non-goals

### Goals
1. Detect CpG islands (CGIs) in DNA sequences with **pluggable algorithms**:
   UCSC-style running score, threshold/sliding-window (Gardiner-Garden & Frommer,
   Takai & Jones, custom), CpGcluster-style distance clustering, and later HMM.
2. **Flexible input** (FASTA in many compressions, indexed FASTA, 2bit, stdin) and
   **flexible output** (BED, UCSC `cpgIslandExt` table, TSV, GFF3, JSON/NDJSON,
   bedGraph; bigBed/bigWig later).
3. **Annotation**: CpG shores, shelves, optional open sea; **merging** of nearby
   islands; **clustering** (grouping) of nearby islands.
4. **Multithreaded**: contig-level parallelism first, intra-contig chunking later.
5. **Deterministic**: identical output regardless of thread count or chunk size.
6. A UCSC-compatible mode that can be validated against the UCSC hg38
   `cpgIslandExt` track.

### Non-goals (for now)
- Methylation data analysis (bisulfite reads, DMRs). We work on sequence only.
- GUI / web server.
- Gene/TSS annotation of islands (users can use bedtools/annotatr downstream).

---

## 2. Repository layout (Cargo workspace)

```
cpgisle/
├── Cargo.toml                 # [workspace], shared lints/profile
├── README.md, CHANGELOG.md, CITATION.cff, LICENSE, CLAUDE.md
├── docs/                      # DESIGN, ALGORITHMS, MILESTONES, PRIOR_ART, HANDOFF;
│                              # user guide USAGE.md, BENCHMARKS.md, RELEASING.md, validation/
├── .github/workflows/         # ci.yml (Linux), platforms.yml (release branches), release.yml (tags),
│                              # pages.yml (website from main)
├── book/                      # website (mdBook): pages include README, CHANGELOG, docs/; app/ = web version (§16)
├── packaging/bioconda/        # Bioconda recipe (M8)
├── crates/
│   ├── cpgisle-core/          # pure logic, NO file I/O, no clap
│   │   └── src/
│   │       ├── seq.rs         # ContigView, normalization, mask policy
│   │       ├── region.rs      # Interval, Feature, FeatureKind, IslandStats
│   │       ├── stats.rs       # composition counting, obs/exp formulas, GenomeStats
│   │       ├── detect/        # Detector trait + one module per algorithm
│   │       │   ├── mod.rs
│   │       │   ├── ucsc.rs
│   │       │   ├── window.rs
│   │       │   ├── cpgcluster.rs
│   │       │   └── hmm.rs     # two-state HMM, Viterbi/posterior, fitting statistics (M7)
│   │       ├── annotate/      # flanks (shores/shelves/open sea), merge, cluster
│   │       ├── pipeline.rs    # per-contig processing: detect → postprocess → features
│   │       └── chunk.rs       # M6 piece splitting (exact reconciliation in each detector, §8.4)
│   ├── cpgisle-io/            # readers & writers, format sniffing, compression
│   │   └── src/
│   │       ├── input/         # fasta.rs, fai.rs, twobit.rs, bed.rs, sniff.rs
│   │       ├── output/        # bed.rs, ucsc.rs, tsv.rs, gff3.rs, json.rs, profile.rs, track.rs, stats.rs
│   │       └── hmm_params.rs  # HMM parameter files (TOML, §9.1)
│   ├── cpgisle/               # the binary: CLI (clap), scheduling, logging
│   │   └── src/
│   │       ├── lib.rs         # library target (M9, shared with cpgisle-web): cli, config, select, report
│   │       ├── cli.rs, config.rs, select.rs, report.rs
│   │       ├── main.rs
│   │       └── run.rs, feed.rs # producer → workers → ordered collector
│   └── cpgisle-web/           # WebAssembly build for the browser (M9, §16; not published)
│       ├── src/               # run.rs (sequential runner), files.rs, schema.rs, wasm.rs (bindings)
│       └── www/               # the page: index.html, app.js, worker.js, style.css, examples/
├── tests/data/                # small synthetic fixtures (committed)
└── scripts/                   # fetch_validation_data.sh, validate_*.sh, bench_*.sh, simulate_islands.py …
```

Dependency direction: `cpgisle-web` → `cpgisle` (library target) → `cpgisle-io` →
`cpgisle-core`. `core` must never depend on `io`. This keeps algorithms unit-testable on `&[u8]` slices.

---

## 3. Coordinates and conventions (invariants)

- **Internal coordinates are 0-based, half-open `[start, end)`**, `u64`.
- Converted only at the edge: GFF3 writes `start+1 .. end` (1-based closed).
- **A CpG at position `i`** means `seq[i] == b'C' && seq[i+1] == b'G'`. A CpG is
  *inside* `[s, e)` iff `s <= i && i + 1 < e` (both bases inside).
- **North / south**: north = lower coordinate side (upstream on the reference `+`
  strand), south = higher coordinate side. Islands are unstranded (`.`).
- Output is sorted by **input contig order**, then `start`, then `end`, then kind.
- Feature IDs are assigned **after** sorting, in the collector, so they are
  deterministic: `cgi_000001`, `shore_000001`, `cluster_000001`, … (global counter
  per kind across the whole run).

---

## 4. Sequence model

```rust
/// Normalized, read-only view of one contig.
pub struct ContigView<'a> {
    pub name: &'a str,
    pub seq: &'a [u8],     // normalized bytes: A C G T N only (uppercase)
    pub offset: u64,       // position of seq[0] in the contig (0: chunks are not views, §8.4)
    pub contig_len: u64,   // full contig length (for clipping flanks)
}
```

Normalization at load time (in `core::seq::normalize`, applied by readers):
- `a c g t` → uppercase unless `MaskPolicy::SoftToN`.
- `MaskPolicy::Ignore` (default): lowercase is treated as normal sequence.
- `MaskPolicy::SoftToN`: lowercase bases become `N` (simulates hard-masking).
- Any non-ACGT byte (IUPAC codes, `N`, `n`, `-`) → `N`.
- `N` never forms a CpG, counts towards length, counts as neither C nor G.
  (Matches the "length = end - start" convention used by UCSC.) **[OPEN]** whether
  to offer `--exclude-n-from-length`.

Memory: 1 byte/base. hg38 chr1 ≈ 248 MB. Only contigs in flight are resident
(see §8).

---

## 5. Core data model

```rust
pub enum FeatureKind { Island, Shore, Shelf, OpenSea, Cluster }
pub enum Side { North, South }

pub struct IslandStats {
    pub length: u64,
    pub cpg: u64,          // number of CpG dinucleotides inside
    pub c: u64, pub g: u64, pub n: u64,
    pub gc_fraction: f64,  // (c+g)/length
    pub cpg_fraction: f64, // 2*cpg/length   (UCSC "perCpg"/100)
    pub obs_exp: f64,      // per ObsExpFormula; 0.0 if c==0 || g==0
}

pub struct Feature {
    pub contig_idx: u32,        // index into run's contig table (keeps sort cheap)
    pub start: u64, pub end: u64,
    pub kind: FeatureKind,
    pub side: Option<Side>,                 // shores/shelves
    pub parents: SmallVec<[u32; 2]>,        // island indices (within contig) for flanks/clusters
    pub members: u32,                       // clusters: number of islands
    pub stats: Option<IslandStats>,         // every feature when the sequence is known (not with --chrom-sizes)
    pub score: Option<f64>,                 // algorithm score (UCSC segment score, -log10 p, mean posterior)
    pub p_value: Option<f64>,               // CpGcluster
    pub measures: IslandMeasures,           // islands, with --measures (M10)
    pub algorithm: &'static str,
}

pub struct IslandMeasures {                 // ALGORITHMS §8; default: no values
    pub kmer_copies: Option<f64>,           // median genome-wide k-mer copy number
    pub flank_contrast: Option<f64>,        // log2 CpG density, island / 2 kb flanks
}
```

IDs: `FeatureId { kind, ordinal }` displays as `cgi_000001` etc.; the collector's
`IdAssigner` turns each contig's sorted features into `FeatureLabels { id,
parents }` (parent island indices → run-wide island IDs). Writers receive
`(&[Feature], &[FeatureLabels])` per contig.

**Single source of truth for statistics:** `IslandStats::compute(seq, start, end,
formula)` recounts directly from the sequence. Every detector, merge step and the
`annotate` subcommand uses it, so reported statistics are always consistent with
the reported coordinates. (Island total length is small relative to the genome, so
recounting is cheap; no genome-wide prefix-sum arrays.)

Obs/exp formulas (`ObsExpFormula`):
- `Ggf` (default; Gardiner-Garden & Frommer 1987, used by UCSC):
  `cpg * length / (c * g)`
- `Saxonov` (Saxonov et al. 2006): `cpg / (((c + g) / 2)^2 / length)`

---

## 6. Detector abstraction

```rust
pub trait Detector: Send + Sync {
    fn name(&self) -> &'static str;

    /// Detectors needing genome-wide statistics (e.g. CpGcluster distance
    /// percentile, CpG frequency) return true; the runner then performs a
    /// stats pre-pass and calls `prepare` once before any `detect`.
    fn needs_genome_stats(&self) -> bool { false }
    fn prepare(&mut self, _stats: &GenomeStats) -> Result<(), CoreError> { Ok(()) }

    /// Detect islands in one contig. Coordinates in the output are
    /// relative to `view.seq` (the pipeline adds `view.offset`).
    fn detect(&self, view: &ContigView) -> Result<DetectOutput, CoreError>;

    /// Exactly what `detect` returns, with the work split into pieces of
    /// `chunk_size` positions run in parallel on the current rayon pool and
    /// reconciled exactly (§8.4; decision 2026-12-08, replacing
    /// `chunk_overlap()`). Default: no split.
    fn detect_chunked(&self, view: &ContigView, chunk_size: u64)
        -> Result<DetectOutput, CoreError> { self.detect(view) }

    /// Judge arbitrary regions (merge rescoring, `--merge-refilter`, §7.2).
    fn evaluator<'a>(&'a self, seq: &'a [u8]) -> Evaluator<'a>;
}

pub struct DetectOutput {
    pub islands: Vec<RawIsland>,         // sorted, non-overlapping
    pub track: Option<ScoreTrack>,       // optional per-base / per-window scores (HMM posterior etc.)
}
pub struct RawIsland { pub start: u64, pub end: u64, pub score: Option<f64>, pub p_value: Option<f64> }

pub enum ScoreTrack {
    Dense { start: u64, step: u32, values: Vec<f32> },  // written as bedGraph (run-length merged)
    Runs(Vec<TrackRun>),  // piecewise constant (HMM posterior, rounded; M7, decision 2026-12-09)
}
pub struct TrackRun { pub start: u64, pub end: u64, pub value: f32 }
```

`GenomeStats` is produced by a parallel pre-pass and is **mergeable** (associative
`merge(&mut self, other)`), so per-contig stats are computed in parallel and folded:

```rust
pub struct GenomeStats {
    pub total_len: u64, pub n: u64, pub c: u64, pub g: u64, pub cpg: u64,
    pub cpg_distance_hist: DistanceHistogram, // exact counts for d < 65_536, overflow bucket beyond
    pub per_contig: Vec<ContigStats>,
}
```

Dispatch via `Box<dyn Detector>` (once per contig, negligible); inner loops are
monomorphic.

Detectors shipped: `ucsc`, `ggf`, `takai-jones`, `cpgcluster` (v1); `hmm` (M7:
Durbin et al. two-state model; Viterbi or posterior decoding; the posterior
track as `ScoreTrack::Runs`).
`ggf` and `takai-jones` share one window engine (two procedures). Specs in
`docs/ALGORITHMS.md`.

Every detector's output must satisfy (enforced by `debug_assert!` and proptests):
sorted, non-overlapping, `0 <= start < end <= len`.

---

## 7. Per-contig pipeline

All post-processing is **per contig** and happens in the worker while the sequence
is resident. There is no cross-contig state except `GenomeStats` and the final ID counter.

```
ContigView
  → detector.detect()                     (RawIsland list)
  → [merge]   if --merge-gap G            (union islands with gap <= G; recompute stats;
                                           optionally re-filter, see ALGORITHMS §5)
  → compute IslandStats for each island
  → [flanks]  if --shores/--shelves/--open-sea
  → [cluster] if --cluster-gap D
  → Vec<Feature> (sorted)                 → collector
```

### 7.1 Flanks (shores, shelves, open sea)
Defaults: shore width 2000 bp, shelf width 2000 bp (i.e. shelves 2–4 kb from the
island). Both configurable.

Algorithm (per contig, islands sorted):
1. For each island `[s,e)`: north shore `[s-W1, s)`, south shore `[e, e+W1)`;
   north shelf `[s-W1-W2, s-W1)`, south shelf `[e+W1, e+W1+W2)`. Clip to `[0, contig_len)`.
2. Precedence **island > shore > shelf > open sea**: subtract all islands from
   shores; subtract islands ∪ shores from shelves.
3. Overlapping same-kind flanks from different islands are **merged** into one
   feature whose `parents` lists all source islands (default; this equals the
   common bedtools `slop | merge | subtract` recipe while keeping attribution).
   `side` is set when all contributing pieces share a side, otherwise `None`.
   **[OPEN]** offer `--flank-overlap midpoint` (split at midpoint between islands);
   deferred past M4 (decision 2026-12-02).
4. Open sea (optional) = contig minus islands ∪ shores ∪ shelves.

### 7.2 Merge
`--merge-gap G`: islands whose gap `next.start - prev.end <= G` are replaced by
their union, left to right (each island joins the group before it). Stats are
recomputed, and the detector rescores the merged region (`Detector::evaluator`:
the `ucsc` segment score, the `cpgcluster` p-value; window detectors have no
score). `--merge-refilter` re-applies the detector's acceptance filters to each
merge; a merge that fails is not made and the island starts a new group
(ALGORITHMS §5). Off by default; `annotate` has no detector, so it rejects
`--merge-refilter` and merged islands there have no score. Overlapping islands
(only possible in `annotate` input) always merge, even with `G = 0`. Merging
changes the island set, so it runs **before** flanks and clustering.

### 7.3 Cluster
`--cluster-gap D` (single linkage): consecutive islands with gap `<= D` form a
cluster. Islands are **not** modified; a `Cluster` feature spanning first-start to
last-end is emitted with `members` and `parents`. `--cluster-min-members K`
(default 2, at least 1) suppresses smaller groups.

### 7.4 Feature statistics (decision 2026-12-02)
Every feature (islands, shores, shelves, open sea, clusters) gets
`IslandStats` over its own span whenever the sequence is known (`detect`,
`annotate --genome`). With `annotate --chrom-sizes` there is no sequence and the
statistics columns are `.`.

### 7.5 Island measures (M10; decisions 2026-12-22)
`--measures kmer,flank` adds up to two columns to the reported islands; the
definitions are in ALGORITHMS §8. Off by default, and output without the option
is unchanged. `--measures` never changes which islands are reported; only the
filter below does.

- `flank` (`flank_contrast`) is computed with the island statistics, from the
  resident contig.
- `kmer` (`kmer_copies`) needs the whole input: §8.6.

**Filter (M11; decisions 2026-12-23, replacing "no filter option" of
2026-12-22).** `--max-kmer-copies N` keeps the islands with `kmer_copies <= N`,
for `detect` and `annotate --genome`. `N` is a decimal number, at least 0.

- Off by default, with no default or automatic cut-off: the detectors stay the
  published methods.
- Order: detect, merge (§7.2), copy numbers, filter, then flanks, open sea and
  clusters from the islands that are left, then IDs (so they have no gaps). The
  result equals filtering the TSV column and passing the islands to `annotate`,
  except that scores and p-values are kept.
- Islands without a copy number are dropped.
- It works without `--measures kmer`: the copy numbers are computed, but the
  column is written only if `--measures` asks for it. The filter therefore also
  works with plain `bed` and `ucsc`.
- `--kmer-exclude-regex` applies, and standard input is a usage error, as for
  `--measures kmer`.
- The number of islands dropped, and how many of them had no copy number, is
  logged at the default level.
- The score track of `detect hmm --track` is not filtered.
- There is no filter on `flank_contrast`: its direction differs between
  organisms (ALGORITHMS §8.2).

---

## 8. Parallel execution model

Runner lives in the binary crate (`run.rs`). Thread pool: `rayon` with
`--threads N` (`0` = all logical cores, default).

### 8.1 Sequential input (plain/compressed FASTA, stdin)
```
reader thread ──(bounded channel, cap = 1)──▶ rayon workers (par_bridge) ──▶ collector (main thread)
  reads contig i, selects                      normalize, pipeline(contig)       reorder buffer keyed by i,
  (--contigs/…), duplicate check                                                 assigns IDs, warns, writes
```
- Resident sequences ≤ `threads + 2`: one per worker, one queued, one being read.
  Normalization runs on the workers (it touches every base; the reader is the
  serial bottleneck).
- Every message (contig, "input empty", "reading done", error) carries the
  reader's sequence number; the collector keeps a `BTreeMap<u64, Event>` and
  handles messages strictly in that order → output, IDs, warnings and the
  position of an error are identical for any `--threads`. Output written before
  an error is kept (exit 1).
- With `--contigs`/`--contigs-file`, reading stops once every requested contig
  was seen; names not found are reported as a warning.
- Decompression is single-threaded in the reader (gzip is the likely bottleneck;
  measure in M2; consider `--decompress-threads` with bgzip later).

### 8.2 Random-access input (FASTA + .fai, bgzip + .fai/.gzi, 2bit)
- Used when **every** input supports random access (`feed.rs`); otherwise all
  inputs are read by the sequential reader thread of §8.1, which reads only
  the selected contigs of indexed inputs.
- Contig list known up front → contigs are admitted (names, duplicates,
  selection) exactly as in §8.1, then scheduled **largest first** (LPT): the
  workers take the next contig from an atomic counter (`rayon` `broadcast`)
  and load it themselves (one file handle per read). Resident sequences ≤
  `threads`. The collector still reorders by input order, so output is
  byte-identical to sequential reading.
- If admission fails (duplicate name), nothing is processed: the error is the
  only event.

### 8.3 Genome-stats pre-pass
Only when `detector.needs_genome_stats()`, i.e. `cpgcluster --stats-scope genome`
(the default is `contig`, as in the paper). Random-access input: parallel pass over contigs. Sequential input:
read the file twice (gz re-decompression cost is acceptable); for stdin, error out
with a hint to use `--stats-scope contig`.

### 8.4 Intra-contig chunking (M6; decisions 2026-12-08)
A contig stays **whole in memory** (one resident sequence per worker, as in
§8.1/§8.2); only the *work* on it is split into pieces of `--chunk-size`
positions (default 10 Mb, `0` = off) that run in parallel on the same rayon
pool (nested inside the contig job, so idle workers steal pieces of the big
contigs). Pieces are reconciled **exactly** (no overlap context, no
heuristics), so output is byte-identical for every chunk size (invariant 6).
`rayon` is a dependency of `cpgisle-core` and `cpgisle-io` for this (it does
no I/O). The earlier plan (`chunk_overlap()` context per chunk, re-detect at
edges) was dropped: a maximal segment's existence can depend on sequence
arbitrarily far away, and the Takai–Jones scan resumes where the previous
island ended, so fixed context cannot be exact.

What runs in pieces:
- **Loading and normalization.** Random-access readers fill disjoint slices
  of one buffer (`RandomAccess::read_normalized`): `.fai` FASTA and bgzip
  (`.gzi`) compute each piece's byte range from the index and check its line
  layout; 2bit decodes pieces after one header read. Each block is
  normalized right after it is read. Sequentially read contigs are
  normalized in pieces on the worker.
- **Detection** (`Detector::detect_chunked`):
  - `ucsc`: with prefix sums `P`, no maximal segment crosses a point `j`
    where `P(j)` is a new running minimum (ALGORITHMS §1), and the reset
    procedure resets there. Each piece is solved on its own while its sum and
    minimum are gathered in the same pass; a sequential step over the piece
    summaries finds which pieces contain new minima and their last one; the
    piece's islands between its first and last new minimum are final, and
    only the stretches between one piece's last and the next piece's first
    new minimum are solved again.
  - `ggf`: a window passes on its own bases; pieces unite their passing
    windows, regions are united across piece boundaries, then filtered or
    re-evaluated per region.
  - `takai-jones`: each piece scans speculatively from its start, taking
    islands whose first window starts in the piece. A step is determined by
    its start, the first passing window at or after the scan position, so
    the true scan adopts a piece's steps from the first one whose search
    range contains the true position; only where the true position falls
    inside a speculative island is the scan redone, until it meets a search
    range. Joining (step 6) then runs over all islands.
  - `cpgcluster`: the contig background (counts, distance histogram) is
    counted in pieces and merged, adding the distance across each boundary;
    clusters are grouped per piece (keeping each piece's first and last run)
    and joined across boundaries.
  - `hmm` (M7): segments (split at N runs longer than `--break-n`) are
    independent and run in parallel. Viterbi within a segment is
    sequential. Posterior decoding keeps forward and backward vectors at the
    ends of the blocks of a fixed 65 536-position grid (both passes at the
    same time), then recomputes blocks in parallel from their checkpoints,
    repeating the sequential floating-point operations exactly
    (ALGORITHMS §4.2). The same machinery gives Baum–Welch expected counts.
- **Feature statistics, `stats`, `profile`.** Counts merge exactly
  (`Composition::count_chunked` adds CpGs spanning boundaries); profile
  windows are independent.

Every split is property-tested against the unsplit computation at chunk
sizes of 1–64 on random mosaics of CpG-rich, CpG-poor and N blocks, and
end-to-end at chunk sizes 0/1/7/100/4096. `stats` and `annotate` use the
default chunk size and have no option (performance only).

### 8.5 Determinism rules
- No floating-point reduction whose order depends on scheduling (fold per contig,
  then fold contigs in input order).
- IDs assigned in collector only.
- Tests run every end-to-end fixture with `--threads 1` and `--threads 8` and
  compare bytes.

### 8.6 K-mer pass (`--measures kmer`, `--max-kmer-copies`; M10, M11)
The counts cover the whole input, so the input is read twice and the features
are held until the end:

1. **First pass**: as §8.1/§8.2, but the collector keeps each contig's
   features and the bases of its islands instead of writing them. Reading does not stop when every `--contigs` name was seen,
   because `k` depends on the length of everything counted.
2. **Table**: the distinct canonical k-mers of the islands, as a sorted array
   of mixed (bijectively hashed) 64-bit codes with a bucket index over their
   top bits, one 32-bit counter each, and a bitmap that rejects most k-mers
   that are not in the table: at most 18 bytes per k-mer.
3. **Second pass**: every counted contig is read again, unmasked, and each of
   its k-mers that is in the table is counted (relaxed atomic additions, which
   commute, so the counts do not depend on `--threads` or `--chunk-size`).
   K-mers are looked up in blocks, first the bitmap for the whole block, then
   the table for those left, so that the memory accesses overlap.
4. The medians are filled in, IDs are assigned in output order and everything is
   written.

With `--max-kmer-copies` the first pass detects and merges only. After the
medians, the filter drops islands, and if flanks, open sea or clusters are
requested, a **third pass** reads the selected contigs again (masked as in the
first pass) and adds them, with statistics from `IslandStats::compute` like
every other feature (invariant 4). Without such features there is no third pass.

Standard input cannot be read twice, so it is a usage error, as in §8.3. The
header is written at the start, but features only after the second pass: after
an error there are none. With `--mask soft` the first pass keeps an unmasked
copy of each contig in flight.

---

## 9. Input formats

| Format | Detection | Access | Crate (candidate) | Milestone |
|---|---|---|---|---|
| FASTA (plain) | first byte `>` | sequential | `needletail` | M1 |
| FASTA .gz / .bz2 / .xz / .zst | magic bytes | sequential | `needletail` on `flate2`, `bzip2`, `liblzma`, `zstd` | M1 (gz), M5 (rest) |
| stdin `-`, pipes | sniffed | sequential | `needletail` | M1 |
| FASTA + `.fai` | index present | random | own `.fai` reader | M5 |
| bgzip FASTA + `.fai` + `.gzi` | BGZF magic + index | random | own `.fai` reader on `noodles-bgzf` | M5 |
| 2bit | magic `0x1A412743` | random | own reader (versions 0 and 1) | M5 |
| GenBank / EMBL | `LOCUS` / `ID` | sequential | `gb-io` | later / optional |

- Format is sniffed from **content (magic bytes)**, not extension; `--input-format`
  overrides. Index files are found by name: `<path>.fai`, `<path>.gzi`
  (samtools/htslib convention). An index that does not match its FASTA (names,
  line lengths, record ends, sequences after the last indexed one) is an error
  asking to rebuild it, never a silently wrong or missing sequence. 2bit needs
  a file (not stdin or a pipe).
- Compressed files are read to the end, however many compressed streams they
  are made of (`bgzip`, `pbzip2`, files joined with `cat`).
- Runs that read the input more than once (`--stats-scope genome`, k-mer
  counts, `hmm-fit --baum-welch`) refuse stdin and pipes.
- Multiple input files allowed; contig names must be unique across all inputs
  (error otherwise; an optional `--allow-duplicate-names` renames with a suffix).
- Contig filters: `--contigs chr1,chr2`, `--contigs-file`, `--exclude-regex`,
  `--min-contig-length`.
- Must handle: CRLF line endings, empty records, very long lines, lowercase, IUPAC.

Before adding any crate: check maintenance status, license compatibility
(MIT/Apache/BSD), and that it builds offline in the target environment.

Decided 2026-12-08 (M5):
- **2bit**: own reader from the public format description (UCSC FAQ), not the
  `twobit` crate: that crate supports only version 0 (32-bit offsets, so files
  over 4 GB fail) and reads one byte per call. Ours handles versions 0 and 1 and
  either byte order, and decodes N and soft-mask blocks (soft-masked bases
  become lowercase, so `--mask soft` applies as for FASTA).
- **noodles** is pinned to the newest releases that support the MSRV (1.85):
  the latest releases need Rust 1.91. Revisit when the MSRV is raised (M8:
  MSRV kept at 1.85 for 0.2.0, so the pin stays).

### 9.1 HMM parameter files (M7; decisions 2026-12-09)
TOML, read by `detect hmm --params` and written by `hmm-fit -o`
(`cpgisle-io::hmm_params`, `toml` crate, no serde derive):

```toml
# comments (hmm-fit writes its settings and counts here)
[transitions]
island_length = 300        # mean lengths (bp), > 1
background_length = 30000

[island]                   # rows: previous base; columns: next base A C G T
A = [0.180, 0.274, 0.426, 0.120]
C = [0.171, 0.368, 0.274, 0.188]
G = [0.161, 0.339, 0.375, 0.125]
T = [0.079, 0.355, 0.384, 0.182]

[background]
A = [0.300, 0.205, 0.285, 0.210]   # … C, G, T
```

Every key is required, unknown keys are errors, probabilities must be
positive, and a row must sum to 1 within 0.01; rows are rescaled to sum to 1
(rows already within 1e-12 of 1 are kept as they are, so a written file reads
back exactly; values are written in shortest round-trip form). An invalid
file is a runtime error (exit 1) naming the file and the key.

---

## 10. Output formats and schemas

Selected with `-f/--format`. Destination `-o/--output <path|->` (default stdout).
Compression inferred from output extension: `.gz` or `.bgz` → bgzip (via
`noodles-bgzf`, so files are tabix-able; applies to every subcommand's `-o`;
`--prefix` files are uncompressed). `--prefix P` writes one file per feature kind instead:
`P.islands.<ext>`, `P.shores.<ext>`, `P.shelves.<ext>`, `P.opensea.<ext>`,
`P.clusters.<ext>` (the HMM track has its own `--track PATH`).

When multiple kinds go to one stream, formats with a type column use it; for BED
the kind is encoded in `name`.

### 10.1 `bed` (default)
BED6: `chrom start end name score strand`
- `name` = feature ID (`cgi_000001`, `shore_000003`, …).
- `score` = `0` for every feature (BED's "no score"; decided 2026-11-30). A
  scaled statistic would be an arbitrary display scale; the real values are in
  `--bed-extra`, `tsv`, `gff3` and `json`.
- `strand` = `.`
- `--bed-extra` appends: `kind side parents length cpg gc_fraction obs_exp p_value`,
  then the requested measures (§10.3).

### 10.2 `ucsc` (drop-in `cpgIslandExt` layout, islands only)
Tab-separated, no header, columns in this exact order:

| # | column | definition |
|---|---|---|
| 1 | bin | UCSC standard bin of `[start,end)` (see below) |
| 2 | chrom | contig name |
| 3 | chromStart | 0-based start |
| 4 | chromEnd | end (exclusive) |
| 5 | name | `CpG: <cpg>` |
| 6 | length | `end - start` |
| 7 | cpgNum | CpG count |
| 8 | gcNum | C + G count |
| 9 | perCpg | `100 * 2 * cpg / length`, 1 decimal |
| 10 | perGc | `100 * (c+g) / length`, 1 decimal |
| 11 | obsExp | GGF obs/exp, 2 decimals |

Verified against hg38 (ALGORITHMS §7, `docs/validation/ucsc_m1.md`): floats
are printed with trailing zeros removed (`73`, `22.2`, `1`), as in the UCSC MySQL
dumps. `obsExp` is the island's exact `obs_exp` and `gcNum` the true C + G count.
UCSC's own values carry artefacts (single-precision `obsExp`; `gcNum` derived
from the rounded `perGc`) that cpgisle does not reproduce, so those two columns
differ on a small fraction of rows; all other columns are byte-identical.

UCSC binning (standard scheme, coordinates < 512 Mb; use the extended scheme
offset 4681 above that):
```
offsets = [585, 73, 9, 1, 0]      // 512+64+8+1, 64+8+1, 8+1, 1, 0
sb = start >> 17; eb = (end - 1) >> 17
for off in offsets { if sb == eb { return off + sb }; sb >>= 3; eb >>= 3 }
error
```

### 10.3 `tsv` (full, with header)
```
#chrom start end id kind side parents members length cpg c g n gc_fraction cpg_fraction obs_exp score p_value algorithm
```
Empty fields are `.`. Floats: 4 decimals (a whole-number `score`, e.g. the
`ucsc` segment score, is printed without decimals), p-values in scientific notation with
3 decimals (`3.250e-7`). `members` is filled for clusters only. An optional
provenance line `## <provenance>` precedes the header (§10.8).

With `--measures` (§7.5), the requested columns follow `algorithm`, always in
the order `kmer_copies flank_contrast`: `kmer_copies` in its shortest form (`2`,
`22886.5`), `flank_contrast` with 4 decimals; `.` for features other than
islands and for islands without a value. `bed` without `--bed-extra` and `ucsc`
have a fixed layout, so `--measures` is a usage error there.

### 10.4 `gff3`
`##gff-version 3`, 1-based closed coords, source `cpgisle`.
- Island type `CpG_island` (Sequence Ontology SO:0000307).
- Shores/shelves/open sea/cluster: types `CpG_shore`, `CpG_shelf`, `open_sea`,
  `CpG_island_cluster` with attribute `Note` explaining they are not SO terms
  (decided 2026-12-08: readable in genome browsers; strict SO validators flag
  them).
- Attributes: `ID=…;Parent=…;side=…;members=…;cpg=…;gc=…;obs_exp=…;p_value=…;kmer_copies=…;flank_contrast=…;Note=…`
  (`Parent` = the parent islands, as the TSV `parents` column; `members` for
  clusters; statistics only when the sequence is known; measures only when
  requested and defined). Column 6 is the detector score or `.`. A
  `# <provenance>` comment follows the version line. Seqids outside
  `[a-zA-Z0-9.:^*$@!+_?-|]` are percent-encoded. With `--prefix`, `Parent` may
  refer to IDs in the islands file.

### 10.5 `json` / `ndjson`
`ndjson`: one object per feature (streaming-friendly), nothing else (no
provenance line, which would break the format). `json`: a single object
`{"tool": {"name", "version", "provenance"}, "features": [...]}`, streamed;
`provenance` is left out with `--no-header`. Field names identical to the TSV
header; empty fields are `null`, `parents` is an array of IDs, floats keep full
precision (shortest round-trip representation), unlike the rounded text
formats.

### 10.6 `bedgraph`
For `ScoreTrack`s (HMM posterior) and the `profile` subcommand (sliding-window
GC / obs/exp / CpG density). Consecutive equal values (as printed) are
run-length merged; windows without a value are left out.

`detect hmm --track PATH` (M7; decisions 2026-12-09): posterior P(island)
per base with `--track-decimals` decimals (default 2; 1–4), touching bases
with the same printed value in one line, contigs in input order, positions
in long N runs (`--break-n`) left out. `.gz`/`.bgz` → bgzip; `-` = stdout
(then the features need `-o` or `--prefix`). `--track-line` (shared with
BED) writes `track type=bedGraph name="cpgisle_hmm" …` first. Workers
render the text; the collector writes it in order. Checked with UCSC
`bedGraphToBigWig` on hg38 (13 M lines at 2 decimals).

### 10.6a `profile` (decisions 2026-12-08)
- Windows `[s, s + W)` for `s = 0, step, 2·step, …` while the window fits;
  `1 ≤ step ≤ W`; defaults `W = 200` (GGF's window), `step = W`. Contigs
  shorter than `W` have no windows.
- Metrics (`--metric`, default all): `gc` = (C+G)/ACGT, `obs-exp` (per
  `--obs-exp-formula`, length = ACGT bases; 0 if C·G = 0), `cpg-density` =
  CpGs per ACGT base, `cpg-count`. CpGs count when both bases are in the
  window. All but `cpg-count` are undefined when fewer than half of the
  window's bases are ACGT (`.` in TSV, left out of bedGraph).
- TSV (default): `## <provenance>`, `#chrom start end <metric columns>`, full
  window coordinates.
- bedGraph: one metric, each window's value on its central step-wide tile
  `[s + (W − step)/2, + step)`, so intervals tile without overlap; several
  metrics need `--prefix P` (`P.<metric>.bedgraph`). `--track-line` writes
  `track type=bedGraph …`. Floats 4 decimals, counts none.

### 10.7 Later
bigBed / bigWig via the `bigtools` crate **[VERIFY]** (needs chrom sizes, which we
have); GenBank/EMBL input via `gb-io`. Both deferred from M5 (decided
2026-12-08); BED and bedGraph output convert with `bedToBigBed`/`bedGraphToBigWig`.

### 10.8 Provenance
Every text format except `bed`/`ucsc`/`bedgraph` starts with a header comment line
containing tool version and the full parameter set. `--no-header` suppresses it.
For BED, `--track-line` optionally writes a UCSC `track` line (without
`useScore`, since all scores are 0).
The provenance lists every result-affecting parameter and the input file names
(basenames), but **not** `--threads`, `--chunk-size`, logging options or the
output path, so output stays byte-identical across them (invariant 6).

---

### 10.9 `stats` table (`cpgisle stats`; decided 2026-12-01)
```
## <provenance>
#chrom length acgt n c g cpg gc_fraction cpg_fraction obs_exp cpg_median_distance
chr21  46709983 40088619 6621364 8185244 8226381 462299 0.4094 0.0115 0.2752 35
…
#total <same columns over all selected contigs>
```
One row per selected contig, in input order, then a `#total` comment line.
`acgt = length − n`; `gc_fraction`, `cpg_fraction` and `obs_exp` are computed
over the ACGT bases (unlike island statistics, which include N in the length),
so assembly gaps do not dilute them. `cpg_median_distance` is the median
distance between neighbouring CpGs, leaving out those with an `N` between the
two (CpGcluster's default threshold, ALGORITHMS §3). Fractions have 4 decimals; a whole-number median has none. Undefined
values (no ACGT bases, fewer than two CpGs) are `.`.

## 11. CLI

```
cpgisle detect <ALGORITHM> [OPTIONS] <INPUT>...   # find islands (+ optional annotation)
cpgisle annotate [OPTIONS] --islands <BED> (--genome <SEQ> | --chrom-sizes <FILE>)
                                         # flanks/merge/cluster for existing islands
                 Statistics/Sequence/Annotation/Measures/Output options as `detect`
                 (no --merge-refilter); -t <N>
cpgisle stats    [OPTIONS] <INPUT>...    # per-contig composition table (§10.9)
                 Statistics/Sequence options as `detect`; -o <PATH|->, --no-header, -t <N>
cpgisle profile  [OPTIONS] <INPUT>...    # sliding-window metrics → TSV/bedGraph (§10.6a)
                 --window <BP> [200] --step <BP> [= window]
                 --metric <gc,obs-exp,cpg-density,cpg-count> [all]
                 -f <tsv|bedgraph> [tsv]  -o <PATH|->  --prefix <P> (bedGraph)
                 --no-header  --track-line (bedGraph); Statistics/Sequence options;
                 -t <N>  --chunk-size <BP> [10000000; 0 = off]
cpgisle hmm-fit  --genome <SEQ> (--islands <BED> | --baum-welch) -o <TOML|->  # M7 (§9.1)
                 --baum-welch: --params <TOML> [embedded] --max-iterations <N> [100]
                 --tolerance <X> [1e-7 nats per base]; --pseudocount <X> [1]
                 --break-n <BP> [1000]; Sequence options; -t <N> --chunk-size <BP>
```

`cpgisle detect <ALGORITHM> [OPTIONS] <INPUT>...`: the algorithm is a required
subcommand (decided 2026-11-30, replacing `-a/--algorithm` and `--preset`). Each
algorithm has its own options, and **every default is the value of the
algorithm's original publication**; any parameter can be overridden, so e.g.
`detect ucsc --min-length 499 --min-gc 0.55 --min-obs-exp 0.65` applies
Takai–Jones thresholds to UCSC segments. `cpgisle detect <ALGORITHM> --help`
lists only the options that apply. `-h` lists only the common ones: advanced
options carry clap's `hide_short_help` (decision 2026-12-09; the web form,
§16, uses the same split).

| algorithm | method (defaults) | comparisons |
|---|---|---|
| `ucsc` | running score +17/−1, maximal segments; length 200, GC 0.5, O/E 0.6 | `>` all |
| `ggf` | Gardiner-Garden & Frommer 1987: 200-bp windows, union; length 200, GC 0.5, O/E 0.6 | `≥` length, `≥` GC, `>` O/E |
| `takai-jones` | Takai & Jones 2002 procedure; length 500, GC 0.55, O/E 0.65, ≥ 7 CpGs per window | `≥` length, `≥` GC, `≥` O/E |
| `cpgcluster` | Hackenberg et al. 2006 (no GC/O/E thresholds) | none |
| `hmm` | Durbin et al. 1998 two-state HMM (Table 3.1; mean lengths 300 / 30 000 bp, chosen by simulation); optional filters, default none | `≥` all (optional) |

Comparisons are fixed per algorithm (as published); only the values are options.

Options (grouped in `--help`):

```
Thresholds            (ucsc, ggf, takai-jones, hmm; defaults per table above)
      --min-length <BP>  --min-gc <FRAC>  --min-obs-exp <RATIO>
Algorithm             (only the selected algorithm's options)
  ucsc:        --cg-score <INT> [17]  --non-cg-score <INT> [-1]
               --min-score <INT> [0]  --segment-mode <rt|reset> [rt]
  ggf:         --window <BP> [200]  --reevaluate
  takai-jones: --window <BP> [200]  --min-cpg <N> [7]  (CpGs per window)
               --join-gap <BP> [100]  (0 = never join)
  cpgcluster:  --distance-percentile <P> [50]  --max-p-value <P> [1e-5]
               --stats-scope <contig|genome> [contig]
  hmm:         --params <TOML>  --decode <viterbi|posterior> [viterbi]
               --min-post <P> [0.5]  --break-n <BP> [1000]  --track <PATH> (bedGraph)
               --track-decimals <1-4> [2]; thresholds --min-length/--min-gc/
               --min-obs-exp default 0 (no filter)
Statistics
      --obs-exp-formula <ggf|saxonov>  [default: ggf]
Sequence
      --mask <none|soft>             soft: lowercase → N         [default: none]
      --contigs <LIST>  --contigs-file <FILE>  --exclude-regex <RE>
      --min-contig-length <BP>  --input-format <auto|fasta|2bit>
Annotation
      --shores  --shore-width <BP> [2000]
      --shelves --shelf-width <BP> [2000]
      --open-sea
      --merge-gap <BP>  --merge-refilter
      --cluster-gap <BP>  --cluster-min-members <K> [2]
Measures              (detect, annotate --genome; §7.5)
      --measures <kmer,flank>        extra island columns        [default: none]
      --kmer-exclude-regex <RE>      sequences left out of the k-mer counts
      --max-kmer-copies <N>          keep islands with kmer_copies <= N  [default: off]
Output
  -f, --format <bed|ucsc|tsv|gff3|json|ndjson>  [default: bed]
  -o, --output <PATH|->  --prefix <PREFIX>  --bed-extra  --no-header  --track-line
Performance
  -t, --threads <N> [0 = all]   --chunk-size <BP> [10000000; 0 = off]
General
  -v/--verbose (repeatable)  -q/--quiet  --progress
```

Option validation happens in one place (`cli.rs` → `RunConfig`), producing
actionable errors. Options of another algorithm are rejected by the parser
(e.g. `detect ucsc --window 300`). `--config <TOML>` mirroring the CLI is a
nice-to-have (later).

`annotate` (M4): `--islands` is a BED file (`chrom start end`, further
columns, blank, `#`, `track` and `browser` lines ignored; `-` = stdin; not
compressed yet). Islands are sorted per contig; overlapping islands are an
error suggesting `--merge-gap 0` (decision 2026-12-02). Output follows the
reference's contig order: `--genome` is read like `detect` input (threaded;
statistics for every feature), `--chrom-sizes` takes `name size` lines (a
`.fai` works) and needs no sequence. Islands on contigs missing from the
reference, or past a contig's end, are errors; contigs excluded by the
selection options are skipped. The `algorithm` column is `.`.

`--prefix P` writes `P.islands.<ext>` and one file per reported kind
(`shores`, `shelves`, `opensea`, `clusters`); `<ext>` is `bed`, `tsv` or `txt`
(`-f ucsc`). IDs and parents are the same as in single-stream output. `-f ucsc`
lists islands only, so it is rejected together with flank or cluster options.

Output files (`-o`, `--prefix`, `--track`) must differ from every file that is
read and from each other, whatever path names them (links, `..`; hard links
not on Windows): a usage error. Inputs are opened before any output file is
created, so an input that cannot be opened leaves existing files alone.

`-f ucsc` holds statistics and is therefore rejected with `annotate
--chrom-sizes`.

Exit codes: `0` ok, `1` runtime/data error, `2` usage error (clap default).

---

## 12. Errors, logging, progress

- `thiserror` enums in `core` and `io`; `anyhow` in the binary with context
  (`"reading contig chr7 from hg38.fa.gz"`).
- Logging: `tracing` + `tracing-subscriber` to stderr; `-v` levels.
- Progress (`--progress`): `indicatif` bar on stderr, bases processed.
- Warnings (not errors): contigs shorter than the window, all-N contigs, unusual
  characters (counted, reported once at end).

---

## 13. Testing strategy (summary; details in MILESTONES)

1. **Unit tests** per algorithm on tiny hand-computed sequences.
2. **Property tests** (`proptest`): output invariants; stats consistency;
   thread-count independence; chunking independence (M6); merge/flank algebra
   (e.g. flanks never overlap islands; shores ∩ shelves = ∅).
3. **Golden/snapshot tests** (`insta`) for each writer on fixtures.
4. **CLI tests** (`assert_cmd`) for end-to-end runs and error messages.
5. **External validation** (scripts, not CI): UCSC mode vs hg38 `cpgIslandExt`
   (chr21, chr22, then whole genome); CpGcluster mode vs CpGislandDB hg38
   predictions; window mode vs EMBOSS `newcpgreport` and `marceelrf/cpg`.
6. **Simulation**: planted islands in background sequence → sensitivity /
   specificity per algorithm (essential for HMM).
7. **Benchmarks**: `criterion` micro-benchmarks for inner loops; `hyperfine`
   end-to-end vs `cpg_lh`, CpGIScan where available.

---

## 14. Performance targets (revised after M2; results in `docs/BENCHMARKS.md`)

- UCSC mode, hg38 uncompressed FASTA, 8 threads: ≤ 60 s wall (M2: 5.3 s).
- Peak RSS ≤ (threads + 2) × largest contig + small overhead (≈ 2.5 GB bound at
  8 threads for hg38 before chunking; M2: 1.04 GB).
- Sequential input (plain/gzip FASTA, stdin): wall time within 15% of
  reader-only time at ≥ 4 threads, where the single reader is the limit (M2: met).
- Scaling: ≥ 5× speedup at 8 threads on random-access input with LPT scheduling.
  Met: 7.5× in M5; 8.7× at 8 and 12.4× at 16 threads in M6 (chunking removed the chr1 floor).

---

## 15. Crate shortlist (candidates; verify before adding)

| Purpose | Crate |
|---|---|
| CLI | `clap` (derive) |
| Parallelism | `rayon` (binary, and core/io for chunking, §8.4), `crossbeam-channel` |
| FASTA parsing | `needletail` |
| Decompression | `flate2`, `bzip2`, `liblzma`, `zstd` (approved 2026-12-25; `cpgisle-io` only; before that used through `needletail`, which reads only the first stream of bzip2 and xz files) |
| BGZF (bgzip input with `.gzi`, bgzip output) | `noodles-bgzf` (pinned for MSRV 1.85, §9) |
| Indexed FASTA (`.fai`), 2bit | own readers (§9) |
| Big files | `bigtools` (M5+) |
| Stats (neg. binomial, incomplete beta) | `statrs` |
| Serialization | `serde_json`; `toml` (M7, `cpgisle-io`: HMM parameter files; no `serde` derive needed) |
| Small vectors | `smallvec` |
| Errors | `thiserror`, `anyhow` |
| Logging/progress | `tracing`, `tracing-subscriber`, `indicatif` |
| Testing | `proptest`, `insta`, `assert_cmd`, `predicates`, `tempfile`, `criterion` (0.7: 0.8 needs Rust 1.86 > MSRV) |
| Contig name patterns | `regex` (approved 2026-11-30 for `--exclude-regex`) |
| WebAssembly bindings | `wasm-bindgen` (approved 2026-12-09; `cpgisle-web` only, §16) |

Licensing rule: permissive licenses only. **Do not copy or port code from UCSC
kent (`cpg_lh.c`), EMBOSS (GPL), or other tools.** Implement from the published
method descriptions in `docs/ALGORITHMS.md`; use other tools only as black-box
oracles for validation.

## 16. Web version (M9; decisions 2026-12-09)

`crates/cpgisle-web` compiles the pipeline to WebAssembly for a static page
(`/cpgisle/app/` on the website). Nothing is uploaded: the files stay in the
browser.

- **Same command line.** The page builds a `cpgisle` command line and the web
  crate parses it with the CLI's own clap definition and validation (the
  `cpgisle` package's library target: `cli`, `config`). Defaults, error
  messages and the provenance header are therefore those of the CLI. Supported
  subcommands: `detect` and `annotate`; the others answer with an error.
- **Files by name.** Paths on the command line (inputs, `--islands`,
  `--genome`, `--chrom-sizes`, `--params`, `--contigs-file`) name files the
  user added to the page. Outputs (`-o`, `--prefix`, `--track`) become
  downloads; `.gz`/`.bgz` names are bgzip-compressed as in the CLI.
- **Reading.** The page's worker reads slices of a `File` synchronously
  (`FileReaderSync`) through an imported function; the Rust side sees a
  `Read + Seek` stream. FASTA is streamed (plain, gzip/bgzip, bzip2; xz and
  zstd are C libraries and are not built for wasm: `cpgisle-io` features
  `xz`, `zstd`); 2bit is read by random access (`ByteSource`). Indexed FASTA
  is not needed (streaming is as fast in one thread).
- **Execution.** One thread (GitHub Pages cannot send the COOP/COEP headers
  that shared-memory threads need; `rayon` runs on the calling thread).
  Contigs are processed one at a time in input order, with the same pipeline
  (`process_contig` / `annotate_contig`), ID assignment and writers as the
  CLI, so output is byte-identical (tested in CI). Memory: one contig plus
  its results; wasm32 limits memory to 4 GB, so the largest human chromosome
  works but `--chunk-size` (default) matters for `hmm`.
- **Interface.** Plain HTML/CSS/JavaScript (no npm, no bundler); the form is
  generated from the clap definition (argument names, help, defaults, possible
  values), and the command line is shown and editable. Options hidden from
  `-h` (clap `hide_short_help`, shown by `--help`) are the advanced ones: the
  form puts them in a closed "Advanced options" section that counts those
  changed from their defaults. Results: messages,
  a feature table, a per-contig plot (features and binned GC / obs/exp), and
  downloads.
- **Crashes.** Errors in the data come back as results. An exception from the
  module (out of memory) leaves it unusable, so the worker reports `crashed`
  and the page starts a new worker; the files stay on the page
  (`crates/cpgisle-web/tests/worker_crash.mjs`).
- **Build.** `cargo build -p cpgisle-web --target wasm32-unknown-unknown`,
  then `wasm-bindgen --target web` (CLI version pinned to the crate version),
  by `scripts/build_web.sh`; `scripts/build_site.sh` puts the app under
  `app/` of the website.
