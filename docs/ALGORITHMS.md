# cpgisle: algorithm specifications

Clean-room specifications written from published method descriptions. **Do not
consult or port other tools' source code**; treat them as black-box oracles.
Items marked **[VERIFY]** must be checked against the cited paper (or, for output
conventions, against the tool's published output) before the implementation is
considered done. Record the outcome of each [VERIFY] in this file.

Common definitions (see DESIGN §3–5):
- Sequence `s` is normalized to `A C G T N`.
- CpG at `i` ⇔ `s[i]=C ∧ s[i+1]=G`.
- For a region `[a,b)`: `L = b-a`, `C`, `G` = base counts, `CpG` = CpGs fully inside.
- `GC = (C+G)/L`; `O/E_ggf = CpG·L/(C·G)` (0 if `C·G = 0`);
  `O/E_saxonov = CpG / (((C+G)/2)² / L)`.

---

## 1. `ucsc`: running score / maximal scoring segments

Reference: UCSC `cpgIslandExt` track description (methods): each dinucleotide is
scored +17 for CG and −1 otherwise, maximally scoring segments are identified, and
each segment is then filtered by GC ≥ 50%, length > 200 bp, obs/exp > 0.6
(Gardiner-Garden & Frommer formula). Original method: Larsen et al., Genomics
1992; obs/exp per Gardiner-Garden & Frommer, J Mol Biol 1987.

### Scoring
For each position `i ∈ [0, n-1)`: `x_i = cg_score (17)` if CpG at `i`, else
`non_cg_score (−1)`. (`N` never scores positive.)

### Segments
Find **all maximal scoring subsequences** of `x` using the linear-time algorithm
of Ruzzo & Tompa (ISMB 1999). A maximal segment always starts and ends on a
positive element (a CpG), so a segment over score positions `[p, q]` maps to bases
`[p, q+2)`, so islands start with `C` and end with `G`.

Optional `--min-score T` (default 0 → any positive segment) drops segments with
total score ≤ T before filtering.

**[VERIFIED 2026-11-30]** UCSC's segments are the Ruzzo–Tompa set: `rt` reproduces
every hg38 chr21/chr22 island exactly (both tables), while the `reset` variant
(running sum reset at ≤ 0, one segment per positive excursion ending at its
maximum) misses 30/1183 masked and 70/1832 unmasked islands: the tails after a
running-sum peak. `rt` is the default; `reset` is kept as `--segment-mode reset`.
See `docs/validation/ucsc_m1.md`.

Implementation note: the candidate list is flushed whenever the running sum
drops to or below the left cumulative score of every open candidate (no later
element can merge across such a point), which bounds memory on long contigs.
A property test checks the output against the formal definition (P1: every
proper subsequence scores lower; P2: no proper supersequence satisfies P1).

Chunking (M6, DESIGN §8.4). With prefix sums `P(0) = 0`,
`P(j+1) = P(j) + x_j`, call `j` a *new minimum* if `P(j) ≤ P(i)` for all
`i < j`. No maximal segment crosses a new minimum: a segment `[i, k]` with
`i < j ≤ k` has the proper prefix `[i, j−1]` scoring `P(j) − P(i) ≤ 0`,
violating P1. Hence supersequences crossing `j` never satisfy P1 either, and
the maximal segments between two new minima are exactly those of the whole
sequence. A new minimum of the whole sequence is a new minimum of any
stretch containing it, so a piece solved on its own is exact between its
first and last new minimum. The `reset` variant resets at every new minimum
(its running sum there is `P(j) − P(last reset) ≤ 0`), so the same split
applies. Property-tested: chunked == whole for both procedures.

### Filter (defaults; all configurable)
- `L > 200` (verified: track description says "length greater than 200 bp"; the
  shortest island in both hg38 tables is 201 bp)
- `GC > 0.50` (**strict**): the UCSC track text says "50% or greater", but the
  published tables reject every segment with GC of exactly 50% (verified
  genome-wide, 9 cases), and cpgisle follows the tables (user decision
  2026-11-30). (`ggf` itself uses `≥ 0.50`; see §2.)
- `O/E_ggf > 0.6`, with O/E the **exact** ratio `CpG·L / (C·G)` (one division of
  exact integer products → correctly rounded double). A ratio of exactly 3/5 does
  not pass. UCSC evaluates O/E in single precision and therefore keeps the three
  hg38 islands with an exact ratio of 0.6 (0.6 in single precision is
  0.6000000238); this is an artefact, not part of the method, and is
  deliberately **not** reproduced (decision 2026-11-30: prefer the most accurate
  computation over bug-compatibility with other tools).

Score reported: segment score.

### Validation (M1 acceptance)
Compare to UCSC hg38 `cpgIslandExt` (masked) and `cpgIslandExtUnmasked` on chr21
and chr22. Verified from the track descriptions: `cpgIslandExt` is computed on
**hard-masked** sequence (`twoBitToFa | maskOutFa stdin hard | cpg_lh`, masked
bases → N), `cpgIslandExtUnmasked` on the unmasked sequence. The UCSC chromosome
FASTA files are soft-masked, so `--mask soft` reproduces `cpgIslandExt` and
`--mask none` reproduces `cpgIslandExtUnmasked`. In the masked table, `length`
includes masked (N) bases and `cpgNum`/`gcNum` exclude them (the same N
convention as DESIGN §4).
- ≥ 95% of UCSC islands have a cpgisle island with reciprocal overlap ≥ 0.9, and
  vice versa; target exact match; document every systematic difference.

---

## 2. `ggf` and `takai-jones`: threshold / sliding window

Thresholds originate from Gardiner-Garden & Frommer (1987) and were revised by
Takai & Jones (PNAS 2002). The two algorithms (`detect ggf`, `detect takai-jones`)
share one incremental window engine and differ in procedure and defaults.

### Incremental window engine
Window `[i, i+W)`, step 1. Maintain `C`, `G`, `CpG` in O(1) per step: when sliding,
remove base `s[i]` (and a CpG at `i` if `s[i..i+2]=CG`), add base `s[i+W]` (and a
CpG at `i+W-1` if `s[i+W-1..i+W+1]=CG`). Unit-test against brute-force recount.

### Procedure `union` (`ggf`)
1. Mark every window that passes `GC ⋈ min_gc` and `O/E ⋈ min_oe`.
2. Union overlapping/adjacent passing windows into regions.
3. Keep regions with `L ⋈ min_length`. Islands are *not* re-evaluated as a whole
   unless `--reevaluate` is set (then trim ends 1 bp at a time until the whole
   region passes, drop if it falls below min length).

(`⋈` is `>` or `≥` per algorithm, see the table below.)

### Procedure `takai-jones`
Takai & Jones 2002, Methods and Fig. 1 legend (steps A–J; the legend has no F),
verified §7. A *window* passes when GC `≥ min_gc`, O/E `≥ min_obs_exp` **and** it
holds at least `--min-cpg` CpGs (default 7: "we added one more condition: that
there are at least seven CpGs in these 200 bp"). A *region* passes on GC and O/E
alone. `W` = window length (200).
1. (A) From the scan position, slide a `W`-bp window 1 bp at a time until it passes
   (none → done). Its start `s` is the island start.
2. (B–D) Jump the window by `W` while the next window passes. Let `e` be the
   start of the last passing window.
3. (E) Take the window after it, `[e+W, e+2W)`, clipped to the sequence end as
   `[min(e+W, len−W), …)`, and shift it 1 bp toward 5′ until it passes (at worst
   back to `e`). With `j` its start, the island is `[s, j+W)`.
4. (G, H) Evaluate the whole island; while it fails, trim 1 bp from **both** ends
   at once. Drop it if it gets shorter than `W`.
5. Resume step 1 at `j+W` (the untrimmed end). *cpgisle choice, not stated.*
6. (I, J) Left to right, join an island to the previous one when the gap
   between them is `< join_gap` bp (default 100: "separated by less than
   100 bp") and the joined region passes ("recalculated to remain within the
   criteria"); otherwise keep them apart (*cpgisle reading of J*). Joined islands can join further.
7. Keep islands with length `≥ min_length` (500).

Chunking (M6, DESIGN §8.4): `ggf` windows pass on their own bases, so
pieces unite their windows and regions are united across boundaries.
`takai-jones` steps 1–4 depend only on the scan position, and a step only on
its start (the first passing window at or after the position): pieces scan
speculatively, and the true scan adopts a piece's steps from the first step
whose search range `[from, start]` contains the true position, redoing the
scan only where that position falls inside a speculative island. Step 6 runs
over the reconciled islands. Property-tested: chunked == whole.

### Defaults
| algorithm | W | min_length | min_gc | min_oe | comparisons | mode |
|---|---|---|---|---|---|---|
| `ggf` | 200 | 200 | 0.50 | 0.60 | `≥` length, `≥` gc, `>` o/e | union |
| `takai-jones` | 200 | 500 | 0.55 | 0.65 | `≥` length, `≥` gc, `≥` o/e, `≥` 7 CpGs per window | takai-jones |

Sources (§7): Takai & Jones 2002 abstract: "Regions of DNA of greater than
500 bp with a G+C equal to or greater than 55% and observed CpG/expected CpG of
0.65"; the same abstract quotes Gardiner-Garden & Frommer's definition as "a
200-bp stretch of DNA with a C+G content of 50% and an observed CpG/expected
CpG in excess of 0.6" (the 1987 full text is not openly accessible).

Every value is an option (`--min-length`, `--min-gc`, `--min-obs-exp`, `--window`,
and `--min-cpg` and `--join-gap` for `takai-jones`); the comparisons are fixed
per algorithm, as published. `--join-gap 0` disables joining (decision
2026-12-02: the join rule is a cpgisle reading, so its gap is tunable).

### Validation (M3)
Both procedures are property-tested against brute-force implementations of the
steps above. Black-box comparison on hg38 chr21 with EMBOSS `newcpgreport` and
marceelrf/cpg (`scripts/validate_window.sh`, `docs/validation/window_m3.md`):
neither implements these procedures (EMBOSS averages over 10 windows; marceelrf
seeds with `min_length` windows and has no stepwise search), so the report gives
overlap: 99.8% of EMBOSS islands lie in `ggf` islands; 99.7% of `takai-jones`
islands overlap marceelrf `takai` islands.

---

## 3. `cpgcluster`: distance-based clustering

Reference: Hackenberg et al., *CpGcluster: a distance-based algorithm for CpG-island
detection*, BMC Bioinformatics 7:446 (2006). Key properties: the only search
parameter is the distance between consecutive CpGs; predicted islands start and
end with a CpG; statistical significance per cluster; integer arithmetic for the
clustering step.

### Steps (verified against the paper, §7)
1. Positions of the C of every CpG, `x_1 < x_2 < … < x_m` (per contig).
2. Distances `d_i = x_{i+1} − x_i − 1` (eq. 2; CGCG → 1).
3. Threshold `d_t` = `P`-th percentile of the distances (`--distance-percentile`,
   default 50 = median; percentile by linear interpolation, so the median of an
   even-sized list is the mean of the two middle values). Scope (`--stats-scope`):
   `contig` (default, as in the paper: "the chromosome sequence") or `genome`
   (pre-pass over all inputs, DESIGN §8.3, using `DistanceHistogram`).
   A distance `d_i` with an `N` between the two CpGs (an `N` in positions
   `x_i + 2 … x_{i+1} − 1`) is left out of the list, in both scopes: the `N`
   run of an assembly gap has a conventional length (100 N in danRer11), so
   a distance across it was never measured (decision 2026-12-18, §7).
4. Clusters = maximal runs of consecutive CpGs with every `d_i ≤ d_t`
   (inclusive: a cluster ends "when a distance exceeding `d_t` is found"; see §7
   for the tie `d_i = d_t`); hence ≥ 2 CpGs. Region =
   `[x_first, x_last + 2)`, which starts and ends with a CpG. An `N` between
   two CpGs does not prevent joining them (decision 2026-12-18, §7).
5. p-value (eqs. 3–6): `N` = CpGs in the cluster, `L` = its length,
   `n_f = L − 2N` failures, `N − 1` successes (the first CpG is given),
   `p = N_s / n_is` over the same scope as step 3, where `N_s` = CpGs and
   `n_is` = independent dinucleotides = dinucleotides without `N` minus the
   forced non-CpG that follows each CpG. p-value = lower tail of the negative
   binomial, `P(X ≤ n_f) = I_p(N − 1, n_f + 1)` (regularized incomplete beta;
   `statrs`). `score = −log10(p_value)`.
6. Keep clusters with `p_value < --max-p-value` (default `1e-5`; "a p-value below
   a given threshold"). No other filters in the paper.

Chunking (M6, DESIGN §8.4): the threshold and `p` are fixed before
clustering (contig scope: background counted in pieces and merged exactly,
with the distance across each piece boundary added), so clusters are grouped
per piece and the runs touching a boundary are joined when the distance
across it is `≤ d_t`. Property-tested: chunked == whole.

### Validation (M3)
Black-box comparison with the authors' `CpGcluster.pl` 2.0
(github.com/bioinfoUGR/cpgcluster; median, p-value 1e-5) on hg38 chr21 + chr22:
`scripts/validate_cpgcluster.sh`. Result: all 5657 clusters identical
(coordinates and CpG counts), p-values equal within the oracle's 3-digit rounding
(`docs/validation/cpgcluster_m3.md`).

---

## 4. `hmm`: hidden Markov models (M7)

### 4.1 Durbin-style model, two-state formulation (M7 core)
Reference: Durbin, Eddy, Krogh & Mitchison, *Biological Sequence Analysis* (1998),
ch. 3 (CpG island Markov chains, Table 3.1; 8-state HMM, §3.2).

Equivalent compact form: hidden state `z_i ∈ {island, background}`; observation
model is a **first-order Markov chain per state**: `P(s_i | s_{i−1}, z_i)` from a
4×4 table `A_island` / `A_background`. This is the textbook 8-state model with
deterministic emissions collapsed to 2 states.

Default tables (rows = previous base A,C,G,T; columns = next base A,C,G,T),
Durbin et al. Table 3.1 as printed (**verified** 2026-12-09, §7). Every row is
divided by its sum before use (the printed `+` C row sums to 1.001):

```
island (+):      A     C     G     T
           A  0.180 0.274 0.426 0.120
           C  0.171 0.368 0.274 0.188
           G  0.161 0.339 0.375 0.125
           T  0.079 0.355 0.384 0.182
background (−):
           A  0.300 0.205 0.285 0.210
           C  0.322 0.298 0.078 0.302
           G  0.248 0.246 0.298 0.208
           T  0.177 0.239 0.292 0.292
```

Transitions: `P(stay island) = 1 − 1/island_length`,
`P(stay background) = 1 − 1/background_length`. The book gives no values
(none of the reproductions consulted gives any). Defaults **300** and
**30 000** bp, chosen on the planted-island simulations (decision
2026-12-09): best mean per-base MCC of Viterbi decoding over the two
simulations on a grid of island lengths 300–2000 × background lengths
5 000–100 000; the grid is flat (all within 0.01 MCC), so the choice matters
little (`docs/validation/hmm_m7.md`). A segment starts in the stationary
distribution `(L_I, L_B) / (L_I + L_B)`.

Observation at `i` is the dinucleotide `(s_{i−1}, s_i)`, emitted under
`z_i`. `N` handling: an observation involving `N` (either `s_{i−1}` or
`s_i`), and the first base of a segment (no predecessor), is missing:
emission probability 1 in both states. Runs of N longer than `--break-n`
(default 1 000) split the sequence into independent segments; positions in
those runs belong to no segment (never island, no track value).

Parameters are loadable from TOML (`--params`; DESIGN §9.1); the default set
is embedded.

### 4.2 Decoding
- `viterbi` (default): log space, running scores renormalized (maximum
  subtracted) at every position; backpointers stored as 1 bit per state per
  position (2 bits/position → ~62 MB for chr1). **Ties go to the
  background state** (as predecessor and at the segment end).
- `posterior`: forward–backward. Vectors are not normalized at every
  position: both components are multiplied by `2^256` when their sum drops
  below `2^-256`; this is exact (a power of two), and the posterior `f_I b_I /
  (f_I b_I + f_B b_B)` and expected counts are ratios; the log-likelihood
  subtracts `256 ln 2` per rescale. Memory: forward and backward vectors are
  kept only at the ends of the blocks of a fixed grid (65 536 positions;
  both passes run at the same time when chunking is on), then each block is
  recomputed from its checkpoints (in parallel). Recomputation repeats the
  sequential operations exactly, so results are identical for every
  `--chunk-size` and thread count; the grid is fixed so that island score
  sums are added in the same order.
- Islands = maximal runs of the island state (viterbi) or of posterior
  ≥ `--min-post` (default 0.5); then optional `--min-length/--min-gc/
  --min-obs-exp` filters, **inclusive** (`≥`), default 0 = none (no
  publication thresholds exist for the model).
- `score`: viterbi = log-odds in bits, `Σ log2(A_island/A_background)` over the
  island's dinucleotides without N (both bases inside); posterior = mean
  posterior over the island. Merged islands (`--merge-gap`) have no score
  (the model scores paths, not regions); merge refiltering applies the
  optional filters.
- Track (`--track`, either decoding): posterior P(island) per base, rounded
  half away from zero to `--track-decimals` (default 2, 1–4; decision
  2026-12-09: 4 decimals gave 102 M bedGraph lines on hg38, 2 give 13 M);
  touching bases with equal rounded values form one bedGraph interval.

### 4.3 Fitting (`cpgisle hmm-fit`)
Sufficient statistics: dinucleotide counts per state (under the state of
the second base) and the four state-transition counts, within segments.
The maximum-likelihood model adds `--pseudocount` (default 1) to every
count: rows = counts / row sum; `L = (stay + leave) / leave` per state.
- Supervised (`--islands I.bed`): positions inside the BED islands are the
  island state; observed counts.
- Baum–Welch (`--baum-welch`): expected counts under the current model (from
  forward–backward, same checkpoint grid; `γ` for dinucleotides, `ξ` for
  transitions), then the M step above; starts from `--params` (default:
  embedded), stops when the log-likelihood gain per counted dinucleotide is
  below `--tolerance` (default 1e-7 nats) or after `--max-iterations` (100).
  The genome is read once per iteration (not from stdin). The initial
  distribution stays the stationary one (not re-estimated). Sums are folded
  per block, segment and contig in a fixed order: identical for any thread
  count and chunk size. On real sequence, unsupervised EM converges to a
  GC-rich/AT-rich split rather than CpG islands (validation report); it is
  offered for exploration, not as a default.

### 4.4 Wu & Irizarry model (scoping only)
Reference: Wu, Caffo, Jaffee, Irizarry & Feinberg, *Redefining CpG islands using
hidden Markov models*, Biostatistics 11(3):499–514 (2010); Irizarry, Wu &
Feinberg, Mammalian Genome 20:674–680 (2009). Poisson HMM on CpG counts in
16-bp segments, conditional on a smoothed GC content. Scoping document:
`docs/WU_IRIZARRY_SCOPING.md`; not part of M7.

### Validation
Simulation with planted islands (known truth) → per-base sensitivity /
specificity / precision / F1 / MCC and island-level recall/precision for
every detector; agreement with the UCSC tracks on hg38 (expected to differ;
reported, not gated). `scripts/validate_hmm.sh`, `docs/validation/hmm_m7.md`.

---

## 5. Post-processing semantics (shared)

- **Merge** (`--merge-gap G`): left to right, each island joins the group
  before it when `next.start − prev.end ≤ G`. The merged region is rescored by
  the detector over the whole span:
  - `ucsc`: score `cg·cpg + non_cg·(L − 1 − cpg)` (every dinucleotide inside);
    filters length/GC/O/E (`>`) and score `> min_score`.
  - `ggf`, `takai-jones`: no score; GC/O/E criteria and length on the whole
    region (the per-window CpG minimum of `takai-jones` applies to windows only).
  - `cpgcluster`: p-value of `cpg` CpGs over `L` bp with the contig's (or
    genome's) background, as for clusters (§3); passes if `< max_p_value`.
  - `hmm`: no score; the optional filters (§4.2).

  With `--merge-refilter`, a merge whose region fails the filters is not made
  and the island starts a new group. This is the same greedy reading as the
  Takai–Jones join (§2 step 6). Without it every merge is kept.
- **Flanks / clusters**: see DESIGN §7.

---

## 6. `profile` metrics (sliding window)

`--window W --step S --metric gc,obs-exp,cpg-density,cpg-count`.
Interval rule for the value of window `[i, i+W)`, chosen so bedGraph intervals
tile without overlap:
- if `S ≥ W`: report the window itself, `[i, i+W)`;
- otherwise: report the centered step interval `[i + (W−S)/2, i + (W+S)/2)`
  (integer division; first/last intervals extended to the contig edges).

Uses the incremental window engine of §2. TSV output gives the raw window
coordinates instead.

---

## 7. VERIFY log
| item | status | outcome |
|---|---|---|
| UCSC segment variant (RT vs reset) | **resolved** 2026-11-30 | Ruzzo–Tompa: exact match of all 3015 chr21/chr22 islands (both tables); `reset` misses 30 masked / 70 unmasked islands. `rt` default, `reset` kept as option. |
| UCSC length comparison (> vs ≥ 200) | **resolved** 2026-11-30 | `>`: track text "greater than 200 bp"; minimum length in both hg38 tables is 201. |
| UCSC masked/unmasked tables + masking used | **resolved** 2026-11-30 | Both exist. `cpgIslandExt` = hard-masked (`maskOutFa hard`), reproduced by `--mask soft` on UCSC soft-masked FASTA; `cpgIslandExtUnmasked` = unmasked, reproduced by `--mask none`. |
| UCSC GC comparison (≥ vs >) | **resolved** 2026-11-30 | Effectively `>`: all 9 genome-wide segments with GC exactly 50% are absent from both tables (contradicts the track text "50% or greater"). |
| UCSC obs/exp precision | **resolved** 2026-11-30 | UCSC uses single precision, `cpg / ((c·g)/length)`, for both the filter (3 islands at exact ratio 0.6 kept) and the published column. cpgisle deliberately uses the exact ratio instead (decision 2026-11-30). Whole-genome effect: those 3 islands are not reported; `obsExp` differs at the 2nd decimal on 27 of 85,623 rows. All other islands match exactly (`docs/validation/ucsc_m1.md`). |
| `ucsc` writer number formatting | **resolved** 2026-11-30 | `perCpg`/`perGc` = 1 decimal, `obsExp` = 2 decimals, trailing zeros removed (MySQL dump style, e.g. `73`, `1`). UCSC `gcNum` is not the true C+G count but `round(length·perGc/100)` from the rounded `perGc`. cpgisle writes the true count and the exact `obsExp` (no emulation of UCSC artefacts). Verified on all 3015 chr21/chr22 rows. |
| Takai–Jones procedure steps/constants | **resolved** 2026-12-01 | Methods + Fig. 1 legend read on PMC (PMC122594): steps A–J as in §2 (legend has no step F); extra window condition "at least seven CpGs in these 200 bp" (`--min-cpg`, default 7, decision 2026-12-01); joining gap "less than 100 bp" (`--join-gap`, default 100, decision 2026-12-02). Not stated, so cpgisle choices: scan resumes at the untrimmed island end; trimming stops below `W` bp; a joined island that fails the criteria is not joined. O/E is not defined in the paper → the GGF formula (DESIGN §5). |
| Takai–Jones length comparison | **resolved** 2026-12-01 | `≥ 500`: the Results text says "≥ 500 bp"; the Abstract's "greater than 500 bp" is prose (decision 2026-12-01). GC `≥ 55%` and O/E `≥ 0.65` are the same in both. |
| `ggf` comparison operators | **resolved** 2026-11-30 | `≥` 200 bp ("a 200-bp stretch"), `≥` 50% GC ("a C+G content of 50%"), `>` 0.6 O/E ("in excess of 0.6"); wording as quoted in the Takai & Jones 2002 abstract; the 1987 full text is subscription-only. |
| CpGcluster distance definition | **resolved** 2026-11-30 | Hackenberg et al. 2006, eq. 2: `d_i = x_{i+1} − x_i − 1` with `x` the positions of the C's (CGCG → 1). |
| CpGcluster threshold and cluster rule | **resolved** 2026-11-30 | `d_t` = median of the distances "in the chromosome sequence" (per chromosome → default `--stats-scope contig`); the cluster rule is `d_i ≤ d_t` (decision 2026-12-01). The paper is ambiguous at the tie: a cluster grows "while the distances are below `d_t`" but ends "when a distance exceeding `d_t` is found"; `d_i = d_t` is neither. The authors' `CpGcluster.pl` includes the tie, and with `≤` all 5657 chr21/chr22 clusters match it exactly (with `<`: 2787/3056 on chr21, as integer medians make ties frequent). The oracle also confirms per-chromosome statistics (each FASTA file is processed independently). Clusters start and end with a CpG. No length/GC/O/E filter. |
| CpGcluster p-value parameterization | **resolved** 2026-11-30 | Negative binomial, N−1 successes (first CpG is given), `n_f = L − 2N` failures (eq. 4), `p = N_s / n_is` with `n_is` the independent dinucleotides of the sequence (CpGs included, the forced non-CpG after each CpG excluded; eq. 5); p-value = lower-tail CDF at `n_f` (eq. 6); cut-off 1e-5. Eq. 3 as printed has `C(n_f − (N+1) − 1, (N−1) − 1)`, a typo for the standard `C(n_f + (N−1) − 1, (N−1) − 1)` that the text describes. Median of an even-sized list and the treatment of `N` in `n_is` are not stated: cpgisle uses the mean of the two middle values and excludes dinucleotides containing `N`. Checked against `CpGcluster.pl` on chr21/chr22: all p-values agree within its 3-significant-digit output (max relative difference 5e-3). |
| CpGcluster median: rank and start term | **resolved** 2026-12-18 | The paper says "median". cpgisle keeps `d_t` = the interpolated percentile of the CpG distances (§3 step 3; median of an even-sized list = mean of the two middle values). `CpGcluster.pl`, observed in black-box runs only (its source was not read), takes a value one or two ranks above the median and adds the distance from the sequence start to the first CpG (`x_0 + 1`), which is not a distance between CpGs. Neither is adopted (decision 2026-12-18; cpgisle-analyses `docs/DEFECTS.md` entry `cpgcluster-median`). On the hg38 primary chromosomes this makes no difference: all 198 445 clusters match `CpGcluster.pl`. |
| CpGcluster distances across `N` | **resolved** 2026-12-18 | Not stated in the paper. A distance with an `N` between the two CpGs is left out of the percentile list (§3 step 3), with `--stats-scope contig` and `genome` alike, and of the `cpgisle stats` median. Reason: the `N` run of an assembly gap has a conventional length (100 N in danRer11), so a distance across it was never measured. `CpGcluster.pl` also leaves these distances out (observed behaviour). Decision 2026-12-18 (cpgisle-analyses `docs/DEFECTS.md` entry `cpgcluster-n-runs`). Minimal case (tests `n_run_distance_is_left_out_of_the_median`, `cpgcluster_leaves_distances_across_n_out_of_the_median`): distances 5, 8, 5, 8, 30 with 10 N inside the 30 → `d_t` = 6.5 instead of 8. danRer11 chr9 (UCSC bigZips, uppercased): 986 247 distances, 679 across `N`; the median goes from 25 to 24 and the default clusters from 6 585 (0.3.1) to 6 453, the same as `CpGcluster.pl` and as 0.3.1 with `--distance-percentile 49`. hg38 primary chromosomes: unchanged (198 445 clusters); chr21/chr22 against `CpGcluster.pl`: still 5657/5657 exact. |
| CpGcluster joining across `N` | **resolved** 2026-12-18 | Not stated in the paper. Two CpGs with an `N` between them are joined when `d_i ≤ d_t`, like any other pair (decision 2026-12-18). Whatever the unknown bases are, the CpGs on either side remain and the true distances between them can only be shorter, so the cluster rule still holds; an assembly gap of 100 N exceeds `d_t` at the default percentile anyway. The alternative (never join across an `N`) was implemented and measured: it changes 35 clusters on danRer11 (chr9: 6 452 instead of 6 453) and 10 on the hg38 primary chromosomes (198 447 instead of 198 445), all at short `N` runs inside CpG-dense sequence such as the single soft-masked `n` at danRer11 chr9:53,398,264, not at assembly gaps. Joining matches `CpGcluster.pl` (observed behaviour). At a high `--distance-percentile` a cluster can span an assembly gap; this is not special-cased. |
| 2bit version 1 layout (M5) | **resolved** 2026-12-08 | The UCSC FAQ describes only version 0 (all fields 32-bit; "readers should abort" on a higher version). Version 1 (`faToTwoBit -long`) was taken to widen only the index offsets to 64 bits, records unchanged (kent's `twoBit.h` not read: clean-room rule). Black-box check: `faToTwoBit` and `faToTwoBit -long` of `tests/data/genome.fa` and of hg38 read back identically to the FASTA (header version field 0 and 1); our Python 2bit encoder (`make_fixtures.py`) equals `faToTwoBit`'s version-0 output byte for byte. |
| Durbin transition tables | **resolved** 2026-12-09 | The book is not online; four independent reproductions read: MIT 10.555 lecture 2 (2004) and an R-bloggers post (2012) print exactly the tables in §4.1; an ETH Zürich R demo and MIT 7.90J slides (2005, "Durbin et al … pg 50") agree on 31 of 32 cells and print the `+` C→A cell as 0.170 (that row then sums to 1.000). We use the 0.171 of the majority of verbatim copies and normalize rows (difference after normalization: < 0.001 per cell). The MIT 10.555 slide states the source: 48 putative islands from a 60 000-nt human database, maximum-likelihood `a+_st = c+_st / Σ c+_st'`, log-odds in bits (`log2`). No reproduction gives transition probabilities between the `+` and `−` groups or mean lengths (§4.1). |

---

## 8. Island quality measures (`--measures`; M10)

Two optional columns that describe a reported island without changing which
islands are reported. Definitions, evaluation and prototype: cpgisle-analyses
`reports/island-measures.md` (commit e3231df) and
`scripts/measures/measures.py` (our own code). Literature: PRIOR_ART "Island
quality measures". Both are computed on the final islands (after `--merge-gap`)
and only for islands; other features have no value.

### 8.1 `kmer_copies`: k-mer copy number
The median, over all overlapping k-mers of the island, of the number of times
the k-mer occurs in the whole input.

1. **Counted sequences**: every contig of the input, whatever `--contigs`,
   `--contigs-file`, `--exclude-regex` and `--min-contig-length` select for
   detection, except names matching `--kmer-exclude-regex`. Let `L` be the sum
   of their lengths (N included).
2. **k** is the smallest `k ≥ 1` with `4^k ≥ L` (16 for human, mouse and
   zebrafish).
3. **Canonical k-mers**: a k-mer and its reverse complement count as one. With
   A, C, G, T = 0, 1, 2, 3 and the first base most significant, the canonical
   code is the smaller of the two codes. A k-mer that is its own reverse
   complement counts once per position.
4. Case is ignored, also with `--mask soft`: the measure asks how often the
   sequence occurs, and masking would hide the repeats it is meant to find.
   K-mers containing any base other than A, C, G or T are left out, in the
   counts and in the island.
5. For an island `[s, e)`: the counts of the k-mers starting at
   `s ≤ i ≤ e − k`. Every position enters the median, so a k-mer that occurs
   twice in the island enters twice. Even number of values: the mean of the two
   middle ones, so `x.5` is possible.
6. No value if the island has no valid k-mer (e.g. it is shorter than `k`).

An island on a counted contig has a value of at least 1. An island on a contig
left out by `--kmer-exclude-regex` can have a smaller value, down to 0.

Alternative haplotypes and fix patches duplicate primary sequence and inflate
the counts. Everything in the input is counted by default (decision
2026-12-22); for UCSC hg38,
`--kmer-exclude-regex '_(alt|fix|hap\d*)$'` leaves them out, as the prototype
did.

Finding repeats from a genome's own k-mer counts is an established idea:
WindowMasker (Morgulis et al. 2006, *Bioinformatics* 22:134–141) and Red
(Girgis 2015, *BMC Bioinformatics* 16:227). The measure applies it per island.

### 8.2 `flank_contrast`: flank CpG contrast
`log2( (CpG_i / N_i) / ((CpG_f + 0.5) / N_f) )`, with `i` the island and `f`
the 2,000 bp on each side of it, both sides pooled.

- `N_i`, `N_f`: the number of A, C, G and T bases (N left out).
- CpGs are counted inside each of the three intervals (both bases inside); one
  that spans a boundary between island and flank belongs to neither.
- Flanks are clipped at the contig ends and are not cut at neighbouring
  islands.
- No value if `N_f < 500` or `CpG_i = 0`.
- It is computed on the normalized sequence, like all other statistics, so with
  `--mask soft` masked bases count as N.
- It is not derived from `cpg_fraction`, which is `2·CpG / length` with N in the
  length.

It is a column to look at, not a filter: in human and mouse the experimentally
non-methylated islands have the lower contrast for most detectors, in
zebrafish the higher.

### 8.3 Reading the values
From the evaluation against experimentally non-methylated regions (Bio-CAP;
Human Methylation Atlas for hg38), `ucsc`, all islands against those with
`kmer_copies ≤ 5`:

| assembly | precision, all | precision, ≤ 5 | recall, ≤ 5 |
|---|---:|---:|---:|
| hg19 | 0.537 | 0.832 | 0.829 |
| hg38 | 0.410 | 0.725 | 0.943 |
| mm9 | 0.675 | 0.969 | 0.981 |
| danRer7 | 0.163 | 0.456 | 0.827 |

Recall is the share of the labelled islands that are kept. The reference
regions cover a limited set of tissues, so an island outside them is not
necessarily a false one, and these precisions are probably too low. `≤ 1` is
too strict: it drops more than half of the labelled human islands.

These cut-offs are not general. Four more species of the Bio-CAP study were
tested on 2026-12-26 with criteria fixed before the run (cpgisle-analyses
`reports/new-species.md`). The cut-offs 3 and 5 meet them in lizard (anoCar2) and
frog (xenTro3). They fail in chicken (galGal3), where few islands are repeated,
and in platypus (ornAna1), where `≤ 3` loses 20–40% and `≤ 5` 16–31% of the
labelled islands, depending on the detector. Among the islands on which Bio-CAP
could place its reads they still hold in zebrafish and frog, but not in mouse and
lizard, so there the gain can be an effect of the experiment. The measure
therefore describes the sequence (likely a repeat or not), and the filter is one
optional use of it.

`--max-kmer-copies N` keeps the islands with `kmer_copies ≤ N` and drops those
without a value (DESIGN §7.5; decision 2026-12-23, replacing that of 2026-12-22
against a filter option). There is no default cut-off. One learned per run
without labels (a Gaussian mixture) is not better than a fixed one: over five
detectors and hg19, hg38, mm9 and danRer7 it has the higher Matthews correlation
in 6 of 20 cases against `≤ 3` and in 4 of 20 against `≤ 5`, so cpgisle has no
mixture model (cpgisle-analyses `reports/island-measures.md`, commit 5d32337).

### Validation (M10)
`scripts/validate_measures.sh`: hg38, `ucsc`, against the prototype's table for
every island on the primary chromosomes, both measures. Reference rows
(0-based half-open, `k` = 16, `_alt` and `_fix` left out, 2 948 609 696 k-mers
counted):

| island | `kmer_copies` | `flank_contrast` |
|---|---:|---:|
| chr1:10468–11240 | 11 | 3.11277 (`N_f` = 2468) |
| chr19:290594–292249 | 2 | 2.16453 |
| chr21:5046712–5046986 | 30482 | 1.69783 |
| chr21:5153931–5155120 | 2 | 2.70481 |
| chr21:5301107–5301388 | 22886.5 | 3.48558 |
