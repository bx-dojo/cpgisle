# cpgisle — Algorithm specifications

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

## 1. `ucsc` — running score / maximal scoring segments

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
`[p, q+2)` — islands start with `C` and end with `G`.

Optional `--min-score T` (default 0 → any positive segment) drops segments with
total score ≤ T before filtering.

**[VERIFY]** Whether the UCSC result corresponds to the Ruzzo–Tompa set or to a
simpler "reset when running sum ≤ 0, recurse into spans above threshold" variant.
Decide empirically in M1 by comparing both variants against hg38 `cpgIslandExt`
on chr21/chr22; keep the closer one as default and the other as
`--segment-mode <rt|reset>` if differences are material.

### Filter (defaults; all configurable)
- `L > 200` **[VERIFY ">" vs "≥" against downloaded track: min length present]**
- `GC ≥ 0.50`
- `O/E_ggf > 0.6`

Score reported: segment score.

### Validation (M1 acceptance)
Compare to UCSC hg38 `cpgIslandExt` (masked) and `cpgIslandExtUnmasked`
**[VERIFY both tables exist and which sequence masking produced each]** on chr21
and chr22:
- ≥ 95% of UCSC islands have a cpgisle island with reciprocal overlap ≥ 0.9, and
  vice versa; target exact match; document every systematic difference.

---

## 2. `window` — threshold / sliding window

Thresholds originate from Gardiner-Garden & Frommer (1987) and were revised by
Takai & Jones (PNAS 2002). Two procedures share one incremental window engine.

### Incremental window engine
Window `[i, i+W)`, step 1. Maintain `C`, `G`, `CpG` in O(1) per step: when sliding,
remove base `s[i]` (and a CpG at `i` if `s[i..i+2]=CG`), add base `s[i+W]` (and a
CpG at `i+W-1` if `s[i+W-1..i+W+1]=CG`). Unit-test against brute-force recount.

### Mode `union` (EMBOSS-like; default for `--preset ggf`)
1. Mark every window that passes `GC ⋈ min_gc` and `O/E ⋈ min_oe`.
2. Union overlapping/adjacent passing windows into regions.
3. Keep regions with `L ⋈ min_length`. Islands are *not* re-evaluated as a whole
   unless `--reevaluate` is set (then trim ends 1 bp at a time until the whole
   region passes, drop if it falls below min length).

(`⋈` is `>` or `≥` per preset.)

### Mode `takai-jones`
Procedure as described in Takai & Jones 2002 **[VERIFY every step and constant]**:
1. Place a 200-bp window at the sequence start.
2. Slide 1 bp at a time until the window meets the criteria.
3. Jump the window by its length (200 bp) repeatedly while the new window meets
   the criteria.
4. When it fails, slide back 1 bp at a time until it meets the criteria; the island
   spans from the first passing window to the end of this window.
5. Evaluate the whole island; while it fails, trim 1 bp from both ends.
6. Continue the scan after the island end.
7. Merge islands separated by < 100 bp; re-evaluate the merged island
   (keep merge only if it passes).
8. Keep islands with `L ≥ 500`.

### Presets
| preset | W | min_length | min_gc | min_oe | comparisons | mode |
|---|---|---|---|---|---|---|
| `ggf` | 200 | 200 | 0.50 | 0.60 | `>` gc, `>` o/e, `≥` length **[VERIFY]** | union |
| `takai-jones` | 200 | 500 | 0.55 | 0.65 | `≥` all | takai-jones |

Any explicit `--min-*`/`--window` flag overrides the preset value.

### Validation (M3)
Black-box comparison against EMBOSS `newcpgreport` (with matching parameters) and
`marceelrf/cpg` (`--criteria takai`) on fixtures and chr21.

---

## 3. `cpgcluster` — distance-based clustering

Reference: Hackenberg et al., *CpGcluster: a distance-based algorithm for CpG-island
detection*, BMC Bioinformatics 7:446 (2006). Key properties: the only search
parameter is the distance between consecutive CpGs; predicted islands start and
end with a CpG; statistical significance per cluster; integer arithmetic for the
clustering step.

### Steps
1. Positions of all CpGs `c_1 < c_2 < … < c_m` (per contig).
2. Distances `d_j = c_{j+1} − c_j` **[VERIFY: paper may define distance as
   `c_{j+1} − c_j − 1` or between G and C; the threshold must use the same
   definition]**.
3. Threshold `d_T` = `P`-th percentile of the distance distribution
   (`--distance-percentile`, default 50 = median). Scope: whole genome (default,
   needs `GenomeStats` pre-pass, using `DistanceHistogram`) or per contig
   (`--stats-scope contig`).
4. Clusters = maximal runs of consecutive CpGs with every `d_j ≤ d_T`; at least
   2 CpGs. Cluster region = `[c_first, c_last + 2)`.
5. p-value: probability under a background where each position starts a CpG with
   probability `p = CpG_total / L_total` (same scope as step 3) of observing at
   least `N` CpGs within the cluster length. Proposed form: number of failures
   before the `N`-th success ~ NegativeBinomial(`N`, `p`);
   `p_value = P(F ≤ L − N) = I_p(N, L − N + 1)` (regularized incomplete beta,
   via `statrs`). **[VERIFY exact parameterization in the paper's Methods —
   N vs N−1 successes, and L vs L−2N trials]**. Compute in log-space; report
   `score = −log10(p_value)`.
6. Keep clusters with `p_value ≤ --max-p-value` (default `1e-5`). Optional
   additional filters `--min-length/--min-gc/--min-obs-exp` (off by default).

`chunk_overlap()`: safe with overlap = a few × `d_T` *only if* stats scope is
fixed beforehand (genome scope). Implement in M6.

### Validation (M3)
CpGislandDB (bioinfo2.ugr.es/CpGislandDB) publishes CpGcluster predictions for
hg38 → compare with reciprocal overlap; investigate differences to settle the
[VERIFY] items.

---

## 4. `hmm` — hidden Markov models (M7)

### 4.1 Durbin-style model, two-state formulation (M7 core)
Reference: Durbin, Eddy, Krogh & Mitchison, *Biological Sequence Analysis* (1998),
ch. 3 (CpG island Markov chains / 8-state HMM).

Equivalent compact form: hidden state `z_i ∈ {island, background}`; observation
model is a **first-order Markov chain per state**: `P(s_i | s_{i−1}, z_i)` from a
4×4 table `A_island` / `A_background`. This is the textbook 8-state model with
deterministic emissions collapsed to 2 states.

Default tables (rows = previous base A,C,G,T; columns = next base A,C,G,T)
**[VERIFY against Durbin et al. Table 3.1]**:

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

Transitions: `P(stay island) = 1 − 1/mean_island_len`,
`P(stay background) = 1 − 1/mean_background_len`; defaults to be tuned on
simulation + hg38 (start: 1 000 and 100 000) **[OPEN]**.

`N` handling: an observation involving `N` (either `s_{i−1}` or `s_i`) is treated
as missing — emission probability 1 in both states. Runs of N longer than
`--hmm-break-n` (default 1 000) split the sequence into independent segments.

Parameters are loadable from TOML (`--hmm-params`); the default set is embedded.

### 4.2 Decoding
- `viterbi` (default): log-space; backpointers stored as 1 bit per state per
  position (2 bits/position → ~62 MB for chr1).
- `posterior`: forward–backward with per-position scaling. Memory: checkpointing
  (store forward vectors every √n positions, recompute blocks) or rely on M6
  chunking with overlap; produces a `ScoreTrack` (posterior P(island)), written
  as bedGraph with `--track`.
- Islands = maximal runs of island state (viterbi) or posterior ≥ `--hmm-min-post`
  (default 0.5); then optional `--min-length/--min-gc/--min-obs-exp` filters.
  `score` = mean posterior over the island (posterior mode) or log-odds (viterbi).

### 4.3 Fitting (M7 optional)
- Supervised: `cpgisle hmm-fit --genome G --islands I.bed` counts dinucleotide
  transitions inside/outside the given islands → TOML parameter file.
- Unsupervised Baum–Welch: stretch goal.

### 4.4 Wu & Irizarry model (stretch / research)
Reference: Wu, Caffo, Jaffee, Irizarry & Feinberg, *Redefining CpG islands using
hidden Markov models*, Biostatistics 11(3):499–514 (2010); Irizarry, Wu &
Feinberg, Mammalian Genome (2009). Summarizes evidence for CGI status as
probability scores and is designed to generalize across species (including
non-vertebrates). Requires reading the papers' model specification in detail
before planning; not part of v1/M7 core.

### Validation
Simulation with planted islands (known truth) → per-base sensitivity/specificity;
overlap statistics vs UCSC track on hg38 (expected to differ; report, don't gate).

---

## 5. Post-processing semantics (shared)

- **Merge** (`--merge-gap G`): union islands with `gap ≤ G`. With
  `--merge-refilter`, merged islands must still pass the active detector's
  acceptance filters (`ucsc`: GC/OE/length; `window`: preset thresholds;
  `cpgcluster`: p-value recomputed on the merged region; `hmm`: optional filters);
  failing merges revert to the original islands.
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
| UCSC segment variant (RT vs reset) | open | |
| UCSC length comparison (> vs ≥ 200) | open | |
| UCSC masked/unmasked tables + masking used | open | |
| `ucsc` writer number formatting | open | |
| Takai–Jones procedure steps/constants | open | |
| GGF preset comparison operators | open | |
| CpGcluster distance definition | open | |
| CpGcluster p-value parameterization | open | |
| Durbin transition tables | open | |
