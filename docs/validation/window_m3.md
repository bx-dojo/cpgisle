# M3 validation — window detectors (`ggf`, `takai-jones`)

Date: 2026-12-01 · cpgisle `feature/m3-detectors` · default parameters · hg38 chr21
(uppercased, so soft-masking plays no role).

Reproduce:
```bash
scripts/fetch_validation_data.sh
EMBOSS_BIN=/path/to/emboss/bin scripts/validate_window.sh     # [CHROM], default chr21
```

## Oracles
Run as black boxes only (clean-room rule); their documentation was read, not their code.
- **EMBOSS `newcpgreport` 6.6.0.0**: `-window 200 -shift 1 -minlen 200 -minoe 0.6 -minpc 50`.
  Its documentation describes values averaged "over an average of 10 windows",
  which is not the GGF definition (single 200-bp windows), so identical
  coordinates are not expected.
- **marceelrf/cpg 0.3.1** (MIT, release binary), `finder --criteria gardiner|takai`.
  Its README describes a seed-and-extend scan "in windows of `min_length`"; the
  `takai` preset applies the Takai–Jones thresholds but not the paper's stepwise
  procedure, the seven-CpG window condition, or the < 100 bp joining.
- **UCSC `cpgIslandExtUnmasked`** (running score, different method), as a reference point.

`ggf` and `takai-jones` themselves are verified against brute-force
implementations of ALGORITHMS §2 by property tests; this report shows how they
relate to other tools on real data.

## Results (chr21)
"A hit by B" = share of A's islands that overlap at least one of B's.

| comparison | n A | n B | exact | A hit by B | B hit by A | bp Jaccard |
|---|---|---|---|---|---|---|
| ggf (A) vs EMBOSS newcpgreport (B) | 5886 | 2022 | 0 | 31.1% | 99.8% | 0.347 |
| ggf with >50% GC, >200 bp (A) vs EMBOSS (B) | 5672 | 2022 | 0 | 32.3% | 99.5% | 0.357 |
| ggf (A) vs marceelrf/cpg gardiner (B) | 5886 | 6907 | 142 | 100.0% | 99.9% | 0.698 |
| takai-jones (A) vs marceelrf/cpg takai (B) | 365 | 729 | 0 | 99.7% | 68.3% | 0.464 |
| takai-jones --min-cpg 0 (A) vs marceelrf/cpg takai (B) | 368 | 729 | 0 | 99.7% | 68.9% | 0.467 |
| ggf (A) vs UCSC unmasked (B) | 5886 | 754 | 0 | 14.8% | 99.7% | 0.230 |
| takai-jones (A) vs UCSC unmasked (B) | 365 | 754 | 0 | 95.9% | 39.5% | 0.549 |
| EMBOSS (A) vs UCSC unmasked (B) | 2022 | 754 | 1 | 45.5% | 92.7% | 0.511 |
| marceelrf/cpg takai (A) vs UCSC unmasked (B) | 729 | 754 | 0 | 83.8% | 56.9% | 0.447 |

### `takai-jones --join-gap` sweep (chr21)

The join rule (ALGORITHMS §2 step 6) is a cpgisle reading of the paper, so its
gap is an option. `0` disables joining; `100` is the default and the published
value.

| comparison | n A | n B | exact | A hit by B | B hit by A | bp Jaccard |
|---|---|---|---|---|---|---|
| join-gap 0 vs UCSC | 344 | 754 | 0 | 97.7% | 35.7% | 0.493 |
| join-gap 50 vs UCSC | 360 | 754 | 0 | 95.6% | 38.5% | 0.541 |
| join-gap 100 vs UCSC | 365 | 754 | 0 | 95.9% | 39.5% | 0.549 |
| join-gap 200 vs UCSC | 347 | 754 | 0 | 95.7% | 39.9% | 0.559 |
| join-gap 500 vs UCSC | 336 | 754 | 0 | 95.8% | 40.5% | 0.563 |

Joining lets short neighbours reach 500 bp (0 → 100: +21 islands) and, at larger
gaps, merges islands (100 → 500: −29). Agreement with UCSC changes little.
Reproduce with `JOIN_GAPS="0 50 100 200 500" scripts/validate_window.sh`.

## Reading
- **`ggf` ⊇ EMBOSS**: 99.8% of EMBOSS islands lie inside `ggf` islands. EMBOSS's
  10-window averaging is stricter, so it reports fewer, shorter islands. Matching
  EMBOSS's comparisons (`>` 50% GC, `>` 200 bp) changes little.
- **`ggf` ≈ marceelrf/cpg `gardiner`** in location (100% / 99.9% mutual hits);
  marceelrf splits regions into more, adjacent pieces (6907 vs 5886).
- **`takai-jones` vs marceelrf/cpg `takai`**: 99.7% of our islands are found by it.
  Of its 231 islands we don't report, 210 are found by `takai-jones` but end up
  shorter than 500 bp: the paper's step back (E) and trim (H) give tighter
  boundaries than marceelrf's 500-bp seeds, which make every island ≥ 500 bp by
  construction. 16 more contain no 200-bp window with seven CpGs.
- **Specificity**: 95.9% of `takai-jones` islands overlap a UCSC island, against
  14.8% for `ggf`: the 1987 criteria pick up many Alu repeats, which is why
  Takai & Jones tightened them.

No difference points to an error in `ggf` or `takai-jones`; every difference
follows from a documented difference in procedure.
