# M1 validation — `ucsc` mode vs UCSC hg38 CpG island tracks

Date: 2026-11-30 · cpgisle 0.1.0 (M1, single-threaded) · default parameters
(`detect ucsc`: +17/−1, Ruzzo–Tompa segments, length > 200, GC > 0.5, exact obs/exp > 0.6).

Reproduce:
```bash
scripts/fetch_validation_data.sh            # chr21, chr22, both UCSC tables
scripts/validate_ucsc.sh                    # M1 acceptance (chr21 + chr22)
scripts/fetch_validation_data.sh genome     # hg38.fa.gz (~1 GB)
scripts/validate_ucsc.sh genome             # whole genome
```

## Data
- Sequence: UCSC `goldenPath/hg38/chromosomes/chr{21,22}.fa.gz` and
  `bigZips/hg38.fa.gz` (455 contigs), soft-masked (RepeatMasker + TRF in lowercase).
- Truth: `goldenPath/hg38/database/cpgIslandExt.txt.gz` (32,038 rows, table
  updated 2022-10-18) and `cpgIslandExtUnmasked.txt.gz` (55,149 rows).
- Per the track descriptions, `cpgIslandExt` is computed on hard-masked sequence
  (`maskOutFa hard`) and `cpgIslandExtUnmasked` on unmasked sequence. cpgisle
  reproduces them with `--mask soft` and `--mask none` respectively.

## Results

### Acceptance set: chr21 + chr22

| comparison | cpgisle | UCSC | exact coordinates | RO ≥ 0.9 (both directions) |
|---|---|---|---|---|
| `--mask soft` vs `cpgIslandExt` | 1183 | 1183 | 1183 (100%) | 100% / 100% |
| `--mask none` vs `cpgIslandExtUnmasked` | 1832 | 1832 | 1832 (100%) | 100% / 100% |

**M1 acceptance (≥ 95% reciprocal overlap ≥ 0.9, target exact) is met: exact.**

### Whole genome (hg38.fa.gz)

| comparison | cpgisle | UCSC | exact coordinates | only cpgisle | only UCSC |
|---|---|---|---|---|---|
| `--mask soft` vs `cpgIslandExt` | 30,476 | 32,038 | 30,476 | 0 | 1,562 ¹ ² |
| `--mask none` vs `cpgIslandExtUnmasked` | 55,147 | 55,149 | 55,147 | 0 | 2 ² |

¹ All 1,561 are on 169 patch contigs (`*_fix`, `*_alt` from later hg38 patch
releases) that are in the 2022 `cpgIslandExt` table but not in
`bigZips/hg38.fa.gz`.

² The 3 islands with an obs/exp of exactly 0.6 (chr12:9569741-9570065 masked;
chr4:36374934-36375393 and chr5:56397816-56398065 unmasked). They fail
"obs/exp > 0.6"; UCSC keeps them only because it evaluates the ratio in single
precision (finding 4). With that single-precision filter emulated (as in the
first M1 build) the match was exact on every contig present in the input
(30,477 / 30,477 and 55,149 / 55,149); cpgisle deliberately does not emulate it.

Runtime: ~35 s per whole-genome pass (single thread, gzip input, release build).

### Columns (`-f ucsc`) on exactly matching islands

| column | identical |
|---|---|
| bin, chrom, chromStart, chromEnd, name, length, cpgNum | 100% |
| perCpg, perGc | 100% |
| obsExp | 30,472 / 30,476 (masked), 55,124 / 55,147 (unmasked) — 2nd decimal, see finding 4 |
| gcNum | 92.8% (masked), 95.2% (unmasked) — see finding 6 |

## Findings (recorded in ALGORITHMS §7)

1. **Segments are the Ruzzo–Tompa maximal scoring subsequences.** The `reset`
   variant (`--segment-mode reset`) misses 30 / 1183 (masked) and 70 / 1832
   (unmasked) chr21/22 islands — the tails after a running-sum peak.
2. **Length is strictly > 200** (shortest UCSC island: 201 bp).
3. **GC is effectively strictly > 50%**, although the track text says "50% or
   greater": genome-wide, all 9 candidate segments with GC exactly 50% (6 masked,
   3 unmasked; e.g. chr19:324016-324218, 101 C+G in 202 bp) are absent from the
   UCSC tables, while segments just above 50% are present.
4. **UCSC evaluates obs/exp in single precision** as `cpg / ((c·g)/length)`:
   - the published `obsExp` values match this exactly (e.g. chr22:32443223-32443459,
     exact ratio 0.885, published `0.88`);
   - the filter uses the same value: three islands with an exact ratio of 0.6
     (chr12:9569741, chr4:36374934, chr5:56397816) are kept by UCSC because
     0.6 in single precision is 0.6000000238 > 0.6.

   cpgisle uses the exact ratio (correctly rounded double) for both the filter
   and the column, by decision: reproduce the method, not other tools'
   numerical artefacts. Effect: the 3 islands above are not reported and
   `obsExp` differs at the 2nd decimal on 27 rows (e.g. 0.89 vs UCSC 0.88).
5. **Number format**: `perCpg`/`perGc` 1 decimal, `obsExp` 2 decimals, trailing
   zeros removed (`73`, `1`), as printed by the MySQL dumps.
6. **`gcNum` in UCSC is not the C+G count.** It equals `round(length × perGc / 100)`
   computed from the already-rounded 1-decimal `perGc` (32,016 / 32,038 and
   55,117 / 55,149 rows; the rest are .5 ties). cpgisle writes the true C+G
   count, so `gcNum` differs on ~5–7% of rows, usually by ±1 (up to ±16 on very
   long islands, e.g. chr21:8204753-8260898: 34401 vs 34417). `perGc` agrees on
   every row because both round to the same 1-decimal value.
7. In the masked table, `length` includes the hard-masked N bases while
   `cpgNum`/`gcNum` exclude them — the same convention as cpgisle (DESIGN §4).
