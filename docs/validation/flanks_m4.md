# M4 validation — shores, shelves and open sea

Acceptance (MILESTONES M4): cpgisle flanks for the UCSC hg38 islands equal the
common bedtools recipe, compared as merged intervals.

```
shores   = slop(W1)      | merge | subtract islands
shelves  = slop(W1 + W2) | merge | subtract slop(W1)
open sea = complement(slop(W1 + W2))
```

Reproduce: `scripts/validate_flanks.sh` (needs `scripts/fetch_validation_data.sh`).
It runs `cpgisle annotate --chrom-sizes` and compares its `--prefix` output with
`scripts/check_flank_recipe.py`, an independent Python implementation of the
recipe, and with bedtools itself.

## Data

- Islands: UCSC `cpgIslandExt` (hg38), columns 2–4. The table has 32,038
  islands; 1,561 of them lie on 170 fix/alt patch contigs that are not in
  `hg38.fa`, so 30,477 islands on the genome's contigs are used. (With all of
  them, `annotate` stops with "islands on 170 contigs (…) not listed in
  hg38.sizes", as intended.)
- Contig sizes: `cpgisle stats hg38.fa` (455 contigs).

## Results (2026-12-02)

Python implementation of the recipe, default widths (shore 2000 bp, shelf 2000 bp):

| kind | merged intervals (cpgisle = recipe) | bp (cpgisle = recipe) | identical |
|---|---|---|---|
| shores | 55,165 | 108,323,912 | yes |
| shelves | 46,345 | 92,126,675 | yes |
| open sea | 22,076 | 2,985,225,119 | yes |

With shore 1000 bp and shelf 3000 bp: shores 57,382 intervals / 56,957,565 bp,
shelves 48,576 / 143,493,022 bp, open sea 22,076 / 2,985,225,119 bp; all
identical.

cpgisle's merged flanks coincide with its own features (no two features of a
kind touch), so the feature counts equal the merged-interval counts above.

**bedtools:** pending. Running the script downloads the bedtools 2.31.1
static release binary when bedtools is not on `PATH`; that step needs the
user's approval.

## Performance (hg38, 16 logical cores)

| run | wall time | peak RSS |
|---|---|---|
| `annotate --chrom-sizes`, shores + shelves + open sea | 0.10 s | 11 MB |
| `annotate --genome hg38.fa -t 8`, + clusters (1 kb), statistics for 155,933 features | 4.9 s | 0.94 GB |
| same, `-t 1` | 9.9 s | 0.81 GB |

The `-t 1` and `-t 8` outputs are byte-identical.
