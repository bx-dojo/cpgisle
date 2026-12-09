# M3 validation — `cpgcluster` vs the authors' CpGcluster.pl

Date: 2026-12-01 · cpgisle `feature/m3-detectors` · default parameters
(`detect cpgcluster`: median distance per contig, `d_i ≤ d_t`, p-value < 1e-5).

Reproduce:
```bash
scripts/fetch_validation_data.sh       # chr21, chr22
scripts/validate_cpgcluster.sh         # clones and runs CpGcluster.pl (needs perl, git)
```

## Oracle
`CpGcluster.pl` 2.0 (11/30/11) from github.com/bioinfoUGR/cpgcluster, by the
authors of Hackenberg et al. 2006. Used as a black box only (run, never read):
`perl CpGcluster.pl <dir> 50 1E-5`, one uppercased FASTA per chromosome.
Running chr21 and chr22 from one directory gives the same tables as running each
alone: the oracle uses per-chromosome statistics (cpgisle `--stats-scope contig`).

## Results: hg38 chr21 + chr22

| chrom | cpgisle | CpGcluster.pl | exact coordinates | only cpgisle | only CpGcluster.pl |
|---|---|---|---|---|---|
| chr21 | 3056 | 3056 | 3056 | 0 | 0 |
| chr22 | 2601 | 2601 | 2601 | 0 | 0 |
| **total** | 5657 | 5657 | 5657 | 0 | 0 |

- CpG count identical for 5657/5657 clusters.
- p-value relative difference: median 6.3e-4, max 5.0e-3. The oracle prints 3
  significant digits, so its rounding error alone is up to 5e-3.

## Resolved by this comparison
- **Tie at the threshold.** The paper extends a cluster "while the distances are
  below `d_t`" and ends it "when a distance exceeding `d_t` is found", leaving
  `d_i = d_t` open. CpG distances are integers and chr21's median is exactly 35,
  so ties are frequent: with strict `<`, only 2787 of 3056 chr21 clusters
  matched. cpgisle uses `≤` (decision 2026-12-01, ALGORITHMS §7).
- **Statistics scope**: per chromosome, as the paper says.

## Oracle quirk (not reproduced)
The oracle's log swaps two labels: its "Length" (chr21: 40,088,619) is the
number of non-N bases and its "Length without Ns" (46,709,983) is the full
length (cf. `cpgisle stats`: `length` 46,709,983, `acgt` 40,088,619). Its GC
content (40.938%) and CpG count (462,299) equal `cpgisle stats`. The clusters
and p-values are not affected.
