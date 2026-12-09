# M6 validation — intra-contig chunking

Acceptance (MILESTONES M6): byte-identical output for all chunk sizes tested;
measurable wall-time improvement on hg38 at ≥ 8 threads. Design: DESIGN §8.4;
correctness arguments: ALGORITHMS §1–§3 ("Chunking").

Reproduce: `scripts/validate_chunking.sh` (needs the inputs built by
`scripts/validate_formats.sh`). Machine and build as in `docs/BENCHMARKS.md`.

## Synthetic and adversarial sequences

- Property tests (`cargo test`) compare chunked with whole-contig results at
  chunk sizes 1–64 on random mosaics of CpG-rich, CpG-poor and `N` blocks, so
  islands cross every piece boundary and many are longer than a piece:
  `ucsc` (both segment procedures, any non-CpG score), `ggf` (with and
  without `--reevaluate`), `takai-jones` (the reconciled steps and the final
  islands), `cpgcluster` (background counts and islands), composition and
  contig statistics, normalization, `profile`, and the per-feature statistics
  of the pipeline. A separate test checks that the `ucsc` cut points are
  exactly the first and last new minima of each piece.
- Each reconciliation rule was broken on purpose once (`ucsc` cut condition
  and both bounds of the kept islands; the `takai-jones` re-scan and sync
  rule; the `cpgcluster` boundary join and boundary distance); every
  mutation made the property tests fail.
- End to end (`output_is_identical_across_chunk_sizes`): every detector
  (with shores, shelves, open sea and clusters) and `profile`, at
  `--chunk-size` 0, 1, 7, 100 and 4096, on FASTA + `.fai`, bgzip + `.gzi`,
  2bit, bzip2, and a 60 kb genome-like sequence read sequentially and with
  random access.
- Reading in pieces reports the same stale-index errors as reading whole
  contigs (`input::fai` tests).

## hg38 (2026-12-08)

All runs `-t 16`, `--chunk-size` 0, 10 000 000, 1 000 003 and 100 003, with
`--shores --shelves --open-sea --cluster-gap 1000 -f tsv`:

| run | identical for all chunk sizes |
|---|---|
| `ucsc --mask soft` | yes |
| `ucsc` (unmasked) | yes |
| `ucsc --mask soft --segment-mode reset` | yes |
| `ggf --mask soft` | yes |
| `ggf --mask soft --reevaluate` | yes |
| `takai-jones --mask soft` | yes |
| `cpgcluster --mask soft` | yes |
| `cpgcluster --mask soft --stats-scope genome` | yes |
| `ucsc --mask soft --merge-gap 500 --merge-refilter` | yes |
| `profile` (all metrics) | yes |

Also identical: bgzip + `.gzi` and 2bit input with the default chunk size vs
FASTA with `--chunk-size 0`; `stats` at 1 vs 16 threads; and `profile -o
….tsv.gz` at 1 vs 16 threads (byte-identical bgzip files, `bgzip -t` ok).
Outputs at `--chunk-size 0` equal the M5 (`develop`) outputs for all four
detectors.

## Wall time

`detect ucsc --mask soft`, hg38: 2.55 → 2.07 s at 8 threads and 1.88 →
1.45 s at 16 threads (`--chunk-size 0` → default), vs 2.38 / 1.77 s in M5.
Full table and `profile` timings: `docs/BENCHMARKS.md` (M6).
