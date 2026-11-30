# cpgisle — Benchmarks

Reproduce: `cargo bench -p cpgisle-core` (inner loops) and
`scripts/bench_genome.sh` (whole genome; needs `scripts/fetch_validation_data.sh
genome` and `hyperfine`).

## M2 — 2026-11-30

Machine: Intel Core Ultra 7 255H (16 cores: 6 P + 8 E + 2 LP-E), 30 GB RAM,
Linux 6.17, NVMe; files in the page cache. rustc 1.100.1, release profile
(`lto = "thin"`, `codegen-units = 1`). Input: UCSC `hg38.fa.gz` (455 contigs,
3.1 Gb; 938 MB compressed, 3.27 GB uncompressed). Command:
`cpgisle detect ucsc -q -t T <input> -o /dev/null` (default parameters,
55,147 islands). hyperfine, 1 warm-up + 3 runs; σ ≤ 0.1 s.

### Wall time

| threads | `hg38.fa` (s) | speed-up | `hg38.fa.gz` (s) | speed-up |
|---:|---:|---:|---:|---:|
| 1 | 14.23 | 1.0× | 20.13 | 1.0× |
| 2 | 8.32 | 1.7× | 17.97 | 1.1× |
| 4 | 5.73 | 2.5× | 17.02 | 1.2× |
| 8 | 5.29 | 2.7× | 16.92 | 1.2× |
| 16 | 5.28 | 2.7× | 16.98 | 1.2× |
| reader only ¹ | 4.82 | | 16.39 | |

¹ `--contigs none_such`: reads, parses and discards every record; no detection.

For comparison, M1 (single-threaded, normalization in the reader, slower
normalization loop) took ~35 s on `hg38.fa.gz`.

**Sequential input is reader-bound.** From 4 threads on, detection is fully
hidden behind the single reader thread: wall time ≈ reader-only time. With gzip,
decompression dominates (single-threaded `flate2`/`miniz_oxide`). Ways to go
further, not needed for the targets:
- a faster gzip backend (`flate2` with `zlib-rs`: 16.9 s → 12.4 s at 8 threads,
  measured; needs a direct `flate2` dependency, not yet approved);
- parallel decompression of bgzip / random-access inputs (FASTA + `.fai`, 2bit)
  with largest-first scheduling (M5, DESIGN §8.2);
- a faster FASTA line parser (the plain-FASTA reader runs at ~680 MB/s).

### Peak memory (RSS)

| threads | `hg38.fa` (MB) | `hg38.fa.gz` (MB) |
|---:|---:|---:|
| 1 | 784 | 533 |
| 2 | 885 | 534 |
| 4 | 1020 | 530 |
| 8 | 1039 | 583 |
| 16 | 1046 | 539 |

Bounded as designed: at most `threads + 2` sequences are resident (one per
worker, one queued, one being read); chr1 is 248 Mb, so the bound is
≈ (threads + 2) × 250 MB. Actual use is far lower because the reader, not the
workers, sets the pace — workers are mostly idle, waiting for the next contig.

### Determinism

`-f tsv` output on whole hg38 is byte-identical at 1, 2, 4, 8 and 16 threads
(`scripts/bench_genome.sh`).

### Inner loops (`cargo bench -p cpgisle-core`, 10 Mb synthetic sequence)

| benchmark | time | throughput |
|---|---:|---:|
| `normalize` (soft mask, LUT) | 12.2 ms | 782 MiB/s |
| `ucsc_detect` (scores + Ruzzo–Tompa + filters) | 21.8–24.5 ms | 390–437 MiB/s |

`normalize` was 33.5 ms (285 MiB/s) before keeping its counters in registers
(M2).

### DESIGN §14 targets

| target | result |
|---|---|
| UCSC mode, hg38 uncompressed FASTA, 8 threads: ≤ 60 s | **5.3 s** ✓ |
| Peak RSS ≈ (threads + 2) × largest contig (≈ 3 GB at 8 threads) | **1.04 GB** ✓ |
| ≥ 5× speed-up at 8 threads on random-access input (LPT) | n/a until M5 (random-access readers); sequential input is reader-bound at 2.7× |

Revised targets (DESIGN §14): keep ≤ 60 s as the hard limit; add "sequential
input: wall time within 15% of reader-only time at ≥ 4 threads" (met: 5.29 vs
4.82 s, 16.92 vs 16.39 s).
