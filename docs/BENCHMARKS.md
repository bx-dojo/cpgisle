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
| ≥ 5× speed-up at 8 threads on random-access input (LPT) | **7.5×** (M5), **8.7×** with chunking (M6, see below) ✓; sequential input is reader-bound at 2.7× |

Revised targets (DESIGN §14): keep ≤ 60 s as the hard limit; add "sequential
input: wall time within 15% of reader-only time at ≥ 4 threads" (met: 5.29 vs
4.82 s, 16.92 vs 16.39 s).

## M5 — 2026-12-08: random-access input (LPT)

Same machine and build as M2. Command:
`cpgisle detect ucsc --mask soft -q -t T hg38.fa -o out.bed`, where `hg38.fa`
has a samtools `.fai`. Single runs (`/usr/bin/time`, from
`scripts/validate_formats.sh`). Outputs are byte-identical at every thread
count.

| threads | wall time (s) | speed-up | peak RSS (MB) |
|---:|---:|---:|---:|
| 1 | 17.92 | 1.0× | 247 |
| 2 | 8.96 | 2.0× | 482 |
| 4 | 4.47 | 4.0× | 860 |
| 8 | 2.38 | 7.5× | 1509 |
| 16 | 1.77 | 10.1× | 2491 |

With random access there is no reader thread. Each worker reads its own
contig, and contigs are started largest first, so the M2 reader bound
(5.3 s at 8 threads) is gone. At 16 threads, chr1 (~1.4 s alone) sets most of
the wall time; M6 (intra-contig chunking) removes that floor. Peak RSS stays
under the (threads + 2) × largest-contig bound.

Other inputs at 8 threads (with `--shores --shelves -f tsv`): bgzip + `.gzi`
takes 3.96 s, 2bit 2.59 s, stdin 5.40 s, and plain gzip 13.19 s
(`docs/validation/formats_m5.md`).

## M6 — 2026-12-08: intra-contig chunking

Same machine and command as M5, from `scripts/validate_chunking.sh` (single
runs, `/usr/bin/time`; the desktop was in use, so expect ±5%). Outputs are
byte-identical between the two columns and at every thread count.

| threads | `--chunk-size 0` (s) | default 10 Mb (s) | speed-up vs M5 1 thread | peak RSS, default (MB) |
|---:|---:|---:|---:|---:|
| 1 | 18.85 | 14.78 | 1.2× | 243 |
| 2 | 9.44 | 7.50 | 2.4× | 474 |
| 4 | 4.77 | 3.79 | 4.7× | 847 |
| 8 | 2.55 | 2.07 | 8.7× | 1488 |
| 16 | 1.88 | 1.45 | 12.4× | 2224 |

With chunking, the big contigs are split across idle workers (chr1 alone:
0.19 s at 16 threads, vs 1.37 s single-threaded on M5), so the M5 chr1 floor
is gone. Chunking also helps on one thread: each 10 Mb piece is read,
normalized and scanned while it is in cache. With `--chunk-size 0` the code
path is the whole-contig one; it is about 5% slower than M5 on one thread
(18.85 vs 17.92 s), unexplained so far and not the default.

Other detectors at 16 threads (`--chunk-size 0` / default): `ggf`
3.10 / 3.12 s, `takai-jones` 2.71 / 2.17 s, `cpgcluster` 1.29 / 1.21 s.
(M6 also fixed a missed inlining of the window scan; `ggf` was 3.8 s on M5.)

`profile` on all of hg38 (15.5 M windows, 200/200, 8 threads), now that the
workers render the text and bgzip blocks are compressed in parallel:

| output | M5 | M6 |
|---|---:|---:|
| TSV, all four metrics (712 MB) | 23.7 s | 10.4 s |
| TSV, all four metrics, `.gz` | 39.9 s | 13.7 s |
| bedGraph, `gc` | 13.8 s | 8.8 s |

## M7 — 2026-12-09: `hmm`

Same machine, `hg38.fa` + `.fai`, `--mask soft`, 16 threads, single runs
(`scripts/validate_hmm.sh`; details in `docs/validation/hmm_m7.md`):

| run | wall time | peak RSS |
|---|---:|---:|
| `detect ucsc` (reference) | 1.43 s | 2284 MB |
| `detect hmm` (Viterbi) | 2.96 s | 2461 MB |
| `detect hmm --decode posterior` | 8.67 s | 2492 MB |
| `detect hmm --track t.bedgraph` (19 M lines) | 11.71 s | 2752 MB |
| `hmm-fit --islands` (UCSC unmasked track) | 2.3 s | 2.6 GB |
| `hmm-fit --baum-welch` (22 iterations) | 177 s | 2573 MB |

Single thread, chr1: Viterbi 2.84 s, posterior 8.6 s (ucsc 1.27 s). Each
sequential step of the recurrences costs about 11 ns here: Viterbi is one
pass with 2-bit backpointers; the posterior needs four passes (forward and
backward checkpoints, then both again per block) — an earlier version with
a division and a logarithm per base was 9.4 s. Interleaving several blocks'
recurrences in one loop would overlap their latencies; not done (no
performance target for the HMM). Writing the track costs about 3 s of
formatting on top of the posterior.
