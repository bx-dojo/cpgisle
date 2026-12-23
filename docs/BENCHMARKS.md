# cpgisle: benchmarks

Reproduce: `cargo bench -p cpgisle-core` (inner loops) and
`scripts/bench_genome.sh` (whole genome; needs `scripts/fetch_validation_data.sh
genome` and `hyperfine`).

## M2 (2026-11-30)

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
workers, sets the pace: workers are mostly idle, waiting for the next contig.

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

## M5 (2026-12-08): random-access input (LPT)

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

## M6 (2026-12-08): intra-contig chunking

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

## M7 (2026-12-09): `hmm`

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
backward checkpoints, then both again per block). An earlier version with
a division and a logarithm per base was 9.4 s. Interleaving several blocks'
recurrences in one loop would overlap their latencies; not done (no
performance target for the HMM). Writing the track costs about 3 s of
formatting on top of the posterior.

## M8 (2026-12-09): comparison with other tools

More tools and genomes (mm39, danRer11), and scores against reference sets
of non-methylated regions, are on the
[comparisons website](https://bx-dojo.github.io/cpgisle-analyses/).

`scripts/bench_tools.sh` (same machine and build; single runs with
`/usr/bin/time`, inputs in the page cache; cpgisle at 1 and 16 threads).
Every other tool is run as a black box (clean-room rule):

| tool | version, source | what it computes |
|---|---|---|
| UCSC `cpg_lh` | prebuilt binary, `hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64` | the `cpgIslandExt` method (≙ `detect ucsc`) |
| CpGIScan | 1.0 Linux binary from its repository (GPL-2.0) | window search; defaults ≥ 500 bp, GC ≥ 55%, O/E ≥ 0.65 (the Takai–Jones values) |
| marceelrf/cpg | 0.3.1 release binary (MIT) | `finder --criteria takai` / `gardiner` |
| EMBOSS `newcpgreport` | 6.6.0 (bioconda) | 200-bp windows averaged over 10 windows, GGF thresholds |
| `CpGcluster.pl` | authors' script (git) | CpGcluster, median distance, p ≤ 1e-5 (≙ `detect cpgcluster`) |

Only `cpg_lh` and `CpGcluster.pl` implement the same procedure as a cpgisle
detector. CpGIScan, marceelrf/cpg and EMBOSS apply similar thresholds with
their own search procedures, so their island counts differ by design
(`docs/validation/window_m3.md`).

### chr21 (uppercased, 46.7 Mb)

| tool | method | threads | wall time (s) | peak RSS (MB) | islands |
|---|---|---:|---:|---:|---:|
| UCSC cpg_lh | running score | 1 | 0.65 | 65 | 754 |
| cpgisle `ucsc` | running score | 1 / 16 | 0.35 / 0.21 | 104 | 754 |
| CpGIScan | ≥ 500 bp, GC ≥ 55%, O/E ≥ 0.65 | own | 1.75 | 67 | 687 |
| marceelrf/cpg | `takai` preset | all | 67.12 | 92 | 729 |
| cpgisle `takai-jones` | Takai & Jones procedure | 1 / 16 | 0.54 / 0.32 | 104 | 365 |
| EMBOSS newcpgreport | GGF thresholds, averaged windows | 1 | 44.05 | 735 | 2 022 |
| marceelrf/cpg | `gardiner` preset | all | 60.59 | 92 | 6 907 |
| cpgisle `ggf` | union of GGF windows | 1 / 16 | 0.74 / 0.40 | 104 | 5 886 |
| CpGcluster.pl | median distance, p ≤ 1e-5 | 1 | 21.57 | 548 | 3 056 |
| cpgisle `cpgcluster` | same | 1 / 16 | 0.32 / 0.19 | 104 | 3 056 |
| cpgisle `hmm` | Viterbi | 1 / 16 | 0.69 / 0.57 | 104 | 1 687 |

On one contig, extra threads help only through chunking (10 Mb pieces), and
reading the file is a fixed cost. `cpgisle ucsc` and `cpg_lh` give identical
islands on chr21, as do `cpgisle cpgcluster` and `CpGcluster.pl` (3 056
clusters, as in `docs/validation/cpgcluster_m3.md`).

### hg38 (`hg38.fa` + `.fai`, 455 contigs, 3.1 Gb; lowercase read as uppercase)

EMBOSS, marceelrf/cpg and `CpGcluster.pl` are left out: at their chr21 speed
they would need 25–75 minutes.

| tool | method | threads | wall time (s) | peak RSS (MB) | islands |
|---|---|---:|---:|---:|---:|
| UCSC cpg_lh | running score | 1 | 41.77 | 3 176 | 55 149 |
| cpgisle `ucsc` | running score | 1 | 15.41 | 243 | 55 147 |
| cpgisle `ucsc` | | 16 | 1.45 | 2 203 | 55 147 |
| CpGIScan | ≥ 500 bp, GC ≥ 55%, O/E ≥ 0.65 | own | 16.31 | 2 095 | 53 840 |
| cpgisle `takai-jones` | Takai & Jones procedure | 1 | 27.93 | 244 | 28 601 |
| cpgisle `takai-jones` | | 16 | 2.52 | 2 422 | 28 601 |
| CpGIScan | `--length 200 --gcc 50 --oe 0.6` | own | 18.04 | 2 288 | 454 365 |
| cpgisle `ggf` | union of GGF windows | 1 | 42.40 | 249 | 386 903 |
| cpgisle `ggf` | | 16 | 3.88 | 2 460 | 386 903 |
| cpgisle `cpgcluster` | | 1 / 16 | 13.69 / 1.33 | 275 / 2 256 | 208 087 |
| cpgisle `hmm` | Viterbi | 1 / 16 | 43.41 / 4.34 | 292 / 2 585 | 87 392 |

Agreement on hg38 ("A hit by B" = share of A's islands overlapping one of
B's; `scripts/compare_regions.py`):

| comparison | n A | n B | exact | A hit by B | B hit by A | bp Jaccard |
|---|---|---|---|---|---|---|
| cpgisle `ucsc` (A) vs cpg_lh (B) | 55 147 | 55 149 | 55 147 | 100.0% | 100.0% | 1.000 |
| cpgisle `takai-jones` (A) vs CpGIScan defaults (B) | 28 601 | 53 840 | 1 | 99.5% | 73.6% | 0.623 |
| cpgisle `ggf` (A) vs CpGIScan 200/50/0.6 (B) | 386 903 | 454 365 | 11 853 | 97.7% | 99.9% | 0.779 |
| CpGIScan defaults (A) vs cpg_lh (B) | 53 840 | 55 149 | 0 | 85.3% | 61.3% | 0.488 |

Reading:

- **`ucsc` = `cpg_lh`.** Every cpgisle island is a `cpg_lh` island with the
  same coordinates. `cpg_lh` has 2 more (chr4:36374934-36375393 and
  chr5:56397816-56398065), both with obs/exp exactly 0.6 (36·459/(162·170)
  and 20·249/(83·100)). The filter is obs/exp > 0.6, and `cpg_lh` keeps them
  only through single-precision rounding, the artefact documented in
  `docs/validation/ucsc_m1.md` that cpgisle does not reproduce. Single-threaded,
  cpgisle is 2.7× faster than `cpg_lh` with 1/13 of the memory (it holds one
  contig, `cpg_lh` the whole genome). At 16 threads it is 29× faster.
- **CpGIScan** is the fastest of the other tools (16 s for hg38, multithreaded)
  but it is not the Takai–Jones procedure: with the same thresholds it reports
  1.9× as many islands as `takai-jones` (no seven-CpG window condition, no
  stepwise extension and trimming). Nearly every `takai-jones` island
  (99.5%) overlaps a CpGIScan island.
- **marceelrf/cpg, EMBOSS, CpGcluster.pl** take 20–70 s for chr21, where
  cpgisle needs 0.3–0.7 s on one thread (60–125× faster).

## M9 (2026-12-09): web version (WebAssembly, one thread)

Same machine; Google Chrome 157 (headless), the page served locally, files
added through the file input (read with `FileReaderSync`, 4 MB slices).
Times as reported by the page (run only, files already added). Every output
was compared with the CLI's by SHA-256: all identical.

| input | command | time (s) | features |
|---|---|---|---|
| chr21 FASTA (47.6 MB) | `detect ucsc --mask soft` | 1.13 | 446 islands |
| chr21 gzip (12.7 MB) | `detect ucsc --mask soft` | 1.03 | 446 islands |
| chr21 2bit (12.1 MB) | `detect ucsc --mask soft` | 0.88 | 446 islands |
| chr21 gzip | `detect hmm --shores --shelves --track t.bedGraph.gz` | 3.64 | 1 687 islands, 3 758 flanks |
| chr21 2bit | `detect cpgcluster` | 1.31 | 3 056 islands |
| hg38 2bit (chr1, 249 Mb) | `detect hmm --contigs chr1` | 10.29 | 6 625 islands |
| hg38 2bit (all 455 contigs, 3.2 Gb) | `detect ucsc --mask soft` | 72.0 | 30 476 islands |

Reading: on one chromosome the browser is as fast as the CLI on one thread
(chr21 `ucsc`: 1 s). On the whole genome it is about 4× slower than the CLI on
one thread; the browser cannot use more threads on GitHub Pages (no
cross-origin isolation, DESIGN §16). Memory holds one contig at a time:
chr1 with `hmm` works within the 4 GB of wasm32.

## M10 (2026-12-23): island measures (`--measures`)

Same machine; `hg38.fa` with `.fai` (455 contigs, all counted), `-f tsv`,
output to `/dev/null`, files in the page cache. Median of three runs at 16
threads, one run otherwise.

| command | threads | wall time (s) | peak RSS (GiB) |
|---|---:|---:|---:|
| `detect ucsc` | 16 | 1.50 | 2.2 |
| `detect ucsc --measures flank` | 16 | 1.58 | 2.2 |
| `detect ucsc --measures kmer` | 16 | 14.09 | 2.8 |
| `detect ggf` | 16 | 4.53 | 2.4 |
| `detect ggf --measures kmer` | 16 | 36.69 | 3.6 |
| `detect ucsc` | 1 | 15.38 | 0.2 |
| `detect ucsc --measures kmer` | 1 | 144.90 | 0.6 |

The flank contrast costs next to nothing. The k-mer copy number looks up each
of the assembly's 3 billion k-mers, which is limited by memory latency: a
bitmap in front of the table and lookups in blocks brought the `ucsc` run at 16
threads from 36 s to 14 s. The time grows with the number of distinct island
k-mers (20 million for `ucsc`, 67 million for `ggf`). The Python prototype took
17 min and 11 GB on one thread, for the calls of all five detectors together.

Web version: the WebAssembly build, run in Node 18 on one thread, takes 278 s
for `detect ucsc --measures kmer,flank` on hg38 (2bit), with 1.0 GB of wasm
memory; the output is identical to the CLI's.

## M11 (2026-12-23): filter on the copy number (`--max-kmer-copies`)

As M10: hg38, 455 contigs, 16 threads, output to `/dev/null`, median of three
runs, alternating the commands.

| command | wall time (s) | peak RSS (GiB) |
|---|---:|---:|
| `detect ucsc --measures kmer` | 15.08 | 2.8 |
| `detect ucsc --max-kmer-copies 5` | 14.70 | 2.8 |
| `detect ucsc --max-kmer-copies 5 --shores --shelves` | 15.55 | 2.8 |

The filter costs what the copy numbers cost. Shores, shelves, open sea and
clusters need a third reading of the input, which adds about 1 s.
