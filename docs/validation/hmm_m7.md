# M7 validation — `hmm` detector

Acceptance (MILESTONES M7): simulation report committed; HMM runs on whole
hg38 within memory bounds; tracks load in IGV/UCSC. Spec: ALGORITHMS §4;
design: DESIGN §6, §8.4, §9.1, §10.6.

Reproduce: `BW_HG38=1 scripts/validate_hmm.sh` (needs the hg38 inputs of
`scripts/fetch_validation_data.sh` and `scripts/validate_formats.sh`; about
5 minutes, 3 of them for Baum–Welch on hg38). Machine and build as in
`docs/BENCHMARKS.md`; 16 threads; single runs.

## Correctness (tests)

- Viterbi is checked against enumeration of every state path (sequences up
  to 11 bases, random mean lengths, N runs and segment breaks): the decoded
  path has the maximal joint probability, and is that path when the maximum
  is unique.
- Posterior probabilities, the log-likelihood and the Baum–Welch expected
  counts (dinucleotides per state, the four transition counts) equal
  brute-force sums over all paths (to 1e-9), for every block grid.
- Posterior islands and tracks are bit-identical for every block grid,
  sequential or parallel; detector output is identical for every
  `--chunk-size` (1–64 on random mosaics; 0/1/7/100/4096 end to end, with
  `-t 1/3/8`) and so are the track file and `hmm-fit --baum-welch` output.
- Breaking the backward recurrence, the `ξ` transition term, a Viterbi
  backpointer bit or the block-checkpoint hand-over made the tests fail.

## Simulations

Two synthetic genomes of 20 × 5 Mb (`scripts/simulate_islands.py`, seed 1).
Island lengths are drawn from the UCSC hg38 unmasked track
(`cpgIslandExtUnmasked`) and background lengths from the distances between
its consecutive islands, so the spacing resembles hg38 (1 763 and 1 767
planted islands).

- **markov**: bases from two first-order chains fitted by `cpgisle hmm-fit`
  to hg38 inside / outside the UCSC unmasked islands. The data follow the
  HMM's assumptions, which makes this an optimistic benchmark for the HMM.
- **genome**: real sequence. Each island is the sequence of a random UCSC
  island; the background is random N-free hg38 fragments at least 2 kb from
  any UCSC island. The background keeps the genome's heterogeneity (repeats,
  isochores, CpG-moderate stretches). The planted islands have the
  boundaries of UCSC's own method, so `ucsc` finds them almost exactly; this
  benchmark is biased towards `ucsc`.

Per-base sensitivity, specificity, precision, F1 and MCC over all bases;
island recall = planted islands overlapped by a call, island precision =
calls overlapping a planted island (`scripts/score_islands.py`).

### markov

| run | sensitivity | specificity | precision | F1 | MCC | island recall | island precision | islands |
|---|---|---|---|---|---|---|---|---|
| ucsc | 0.8780 | 0.999931 | 0.9928 | 0.9318 | 0.9329 | 0.8151 | 1.0000 | 1422 |
| ggf | 0.9972 | 0.995799 | 0.7187 | 0.8354 | 0.8448 | 0.9989 | 0.9339 | 1877 |
| takai-jones | 0.7737 | 0.998569 | 0.8534 | 0.8116 | 0.8107 | 0.4935 | 1.0000 | 854 |
| cpgcluster | 0.9748 | 0.999289 | 0.9365 | 0.9553 | 0.9550 | 0.9989 | 0.9913 | 1837 |
| **hmm viterbi (default)** | 0.9575 | 0.999957 | 0.9958 | 0.9763 | 0.9763 | 0.9807 | 1.0000 | 1728 |
| hmm posterior ≥ 0.5 | 0.9619 | 0.999964 | 0.9966 | 0.9789 | 0.9789 | 0.9966 | 1.0000 | 1762 |
| hmm posterior ≥ 0.9 | 0.9053 | 0.999999 | 0.9999 | 0.9502 | 0.9509 | 0.9932 | 1.0000 | 1775 |
| hmm viterbi, length ≥ 200 | 0.9360 | 0.999958 | 0.9959 | 0.9650 | 0.9651 | 0.9058 | 1.0000 | 1596 |
| hmm viterbi, hg38-fitted parameters | 0.9859 | 0.999891 | 0.9898 | 0.9878 | 0.9877 | 1.0000 | 1.0000 | 1762 |
| hmm viterbi, Baum–Welch on this genome | 0.9859 | 0.999890 | 0.9898 | 0.9878 | 0.9877 | 1.0000 | 1.0000 | 1762 |

### genome

| run | sensitivity | specificity | precision | F1 | MCC | island recall | island precision | islands |
|---|---|---|---|---|---|---|---|---|
| ucsc | 0.9996 | 0.999788 | 0.9809 | 0.9901 | 0.9901 | 0.9989 | 1.0000 | 1740 |
| ggf | 0.9822 | 0.978930 | 0.3364 | 0.5012 | 0.5685 | 0.9994 | 0.2510 | 7463 |
| takai-jones | 0.6877 | 0.998629 | 0.8451 | 0.7583 | 0.7601 | 0.4493 | 0.9821 | 838 |
| cpgcluster | 0.9457 | 0.993079 | 0.5977 | 0.7325 | 0.7487 | 1.0000 | 0.4584 | 5085 |
| **hmm viterbi (default)** | 0.8169 | 0.997874 | 0.8069 | 0.8119 | 0.8099 | 0.7725 | 0.7829 | 1879 |
| hmm posterior ≥ 0.5 | 0.8498 | 0.996366 | 0.7178 | 0.7783 | 0.7785 | 0.9247 | 0.5632 | 3510 |
| hmm posterior ≥ 0.9 | 0.7604 | 0.997974 | 0.8032 | 0.7813 | 0.7792 | 0.8449 | 0.7000 | 2660 |
| hmm viterbi, length ≥ 200 | 0.7879 | 0.998074 | 0.8165 | 0.8019 | 0.8000 | 0.6604 | 0.8204 | 1526 |
| hmm viterbi, hg38-fitted parameters | 0.9745 | 0.983744 | 0.3947 | 0.5618 | 0.6147 | 0.9994 | 0.3001 | 6125 |
| hmm viterbi, Baum–Welch on this genome | 0.9907 | 0.764426 | 0.0437 | 0.0838 | 0.1815 | 1.0000 | 0.0270 | 68717 |

Reading:

- Under its own assumptions (markov) the HMM is the most accurate detector
  (MCC 0.976 with Durbin's tables, 0.988 with the generating parameters).
  On real background (genome) it keeps a good balance (MCC 0.81, second only
  to `ucsc`, which is favoured by construction). `ggf` and `cpgcluster` find
  nearly every island but call much of the CpG-moderate background.
- Durbin's 1998 tables beat the tables fitted to hg38 on real background:
  the fitted background chain has fewer CpGs (CG after C: 0.045 vs 0.078),
  so CpG-moderate repeats look like islands to it. Better fitted parameters
  do not by themselves make a better detector on real sequence.
- Unsupervised Baum–Welch recovers the generating model on the markov genome,
  but on real sequence it converges to a split of the background (GC-rich
  vs AT-rich stretches), not to CpG islands. The same happens on hg38 (below).

### Mean lengths (decision 2026-12-09)

Durbin's tables, Viterbi, per-base MCC on markov / genome / mean:

| island \ background | 5000 | 10000 | 30000 | 100000 |
|---|---|---|---|---|
| 300 | 0.9774 / 0.8070 / 0.8922 | 0.9768 / 0.8088 / 0.8928 | **0.9763 / 0.8099 / 0.8931** | 0.9744 / 0.8066 / 0.8905 |
| 600 | 0.9778 / 0.8067 / 0.8922 | 0.9771 / 0.8078 / 0.8925 | 0.9765 / 0.8080 / 0.8922 | 0.9747 / 0.8046 / 0.8896 |
| 1000 | 0.9776 / 0.8075 / 0.8926 | 0.9774 / 0.8085 / 0.8930 | 0.9761 / 0.8067 / 0.8914 | 0.9742 / 0.8049 / 0.8895 |
| 2000 | 0.9775 / 0.8080 / 0.8927 | 0.9772 / 0.8071 / 0.8921 | 0.9753 / 0.8060 / 0.8907 | 0.9735 / 0.8024 / 0.8879 |

The grid is flat (every cell within 0.006 of the best mean). The defaults are
the best mean: **island 300 bp, background 30 000 bp** (the starting values
1 000 / 100 000 scored 0.8895). An earlier, coarser grid (island
200–5 000, background 10 000–1 000 000) showed the same flatness.

## hg38

16 threads, `hg38.fa` + `.fai`, default parameters (Viterbi unless stated):

| run | wall time, peak RSS | islands |
|---|---|---|
| viterbi, `--mask soft` | 2.96 s, 2461 MB | 61 777 |
| posterior, `--mask soft` | 8.67 s, 2492 MB | 122 616 |
| viterbi + `--track`, `--mask soft` | 11.71 s, 2752 MB | 61 777 |
| viterbi, unmasked | 4.28 s, 2566 MB | 87 392 |
| `ucsc --mask soft` (reference) | 1.43 s, 2284 MB | 30 476 |

Memory stays within the DESIGN §14 bound ((threads + 2) × largest contig ≈
4.5 GB at 16 threads); the Viterbi backpointers add 2 bits per base of each
segment being decoded.

Agreement with the UCSC tracks (UCSC as reference; a different definition,
so this is reported, not gated):

| run | sensitivity | specificity | precision | F1 | MCC | island recall | island precision | islands |
|---|---|---|---|---|---|---|---|---|
| hmm viterbi `--mask soft` vs `cpgIslandExt` | 0.9359 | 0.988782 | 0.3821 | 0.5426 | 0.5940 | 0.9689 | 0.4879 | 61 777 |
| hmm posterior `--mask soft` vs `cpgIslandExt` | 0.9330 | 0.986541 | 0.3394 | 0.4977 | 0.5582 | 0.9860 | 0.2781 | 122 616 |
| hmm viterbi unmasked vs `cpgIslandExtUnmasked` | 0.8249 | 0.988435 | 0.4304 | 0.5656 | 0.5904 | 0.7844 | 0.5220 | 87 392 |
| cpgisle `ucsc --mask soft` vs `cpgIslandExt` | 1.0000 | 1.000000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 30 476 |

Island lengths (`--mask soft`): HMM Viterbi median 644 bp, mean 936 bp,
57.8 Mb in total (56 375 islands ≥ 200 bp); posterior median 323 bp,
64.9 Mb; UCSC `cpgIslandExt` median 566 bp, 24.8 Mb. The HMM covers 94% of
the UCSC island bases and calls about 2.3× as many bases: CpG-moderate
stretches that the GGF thresholds reject. `--min-length`, `--min-gc`,
`--min-obs-exp` or `--decode posterior --min-post 0.9` narrow the calls.

### Track (UCSC / IGV readiness)

`--track` with the default 2 decimals: 19.0 M bedGraph lines (537 MB) for
hg38. UCSC `bedGraphToBigWig` (v. from bioconda `ucsc-bedgraphtobigwig`)
accepts it with `hg38.fa.fai` as chrom sizes (105 MB bigWig): sorted,
non-overlapping, within the contigs. That is the format the UCSC browser
and IGV load. At the originally planned 4 decimals the track had 102 M lines
(3.2 GB), hence `--track-decimals` (decision 2026-12-09). Loading the
bigWig into IGV by hand was not done in this environment.

### Baum–Welch on hg38

`hmm-fit --genome hg38.fa --mask soft --baum-welch` from Durbin's tables:
converged after 22 iterations (gain < 1e-7 nats per base), 177 s, 2.5 GB.
The fitted model has mean lengths 215 / 529 bp: it alternates between two
kinds of background every few hundred bases. Detection with it gives
730 247 "islands" (per-base precision 0.04 against `cpgIslandExt`). As on
the genome simulation, unsupervised EM on this model does not find CpG
islands; supervised fitting (`--islands`) or the embedded parameters should
be used for detection.
