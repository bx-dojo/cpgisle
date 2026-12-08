# M5 validation — input formats, bgzip output, profile

Acceptance (MILESTONES M5): the same islands from FASTA, bgzip FASTA and 2bit
of the same genome; bgzipped output readable by a tabix-compatible reader.
Also checked here: `profile` against an independent computation, and LPT
scaling on random-access input (DESIGN §8.2, §14).

Reproduce: `scripts/validate_formats.sh` (needs `scripts/fetch_validation_data.sh`).
Oracles, run as black boxes: samtools 1.22 `faidx`, htslib `bgzip -i` and
`tabix`, UCSC `faToTwoBit` (with `-long` for 2bit version 1), from the
`cpgisle-oracles` conda environment. `scripts/check_profile.py` is a plain
Python implementation of the profile definitions (DESIGN §10.6a).

Machine and build as in `docs/BENCHMARKS.md` (Core Ultra 7 255H, 16 logical
cores, files in the page cache). Single runs, `/usr/bin/time`.

## Same islands from every input format (2026-12-08)

`cpgisle detect ucsc --mask soft --shores --shelves -f tsv -t 8` on hg38
(455 contigs); 30,476 islands plus their shores and shelves.

| input | reading | wall time | peak RSS | output |
|---|---|---:|---:|---|
| `hg38.fa` + `.fai` | random access | 2.60 s | 1.51 GB | identical |
| `hg38.fa` on stdin | sequential | 5.40 s | 1.03 GB | identical |
| `hg38.fa.gz` (UCSC, plain gzip) | sequential | 13.19 s | 0.69 GB | identical |
| `hg38.bgz.fa.gz` + `.fai` + `.gzi` (`bgzip -i`) | random access | 3.96 s | 1.51 GB | identical |
| `hg38.2bit` (`faToTwoBit`, version 0) | random access | 2.59 s | 1.74 GB | identical |
| `hg38.long.2bit` (`faToTwoBit -long`, version 1) | random access | 2.47 s | 1.62 GB | identical |

All six outputs are byte-identical (md5 `9a1cbf0e9e15…`). The 2bit runs use
the soft-mask blocks of the 2bit file, so `--mask soft` gives the same result
as on the FASTA's lowercase.

The island count, 30,476, is the M1 result for `--mask soft`
(`docs/validation/ucsc_m1.md`): every one has the same coordinates as a UCSC
`cpgIslandExt` island.

## bgzip output and tabix

`-o islands.bed.gz`, `islands.gff3.gz` and `islands.tsv.gz` (`--shores`):

- `bgzip -t` accepts the BED file, and `bgzip -dc` gives exactly the plain
  `-o islands.bed` output.
- `tabix` indexes all three (`-p bed`, `-p gff`, and
  `-s 1 -b 2 -e 3 -0 -c '#'` for TSV).
- Region queries return the same features as `awk` overlap filters on the
  plain BED: BED byte for byte, GFF3 and TSV by count.

| region | features |
|---|---:|
| chr1:1,000,000–2,000,000 | 318 |
| chr21:30,000,000–35,000,000 | 114 |
| chrX:1–200,000 | 9 |
| chr22_KI270731v1_random:1–200,000 | 12 |

## profile vs independent Python

`cpgisle profile --contigs chr21` (TSV, all four metrics) against
`scripts/check_profile.py` on chr21 (46,709,983 bp):

| window / step | windows | mismatches |
|---|---:|---:|
| 200 / 200 | 233,549 | 0 |
| 500 / 100 | 467,095 | 0 |

The Python script counts each window directly; cpgisle slides. Every printed
value agrees, including `.` for windows that are under half ACGT.

## LPT scaling (random access)

`detect ucsc --mask soft -t T hg38.fa` (with `.fai`). Outputs at every
thread count are byte-identical.

| threads | wall time | speed-up | peak RSS |
|---:|---:|---:|---:|
| 1 | 17.92 s | 1.0× | 0.25 GB |
| 2 | 8.96 s | 2.0× | 0.48 GB |
| 4 | 4.47 s | 4.0× | 0.86 GB |
| 8 | 2.38 s | **7.5×** | 1.51 GB |
| 16 | 1.77 s | 10.1× | 2.49 GB |

The DESIGN §14 target is ≥ 5× at 8 threads; this run reached 7.5×. Above 8
threads the gain flattens: chr1 (248 Mb, ~1.4 s alone) sets the floor until
M6 splits contigs. Also, 8 of the 16 logical cores are E-cores.

## Known limitation: profile output speed

`profile` on all of hg38 (15.5 M windows, 200/200, -t 8):

| output | wall time |
|---|---:|
| TSV, all four metrics (712 MB) | 23.7 s |
| TSV, all four metrics, `.gz` (bgzip, 139 MB) | 39.9 s |
| bedGraph, `gc` (442 MB) | 13.8 s |

The windows are computed in parallel. Formatting the values and compressing
the output both happen on the single collector thread, and that thread sets
the wall time. Possible fixes, not done in M5:

- render each contig's text in the workers, so the collector only copies bytes;
- format floats without allocating;
- compress BGZF blocks in parallel.
