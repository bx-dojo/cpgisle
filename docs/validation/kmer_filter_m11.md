# M11 validation: filter on the k-mer copy number

Acceptance (MILESTONES M11): `--max-kmer-copies` keeps the reference numbers of
hg38 islands for every detector, and gives the same features as filtering the
`kmer_copies` column and running `annotate`; output without the option is
unchanged. Definition: DESIGN §7.5, ALGORITHMS §8.3.

Reproduce: `scripts/validate_kmer_filter.sh` (needs the FASTA and index made by
`scripts/validate_formats.sh`).

## hg38, every detector

Whole assembly (455 sequences), default detector settings,
`--kmer-exclude-regex '_(alt|fix|hap\d*)$'`.

| detector | islands | kept, N = 3 | kept, N = 5 | features compared, N = 5 |
|---|---:|---:|---:|---:|
| `ucsc` | 51 400 | 26 294 | 27 403 | 154 505 |
| `ggf` | 361 921 | 108 323 | 119 153 | 495 585 |
| `takai-jones` | 26 441 | 20 687 | 21 732 | 125 730 |
| `cpgcluster` | 198 445 | 94 646 | 99 125 | 385 461 |
| `hmm` | 80 428 | 52 568 | 58 305 | 260 961 |

- Islands are counted on chr1–chr22, chrX and chrY. All fifteen numbers equal the
  reference numbers of cpgisle-analyses, which come from the table of our Python
  prototype (`measures_m10.md`).
- The last column compares the whole assembly with `--shores --shelves
  --open-sea --cluster-gap 2000`: the TSV equals that of `annotate` on the
  islands with `kmer_copies` ≤ 5, IDs, parents and statistics included. Scores,
  p-values and the algorithm name, which `annotate` does not know, are left out.
- The same run with `-q` writes the same file, byte for byte. (Added 2026-12-25:
  before that, `-q` switched the filter off, which the runs without it did not
  show. Found by cpgisle-analyses; never in a release.)
- Islands without a copy number, which are dropped, occur only for `cpgcluster`:
  875 on the whole assembly, 816 on the chromosomes above.

## Tests in the suite

- The same comparison for every detector on synthetic contigs with unique and
  repeated islands, also with `--merge-gap`, `--mask soft`, contig selection and
  `--kmer-exclude-regex`; `annotate --max-kmer-copies` gives the same as
  `detect`.
- Identical output for several `--threads` and `--chunk-size`; every output
  format; IDs without gaps; the message; an island without a copy number; a
  contig left without islands; usage errors.
- `-q` changes nothing in the output of `detect` and `annotate`.
- The web version's output and messages equal the CLI's.
