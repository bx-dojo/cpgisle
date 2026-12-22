# M10 validation: island quality measures

Acceptance (MILESTONES M10): `kmer_copies` and `flank_contrast` equal to the
prototype's values for every hg38 `ucsc` island on the primary chromosomes;
output without `--measures` unchanged. Definitions: ALGORITHMS §8.

Reproduce: `scripts/validate_measures.sh` (needs the FASTA and index made by
`scripts/validate_formats.sh`, and the prototype's tables). The prototype is our
own Python program, `scripts/measures/measures.py` in cpgisle-analyses, whose
report evaluates the measures; its implementation (sorted arrays, three passes)
shares no code with cpgisle's.

## hg38, every detector

Run on the whole assembly (455 sequences) with
`--measures kmer,flank --kmer-exclude-regex '_(alt|fix|hap\d*)$'`; compared on
chr1–chr22, chrX and chrY. Both programs' values are printed with six
significant digits, the precision of the prototype's tables.

| detector | islands compared | `kmer_copies` equal | `flank_contrast` equal | distinct island k-mers |
|---|---:|---:|---:|---:|
| `ucsc` | 51 400 | 51 400 | 51 400 | 19 977 492 |
| `ggf` | 361 921 | 361 921 | 361 921 | 66 529 527 |
| `takai-jones` | 26 441 | 26 441 | 26 441 | 21 850 494 |
| `cpgcluster` | 198 445 | 198 445 | 198 445 | 28 057 568 |
| `hmm` | 80 428 | 80 428 | 80 428 | 40 070 156 |

- Both count 2 948 609 696 k-mers (`k` = 16), and both have the same islands.
- The distinct island k-mers include those of islands on alternative
  sequences, which are not compared.
- In every run the other columns are byte-identical to a run without
  `--measures`.

## Tests in the suite

- Property tests compare the copy numbers with a recount from the definition
  (strings, sorting, reverse complements) for `k` = 1–8, random islands on two
  random contigs, and pieces of 1–39 positions; and the flank contrast with a
  direct count.
- Hand-computed cases: both strands, repeated k-mers, half values, palindromic
  k-mers, N, islands shorter than `k`, lowercase, `k` = 32; flanks clipped at
  contig ends, N in island and flanks, 499 and 500 flank bases, CpGs across the
  island boundary.
- End to end: a recount from the FASTA for every island, with contig
  selection, `--mask soft` and `--kmer-exclude-regex`; indexed FASTA, bzip2 and
  2bit agree; identical output for several `--threads` and `--chunk-size`; the
  web version's output equals the CLI's.
