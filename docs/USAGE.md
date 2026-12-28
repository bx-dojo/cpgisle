# cpgisle: user guide

This guide covers every subcommand and option and what the output looks like.
`cpgisle <SUBCOMMAND> --help` (and `cpgisle detect <ALGORITHM> --help`) lists
the options with their defaults; `-h` lists only the common ones, and `--help`
adds the advanced ones (detector internals, flank widths, merging and
clusters, contig selection, output details, performance). This document
explains them. The exact
algorithm definitions are in [ALGORITHMS.md](ALGORITHMS.md).

- [Subcommands](#subcommands)
- [Input](#input)
- [Detecting islands](#detecting-islands)
- [Shores, shelves, open sea, merging, clusters](#shores-shelves-open-sea-merging-clusters)
- [Quality measures](#quality-measures)
- [Output formats](#output-formats)
- [The HMM: decoding, tracks, parameters](#the-hmm-decoding-tracks-parameters)
- [Composition: `stats` and `profile`](#composition-stats-and-profile)
- [Performance](#performance)
- [Logging, errors, exit codes](#logging-errors-exit-codes)
- [Web version](#web-version)
- [References](#references)

## Subcommands

| subcommand | what it does |
|---|---|
| `cpgisle detect <ALGORITHM> [OPTIONS] <INPUT>...` | find CpG islands, optionally with shores, shelves, open sea, merging and clusters |
| `cpgisle annotate --islands <BED> (--genome <SEQ> \| --chrom-sizes <FILE>)` | shores, shelves, open sea, merging and clusters for islands you already have |
| `cpgisle stats <INPUT>...` | base composition, CpG counts, GC, obs/exp and median CpG distance per contig |
| `cpgisle profile <INPUT>...` | sliding-window GC, obs/exp, CpG density and CpG count, as TSV or bedGraph |
| `cpgisle hmm-fit --genome <SEQ> (--islands <BED> \| --baum-welch)` | fit parameters for `detect hmm` |

General options, accepted everywhere: `-v` (repeatable: `-vv`, `-vvv`) for
more log messages, `-q` for errors only, `--progress` for a progress bar on
stderr.

## Input

### Formats

The format is recognised from the file content, not its name
(`--input-format fasta|2bit` overrides the detection):

| input | notes |
|---|---|
| FASTA | multi-record; any line length; CRLF line endings; empty records allowed |
| FASTA compressed with gzip, bgzip, bzip2, xz or zstd | decompressed on the fly; files made of several compressed parts (`pbzip2`, `cat a.gz b.gz`) are read whole |
| standard input, pipes | give `-` as the input, or a pipe such as `<(zcat x.fa.gz)`; not for 2bit |
| FASTA with a samtools index (`.fai`) | contigs read in parallel, largest first |
| bgzip FASTA with `.fai` and `.gzi` (`samtools faidx` on a `.gz`) | as above |
| UCSC 2bit (versions 0 and 1) | random access; soft-mask blocks become lowercase |

Several input files can be given; contig names must be unique across all of
them. An index (`<file>.fai`, `<file>.gzi`) is used whenever it is present
next to the file. An index that does not match its FASTA, for example because
sequences were added or renamed later, is an error that asks you to rebuild it
(`samtools faidx`).

Random-access inputs (indexed FASTA, bgzip with `.gzi`, 2bit) are the
fastest: every worker reads its own contig. Plain gzip is limited by
single-threaded decompression (about 17 s for hg38). To speed it up, convert
it once with `bgzip` and `samtools faidx`.

### Sequence handling

- Bases are case-insensitive. Every character other than `ACGT`, including
  IUPAC codes, becomes `N`. `N` never forms a CpG and counts towards an
  island's length but not towards C or G.
- `--mask soft` turns lowercase (soft-masked repeat) bases into `N`. UCSC's
  `cpgIslandExt` track is computed this way on the repeat-masked genome;
  `cpgIslandExtUnmasked` corresponds to the default `--mask none`.
- Coordinates are 0-based half-open (`[start, end)`) everywhere, as in BED.
  Only GFF3 output is 1-based closed. A CpG at position `i` means
  `seq[i] = C` and `seq[i+1] = G`. It lies inside an island only when both
  bases do.

### Selecting contigs

| option | effect |
|---|---|
| `--contigs chr1,chr2` | only these contigs (names not found are reported as a warning) |
| `--contigs-file FILE` | only the contigs listed in FILE, one per line |
| `--exclude-regex RE` | skip contigs whose name matches RE, e.g. `'_(alt\|random\|fix)$\|^chrUn'` |
| `--min-contig-length BP` | skip contigs shorter than BP |

Output follows the input order of the contigs.

## Detecting islands

```bash
cpgisle detect <ALGORITHM> [OPTIONS] <INPUT>...
```

Each algorithm is a subcommand with its own options. **Every default is the
value of the original publication**, and every parameter can be changed.
Options of another algorithm are rejected (`detect ucsc --window 300` is an
error).

### Which algorithm?

| algorithm | finds | use it for |
|---|---|---|
| `ucsc` | high-scoring CpG-dense segments that pass length/GC/obs-exp filters | the de-facto standard; identical to the UCSC browser track |
| `ggf` | every 200-bp window passing the original 1987 criteria, united | permissive, classic definition; many short CpG-moderate regions |
| `takai-jones` | longer, stricter islands (≥ 500 bp, GC ≥ 55%, obs/exp ≥ 0.65) | excluding Alu repeats and other CpG-rich repeats without masking |
| `cpgcluster` | clusters of closely spaced CpGs with a significance p-value | islands that start and end at CpGs; a threshold-free definition |
| `hmm` | runs of the island state of a two-state HMM, or a per-base probability | a probabilistic definition; posterior tracks for browsers |

On hg38 with `--mask soft`: `ucsc` 30 476 islands (24.8 Mb), `hmm` (Viterbi)
61 777 (57.8 Mb). Accuracy on simulated genomes with planted islands is
reported in [validation/hmm_m7.md](validation/hmm_m7.md).

### Thresholds

`ucsc`, `ggf`, `takai-jones` and `hmm` share three filters, each comparing
with the operator of its publication:

| option | `ucsc` | `ggf` | `takai-jones` | `hmm` |
|---|---|---|---|---|
| `--min-length <BP>` | > 200 | ≥ 200 | ≥ 500 | ≥ 0 (off) |
| `--min-gc <FRAC>` | > 0.5 | ≥ 0.5 | ≥ 0.55 | ≥ 0 (off) |
| `--min-obs-exp <RATIO>` | > 0.6 | > 0.6 | ≥ 0.65 | ≥ 0 (off) |

GC is a fraction between 0 and 1 (`0.55`, not `55`). The observed/expected
CpG ratio is `cpg × length / (c × g)` (Gardiner-Garden & Frommer; used by
UCSC). `--obs-exp-formula saxonov` uses `cpg / (((c + g)/2)² / length)`
(Saxonov et al. 2006) instead, both for the filters and for the reported
values.

Thresholds and procedures can be mixed. For example,
`detect ucsc --min-length 499 --min-gc 0.55 --min-obs-exp 0.65` applies the
Takai–Jones criteria to UCSC segments.

### `ucsc`

Each dinucleotide scores `--cg-score` (17) if it is CG and `--non-cg-score`
(−1) otherwise. All maximal scoring segments (Ruzzo & Tompa 1999) with score
above `--min-score` (0) are then filtered. `--segment-mode reset` uses the
simpler "reset when the running sum drops to zero" procedure instead; it is
there for comparison only, and the default `rt` is what UCSC uses. The TSV
`score` column is the segment score.

### `ggf`

Every `--window` (200) bp window with GC ≥ 50% and obs/exp > 0.6 is marked,
and overlapping or touching marked windows are united. `--reevaluate`
re-checks each united region as a whole and trims it until it passes.

### `takai-jones`

The stepwise procedure of Takai & Jones (2002): a 200-bp window moves along
the sequence; windows that pass (and contain at least `--min-cpg` CpGs, 7)
are extended and then trimmed. Islands closer than `--join-gap` (100) bp are
joined when the joined region still passes; `--join-gap 0` disables joining.

### `cpgcluster`

Neighbouring CpGs closer than a distance threshold form clusters (Hackenberg
et al. 2006). The threshold is the `--distance-percentile` (50, the median)
of the distances between neighbouring CpGs in the contig. Distances with an
`N` between the two CpGs are left out: an assembly gap has a conventional
length, so such a distance was never measured. With `--stats-scope genome` it is
taken over all input contigs instead, which reads the input twice. A cluster
is kept when its negative-binomial p-value is below `--max-p-value` (1e-5).
There are no length, GC or obs/exp filters. The TSV `p_value` column holds
the p-value and `score` holds −log10 p. These settings reproduce the authors'
`CpGcluster.pl` exactly.

### `hmm`

See [below](#the-hmm-decoding-tracks-parameters).

## Shores, shelves, open sea, merging, clusters

The annotation options apply to `detect` (after detection) and to
`annotate` (on a BED of existing islands):

| option | effect |
|---|---|
| `--shores` | report the 2 kb on each side of every island (`--shore-width`) |
| `--shelves` | report the next 2 kb beyond the shores (`--shelf-width`) |
| `--open-sea` | report everything that is not island, shore or shelf |
| `--merge-gap <BP>` | merge islands separated by at most BP |
| `--merge-refilter` | (`detect` only) make a merge only if the merged island still passes the detector's filters |
| `--cluster-gap <BP>` | report groups of islands separated by at most BP as clusters |
| `--cluster-min-members <K>` | smallest cluster reported (2) |

Rules:

- Precedence is island > shore > shelf > open sea. Shores never overlap
  islands, and shelves never overlap islands or shores. Flanks are clipped at
  contig ends.
- Flanks of different islands that overlap are merged into one feature whose
  `parents` lists every island it belongs to. `side` (`north` = towards lower
  coordinates, `south` = higher) is set when all pieces are on the same side.
  This equals the usual `bedtools slop | merge | subtract` recipe while
  keeping the attribution.
- Merging runs before flanks and clustering, and changes the islands.
  Clustering does not change the islands: it adds a cluster feature spanning
  its members.
- Every feature has statistics (length, CpGs, GC, obs/exp) when the sequence
  is known.

`annotate` reads islands from a BED file (`chrom start end`; further columns,
blank lines, `#`, `track` and `browser` lines are ignored; `-` reads stdin).
The contigs come from `--genome SEQ` (with statistics) or from
`--chrom-sizes FILE` (`name size` lines or a `.fai`; no statistics, so not with
`-f ucsc`).
Overlapping input islands are an error; `--merge-gap 0` merges them.

```bash
cpgisle annotate --islands cpgIslandExt.bed --chrom-sizes hg38.fa.fai \
    --shores --shelves --prefix hg38_cgi
```

## Quality measures

A detector reports every stretch that meets its criteria, repeats included.
`--measures` adds columns that help to tell them apart, for `detect` and for
`annotate --genome` (so also for islands from another tool). The columns never
change which islands are reported; `--max-kmer-copies` (below) does.

| `--measures` | column | meaning |
|---|---|---|
| `kmer` | `kmer_copies` | how often the island's sequence occurs in the input: the median, over its k-mers, of the number of times the k-mer occurs on either strand. About 1–2 for unique sequence, high for repeats |
| `flank` | `flank_contrast` | log2 of the island's CpG density over that of the 2,000 bp on each side; above 0 means the island is richer in CpG than its surroundings |

```bash
cpgisle detect ucsc --measures kmer,flank -f tsv -o islands.tsv \
    --kmer-exclude-regex '_(alt|fix|hap\d*)$' hg38.fa
```

The columns come last in `tsv`, `json`, `ndjson` and `bed --bed-extra`, and as
attributes in `gff3`. Plain `bed` and `ucsc` have no room for them. The value is
`.` for shores, shelves, open sea and clusters, and for islands where the
measure is undefined (no k-mer without N; no CpG; fewer than 500 bases in the
flanks).

**`kmer`** needs no repeat annotation, so it also works for genomes without
soft-masking.

- Give it the whole assembly. The counts cover everything in the input, also
  when `--contigs` or `--exclude-regex` limit where islands are called. On a
  single chromosome, repeats look rarer than they are.
- Alternative haplotypes and fix patches repeat primary sequence. In UCSC's
  hg38 they inflate the values unless `--kmer-exclude-regex` leaves them out,
  as above.
- The k-mer length follows from the size of the input (16 for mammals and
  zebrafish; `-v` prints it), and soft-masking is ignored, also with
  `--mask soft`.
- The input is read twice, so it cannot be standard input, and the features
  are written at the end.

**Reading `kmer_copies`.** The copy number describes the sequence: whether the
island is likely a repeat. It does not say whether the island is methylated,
which depends on the species, the tissue and the developmental stage and has to
be measured. Three classes are enough for most purposes:

| `kmer_copies` | class | meaning |
|---|---|---|
| ≤ 5 | `unique` | the sequence occurs once, or a few times at most |
| > 5 to 100 | `low_copy_repeat` | it occurs several times, for example in duplicated genes |
| > 100 | `high_copy_repeat` | it occurs very often, as in common repeats |

The limits are a convention, not a fitted result: the values form a continuous
scale. The median can be a half value, so 5.5 is a `low_copy_repeat`. cpgisle
does not write the class; this adds it as a last column to the table from the
command above:

```bash
awk -F'\t' -v OFS='\t' '
  /^##/ { print; next }
  /^#/  { for (i = 1; i <= NF; i++) if ($i == "kmer_copies") c = i
          print $0, "copy_class"; next }
  { k = "high_copy_repeat"
    if ($c <= 100) k = "low_copy_repeat"
    if ($c <= 5) k = "unique"
    if ($c == ".") k = "."
    print $0, k }
' islands.tsv > islands_class.tsv
```

**Filtering.** Annotating keeps every island and leaves the decision to you.
Filtering is one use of the copy number: `--max-kmer-copies N` keeps only the
islands with a copy number of at most `N`, for `detect` and
`annotate --genome`:

```bash
cpgisle detect ucsc --max-kmer-copies 5 --shores -o islands.bed \
    --kmer-exclude-regex '_(alt|fix|hap\d*)$' hg38.fa
```

- It is off by default: the detectors report what their published methods define.
- Islands are merged (`--merge-gap`) before the filter. Shores, shelves, open sea
  and clusters are made after it, from the islands that are left, and IDs have
  no gaps.
- Islands without a copy number are dropped. The number of islands dropped is
  printed to standard error (not with `-q`).
- It works with every output format. The copy numbers are written only with
  `--measures kmer`.
- The advice for `kmer` above applies: whole assembly, a file rather than
  standard input. The input is read once more if shores, shelves, open sea or
  clusters are requested.
- The score track of `detect hmm --track` is not filtered.

**Does it help?** The filter always removes repeated sequence, which can be
useful in itself, for example when short reads cannot be placed there. Passing it
means "not repeated", not "a real island". Whether the islands left are more
often non-methylated depends on the species. In seven vertebrates, islands were
compared with regions that experiments found non-methylated; "confirmed" islands
overlap such a region:

| species | does a cut-off of 3 to 5 raise the share of confirmed islands? |
|---|---|
| human, zebrafish, frog | yes, clearly |
| mouse, lizard | yes, but the experiment (Bio-CAP) could not measure most of the islands removed, so they may or may not be methylated |
| chicken | hardly: there is almost nothing to remove |
| platypus | a little, but it loses many confirmed islands: 20–40% at `N` = 3 and 16–31% at `N` = 5, depending on the detector |

For any other species, no rule we know of tells in advance. Compare with
methylation data if there are any; otherwise annotate instead of filtering.

**Choosing N.** Look at the distribution of `kmer_copies` first
(`--measures kmer -f tsv`). Where the filter helps, 3 to 5 is a good start; the
lower one is stricter. A cut-off of 1 is too strict: it drops more than half of
the confirmed islands in human.

How much it helps also depends on the detector. At `N` = 5, the share of islands
that are confirmed, before → after, and in brackets the share of the confirmed
islands that is kept, in two of the species with a clear gain:

| detector | hg38 | danRer7 |
|---|---|---|
| `ucsc` | 0.41 → 0.73 (94%) | 0.16 → 0.46 (83%) |
| `ggf` | 0.14 → 0.37 (84%) | 0.09 → 0.17 (79%) |
| `takai-jones` | 0.72 → 0.84 (97%) | 0.14 → 0.43 (89%) |
| `cpgcluster` | 0.29 → 0.52 (92%) | 0.13 → 0.37 (82%) |
| `hmm` | 0.40 → 0.54 (97%) | 0.15 → 0.44 (80%) |

In danRer7, 54% of the `ucsc` islands kept are still not confirmed. The
experiments cover a limited set of tissues, so an island outside their regions is
not necessarily a false one.

Limits: in a polyploid genome, or an assembly with many duplicated or uncollapsed
sequences, real islands may occur in several copies, and 5 may be too strict. We
expect this but have not tested it.

In a paper, state the cut-off, the cpgisle version, and which sequences were left
out of the counts. `tsv`, `gff3` and `json` output records all three at the start
(unless `--no-header` is given); `bed`, `ucsc` and `ndjson` do not.

`flank_contrast` is for looking at, not for filtering: in human and mouse the
non-methylated islands have the lower contrast for most detectors, in zebrafish
the higher.

Definitions: [ALGORITHMS.md](ALGORITHMS.md) §8. Evaluation, species by species:
[Copy number](https://bx-dojo.github.io/cpgisle-analyses/copy-number.html) on the
comparisons website.

## Output formats

`-f/--format` selects the format and `-o/--output` the file (default: standard
output). An output name ending in `.gz` or `.bgz` is written bgzip-compressed,
so it can be indexed with `tabix`. `--prefix P` writes one file per feature
kind instead: `P.islands.<ext>`, `P.shores.<ext>`, `P.shelves.<ext>`,
`P.opensea.<ext>`, `P.clusters.<ext>`.

Features are ordered by contig (input order), start, end and kind. IDs are
numbered per kind across the whole output: `cgi_000001`, `shore_000001`,
`shelf_…`, `opensea_…`, `cluster_…`.

### `bed` (default)

BED6: `chrom start end name score strand`, with name = feature ID, score = 0
and strand = `.`:

```
planted	1200	1794	cgi_000001	0	.
```

`--bed-extra` appends `kind side parents length cpg gc_fraction obs_exp
p_value` and the requested [measures](#quality-measures). `--track-line` writes a UCSC `track` line first.

### `ucsc`

The UCSC `cpgIslandExt` table layout (islands only, no header): `bin chrom
chromStart chromEnd name length cpgNum gcNum perCpg perGc obsExp`. It
can be used wherever that table is expected. `obsExp` is computed exactly, and
`gcNum` is the true C + G count, so a few rows differ in those two columns
from UCSC's own files, which carry single-precision rounding.

### `tsv`

A provenance line (tool version and every result-affecting parameter), then a
header and one row per feature:

```
## cpgisle 0.5.1 detect ucsc min_length=200 min_gc=0.5 … inputs=planted.fa
#chrom	start	end	id	kind	side	parents	members	length	cpg	c	g	n	gc_fraction	cpg_fraction	obs_exp	score	p_value	algorithm
planted	1200	1794	cgi_000001	island	.	.	.	594	72	205	207	0	0.6936	0.2424	1.0078	703	.	ucsc
```

| column | meaning |
|---|---|
| `id`, `kind`, `side` | feature ID; `island`, `shore`, `shelf`, `opensea`, `cluster`; `north`/`south` for flanks |
| `parents` | islands a flank or cluster belongs to (comma-separated IDs) |
| `members` | number of islands in a cluster |
| `length`, `cpg`, `c`, `g`, `n` | counts over `[start, end)` |
| `gc_fraction`, `cpg_fraction`, `obs_exp` | `(c+g)/length`, `2·cpg/length`, the chosen obs/exp formula |
| `score` | `ucsc`: segment score; `cpgcluster`: −log10 p; `hmm`: Viterbi log-odds (bits) or mean posterior |
| `p_value` | `cpgcluster` only |
| `algorithm` | the detector (`.` in `annotate`) |
| `kmer_copies`, `flank_contrast` | only with `--measures`: [quality measures](#quality-measures) |

Empty fields are `.`. Fractions have 4 decimals, and p-values are printed in
scientific notation. `--no-header` leaves out the provenance line. The
provenance never includes `--threads`, `--chunk-size` or the output path, so
the output is byte-identical however it was run.

### `gff3`

1-based closed coordinates, source `cpgisle`. Islands have type
`CpG_island` (SO:0000307). Shores, shelves, open sea and clusters have the
types `CpG_shore`, `CpG_shelf`, `open_sea` and `CpG_island_cluster`, with a
`Note` saying they are not Sequence Ontology terms. Attributes: `ID`,
`Parent`, `side`, `members`, `cpg`, `gc`, `obs_exp`, `p_value`, and with
`--measures` `kmer_copies` and `flank_contrast`.

### `json`, `ndjson`

`ndjson`: one JSON object per feature and line, with the TSV column names
(`null` for empty fields, `parents` as an array, floats in full precision).
`json`: one document `{"tool": {"name", "version", "provenance"},
"features": [...]}`.

### Genome browsers

BED and bedGraph files load directly into IGV and the UCSC browser. For
large files, convert them with UCSC's `bedToBigBed` and `bedGraphToBigWig`,
using the `.fai` as the chrom sizes:

```bash
cpgisle detect hmm --mask soft hg38.fa --track post.bedgraph -o hmm.bed
bedGraphToBigWig post.bedgraph hg38.fa.fai post.bw
```

## The HMM: decoding, tracks, parameters

`detect hmm` is a two-state hidden Markov model (island / background). Each
state emits the next base from its own first-order Markov chain, using
Durbin et al.'s (1998) Table 3.1. The mean island and background lengths are
300 and 30 000 bp, chosen by simulation (see
[validation/hmm_m7.md](validation/hmm_m7.md)). Sequences are split at runs of
more than `--break-n` (1000) N.

- `--decode viterbi` (default): islands are the island-state runs of the most
  likely state path. `score` = log-odds of the island in bits.
- `--decode posterior`: islands are runs where P(island) ≥ `--min-post`
  (0.5). `score` = mean posterior. `--min-post 0.9` gives fewer, more
  certain islands.
- The HMM has no filters by default. `--min-length`, `--min-gc` and
  `--min-obs-exp` (all `≥`) can be added.
- `--track PATH` writes the per-base posterior P(island) as bedGraph (with
  either decoding). It uses `--track-decimals` (2) decimals and merges
  touching bases with the same value into one line. Positions in long N runs
  are left out. A `.gz` name gives bgzip output, and `-` writes the track to
  stdout (the islands then need `-o`). For hg38 the track has 19 M lines
  (537 MB); use `bedGraphToBigWig` for browsers.

### Parameter files and `hmm-fit`

`--params FILE` replaces the built-in model with a TOML file:

```toml
[transitions]
island_length = 300          # mean lengths (bp), > 1
background_length = 30000

[island]                     # row: previous base; columns: next base A C G T
A = [0.180, 0.274, 0.426, 0.120]
C = [0.171, 0.368, 0.274, 0.188]
G = [0.161, 0.339, 0.375, 0.125]
T = [0.079, 0.355, 0.384, 0.182]

[background]
A = [0.300, 0.205, 0.285, 0.210]
C = [0.322, 0.298, 0.078, 0.302]
G = [0.248, 0.246, 0.298, 0.208]
T = [0.177, 0.239, 0.292, 0.292]
```

Every key is required. Probabilities must be positive, and each row must sum
to 1 within 0.01 (rows are rescaled to exactly 1).

`cpgisle hmm-fit` writes such a file:

```bash
# Supervised: count dinucleotides and transitions inside / outside known islands
cpgisle hmm-fit --genome mm39.fa --islands mm39_islands.bed -o mm39.toml
# Unsupervised: Baum–Welch from the built-in model (or --params FILE)
cpgisle hmm-fit --genome genome.fa --baum-welch -o fitted.toml
cpgisle detect hmm --params mm39.toml mm39.fa -o islands.bed
```

`--pseudocount` (1) is added to every count. Baum–Welch stops after
`--max-iterations` (100) or when the log-likelihood gain per base drops below
`--tolerance` (1e-7). It reads the genome once per iteration (hg38: 22
iterations, 3 minutes on 16 threads).

**Caution:** on real genomes unsupervised Baum–Welch converges to a split
between GC-rich and AT-rich background, not to CpG islands (hg38: mean
lengths 215 / 529 bp, 730 000 "islands"). For detection, use the built-in
parameters or a supervised fit.

## Composition: `stats` and `profile`

`cpgisle stats` gives one row per contig and a `#total` line:

```
#chrom	length	acgt	n	c	g	cpg	gc_fraction	cpg_fraction	obs_exp	cpg_median_distance
chr21	46709983	40088619	6621364	8185244	8226381	462299	0.4094	0.0115	0.2752	35
```

Fractions and obs/exp are computed over the ACGT bases, so assembly gaps do
not dilute them. `cpg_median_distance` is the CpGcluster distance threshold
of that contig.

`cpgisle profile` computes metrics in sliding windows of `--window` (200) bp
every `--step` (= window) bp:

| metric | value |
|---|---|
| `gc` | (C + G) / ACGT bases |
| `obs-exp` | observed/expected CpG ratio (`--obs-exp-formula`) |
| `cpg-density` | CpGs per ACGT base |
| `cpg-count` | number of CpGs |

Windows with fewer than half ACGT bases have no value (`.` in TSV, left out
of bedGraph) except `cpg-count`. TSV (default) has one row per window, with
the full window coordinates. In bedGraph (`-f bedgraph`, one metric;
several metrics with `--prefix P` write `P.<metric>.bedgraph`), each value
covers the central `step` bases of its window, so the intervals tile the
contig:

```bash
cpgisle profile --metric gc,obs-exp -f bedgraph --window 500 --step 100 --prefix hg38 hg38.fa
```

## Performance

- `-t/--threads N` sets the worker threads; 0 (default) uses all logical
  cores. Output is identical for every thread count.
- `--chunk-size BP` (default 10 Mb) splits long contigs into chunks that
  are processed in parallel and stitched together exactly. Results are
  identical for every chunk size; `0` turns chunking off.
- Memory is about (threads + 2) × the largest contig (hg38: 250 MB on one
  thread, 2.2 GB on 16).

hg38, 16 threads, `hg38.fa` with `.fai`, `--mask soft`:

| command | wall time |
|---|---:|
| `detect ucsc` | 1.5 s |
| `detect cpgcluster` | 1.2 s |
| `detect takai-jones` | 2.2 s |
| `detect ggf` | 3.1 s |
| `detect hmm` (Viterbi / posterior) | 3.0 s / 8.7 s |
| `profile`, all metrics, TSV (8 threads) | 10.4 s |

Without masking, `detect ucsc` takes 1.5 s, and 14 s with `--measures kmer`,
which looks up every k-mer of the assembly (145 s on one thread); `--measures
flank` adds almost nothing.

More numbers, including comparisons with other tools, are in
[BENCHMARKS.md](BENCHMARKS.md).

## Logging, errors, exit codes

Messages go to stderr; stdout carries only data. Exit codes: `0` success,
`1` runtime or data error (unreadable file, malformed input, invalid
parameter file), `2` usage error (unknown or conflicting options). Warnings
(empty or all-N contigs, characters other than ACGTN, requested contigs not
found) do not stop the run.

An output file that is also an input, or two outputs with the same file name,
are usage errors: writing would destroy the data. An input that cannot be
opened leaves existing output files as they are.

## Web version

<https://bx-dojo.github.io/cpgisle/app/> runs `detect` and `annotate` in
the browser, compiled to WebAssembly. **Files are not uploaded**: they are
read in slices from your computer, and the results are made there.

1. Add files: drop them on the page, choose them, or paste a sequence.
   FASTA (plain, gzip, bgzip, bzip2) and 2bit; xz and zstd are not supported
   in the browser. For `annotate`, also the island BED and chrom sizes.
2. Choose the algorithm (or `annotate`) and set its options. The form is
   generated from the command line's own definition, so it has the same
   options, defaults and help texts. The options `-h` leaves out are under
   **Advanced options**, closed at first; its title counts the ones you
   changed.
3. The page shows the equivalent `cpgisle` command line. You can edit it
   (paths name the files you added). **Run** runs exactly that command line.
4. Results: the output files as downloads (`-o`, `--prefix`, `--track`;
   without `-o` the output is `cpgisle.<format>`), the warnings and
   information the CLI would log, a feature table, and a plot per contig
   (islands, shores, shelves, clusters; GC fraction and obs/exp in up to
   1000 bins). The table and plot hold up to 200 000 features; the downloads
   have all of them.

The output is byte-identical to the CLI's (tested in CI). The browser uses
one thread, so large inputs take longer than with the CLI: hg38 chr21 takes
about 1 s with `ucsc` and 4 s with `hmm`, and the whole of hg38 (2bit) about
70 s with `ucsc` (`docs/BENCHMARKS.md`, M9), or about 5 min with `--measures
kmer`. Memory is limited to 4 GB (the
largest human chromosome works). **Load an example** loads the HOXA cluster
of hg38 (chr7:27,090,001–27,260,000); with `--mask soft`, `ucsc` finds the
37 islands of the UCSC track in this region.

## References

Cite the software (Zenodo,
[doi:10.5281/zenodo.25026125](https://doi.org/10.5281/zenodo.25026125);
[CITATION.cff](../CITATION.cff)) and the method you used:

- **ucsc**: Larsen F, Gundersen G, Lopez R, Prydz H (1992). CpG islands as
  gene markers in the human genome. *Genomics* 13:1095–1107.
  doi:[10.1016/0888-7543(92)90024-M](https://doi.org/10.1016/0888-7543(92)90024-M).
  UCSC Genome Browser, CpG Islands track (`cpgIslandExt`) description.
  Ruzzo WL, Tompa M (1999). A linear time algorithm for finding all maximal
  scoring subsequences. *Proc Int Conf Intell Syst Mol Biol (ISMB)*
  1999:234–241.
- **ggf**, obs/exp: Gardiner-Garden M, Frommer M (1987). CpG islands in
  vertebrate genomes. *J Mol Biol* 196:261–282.
  doi:[10.1016/0022-2836(87)90689-9](https://doi.org/10.1016/0022-2836(87)90689-9).
- **takai-jones**: Takai D, Jones PA (2002). Comprehensive analysis of CpG
  islands in human chromosomes 21 and 22. *PNAS* 99:3740–3745.
  doi:[10.1073/pnas.052410099](https://doi.org/10.1073/pnas.052410099).
- **cpgcluster**: Hackenberg M, Previti C, Luque-Escamilla PL, Carpena P,
  Martínez-Aroza J, Oliver JL (2006). CpGcluster: a distance-based algorithm
  for CpG-island detection. *BMC Bioinformatics* 7:446.
  doi:[10.1186/1471-2105-7-446](https://doi.org/10.1186/1471-2105-7-446).
- **hmm**: Durbin R, Eddy SR, Krogh A, Mitchison G (1998). *Biological
  Sequence Analysis*, ch. 3. Cambridge University Press.
  doi:[10.1017/CBO9780511790492](https://doi.org/10.1017/CBO9780511790492).
- `--measures kmer`: the idea of finding repeats from the genome's own k-mer
  counts. Morgulis A, Gertz EM, Schäffer AA, Agarwala R (2006). WindowMasker:
  window-based masker for sequenced genomes. *Bioinformatics* 22:134–141.
  doi:[10.1093/bioinformatics/bti774](https://doi.org/10.1093/bioinformatics/bti774).
  Girgis HZ (2015). Red: an intelligent, rapid, accurate tool for detecting
  repeats de-novo on the genomic scale. *BMC Bioinformatics* 16:227.
  doi:[10.1186/s12859-015-0654-5](https://doi.org/10.1186/s12859-015-0654-5).
- `--obs-exp-formula saxonov`: Saxonov S, Berg P, Brutlag DL (2006). A
  genome-wide analysis of CpG dinucleotides in the human genome distinguishes
  two distinct classes of promoters. *PNAS* 103:1412–1417.
  doi:[10.1073/pnas.0510310103](https://doi.org/10.1073/pnas.0510310103).
