# Prior art (survey, 2026-11-23)

Purpose: inform algorithm choice, output conventions and validation oracles.
**Reuse ideas and published methods only, never code.** Several of these tools are
GPL or carry restrictive licenses.

## Algorithm families and tools

| Family | Tool | Language / form | Notes | Link |
|---|---|---|---|---|
| Running score / max segments | UCSC `cpg_lh` | C (kent source tree) | Produces the UCSC `cpgIslandExt` track: +17 per CG, −1 otherwise, maximal scoring segments, then GC ≥ 50%, length > 200, O/E > 0.6. Our main validation oracle. Licensed under UCSC terms; do not copy. | https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cpgIslandExt |
| Threshold / window | EMBOSS `cpgplot`, `cpgreport`, `newcpgreport`, `newcpgseek` | C, GPL | Classic window-based reports; useful black-box comparison for `window` mode. | https://bioweb.pasteur.fr/docs/modules/EMBOSS/6.6.0/nucleic_cpg_islands_group.html |
| Threshold / window | CpGIScan | C++ | "Ultrafast" sliding-window tool parameterized by length, GC, O/E (defaults 500 bp / 55% / 0.65, the Takai–Jones values), multithreaded, GFF output. GPL-2.0; prebuilt 1.0 binaries in the repository (last change 2017). README cites Jian et al., Curr Bioinform 11:1–4 (2016). Black-box comparison only (M8, `docs/BENCHMARKS.md`). | https://github.com/jianzuoyi/CpGIScan |
| Threshold / window | `marceelrf/cpg` | **Rust** | Only Rust CGI tool found. `finder` with GGF-1987 (default) and Takai–Jones-2002 presets or custom thresholds; `stats`, `profiler` subcommands; FASTA input; table/tsv/json output. Early stage (v0.1.0, 1 star), no license file seen, no multithreading/shores/merging mentioned. Black-box comparison only. | https://github.com/marceelrf/cpg |
| Threshold / window | CpGProD, CpGIE, CpGIS, CpGPAP | web / various | Older window-based predictors; CpGPAP adds parameter optimization. Low priority. | https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3313849/ |
| Distance clustering | CpGcluster | (see repo) | Hackenberg et al. 2006. Only parameter: distance between consecutive CpGs; islands start/end with CpG; p-value per cluster; integer arithmetic. | https://github.com/bioinfoUGR/cpgcluster · paper https://www.ncbi.nlm.nih.gov/pmc/articles/PMC1617122/ |
| Distance clustering | GenomeCluster / gCluster | Java | Generalization to any DNA word ("CG" → CpG islands). | https://github.com/bioinfoUGR/genomecluster · https://bioinfo2.ugr.es/gCluster/ |
| Distance clustering | CpGislandDB | database | Precomputed CpGcluster islands for hg38, hg19 and others → validation oracle for `cpgcluster` mode. | https://bioinfo2.ugr.es/CpGislandDB |
| HMM | makeCGI (Wu & Irizarry) | R | Probability scores, species-generalized; Biostatistics 2010. | https://pmc.ncbi.nlm.nih.gov/articles/PMC2883304 · https://pmc.ncbi.nlm.nih.gov/articles/PMC2962567 |
| HMM | CPGIFinder | Python | Small Durbin-style Viterbi implementation; reference for expected behaviour only. | https://github.com/Jearce/CPGIFinder |

## Shores and shelves conventions
- Consensus: shores = up to 2 kb from the island; shelves = 2–4 kb; "open sea"
  = everything else (Illumina methylation array annotation uses north/south
  shore/shelf labels).
- Common manual recipe: `bedtools slop -b 2000` → `bedtools merge` →
  `bedtools subtract` islands (and analogous for shelves). Bioconductor `annotatr`
  provides these as annotations.
  - https://biostars.org/p/136688
  - https://bioconductor.org/packages/devel/bioc/vignettes/annotatr/inst/doc/annotatr-vignette.html

## Method literature (cite in docs/help)
- Gardiner-Garden M, Frommer M. CpG islands in vertebrate genomes. *J Mol Biol* 1987.
- Larsen F, Gundersen G, Lopez R, Prydz H. CpG islands as gene markers in the human genome. *Genomics* 1992.
- Takai D, Jones PA. Comprehensive analysis of CpG islands in human chromosomes 21 and 22. *PNAS* 2002.
- Hackenberg M et al. CpGcluster: a distance-based algorithm for CpG-island detection. *BMC Bioinformatics* 7:446, 2006.
- Hackenberg M et al. Prediction of CpG-island function: CpG clustering vs. sliding-window methods. *BMC Genomics* 11:327, 2010. Notes that window-based islands can spuriously merge distinct islands (relevant to our merge default = off).
- Saxonov S, Berg P, Brutlag DL. A genome-wide analysis of CpG dinucleotides in the human genome… *PNAS* 2006 (alternative O/E).
- Ruzzo WL, Tompa M. A linear time algorithm for finding all maximal scoring subsequences. *ISMB* 1999.
- Durbin R, Eddy S, Krogh A, Mitchison G. *Biological Sequence Analysis*. 1998 (ch. 3).
- Wu H, Caffo B, Jaffee HA, Irizarry RA, Feinberg AP. Redefining CpG islands using hidden Markov models. *Biostatistics* 11(3):499–514, 2010.
- Irizarry RA, Wu H, Feinberg AP. A species-generalized probabilistic model-based definition of CpG islands. *Mamm Genome* 2009.

## Island quality measures (literature check, 2026-12-21)

Checked before any novelty claim for the per-island measures that separate
real CpG islands from compositional or repeat-derived calls (the candidates
are listed in the brief to the cpgisle-analyses session; DESIGN has nothing
yet). Web search plus the full text (in part) of Hackenberg 2006, Hackenberg
2010, Bock 2007, Su 2010 and Mendizabal & Yi 2016; the other entries were
checked at the level of the abstract. Not a systematic review: "not found"
below means not found in this search.

Per-island scores and evaluations of island sets:
- Bock C, Paulsen M, Tierling S, Mikeska T, Lengauer T, Walter J. CpG island
  methylation in human lymphocytes is highly correlated with DNA sequence,
  repeats, and predicted DNA structure. *PLoS Genet* 2(3):e26, 2006.
  1,184 DNA attributes scored on 132 islands of chromosome 21.
- Bock C, Walter J, Paulsen M, Lengauer T. CpG island mapping by epigenome
  prediction. *PLoS Comput Biol* 3(6):e110, 2007. "CpG island strength": a
  per-island score from repeat distribution, predicted DNA helix structure
  and CpG island attributes, trained on epigenome data of human chromosomes
  21 and 22. The repeat attributes need a repeat annotation, and the models
  are trained on human methylation, promoter and chromatin data; no other
  species is tested. The closest prior work to the planned measures.
- Hackenberg M et al. *BMC Genomics* 11:327, 2010 (above). Compares island
  sets by overlap with promoters, PhastCons elements, Alu and RepeatMasker
  repeats, methylation and Polycomb domains, and notes that without
  methylation data from many tissues the number of false positives "cannot
  be assessed in this way". No sequence-only quality measure.
- Mendizabal I, Yi SV. Whole-genome bisulfite sequencing maps from multiple
  human tissues reveal novel CpG islands associated with tissue-specific
  regulation. *Hum Mol Genet* 25(1):69–82, 2016. 4,208 UCSC islands are
  methylated in all tissues studied, "likely false positives"; experimental
  islands are defined from methylation, not from sequence.
- Weber M et al. Distribution, silencing potential and evolutionary impact
  of promoter DNA methylation in the human genome. *Nat Genet* 39:457–466,
  2007. High, intermediate and low CpG promoter classes (HCP, ICP, LCP) from
  obs/exp and GC: sequence only, but built from the baseline columns.
- Han L, Su B, Li WH, Zhao Z. CpG island density and its correlations with
  genomic features in mammalian genomes. *Genome Biol* 9:R79, 2008. Island
  counts and density differ widely across ten mammals.

Per candidate measure:
- Contrast with the flanks: no published per-island measure of CpG content
  relative to the flanks found. Shores concern methylation in the flanks,
  not their CpG content.
- Local complexity: the standard score is DUST. Morgulis A, Gertz EM,
  Schäffer AA, Agarwala R. A fast and symmetric DUST implementation to mask
  low-complexity DNA sequences. *J Comput Biol* 13(5):1028–1040, 2006.
  Using it per island is an application, not a new method.
- Genome-wide k-mer copy number: an established idea for repeat detection
  without a repeat library. Morgulis A, Gertz EM, Schäffer AA, Agarwala R.
  WindowMasker: window-based masker for sequenced genomes. *Bioinformatics*
  22(2):134–141, 2006 (masks from the genome's own word counts). Girgis HZ.
  Red: an intelligent, rapid, accurate tool for detecting repeats de-novo on
  the genomic scale. *BMC Bioinformatics* 16:227, 2015. Cite both; what is
  left is its use as a per-island column and the check against soft-masking.
- CpG spacing: Su J et al. CpG_MI: a novel approach for identifying
  functional CpG islands in mammalian genomes. *Nucleic Acids Res*
  38(1):e6, 2010. Cumulative mutual information of the distances between
  neighbouring CpGs, per segment, against a background of random human
  segments (hg18) whose distribution the authors report as nearly the same
  in six mammals. Glass JL et al. CG dinucleotide clustering is a
  species-specific property of the genome. *Nucleic Acids Res*
  35(20):6798–6807, 2007: clusters without a composition threshold; some
  methylating genomes (*Takifugu rubripes*) show essentially none. A spacing
  measure must be compared with CpG_MI.
- Null model from shuffled sequence: Altschul SF, Erickson BW. Significance
  of nucleotide sequence alignments: a method for random sequence
  permutation that preserves dinucleotide and codon usage. *Mol Biol Evol*
  2(6):526–538, 1985. Jiang M, Anderson J, Gillespie J, Mayne M. uShuffle: a
  useful tool for shuffling biological sequences while preserving the k-let
  counts. *BMC Bioinformatics* 9:192, 2008. Hackenberg et al. 2006 already
  placed experimental islands in dinucleotide-shuffled non-island sequence
  of chromosome 22 for a benchmark (2.4% of predicted nucleotides outside an
  island). A per-organism, per-detector false-discovery estimate from a
  locally shuffled genome was not found.

Reference sets used by the analyses (cited there): Bio-CAP, Long et al.
2013, *eLife* 2:e00348; the Human Methylation Atlas, Loyfer et al. 2023,
*Nature* 613:355.

Outcome: none of the five candidates is new on its own. Bock et al. 2007 is
the main precedent for a per-island quality score; it needs a repeat
annotation and epigenome training data, and was built for human only. What
was not found: a set of annotation-free measures with one definition for
every organism, computed for the output of any detector (or any BED),
evaluated against experimental non-methylated regions in several vertebrates,
with a per-organism null. Any claim of novelty is limited to that, and is
made only after the analyses show the measures add to the existing columns.

Analyses done 2026-12-22 (cpgisle-analyses `reports/island-measures.md`): the
k-mer copy number adds to the existing columns in human, mouse and zebrafish for
every detector, and does about as well as soft-masking; the flank contrast adds
a little. Both are implemented (ALGORITHMS §8). Complexity, CpG spacing and
CpG_MI added little or nothing, and the shuffled-genome null depends mostly on
its window size and misses the calls on repeats, so it is not a false-discovery
rate; none of these is implemented. The k-mer measure is the WindowMasker/Red
idea applied per island and is not claimed as new.

## Gap our tool fills
No existing tool combines: multiple algorithm families behind one CLI,
multithreading, native shores/shelves/merge/cluster, many input/output formats,
and a UCSC-compatible mode, and none of the actively usable ones is in Rust with
a permissive license.
