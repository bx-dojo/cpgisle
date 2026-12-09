# Prior art (survey, 2026-11-23)

Purpose: inform algorithm choice, output conventions and validation oracles.
**Reuse ideas and published methods only — no code.** Several of these tools are
GPL or carry restrictive licenses.

## Algorithm families and tools

| Family | Tool | Language / form | Notes | Link |
|---|---|---|---|---|
| Running score / max segments | UCSC `cpg_lh` | C (kent source tree) | Produces the UCSC `cpgIslandExt` track: +17 per CG, −1 otherwise, maximal scoring segments, then GC ≥ 50%, length > 200, O/E > 0.6. Our main validation oracle. Licensed under UCSC terms — do not copy. | https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cpgIslandExt |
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
- Hackenberg M et al. Prediction of CpG-island function: CpG clustering vs. sliding-window methods. *BMC Genomics* 11:327, 2010 — notes that window-based islands can spuriously merge distinct islands (relevant to our merge default = off).
- Saxonov S, Berg P, Brutlag DL. A genome-wide analysis of CpG dinucleotides in the human genome… *PNAS* 2006 (alternative O/E).
- Ruzzo WL, Tompa M. A linear time algorithm for finding all maximal scoring subsequences. *ISMB* 1999.
- Durbin R, Eddy S, Krogh A, Mitchison G. *Biological Sequence Analysis*. 1998 (ch. 3).
- Wu H, Caffo B, Jaffee HA, Irizarry RA, Feinberg AP. Redefining CpG islands using hidden Markov models. *Biostatistics* 11(3):499–514, 2010.
- Irizarry RA, Wu H, Feinberg AP. A species-generalized probabilistic model-based definition of CpG islands. *Mamm Genome* 2009.

## Gap our tool fills
No existing tool combines: multiple algorithm families behind one CLI,
multithreading, native shores/shelves/merge/cluster, many input/output formats,
and a UCSC-compatible mode — and none of the actively usable ones is in Rust with
a permissive license.
