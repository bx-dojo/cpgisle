# Scoping: the Wu & Irizarry CpG island HMM

Status: scoping only (M7 stretch item, 2026-12-09). Nothing here is
implemented. Written from the papers' text alone, under the clean-room rule:
the authors' R code (makeCGI) was not read and must not be read.

## Sources

1. Irizarry RA, Wu H, Feinberg AP. *A species-generalized probabilistic
   model-based definition of CpG islands.* Mammalian Genome 20:674–680
   (2009). PMC2962567. **Full text read** (methods are a summary; the
   mathematics is deferred to Wu et al.).
2. Wu H, Caffo B, Jaffee HA, Irizarry RA, Feinberg AP. *Redefining CpG
   islands using hidden Markov models.* Biostatistics 11(3):499–514 (2010).
   PMC2883304. **Only partly read.** The publisher does not allow full-text
   XML download from PMC, and the HTML equations are images. Items from this
   paper marked *(unverified)* come from a partial read and must be checked
   against the PDF and its supplement
   (`biostatistics.oxfordjournals.org/cgi/content/full/kxq005/DC1`) before
   any implementation.

## The model (Irizarry et al. 2009, as printed)

- The genome is cut into non-overlapping segments of `L = 16` bp. Per segment
  `s`: `N_C(s)`, `N_G(s)`, `N_CG(s)` (counts of C, G, CpG). Hidden state
  `Y(s) ∈ {1 = CGI, 0 = baseline}`.
- Emission: conditional on `p_C(s)`, `p_G(s)` and `Y(s) = i`, `N_CG(s)` is
  Poisson with mean `a_i · L · p_C(s) · p_G(s)`. `a_1` and `a_0` are the O/E
  of islands and baseline.
- Simplification: `p_C(s) = p_G(s)` (strand symmetry), and the mean is
  rewritten as `a_i · L · p(s)² / 4`.
  - **Inconsistency in the text**: `p(s)` is called "the average
    {p_C(s) + p_G(s)}/2", but `/4` is only right if `p(s) = p_C + p_G`, the
    GC content. The text also says `p(s)` "is equivalent to the expected GC
    content". **Reading: `p(s)` = GC fraction**, so each of `p_C`, `p_G` is
    `p/2`. Confirm with Wu et al.
- `p(s)` is estimated first, as a smooth function of position: cubic splines
  fitted to the observed GC fraction `(N_C + N_G)/L`. Knots and smoothing are
  not given.
- With `p(s)` fixed, the two-state HMM on `N_CG` is fitted with "standard
  algorithms" (EM / Baum–Welch presumably). Posterior probabilities give
  island lists at chosen "specificity cutoffs"; specificity is not defined.
- Presence of islands: likelihood ratio of the 2-state vs 1-state model;
  the null distribution is not given.
- Results: 30 species; yeast and E. coli show no islands. Vertebrate `a_0 <
  0.2` (Monodelphis 0.08), fish ≈ 0.4, worms and insects ≈ 0.9; `a_1` ≈
  `a_0 + 0.3`. Many model islands are shorter than 200 bp.

## Differences in Wu et al. 2010 *(unverified)*

- Alu repeats are removed first (a known "Alu state", making it a semi-HMM),
  and the chain runs on the non-Alu sequence.
- The GC layer is itself a two-state HMM (`X(s)`: baseline / high GC) with
  normal emissions on `N_C + N_G`, plus a smooth trend `f(s)` estimated by a
  Tukey-biweight moving average (window 400 bp), iterated with the X-chain
  fit (about 5 iterations).
- The Poisson mean then depends on `a_i`, `L` and `p(s)`; a "parsimony
  assumption" ties parameters together (formula not readable).
- `L` = 8, 16 and 32 were compared; 16 gave the best association with
  epigenetic marks. Posterior cut-offs from 0.5 to 0.9995 were swept, with
  0.99 called canonical.

## Mapping onto cpgisle

| aspect | Durbin `hmm` (M7) | Wu & Irizarry |
|---|---|---|
| observation | each dinucleotide | counts per 16-bp segment |
| states | island / background | CGI / baseline (+ GC layer, + Alu in 2010) |
| emissions | 4×4 Markov tables | Poisson on `N_CG`, mean from smoothed GC |
| fitting | fixed defaults; supervised or Baum–Welch | per-genome EM (unsupervised) |
| output | Viterbi runs or posterior ≥ threshold | posterior per segment, lists at cut-offs |

What could be reused:

- `Detector` trait, per-contig pipeline, posterior track (`ScoreTrack::Runs`
  or `Dense` with `step = 16`), segment splitting at long N runs.
- The forward–backward checkpoint grid and rescaling (ALGORITHMS §4.2) on
  per-segment observations instead of per-base ones (16× fewer steps).
- Baum–Welch: the E step is the same; the M step for Poisson rates
  `a_i` given known `L · p(s)²/4` exposures is closed form
  (`a_i = Σ γ_i N_CG / Σ γ_i μ(s)`).

New work:

- GC smoothing (cubic splines, or the 2010 two-stage GC HMM): a spline
  needs knot choices the papers do not give; a dependency-free penalized
  spline or a biweight moving average would have to be specified by us.
- A genome-wide pre-pass (`needs_genome_stats` exists) and an EM loop over
  all contigs inside `detect` (today EM lives in `hmm-fit`), or a two-step
  workflow: `hmm-fit --model wu-irizarry` then `detect wu-irizarry --params`.
- Segment boundaries: how CpGs spanning two segments count, and how
  segments containing N are treated, are not stated (choose: CpG counted in
  the segment of its C; segments with any N missing).
- The 2-state vs 1-state likelihood-ratio test and the "specificity"
  definition for cut-offs.

## Open questions before planning

1. Confirm `p(s)` = GC fraction and the exact Poisson mean (2010 paper).
2. 2009 model (splines, simpler) or 2010 model (Alu state, GC HMM)?
3. Where do Alu annotations come from (RepeatMasker track as input)? This
   would add an annotation input that cpgisle does not have today.
4. Validation oracle: the published lists and genome-wide posteriors
   (rafalab.org) if still available, used as black-box output only.

Estimated size: one milestone (model, spline/smoother, EM over the genome,
posterior track, validation against the published lists), after M8 or as
part of a later research release.
