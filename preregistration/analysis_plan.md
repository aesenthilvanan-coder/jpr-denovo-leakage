# Pre-registered analysis plan

**Project:** Homology leakage in deep de novo peptide sequencing benchmarks.
**Timestamp of this version:** 2026-09-07 (to be frozen as a git tag `prereg-v1` before any
model inference is run; the homology census below is deterministic and reads only public
peptide lists, so it carries no researcher degrees of freedom that a pre-registration would
constrain — it is included here for completeness).

This plan is written **before** running any deep-learning inference. It fixes the questions,
the datasets, the model list, the homology-distance definitions, the primary metrics, and
the statistical tests. Deviations will be reported as deviations.

---

## 1. Questions and decision rules

| ID | Operational statement | Primary metric | Decision rule |
|----|-----------------------|----------------|---------------|
| Q1 | Fraction of test peptides with ≥ 1 training peptide at (a) exact match, (b) edit distance ≤ 1, (c) edit distance ≤ 2, (d) shared contiguous 7-mer, (e) same MMseqs2 protein cluster (30 % id, 80 % cov). | Leakage rate per (test set × training corpus × definition). | Descriptive; report with bootstrap 95 % CI over test peptides. |
| Q2 | Peptide-level precision (exact, I/L-equivalent) and AA-level precision/recall on full vs homology-decontaminated test subset. | Δprecision = precision(full) − precision(decontaminated), per model. | Paired BCa bootstrap over spectra (10 000 resamples); Holm–Bonferroni across models; report effect size + 95 % CI. "Material" = CI excludes 0 **and** point estimate ≥ 2 percentage points. |
| Q3 | Accuracy as a function of homology-distance bin: {identical, ≤ 1, ≤ 2, k-mer-only, cluster-only, distant}. | Precision per bin, per model. | Jonckheere–Terpstra trend test (H1: precision decreases as distance increases); report standardised JT statistic + per-bin precision curve. |
| Q4 | Calibration of native confidence scores, full vs distant subset. | Expected Calibration Error (15 equal-width bins), Brier score, Spearman(score, correctness). | ΔECE = ECE(distant) − ECE(full) with bootstrap 95 % CI. |
| Q5 | Precision–coverage of the recalibrated + abstaining wrapper at a target entrapment-verified error rate. | Coverage at entrapment-verified 5 % and 10 % error; AUC of the precision–coverage curve. | Compare wrapper vs native-threshold vs Winnow (zero-shot) by paired bootstrap on AUC. |
| Q6 | Does the entrapment-estimated error track the ground-truth error on ProteomeTools synthetic peptides? | Estimated vs true FDR, 10 points along the score axis. | Linear fit; estimator declared valid if the 95 % CI for slope contains 1 and for intercept contains 0. |

## 2. Datasets (accessions fixed here; see `data/DATASETS.md` for checksums)

**Test sets:** nine-species benchmark v1; nine-species benchmark revised (v2); multi-species
benchmark "main" and "balanced" splits (Wen & Noble 2024).
**Training-corpus references:** MassIVE-KB v1 peptide library; ProteomeTools (PXD004732).
**External:** two phylogenetically distant PRIDE datasets, chosen in week 1 by the rule in
§5; one HLA class-I immunopeptidomics dataset.
**Models:** Casanovo v4 (nine-species-CV checkpoint **and** MassIVE-KB checkpoint, analysed
separately); InstaNovo + InstaNovo+ (diffusion); ContraNovo; π-HelixNovo; PepNet. AdaNovo
and Pairwise-Attention are optional additions if compute allows. Minimum viable set for the
paper: 4 models.

## 3. Homology-distance definitions (frozen)

Peptides are compared as amino-acid strings after: (i) removing modification annotations
(sequence backbone only), (ii) mapping I and L to a single symbol `J` (the standard de novo
convention; results are **also** reported with I/L distinguished as a sensitivity analysis),
(iii) upper-casing. A test peptide `p` is assigned the **minimum** applicable distance class
against a training corpus `T`:

0. `identical`  — `p ∈ T` (as J-collapsed strings).
1. `edit<=1`    — `min_{t∈T} Levenshtein(p, t) == 1`.
2. `edit<=2`    — `min_{t∈T} Levenshtein(p, t) == 2`.
3. `kmer`       — not 0–2, but `p` shares a contiguous k-mer (k = 7 primary; k ∈ {6, 8, 9}
   as sensitivity) with some `t ∈ T`.
4. `cluster`    — not 0–3, but the source protein of `p` is in the same MMseqs2 cluster
   (`--min-seq-id 0.3 -c 0.8 --cov-mode 1`) as the source protein of some `t ∈ T`.
5. `distant`    — none of the above.

The **decontaminated benchmark** = peptides in class `distant`. A secondary
"cluster-excluded" benchmark = classes `distant ∪` (nothing) i.e. same thing; a looser
"identity-and-near-excluded" benchmark = classes `{kmer, cluster, distant}` is also released
for users who reject the k-mer / cluster criteria.

Edit distance ≤ 2 is computed with a **symmetric-delete index** (all deletion neighbourhoods
up to depth 2) over the training peptide set; candidate pairs are verified with exact
Levenshtein. Length filter: only training peptides with `abs(len(t) - len(p)) <= 2` are
considered (a necessary condition for edit distance ≤ 2).

## 4. Statistics (frozen)

- All Δ metrics: paired BCa bootstrap over **spectra** (the resampling unit), 10 000
  resamples, seed `configs/census.yaml:bootstrap_seed` (= 20260907).
- Multiplicity: Holm–Bonferroni within each family of tests (one family = one metric across
  all models).
- Monotone trend: Jonckheere–Terpstra, distance class as the ordered factor.
- AUC comparisons: bootstrap (same resamples) difference in AUC with 95 % CI.
- Report order: effect size, 95 % CI, then p-value. No result is called "significant"
  without a pre-registered test **and** a CI.

## 5. External-dataset selection rule (applied in week 1, recorded as a deviation log)

From PRIDE, restricted to CC-BY / PXD datasets with a high-quality reference proteome
(UniProt reference proteome, BUSCO completeness ≥ 90 %): pick the two datasets whose
organism has the **lowest** peptide representation in MassIVE-KB ∪ ProteomeTools (measured
by the fraction of the organism's tryptic peptidome present in those corpora), subject to
each dataset yielding ≥ 10 000 PSMs at 1 % PSM-FDR from a standard Sage search. Candidate
clades pre-screened: an archaeon (*Sulfolobus*/*Haloferax*), a protist (*Plasmodium
falciparum*, *Tetrahymena thermophila*), a non-model plant, an extremophile bacterium.

## 6. Things that would falsify or shrink the paper (declared in advance)

- If Q1 leakage rates for the `distant`-excluded set are < 5 % across all corpora/definitions,
  H1 is **not supported**; the paper reports this as a reassuring result and the contribution
  becomes the calibration/abstention wrapper (Q4–Q6).
- If Q2 Δprecision CIs include 0 for ≥ 4 of the models, H2 is **not supported**.
- If Q4 ΔECE CI includes 0, H3 is **not supported**.
- If Q5 shows the wrapper does not beat the native threshold, H4 is **not supported**;
  we report "simple recalibration suffices; homology features add nothing".
