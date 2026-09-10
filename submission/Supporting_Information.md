---
title: "Supporting Information for: Homology Leakage in Deep De Novo Peptide Sequencing Benchmarks: A Structural Census and a Decontaminated, Calibration-Aware Evaluation Resource"
author:
  - Aaryan Senthilvanan
date: "2026"
geometry: margin=1in
fontsize: 11pt
---

# Supporting Information

*Homology Leakage in Deep De Novo Peptide Sequencing Benchmarks: A Structural Census and a
Decontaminated, Calibration-Aware Evaluation Resource*

Aaryan Senthilvanan

> Sections tied to the structural census (S2, S4, S5, S6, S7) are populated from
> `results/census/`. Sections tied to model inference (S1, S8) are specified for the
> planned extension (main text §4.5).

## S1. External-dataset selection rule (for §4.5)

From PRIDE, restricted to CC-BY / PXD datasets with a UniProt reference proteome of BUSCO
completeness >= 90 %, choose the two datasets whose organism has the lowest fraction of its
tryptic peptidome present in MassIVE-KB / ProteomeTools, subject to each yielding >= 10,000
PSMs at 1 % PSM-FDR from a standard Sage search. Pre-screened clades: an archaeon
(*Sulfolobus* / *Haloferax*), a protist (*Plasmodium falciparum*, *Tetrahymena
thermophila*), a non-model plant, an extremophile bacterium. Plus one HLA class-I
immunopeptidomics dataset (non-tryptic). Final accessions recorded in `data/DATASETS.md`
at selection time.

## S2. Homology engine — extended methods and complexity

**Normalisation.** `denovo_leakage.peptides.normalize`: strip bracketed / inline-mass
modifications, upper-case, map I, L -> J, drop non-standard residues.

**Classes and structures.**

- *identical*: Python `set` membership, O(1).
- *edit <= 1 / <= 2*: inverted q-gram index (`array('i')` postings). For a query of length
  *m*, disjoint blocks of size *q* = 5 if floor(m/5) >= 3 else *q* = 3. Lemma: with floor(m/q) >=
  cap + 1, any corpus peptide within Levenshtein *cap* shares >= 1 verbatim block => the
  candidate set has no false negatives. Verification: banded capped Levenshtein
  (`rapidfuzz.distance.Levenshtein`, `score_cutoff = cap`).
- *k-mer* (k = 7): `set` of the corpus's distinct 7-mers; membership query over the query's
  7-mers.
- *k-mer gate*: for *m* >= k*(cap + 1) = 21, Levenshtein <= cap => shared 7-mer, so a peptide
  with no shared 7-mer is at best *cluster* / *distant* and the edit-distance test is
  skipped. This makes the *leaked vs distant* partition exact without an all-pairs scan.
- *cluster*: MMseqs2 `cluster` on the union of source proteins, `--min-seq-id 0.3 -c 0.8
  --cov-mode 1`; a test peptide is *cluster* if its source protein's cluster contains a
  corpus peptide's protein. Not evaluated in the headline run (folded into *distant* => leak
  rate is a lower bound).

**Refinement subsample.** The identical / Levenshtein <= 1 / Levenshtein <= 2 / 7-mer split
among leaked peptides is obtained by re-running the engine with `subclassify = True` on a
seeded random subsample (n = 15,000 / fold) with the full edit-distance test;
`max_posting = 40,000` skips ultra-common q-gram blocks in candidate generation for that
subsample only (never for the exact leaked-vs-distant partition). In the run reported here
the exact and 7-mer classes are resolved for the full peptidome (13.6 % and 64.6 %
pooled); the Levenshtein <= 1 vs <= 2 split within the 7-mer-sharing set is produced by
`scripts/20_run_homology_census.py` and is not part of the headline numbers.

**Complexity.** Build: O(Σ |corpus peptide|) for the three indexes. Fast classify:
O(Σ (m − 6)) 7-mer lookups + O(1) exact lookups. Peak RSS for the nine-fold LOSO run: see
`results/census/run_meta.json`.

**Tests.** `tests/` — 82 engine / stat / calibration tests including
`test_random_matches_naive` (capped Levenshtein vs naïve DP over random peptides),
`test_disjoint_block_filter_is_complete_for_cap2` (filter completeness vs brute force),
`test_kmer_gate_is_sound` (gate lemma), `test_bca_binary_matches_generic` and
`test_bca_binary_scales_to_million` (fast BCa vs generic BCa).

## S3. Census with I and L distinguished

`configs/census.yaml: ablation.il_distinguished: [false, true]`; re-run
`scripts/27_census_ablations.py`. Table S3 reports pooled leak / identical / distant rates
with I/L collapsed (main text) and with I/L distinct. Expectation: the *identical* rate
drops (I-L substitutions become edit-1) while the *any-leak* rate is nearly unchanged.

## S4. Per-species tables and QC

Table S4a: per-species unique tryptic peptide counts, source-protein counts,
`reviewed_only` flag (from `data/interim/digest_summary.json`; main-text Table 1). Table
S4b: per-species class fractions with 95 % CIs (from
`results/census/leakage_by_species.csv`). Table S4c: effect of adding the MMseqs2
`cluster` class (`scripts/25_cluster_class.py`). Figure S4: peptide length and
missed-cleavage distributions per species.

## S5. Sensitivity analyses

`scripts/27_census_ablations.py` sweeps: `kmer_k  in  {6, 7, 8, 9}`; `edit_cap  in  {1, 2}`;
`missed_cleavages  in  {0, 1, 2}`; `min_len  in  {7, 9, 12}`; `max_posting  in  {20000, 40000, ∞}`
(refinement split only); MMseqs2 `min_seq_id  in  {0.30, 0.40}`. Table S5 reports the pooled
distant rate under each; the headline conclusion (most of each held-out peptidome is
homologous) holds across all tested settings.

## S6. Software versions, dataset accessions, licences

From `results/census/run_meta.json` and `environment.yml`: Python 3.11, NumPy, pandas,
SciPy, scikit-learn, statsmodels, `rapidfuzz`, MMseqs2 15-6f452. UniProt proteome
accessions and SHA256: `data/raw/proteomes/MANIFEST.json`. Benchmark / corpus / model
accessions and licences: `data/DATASETS.md`.

## S7. Pre-registered analysis plan

Reproduced verbatim from `preregistration/analysis_plan.md` (git tag `prereg-v1`).

## S8. Model-benchmark details (for §4.5)

Per-model checkpoint hashes, exact inference commands, decoding parameters, runtimes, and
the positive-control comparison (reproduced vs published nine-species precision). Entrapment
construction (foreign-proteome entrapment peptides, 1:1 ratio, r-factor). Recalibrator
feature definitions and the species-disjoint training split. From `configs/models.yaml`,
`configs/calibration.yaml`, and `results/inference/`, `results/calibration/` once the GPU
run completes.
