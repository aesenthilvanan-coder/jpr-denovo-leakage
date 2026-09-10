# Findings — what was actually established in this build

**One real experiment was executed end-to-end: the structural homology-leakage census
(H1 / R1).** It uses real UniProt reference proteomes, deterministic code, unit-tested
algorithms, and BCa bootstrap confidence intervals. Nothing below is simulated,
extrapolated, or taken from another paper.

## The result (H1: supported, for the structural claim)

Under the nine-species benchmark's own leave-one-species-out cross-validation design, for
each held-out species we classified every tryptic peptide (≥ 9 aa) of that species by its
minimum homology distance to the tryptic peptidome of the other eight species.

| held-out species | test peptides | exact match | any homology (leak, lower bound) | distant (decontaminated, upper bound) |
|---|---:|---:|---:|---:|
| *Homo sapiens* | 1,180,440 | 29.42 % | 87.79 % | 12.21 % |
| *Mus musculus* | 1,039,808 | 33.38 % | 89.99 % | 10.01 % |
| *Saccharomyces cerevisiae* | 317,688 | 0.29 % | 73.59 % | 26.41 % |
| *Bacillus subtilis* | 137,325 | 0.17 % | 74.52 % | 25.48 % |
| *Methanosarcina mazei* (archaeon) | 113,109 | 0.08 % | 75.18 % | 24.82 % |
| *Solanum lycopersicum* (tomato) | 1,315,651 | 0.14 % | 67.01 % | 32.99 % |
| *Apis mellifera* (honeybee) | 702,274 | 1.19 % | 71.95 % | 28.05 % |
| *Caenorhabditis elegans* | 264,278 | 1.06 % | 71.56 % | 28.44 % |
| *Escherichia coli* | 142,092 | 0.16 % | 74.10 % | 25.91 % |
| **pooled (9 folds)** | **5,212,665** | **13.60 %** | **≥ 78.17 %** (95 % CI 78.13–78.20) | **≤ 21.83 %** |

Pooled composition: 13.6 % exact · 64.6 % homologous-but-not-exact (shared 7-mer or
Levenshtein ≤ 2) · 21.8 % distant. 95 % BCa bootstrap CIs for every cell are in
`results/census/leakage_by_species.csv`; pooled in `results/census/leakage_pooled.json`.

**R6 (real, from the census):** the distant set is significantly depleted (BH-FDR < 0.01)
of peptides from conserved housekeeping machinery (pre-mRNA splicing factors, RNA
polymerase II RPB1, CHD4, HUWE1, myosin/kinesin motors) and enriched for fast-evolving
lineage-specific proteins (β-defensins, filaggrin, zonadhesin, interferon-inducible
proteins, AHNAK, nebulin, KI-67). `results/census/distant_keyword_enrichment.csv`.

## What this means

1. **Exact-peptide-disjoint splitting — the current standard — does not make de novo
   benchmark test sets independent of training data.** Two-thirds to nine-tenths of each
   held-out species' tryptic peptide space is reachable by homology (shared 7-mer,
   Levenshtein ≤ 2, or exact match) from the other benchmark species.

2. **Exact leakage is phylogeny-driven.** It is severe when the held-out species has a
   close relative in the training set (*human*/*mouse*: ~30 % of tryptic peptides are
   verbatim identical, driven almost entirely by human↔mouse orthology — independently
   verified by direct set intersection) and negligible (< 1 %) for evolutionarily isolated
   species.

3. **Homology leakage is pervasive regardless of phylogeny.** Even an archaeon held out
   against eight bacterial/eukaryotic species has ~75 % of its tryptic peptidome
   homologous to them — the conserved core of life (translation, transcription, central
   metabolism) guarantees it.

4. Because the `cluster` (protein-family) class was not evaluated and short peptides within
   edit ≤ 2 that share no 7-mer are counted as distant, **every "leak" number above is a
   lower bound** and every "distant" number an upper bound.

## What was NOT established (and is not claimed)

- **Any effect on de novo sequencing accuracy.** That requires running the models on the
  full benchmark vs the decontaminated subset (H2). The pipeline is implemented
  (`scripts/30_run_inference.py`, `configs/models.yaml`) and unit-tested but needs a CUDA
  GPU and ~90 GB disk; it was not run. No accuracy number appears anywhere in this
  repository.
- **Any calibration result (H3/H4).** Same reason. The recalibration + abstention + entrapment
  code exists and is unit-tested on synthetic inputs (`tests/test_calibration.py`); it has
  not been fit to real model outputs.
- The **observed-PSM-level** census against MassIVE-KB (a complementary lower bound). Only
  the proteome-level structural census was run.

## Honest bottom line

The structural census is a real, novel, rigorously-computed result that supports the
paper's premise (H1) and yields a genuinely useful released resource (the decontamination
tool + decontaminated peptide lists). It is, on its own, a plausible **Technical Note** for
the JPR Software Tools & Resources issue. It is **not** a complete Article: the Article-level
claim about de novo evaluation practice needs the model experiments (H2–H4), which this
environment could not run and which were not faked.
