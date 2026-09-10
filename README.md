# Homology leakage in deep de novo peptide sequencing benchmarks

A leakage-and-calibration audit of deep-learning de novo peptide sequencing, targeting the
*Journal of Proteome Research* "Software Tools and Resources 2027" special issue
(submission deadline 2 Nov 2026).

> **Execution status (2026-09-07).** This repository was built and partially executed in an
> environment **without a CUDA GPU and with limited disk**. The GPU-free **homology-leakage
> census (H1)** is executed for real; the model-inference experiments (H2–H4) are
> **implemented but NOT RUN** here and are clearly marked as such throughout. No performance
> number, p-value, figure, or biological interpretation in this repository or the manuscript
> is fabricated. Sections that depend on un-run experiments carry an explicit
> `RESULTS PENDING` marker. See `STATUS.md` for the authoritative phase-by-phase status.

---

## 1. Project specification (reconstructed from the strategy dossier)

### Research question
When a de novo model is evaluated only on peptides whose sequences are also *homologically
distant* (not merely non-identical) from anything in its training corpus:
(a) how much does peptide- and amino-acid-level accuracy drop,
(b) do the model's own confidence scores remain calibrated, and
(c) can a retraining-free recalibration + selective-prediction wrapper restore trustworthy,
FDR-controlled output on genuinely novel peptides?

### Hypotheses
| ID | Statement | GPU needed? |
|----|-----------|-------------|
| **H1** | A non-trivial fraction of peptides in the nine-species benchmark and in the "peptide-disjoint" multi-species benchmark are within edit distance ≤ 2, share a ≥ 7-mer, or fall in the same MMseqs2 protein cluster as peptides in MassIVE-KB / ProteomeTools training corpora. | **No** — executed here |
| **H2** | Peptide-level precision on the homology-decontaminated subset is materially lower than on the full benchmark, and the drop scales monotonically with homology distance. | Yes — pipeline provided, not run |
| **H3** | Confidence scores that are ~calibrated on the standard benchmark become over-confident on homology-distant peptides (ECE increases). | Yes — pipeline provided, not run |
| **H4** | A post-hoc calibrator + abstention rule recovers a usable precision–coverage trade-off at an entrapment-verified error rate, without retraining any model. | Yes — pipeline provided, not run |

**Honest-null contingency.** If H1 is small (leakage minor), that is itself a publishable,
reassuring result ("exact-peptide-disjoint splits are adequate — here is the evidence") and
the paper pivots to H3/H4 as the primary contribution. Nothing is tuned to rescue a
hypothesis.

### Novelty claim (bounded)
1. First quantification of *homology* (not identity) leakage between the canonical de novo
   training corpora and the canonical test sets, with a defined, reusable homology-distance
   metric.
2. First homology-decontaminated public de novo benchmark, with leakage-corrected
   performance re-derived for ≥ 5 public pretrained models under one protocol.
3. First calibration analysis stratified by train–test homology distance.
4. A no-retraining recalibration + abstention wrapper whose error control is verified by
   entrapment.

The claim is **not** "existing models are bad", **not** "a new state-of-the-art sequencer",
**not** "prior benchmarks are worthless".

### Datasets (all public; see `data/DATASETS.md` for accessions, licences, checksums)
- Nine-species benchmark v1 (Casanovo-era annotated MGF) — MassIVE.
- Nine-species benchmark, revised / v2 — Wen & Noble reprocessing.
- Multi-species benchmark, "main" + "balanced" peptide-disjoint splits — Wen & Noble,
  *Sci. Data* 2024.
- MassIVE-KB v1 peptide library — training corpus reference #1.
- ProteomeTools (PROPEL) — PXD004732 — training corpus reference #2 and synthetic-peptide
  ground truth.
- 1–2 phylogenetically distant PRIDE datasets — external "honestly novel" test.
- One public HLA class-I immunopeptidomics dataset — external validation (non-tryptic).
- Model weights: Casanovo v4, InstaNovo (+ diffusion), ContraNovo, π-HelixNovo, PepNet,
  AdaNovo — all open, pretrained, inference-only.

### Methods
Homology-leakage engine (exact hash membership; symmetric-delete edit-distance index for
d ≤ 2; contiguous k-mer overlap; MMseqs2 protein-cluster co-membership; composite ordinal
distance) → decontaminated test set → inference across models → accuracy on full vs
decontaminated vs external → calibration analysis → recalibration + abstention wrapper →
entrapment and synthetic-peptide validation.

### Baselines / comparators
Reported nine-species numbers reproduced as a sanity check; native score threshold;
Casanovo product-rule score; Winnow (zero-shot) as the external calibrator to match/beat;
NovoBoard-style target–decoy-spectrum FDR; entrapment eFDR (FDRBench methodology).

### Validation
Shuffled/permuted-peak negative control; entrapment negative control; ProteomeTools
synthetic-peptide ground truth; positive control (reproduce published numbers);
8-item ablation battery; external validation on distant + immunopeptidomics sets;
species-disjoint recalibrator training; ground-truth-bias sensitivity (high-S/N subset).

### Statistics
Paired BCa bootstrap over spectra (10 000 resamples); Holm–Bonferroni across models;
Jonckheere–Terpstra for the monotone homology-distance trend; DeLong / bootstrap for AUC.
Effect sizes and CIs foregrounded; p-values secondary. Tests pre-registered
(`preregistration/`).

### Expected contribution
A reusable homology-decontaminated benchmark + decontamination script + retraining-free
calibration/abstention tool, plus honest leakage-corrected performance figures for current
public de novo models.

---

## 2. Repository layout

```
jpr-denovo-leakage/
├── README.md                 this file
├── STATUS.md                 authoritative phase-by-phase execution status
├── environment.yml           conda environment (pinned)
├── pyproject.toml            package metadata + pinned deps + tool config
├── Snakefile                 one-command reproduction of every real result
├── configs/                  YAML: datasets, models, distance thresholds, metrics
├── data/
│   ├── DATASETS.md           accessions, versions, licences, SHA256, inclusion criteria
│   ├── raw/                  downloaded inputs (git-ignored)
│   ├── external/             model checkpoints (git-ignored)
│   ├── interim/              normalised peptide lists
│   └── processed/            decontaminated benchmark + released artefacts
├── scripts/                  numbered, runnable entry points
├── src/denovo_leakage/       importable package (engine, eval, calibration, stats, viz)
├── tests/                    unit tests (pytest) — run with `pytest -q`
├── results/                  JSON/parquet outputs (git-tracked when small)
├── figures/                  publication figures, regenerated from results
├── tables/                   publication tables (CSV + LaTeX)
├── manuscript/               JPR manuscript, references.bib, cover letter, checklist
├── supplementary/            Supporting Information
├── preregistration/          timestamped analysis plan (Q1–Q6, thresholds, model list)
└── logs/                     run logs, environment captures
```

## 3. Reproducing the real results

```bash
conda env create -f environment.yml
conda activate denovo-leakage
pip install -e .
pytest -q                               # unit tests for the homology engine + stats
python scripts/00_fetch_data.py         # downloads public peptide lists (see STATUS.md)
python scripts/10_build_peptide_lists.py
python scripts/20_run_homology_census.py --config configs/census.yaml   # H1 — GPU-free
python scripts/50_make_figures.py census
```

GPU-dependent steps (H2–H4), for a machine with a CUDA GPU:

```bash
python scripts/30_run_inference.py --config configs/models.yaml   # NOT RUN in this repo
python scripts/40_run_calibration.py --config configs/calibration.yaml
python scripts/50_make_figures.py all
```

## 4. Data and code availability

All spectra and model weights are already public; nothing is generated in-house and nothing
simulated is presented as empirical. The decontaminated benchmark and the decontamination
script are released under this repository's licence (MIT for code; CC-BY-4.0 for derived
data files). A tagged release corresponding to the manuscript submission commit will be
archived to Zenodo with a DOI.

## 5. Provenance of every number

`STATUS.md` maps each manuscript claim to the script and results file that produced it, or
marks it `PENDING`. `scripts/99_audit_provenance.py` walks the manuscript and checks every
numeric token against `results/`.
