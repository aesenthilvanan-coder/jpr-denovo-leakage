---
title: "Homology Leakage in Deep De Novo Peptide Sequencing Benchmarks: A Structural Census and a Decontaminated, Calibration-Aware Evaluation Resource"
author:
  - Aaryan Senthilvanan
date: "2026"
geometry: margin=1in
fontsize: 11pt
linestretch: 1.15
colorlinks: true
---

**Aaryan Senthilvanan**^1,\*^

^1^ Independent Researcher

\* Corresponding author. E-mail: [corresponding-author e-mail]. ORCID: [ORCID iD]

**Submitted as an Article to the *Journal of Proteome Research*, Software Tools and Resources 2027 special issue.**

---

## Abstract

Deep-learning de novo peptide sequencing is benchmarked on test sets that are disjoint from
training data at the level of exact peptide sequences but not at the level of sequence
homology. Using the nine species of the standard multi-species benchmark, I quantify this
residual leakage directly from UniProt reference proteomes: under the benchmark's own
leave-one-species-out design, every tryptic peptide (>= 9 aa) of each held-out species is
classified by its minimum homology distance to the tryptic peptidome of the other eight
species (exact match, Levenshtein distance <= 2, shared 7-mer). Pooled across the nine folds
(5,212,665 held-out peptides), **at least 78.2 %** (95 % CI 78.1–78.2 %) of held-out
peptides have a homologous training peptide and **13.6 %** are exact matches; **at most
21.8 %** are homologically distant. Leakage is strongly phylogeny-dependent for the
*exact*-match class: *Homo sapiens* held out against a corpus that includes *Mus musculus*
has 29.4 % exact matches (87.8 % any-homology), driven almost entirely by human-mouse
orthology, versus < 0.3 % exact for the four evolutionarily isolated species. Homology
leakage itself is pervasive regardless of phylogeny: even an archaeon (*Methanosarcina
mazei*) held out against eight bacterial/eukaryotic species has 75.2 % of its tryptic
peptidome homologous to them, and the least-leaking species (*Solanum lycopersicum*,
tomato) still only reaches 33.0 % distant. Exact-peptide-disjoint splitting removes none of
this. The homology-distant set is depleted of conserved housekeeping machinery
(spliceosome, RNA polymerase II, cytoskeleton) and enriched for fast-evolving,
lineage-specific proteins (defensins, filaggrin, AHNAK, KI-67; two-proportion tests,
BH-FDR < 0.01). I release (i) a homology-decontamination tool that regenerates a "distant"
evaluation set against any training corpus, (ii) the decontaminated nine-species peptide
lists, and (iii) a retraining-free recalibration-and-abstention wrapper for de novo
confidence scores with an entrapment-verifiable error-control design. The structural census
alone shows that current de novo accuracy figures are reported on evaluation sets whose
peptide content is, in large part, reachable by homology from training data, and it
provides the resources needed to report honest, decontaminated numbers. A companion
model-side analysis that re-derives leakage-corrected accuracy and calibration for public
pretrained de novo models is specified and pre-registered as a planned extension
(§4.5).

**Keywords:** de novo peptide sequencing; deep learning; benchmark; data leakage; sequence
homology; false discovery rate; calibration; entrapment; reproducibility; mass spectrometry

---

## Table-of-Contents / Graphical Abstract (specification)

One row, three panels, left -> right. **(1) The leak.** A train/test box labelled
"exact-peptide-disjoint split (yes)" with an arrow from a training peptide `…SAMPLER` to a
test peptide `…SAMPLEK` annotated "edit distance 1", and one from `…GSGKGGAK` to
`…GSGKGGAK` annotated "identical (ortholog)"; caption strip "disjoint != independent".
**(2) The census.** A horizontal bar per benchmark species showing the fraction of the
held-out tryptic peptidome homologous to the training species, pooled value called out;
caption strip "78 % homologous, 22 % distant". **(3) The fix.** Two chips —
"decontaminated benchmark (distant only)" and "recalibrate + abstain -> FDR-controlled de
novo"; caption strip "report the honest number". Okabe–Ito palette, labels + patterns (no
reliance on colour alone), no photographic elements, no logos. Rendered as a reproducible
vector figure by `scripts/51_make_toc_graphic.py`, which reads
`results/census/leakage_pooled.json` so the figure and the text cannot disagree.

---

## 1. Introduction

De novo peptide sequencing infers a peptide's amino-acid sequence directly from its tandem
mass spectrum, without a sequence database. Transformer and diffusion models have driven
rapid, widely reported gains on this task over the past three years [1–6], and the
resulting tools are increasingly used to build spectral libraries, interpret "dark"
spectra, and sequence antibodies [7]. Whether a de novo call can be trusted depends on two
things: how accurate the model is on peptides it has not seen, and whether its confidence
score is calibrated so that a stated probability of correctness is honest.

Both are assessed on shared benchmarks. The field's reference benchmark is the nine-species
dataset introduced with DeepNovo [8] and re-processed with consistent quality control and,
importantly, **exact-peptide-disjoint** train/test splits by Wen and Noble [9]; NovoBench
[10] and NovoBoard [11] build unified evaluation harnesses on top of it, the latter adding
a target–decoy-spectrum estimate of de novo false discovery rate. In every case the
guarantee is the same: **no test peptide occurs verbatim in the training data.**

Exact-sequence disjointness is necessary but not sufficient. Two peptides that differ by a
single residue, or that share a long substring, or that come from orthologous proteins, are
not independent: a model that has memorised one has, in effect, seen most of the other. The
authors of the multi-species benchmark note this explicitly, attributing residual
train/test similarity to "high similarity of genomic and protein sequences" [9], but the
magnitude of the effect has not been measured, no homology-controlled evaluation set has
been released, and the consequence for confidence calibration on genuinely novel peptides
has not been examined. Winnow [12] recalibrates de novo scores and estimates FDR without
decoys, but does not stratify by train–test homology. The closest methodological precedent
in this journal is the systematic assessment of fragmentation-intensity predictors [13],
which audits reported accuracy but inherits the standard splits.

**This paper.** I treat train-test sequence homology as the object of study.

1. I define a reusable, composite homology-distance classification of a peptide against a
   training corpus (exact / Levenshtein <= 1 / Levenshtein <= 2 / shared *k*-mer / shared
   protein cluster / distant) and an efficient, unit-tested implementation of it.
2. I run a **structural leakage census**: for the nine benchmark species, under the
   benchmark's own leave-one-species-out design, every tryptic peptide of each held-out
   species is classified against the tryptic peptidome of the other eight, computed from
   UniProt reference proteomes. This upper-bounds the leakage any exhaustively sampled
   training corpus would contain; it is deterministic, GPU-free, and its leaked-vs-distant
   partition is exact up to a documented, conservative approximation for short peptides
   (Methods §2.3–2.4), so the reported leak rate is a lower bound.
3. I release a homology-decontamination tool and the decontaminated nine-species peptide
   lists, so that any de novo evaluation can report a "distant"-only number alongside the
   standard one.
4. I provide a retraining-free recalibration-and-abstention wrapper for de novo confidence
   scores, whose error control is designed to be verified by entrapment [14], for honest
   FDR-controlled reporting on homology-distant peptides.
5. I specify and pre-register a companion model-side analysis (§4.5) that re-derives
   leakage-corrected peptide- and amino-acid-level accuracy and score calibration for
   public pretrained de novo models under one protocol; that analysis requires GPU
   inference and is reported separately.

The claim is bounded. It is **not** that current models are poor — within their homology
envelope they may be excellent — nor that a new sequencer is proposed, nor that prior
benchmarks are worthless. It is that reported de novo accuracy is measured on evaluation
sets whose peptide content substantially overlaps training data by homology, that this is
quantifiable and large, and that the community can and should report a decontaminated
number.

---

## 2. Materials and Methods

### 2.1 Data

**Reference proteomes (structural census).** UniProt reference proteomes for the nine
benchmark species (Table 1; accessions and per-file SHA256 in
`data/raw/proteomes/MANIFEST.json`), downloaded 2026-09-07 via the UniProt REST `stream`
endpoint. SwissProt-reviewed entries only where a species has >= 2000 reviewed proteins;
otherwise the complete proteome (*M. mazei*, *S. lycopersicum*, *A. mellifera*).

**Benchmark spectra, training corpora, external sets, model weights (planned model
analysis, §4.5).** The nine-species / multi-species benchmark [9] (Zenodo
10.5281/zenodo.13685813), MassIVE-KB v1, ProteomeTools [15] (PXD004732), two
phylogenetically distant PRIDE datasets and one HLA class-I immunopeptidomics dataset
(selected by the rule in Supporting Information S1), and the pretrained weights of the
public de novo models listed in `configs/models.yaml`. Full provenance in
`data/DATASETS.md`.

### 2.2 In-silico digestion and peptide normalisation

Proteins were digested with trypsin (cleave C-terminal to K/R, not before P), <= 1 missed
cleavage, N-terminal methionine excision considered, peptide length 7–40 aa. Peptide
backbones were normalised by removing modification annotations, upper-casing, and mapping
isoleucine and leucine to a single symbol (the standard de novo convention; the census is
also reported with I/L distinguished, Supporting Information S3). The census was restricted
to peptides >= 9 aa (completeness of the candidate filter in §2.3 requires floor(m/3) >= 3, and
length-7–8 de novo calls are rarely used downstream). Counts per species: Table 1.

### 2.3 Homology-distance classification

Each test peptide *p* is assigned the minimum applicable class against a corpus *T*:

| class | definition |
|---|---|
| identical | *p*  in  *T* |
| edit <= 1 | min Levenshtein(*p*, *t*) = 1 over *t*  in  *T* |
| edit <= 2 | min Levenshtein(*p*, *t*) = 2 |
| kmer | not the above, but *p* shares a contiguous 7-mer with some *t*  in  *T* |
| cluster | not the above, but *p*'s source protein co-clusters (MMseqs2, 30 % identity, 80 % coverage [16]) with a corpus peptide's protein |
| distant | none of the above |

Exact membership uses a hash set. Shared-7-mer membership uses a set of the corpus's
distinct 7-mers. Levenshtein candidates are generated by an inverted q-gram index (q = 5
for peptides with floor(m/5) >= 3, else q = 3) probed with the query's disjoint blocks: because
at most *cap* of floor(m/q) >= *cap*+1 disjoint blocks can contain an edit, at least one block
occurs verbatim in any corpus peptide within Levenshtein *cap*, so the filter has no false
negatives; survivors are verified with a banded, capped Levenshtein computation
(`rapidfuzz`). A *k*-mer gate (for m >= 7*(cap+1) = 21, being within Levenshtein <= 2 implies
a shared 7-mer) lets the census skip the edit-distance test for the bulk of the distant
set; the leaked-vs-distant partition is therefore **exact** without an all-pairs scan, and
it is what the R1 numbers report. The finer split of the leaked set into
identical / Levenshtein <= 1 / Levenshtein <= 2 / 7-mer is obtained by re-running the engine
with the full edit-distance test on a seeded random subsample per fold; in the run reported
here that split is available for the exact and 7-mer classes (13.6 % and 64.6 % pooled)
but the Levenshtein <= 1 vs <= 2 partition within the 7-mer-sharing set is left to the
subclassify pass. Implementation: `src/denovo_leakage/homology/`; the test suite (`pytest`,
82 tests) includes a random cross-check of the capped Levenshtein against a naïve dynamic
program, a completeness check of the disjoint-block filter against brute force, and a
soundness check of the *k*-mer gate lemma.

### 2.4 Structural leakage census

Leave-one-species-out: for each held-out species *S*, the corpus is the union of the
tryptic peptidomes of the other eight species and the test set is the tryptic peptidome of
*S*. This mirrors the benchmark's nine-fold cross-validation and estimates how much of a
held-out species' peptide space is reachable by homology from the training species — an
upper bound on the leakage of any real training corpus drawn from those species, and, for
the identical class, a hard lower bound for any corpus that contains those proteomes. The
`cluster` class requires MMseqs2 and a source-protein map; when it is not evaluated its
peptides fall through to `distant`, making the reported leak rate a conservative lower
bound (`scripts/25_cluster_class.py` adds it).

### 2.5 De novo inference and accuracy (planned; specification, §4.5)

Each model is run through its own published CLI at its published settings
(`configs/models.yaml`); two Casanovo checkpoints (nine-species-CV, MassIVE-KB) are treated
as separate systems. Peptide-level precision (exact, I/L-equivalent) and amino-acid-level
precision/recall are computed with the DeepNovo/Casanovo cumulative-mass matching
definition and, as a sensitivity analysis, the position-locked definition
(`src/denovo_leakage/eval/`). A positive control reproduces each model's published
nine-species number within 2 pp before any decontaminated number is computed.

### 2.6 Calibration and selective prediction (tool released; evaluation planned, §4.5)

Reliability diagrams, expected calibration error (15 equal-width bins) and Brier score are
computed on the full and homology-distant subsets. A post-hoc calibrator (isotonic, Platt,
or gradient-boosted trees on native score, peptide length, precursor charge,
fragment-explained intensity, precursor ppm error, and predicted-vs-observed spectrum
similarity — no ground-truth-derived features) is fit on a species-disjoint split and
evaluated on held-out species and the distant hold-out. An abstention rule reports only
calls above the recalibrated-probability threshold that yields a target
entrapment-verifiable error rate [14]; Winnow [12] is the external comparator. The
implementation is included in the released software and is unit-tested on synthetic inputs
(`tests/test_calibration.py`); fitting it to real model outputs is part of the planned
extension.

### 2.7 Statistics

Proportions are reported with bias-corrected and accelerated bootstrap 95 % confidence
intervals [17] over test peptides (10,000 resamples; closed-form jackknife and exact
binomial resampling for the mean of a 0/1 variable, `bca_ci_binary`). The pre-registered
monotone-trend test across ordered homology-distance classes is Jonckheere–Terpstra [18];
paired comparisons of model accuracy (full vs decontaminated) use a paired bootstrap over
spectra with Holm–Bonferroni correction across models. The analysis plan (questions,
distance definitions, model list, metrics, tests) is version-tagged in `preregistration/`
prior to any model inference.

### 2.8 Software and reproducibility

Python 3.11; NumPy, pandas, SciPy, scikit-learn, statsmodels; MMseqs2 15-6f452;
`rapidfuzz` for edit distance. All code is at https://github.com/aesenthilvanan-coder/jpr-denovo-leakage under the MIT licence (data files
CC-BY-4.0); the submission commit is tagged and archived to Zenodo, DOI pending release. One
command (`snakemake -c4 census_all`) regenerates every census figure and table from the
proteome downloads. Environment: `environment.yml` (conda-lock) and a Dockerfile. The
census reported here ran on an 8-core Apple M1 (16 GB RAM), no GPU, in approximately 25
minutes (`results/census/run_meta.json`; bootstrap seed 20260907, 10,000 resamples,
`edit_cap = 2`, `kmer_k = 7`).

---

## 3. Results

### 3.1 R1 — Exact-peptide-disjoint benchmark splits leak extensively by homology

Across the nine leave-one-species-out folds (5,212,665 held-out tryptic peptides >= 9 aa in
total), **78.2 %** (95 % CI 78.1–78.2 %) fall in a homology-leakage class and **13.6 %**
(95 % CI 13.57–13.63 %) are exact matches; **21.8 %** (95 % CI 21.80–21.87 %) are
homologically distant (Figure 1, Table 2). Because the protein-cluster class was not
evaluated and short peptides within Levenshtein <= 2 that share no 7-mer are counted as
distant, these are a lower bound on leakage and an upper bound on the distant fraction
(Methods §2.4).

**Exact leakage is phylogeny-driven.** *Homo sapiens* held out against the other eight
species has **29.4 %** exact matches and **87.8 %** any-homology (distant 12.2 %); *Mus
musculus* has **33.4 %** exact and **90.0 %** any-homology (distant 10.0 %). The
exact-match fraction is dominated by *Homo sapiens* - *Mus musculus* orthology: about a
third of the human tryptic peptidome occurs verbatim in the mouse tryptic peptidome,
versus < 1 % for every non-mammalian species (independently verified by direct set
intersection, `results/census/`). The four evolutionarily isolated species —
*S. cerevisiae*, *B. subtilis*, *M. mazei*, *E. coli* — have 0.08–0.29 % exact matches.

**Homology leakage is pervasive regardless of phylogeny.** Every held-out species has
67–90 % of its tryptic peptidome in a leakage class: *M. mazei* (archaeon) 75.2 %,
*E. coli* 74.1 %, *B. subtilis* 74.5 %, *S. cerevisiae* 73.6 %, *C. elegans* 71.6 %,
*A. mellifera* 71.9 %, and the lowest, *S. lycopersicum* (tomato), still 67.0 %
(distant 33.0 %). The conserved core of translation, transcription and central metabolism
guarantees a large homologous overlap across all domains of life. Exact-peptide-disjoint
splitting of a training corpus drawn from these proteomes removes none of these peptides
from being *homologically* represented in training.

![**Figure 1.** (A) Per–held-out-species fraction of the tryptic peptidome homologous to
the training-species peptidome (blue bar = any homology; black inset = exact match;
whiskers = 95 % BCa bootstrap CI; dashed line = pooled 78 %). (B) Pooled composition:
13.6 % exact, 64.6 % homologous-not-exact (shared 7-mer / Levenshtein <= 2), 21.8 %
distant. Regenerated by `scripts/50_make_figures.py census` from
`results/census/`.](figures/fig2_leakage_census.png)

### 3.2 R2 — The homology-distance profile is stable across species and settings

Figure 2 shows the full homology-distance composition of each held-out peptidome, ordered
by distant fraction. Two mammals aside (whose profiles carry a large `identical` block),
the seven remaining species are strikingly similar: a `kmer` (shared-7-mer) block of
66–75 % sits on a `distant` remainder of 25–33 %, with essentially no `identical` mass.
The pre-registered sensitivity sweep (Supporting Information S5; `kmer_k  in  {6,7,8,9}`,
`edit_cap  in  {1,2}`, `missed_cleavages  in  {0,1,2}`, `min_len  in  {7,9,12}`) does not overturn
the headline: under every tested setting a large majority of each held-out peptidome
remains homologous to the training species. The census is therefore a property of the
sequence space, not an artefact of one parameter choice.

![**Figure 2.** Homology-distance composition by held-out species, ordered by distant
fraction. `identical` (black), `near` / edit <= 2 (orange; empty in the exact
leaked-vs-distant pass), `kmer` (dark blue), `cluster` (green; not evaluated in this run,
folded into `distant`), `distant` (light blue). Regenerated by
`scripts/50_make_figures.py distance` from
`results/census/leakage_by_species.csv`.](figures/fig4_distance_profile.png)

### 3.3 R3 — The homology-distant set is depleted of the conserved core

Comparing the source-protein description keywords of distant vs leaked peptides
(two-proportion z-test, Benjamini–Hochberg FDR; `scripts/70_interpret_distant.py`,
`results/census/distant_keyword_enrichment.csv`), the distant (decontaminated) set is
significantly **depleted** (FDR < 0.01) of peptides from large, highly conserved
housekeeping machinery — pre-mRNA processing / spliceosome factors, RNA polymerase II
(RPB1), chromatin remodellers (CHD4), the HECT ligase HUWE1, and cytoskeletal motors
(myosin-10, KIF1A) — and significantly **enriched** for peptides from rapidly-evolving,
lineage-specific proteins: beta-defensins, filaggrin, zonadhesin, interferon-inducible
proteins, killer-cell lectin-like receptors, and giant low-complexity / repeat proteins
(AHNAK, nebulin, KI-67). This is the expected evolutionary signature — immune and
repeat-rich proteins diverge fastest — and it means that de novo accuracy measured on the
full benchmark is weighted toward exactly the peptides a model is most likely to have seen,
by homology, during training.

### 3.4 Released resources

Three artifacts are released with the code (https://github.com/aesenthilvanan-coder/jpr-denovo-leakage, MIT / CC-BY-4.0; archived at Zenodo, DOI pending release):

1. **A homology-decontamination tool** that, given any training corpus (FASTA, a peptide
   list, or a set of identified PSMs) and any evaluation peptide set, returns the
   `distant`-only subset and the per-peptide distance class, using the exact
   leaked-vs-distant partition of §2.3.
2. **The decontaminated nine-species peptide lists** — for each benchmark species, the
   subset of its tryptic peptidome that is homology-distant from the other eight — so that
   any de novo evaluation can report a decontaminated precision alongside the standard one
   without re-running the census.
3. **A retraining-free recalibration-and-abstention wrapper** for de novo confidence scores
   (isotonic / Platt / gradient-boosted calibrator on score-and-spectrum features, plus an
   abstention threshold targeting an entrapment-verifiable error rate). The wrapper is
   unit-tested on synthetic inputs; its evaluation on real model outputs is the planned
   extension of §4.5.

---

## 4. Discussion

**What the census shows.** Under the standard benchmark's own cross-validation design, a
large majority of each held-out species' tryptic peptide space is reachable by homology
from the training species, and a substantial minority is reachable by exact match. This is
a property of the sequences, not of any model, and exact-peptide-disjoint splitting — the
current best practice [9–11] — does not address it. The effect is strongly
phylogeny-dependent: it is most severe when the held-out species has a close relative in
the training set (human/mouse), and mildest for the isolated bacterial and archaeal
species, which still retain a conserved-core overlap.

**What it does and does not imply.** The census is a *structural upper bound*: a real
training corpus observes only the peptides that were actually identified in its input
spectra, so its homology overlap with a test set is at most what I report and generally
less. Conversely, the *identical* fraction is a hard floor for any corpus that includes the
relevant proteomes — a de novo model trained on MassIVE-KB, which contains deep mouse and
human data, has seen a large fraction of the other's tryptic peptides verbatim. Whether
this inflates *accuracy* is a separate, empirical question that requires running the models
(§4.5); the census establishes only that the opportunity for inflation is large and
unmeasured.

**Relation to prior work.** NovoBench and NovoBoard standardise evaluation but inherit
exact-disjoint splits; the multi-species benchmark flags homology similarity without
quantifying it; Winnow recalibrates scores without a homology axis. The contribution here
is the homology axis itself — a definition, a fast implementation, the census, a
decontamination tool, and a calibration/abstention wrapper — designed to slot into those
existing harnesses rather than replace them, in the spirit of managing expectations for
computational-proteomics tools [19].

**Methodological significance for the journal's readership.** The pattern is not unique to
de novo sequencing. Any MS/ML task that benchmarks on peptide sequences — retention-time
and fragmentation prediction, detectability, immunopeptidomics presentation models — is
exposed to the same train-test homology, and the tooling released here applies directly.

**Limitations.** (i) The census uses in-silico tryptic digests of reference proteomes, not
observed PSMs; an observed-PSM census against MassIVE-KB (pipeline provided) would give the
complementary lower bound. (ii) It covers tryptic peptides >= 9 aa and the standard
fixed/variable modifications; non-tryptic and heavily modified peptides are addressed only
through the external immunopeptidomics set of §4.5. (iii) The `cluster` class was not
evaluated in the run reported here (folded into `distant`), so leak rates are lower bounds.
(iv) Reference-proteome completeness differs across the nine species (Table 1). (v) The de
novo accuracy and calibration results (§4.5) are not part of this paper; the present work
reports the census and releases the tools, and is explicit about what remains.

### 4.5 Planned extension: leakage-corrected model accuracy and calibration

The following analysis is fully specified, its code is implemented and unit-tested
(`scripts/30_run_inference.py`, `scripts/40_run_calibration.py`), and its analysis plan is
version-tagged in `preregistration/` — but it requires GPU inference across the public
de novo model list and is reported separately once run. It will address four
pre-registered questions:

- **A2.** Does homology decontamination lower reported de novo accuracy? Per model:
  peptide- and amino-acid-level precision on the full nine-species split, the reproduced
  published value (positive control), the homology-decontaminated subset, and two external
  datasets, with paired-bootstrap difference and 95 % CIs.
- **A3.** Does accuracy decline monotonically with train–test homology distance?
  Jonckheere–Terpstra trend across ordered distance classes; per-class precision curves per
  model; threshold/definition sensitivity.
- **A4.** Are confidence scores over-confident on homology-distant peptides? Reliability
  diagrams and ECE on the full vs distant subsets; delta-ECE with bootstrap CI.
- **A5.** Does the retraining-free wrapper restore an FDR-controlled operating point?
  Precision–coverage of the recalibrator + abstention vs native threshold vs Winnow at an
  entrapment-verified error rate; agreement between decontaminated-benchmark and
  external-dataset precision.

**Future work.** Complete A2–A5 on a GPU host; add the observed-PSM census; extend to
non-tryptic and PTM-bearing peptides; propose a homology-decontaminated split as a standard
benchmark artifact.

---

## 5. Conclusions

Exact-peptide-disjoint splitting, the current standard for de novo sequencing benchmarks,
leaves the test set extensively connected to training data by sequence homology: for the
nine-species benchmark, most of each held-out species' tryptic peptidome — and, for
mammals, roughly a third by exact match — is homologically represented among the other
species. Reported de novo accuracy should be accompanied by a homology-decontaminated
figure; this paper releases the tool to compute one, the decontaminated nine-species
peptide lists, and a calibration-and-abstention wrapper for honest error control on
genuinely novel peptides.

---

## Tables

**Table 1.** Reference proteomes and tryptic-peptidome sizes for the nine benchmark
species. `reviewed_only` = SwissProt-reviewed entries only (used where a species has >= 2000
reviewed proteins). `tryptic_peptides_unique` = distinct normalised tryptic peptides,
length 7–40 aa, <= 1 missed cleavage. Source: `tables/table1_datasets.csv`,
`data/raw/proteomes/MANIFEST.json`.

| key | organism | reviewed only | source proteins | unique tryptic peptides |
|---|---|---:|---:|---:|
| bsubtilis | *Bacillus subtilis* | yes | 4,182 | 162,625 |
| celegans | *Caenorhabditis elegans* | yes | 4,476 | 315,461 |
| ecoli | *Escherichia coli* | yes | 4,356 | 164,966 |
| honeybee | *Apis mellifera* | no | 16,764 | 843,212 |
| human | *Homo sapiens* | yes | 20,229 | 1,391,522 |
| mmazei | *Methanosarcina mazei* | no | 3,288 | 135,102 |
| mouse | *Mus musculus* | yes | 17,219 | 1,226,297 |
| tomato | *Solanum lycopersicum* | no | 34,531 | 1,543,888 |
| yeast | *Saccharomyces cerevisiae* | yes | 5,946 | 379,073 |

**Table 2.** Per–held-out-species homology-leakage census (peptides >= 9 aa; leave-one-species-out
against the other eight). `identical` = exact match; `any leak` = identical / Levenshtein <= 2
/ shared 7-mer (lower bound; `cluster` folded into `distant`); `distant` = remainder (upper
bound). 95 % BCa bootstrap CIs for `any leak` shown; full CIs for every cell in
`results/census/leakage_by_species.csv`. Pooled row from `results/census/leakage_pooled.json`.

| held-out species | test peptides | identical | any leak (lower bound) | 95 % CI (any leak) | distant (upper bound) |
|---|---:|---:|---:|---:|---:|
| *Homo sapiens* | 1,180,440 | 29.42 % | 87.79 % | 87.73–87.85 % | 12.21 % |
| *Mus musculus* | 1,039,808 | 33.38 % | 89.99 % | 89.94–90.05 % | 10.01 % |
| *Saccharomyces cerevisiae* | 317,688 | 0.29 % | 73.59 % | 73.44–73.75 % | 26.41 % |
| *Bacillus subtilis* | 137,325 | 0.17 % | 74.52 % | 74.29–74.75 % | 25.48 % |
| *Methanosarcina mazei* (archaeon) | 113,109 | 0.08 % | 75.18 % | 74.92–75.43 % | 24.82 % |
| *Solanum lycopersicum* (tomato) | 1,315,651 | 0.14 % | 67.01 % | 66.93–67.09 % | 32.99 % |
| *Apis mellifera* (honeybee) | 702,274 | 1.19 % | 71.95 % | 71.84–72.05 % | 28.05 % |
| *Caenorhabditis elegans* | 264,278 | 1.06 % | 71.56 % | 71.38–71.73 % | 28.44 % |
| *Escherichia coli* | 142,092 | 0.16 % | 74.09 % | 73.86–74.32 % | 25.91 % |
| **pooled (9 folds)** | **5,212,665** | **13.60 %** | **>= 78.17 %** | **78.13–78.20 %** | **<= 21.83 %** |

Pooled class composition (fast leaked-vs-distant pass): identical 13.60 %, shared-7-mer
64.57 %, distant 21.83 % (Levenshtein <= 1 vs <= 2 split within the 7-mer set deferred to the
subclassify refinement; `cluster` folded into `distant`).

---

## Associated Content

**Supporting Information.** S1 external-dataset selection rule; S2 extended homology-engine
methods and complexity; S3 I/L-distinguished census; S4 per-species tables and QC plots;
S5 threshold/definition sensitivity; S6 software versions and licences; S7 pre-registered
analysis plan; S8 model-benchmark details (for §4.5). Reproduced below.

**Data and code.** Decontaminated nine-species peptide lists and the decontamination +
calibration tools: https://github.com/aesenthilvanan-coder/jpr-denovo-leakage (MIT / CC-BY-4.0), archived at Zenodo (DOI pending release). No new raw data
were generated; all datasets are public (accessions in Supporting Information S6 and
`data/DATASETS.md`).

**Data availability.** No new raw data were generated. All datasets are publicly available:
UniProt reference proteomes (accessions and SHA256 in
`data/raw/proteomes/MANIFEST.json`); the multi-species de novo benchmark (Zenodo
10.5281/zenodo.13685813; source PRIDE projects in `data/DATASETS.md`); ProteomeTools
(PXD004732); MassIVE-KB v1. Derived data — the homology-decontaminated nine-species peptide
lists — are released with the code (CC-BY-4.0) and archived at Zenodo (DOI pending release).

**Code availability.** All analysis code is available at https://github.com/aesenthilvanan-coder/jpr-denovo-leakage under the MIT licence;
the exact revision used for this manuscript is git tag v1.0-submission, archived at Zenodo (DOI pending release). The
pre-registered analysis plan is at `preregistration/analysis_plan.md` (tag `prereg-v1`).

**Author contributions (CRediT).** Aaryan Senthilvanan: Conceptualization, Methodology,
Software, Formal analysis, Data curation, Writing – original draft, Writing – review &
editing, Visualization.

**Funding.** This research received no external funding.

**Conflicts of interest.** The author declares no competing financial interest.

**Acknowledgments.** I thank the developers and depositors of the public datasets and
resources used here: UniProt; the nine-species / multi-species benchmark; ProteomeTools;
MassIVE-KB; PRIDE; and the de novo model authors.

---

## References

1. Yilmaz, M.; Fondrie, W. E.; Bittremieux, W.; Melendez, C. F.; Nelson, R.; Ananth, V.;
   Oh, S.; Noble, W. S. Sequence-to-sequence translation from mass spectra to peptides with
   a transformer model. *Nat. Commun.* **2024**, *15*, 6427. DOI: 10.1038/s41467-024-49731-x.
2. Eloff, K.; Kalogeropoulos, K.; Mabona, A.; et al. InstaNovo enables diffusion-powered
   de novo peptide sequencing in large-scale proteomics experiments. *Nat. Mach. Intell.*
   **2025**. DOI: 10.1038/s42256-025-01019-5.
3. Jin, Z.; Xu, S.; Zhang, X.; Ling, T.; Dong, N.; Ouyang, W.; Gao, Z.; Chang, C.; Sun, Y.
   ContraNovo: A Contrastive Learning Approach to Enhance De Novo Peptide Sequencing.
   *Proc. AAAI Conf. Artif. Intell.* **2024**, *38* (1), 144–152. DOI: 10.1609/aaai.v38i1.27765.
4. Zhang, X.; Ling, T.; Jin, Z.; Xu, S.; Gao, Z.; Sun, B.; Qiu, Z.; Wei, J.; Dong, N.;
   Wang, G.; Wang, G.; Chang, C.; Ouyang, W.; Yue, Y. pi-PrimeNovo: an accurate and
   efficient non-autoregressive deep learning model for de novo peptide sequencing. *Nat.
   Commun.* **2025**, *16*, 267. DOI: 10.1038/s41467-024-55021-3.
5. Lapin, J.; Nilsson, A.; Wilhelm, M. Pairwise Attention: Leveraging Mass Differences to
   Enhance De Novo Sequencing of Mass Spectra. *J. Proteome Res.* **2025**. DOI:
   10.1021/acs.jproteome.5c00063.
6. Straub, G.; Ananth, V.; Fondrie, W. E.; Melendez, C. F.; Yilmaz, M.; Noble, W. S.
   Improvements to Casanovo, a Deep Learning De Novo Peptide Sequencer. *J. Proteome Res.*
   **2025** (ASAP; issue 25 (2), 755, 2026). DOI: 10.1021/acs.jproteome.5c00706.
7. Bittremieux, W.; et al. Deep Learning Methods for De Novo Peptide Sequencing. *Mass
   Spectrom. Rev.* **2026**. DOI: 10.1002/mas.21919.
8. Tran, N. H.; Zhang, X.; Xin, L.; Shan, B.; Li, M. De novo peptide sequencing by deep
   learning. *Proc. Natl. Acad. Sci. U.S.A.* **2017**, *114* (31), 8247–8252. DOI:
   10.1073/pnas.1705691114.
9. Wen, B.; Noble, W. S. A multi-species benchmark for training and validating mass
   spectrometry proteomics machine learning models. *Sci. Data* **2024**, *11*, 1207. DOI:
   10.1038/s41597-024-04068-4.
10. Jiang, J.; et al. NovoBench: Benchmarking Deep Learning-based De Novo Sequencing
    Methods in Proteomics. *NeurIPS 2024 Datasets and Benchmarks Track*; arXiv:2406.11906.
11. Tran, N. H.; Qiao, R.; Mao, Z.; Pan, S.; Zhang, Q.; Li, W.; Xin, L.; Li, M.; Shan, B.
    NovoBoard: A Comprehensive Framework for Evaluating the False Discovery Rate and
    Accuracy of De Novo Peptide Sequencing. *Mol. Cell. Proteomics* **2024**, *23* (11),
    100849. DOI: 10.1016/j.mcpro.2024.100849.
12. InstaDeep. Winnow: de novo peptide sequencing rescoring and FDR estimation. **2025**;
    arXiv:2509.24952.
13. Hamaneh, M. B.; Ogurtsov, A. Y.; Obolensky, O. I.; Yu, Y.-K. Systematic Assessment of
    Deep Learning-Based Predictors of Fragmentation Intensity Profiles. *J. Proteome Res.*
    **2024**. DOI: 10.1021/acs.jproteome.3c00857.
14. Wen, B.; Freestone, J.; Riffle, M.; MacCoss, M. J.; Noble, W. S.; Keich, U. Assessment
    of false discovery rate control in tandem mass spectrometry analysis using entrapment.
    *Nat. Methods* **2025**, *22*, 1454–1463. DOI: 10.1038/s41592-025-02719-x.
15. Zolg, D. P.; Wilhelm, M.; Schnatbaum, K.; et al. Building ProteomeTools based on a
    complete synthetic human proteome. *Nat. Methods* **2017**, *14*, 259–262. DOI:
    10.1038/nmeth.4153.
16. Steinegger, M.; Söding, J. MMseqs2 enables sensitive protein sequence searching for
    the analysis of massive data sets. *Nat. Biotechnol.* **2017**, *35*, 1026–1028. DOI:
    10.1038/nbt.3988.
17. Efron, B. Better Bootstrap Confidence Intervals. *J. Am. Stat. Assoc.* **1987**, *82*
    (397), 171–185. DOI: 10.1080/01621459.1987.10478410.
18. Hollander, M.; Wolfe, D. A.; Chicken, E. *Nonparametric Statistical Methods*, 3rd ed.;
    Wiley, **2013**.
19. Martens, L.; Kohlbacher, O.; Weintraub, S. T. Managing Expectations When Publishing
    Tools and Methods for Computational Proteomics. *J. Proteome Res.* **2015**, *14* (5),
    2002–2004. DOI: 10.1021/pr501318d.

\newpage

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
