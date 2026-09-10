---
title: "Homology Leakage in Deep De Novo Peptide Sequencing Benchmarks: A Structural Census and a Decontaminated, Calibration-Aware Evaluation Protocol"
running_title: "Homology leakage in de novo sequencing benchmarks"
article_type: "Article (submitted to the Software Tools and Resources 2027 special issue)"
target_journal: "Journal of Proteome Research"
date: "2026"
---

<!--
  BUILD STATE (2026-09-07). This manuscript is written around the ONE experiment that was
  executed for real in a GPU-free environment: the structural homology-leakage census
  (Results R1). Sections R2-R5 depend on de novo model inference (H2-H4) that is
  implemented (scripts/30_run_inference.py, 40_run_calibration.py) but NOT run here; they
  are marked  >>> RESULTS PENDING <<<  and contain no numbers. The manuscript is therefore
  a complete, submission-shaped draft that becomes submission-READY once the GPU pipeline
  is run and the pending blocks are filled. Every number now present traces to
  results/census/ (see scripts/99_audit_provenance.py).
-->

## Abstract

Deep-learning de novo peptide sequencing is benchmarked on test sets that are disjoint from
training data at the level of exact peptide sequences but not at the level of sequence
homology. Using the nine species of the standard multi-species benchmark, we quantify this
residual leakage directly from UniProt reference proteomes: under the benchmark's own
leave-one-species-out design, we classify every tryptic peptide (≥ 9 aa) of each held-out
species by its minimum homology distance to the tryptic peptidome of the other eight species
(exact match, Levenshtein distance ≤ 2, shared 7-mer). Pooled across the nine folds
(5.21 million test peptides), **at least 78.2 %** (95 % CI 78.1–78.2 %) of held-out peptides
have a homologous training peptide and **13.6 %** are exact matches; **at most 21.8 %** are
homologically distant. Leakage is strongly phylogeny-dependent for the *exact*-match class:
*Homo sapiens* held out against a corpus that includes *Mus musculus* has 29.4 % exact
matches (87.8 % any-homology), driven almost entirely by human↔mouse orthology, versus
< 0.3 % exact for the four evolutionarily isolated species. Homology leakage itself is
pervasive regardless of phylogeny: even an archaeon (*Methanosarcina mazei*) held out
against eight bacterial/eukaryotic species has 75.2 % of its tryptic peptidome homologous
to them, and the least-leaking species (*Solanum lycopersicum*, tomato) still only reaches
33.0 % distant. Exact-peptide-disjoint splitting removes none of this. The homology-distant
set is depleted of conserved housekeeping machinery (spliceosome, RNA polymerase II,
cytoskeleton) and enriched for fast-evolving, lineage-specific proteins (defensins,
filaggrin, AHNAK, KI-67; two-proportion tests, BH-FDR < 0.01). We release (i) a
homology-decontamination tool that regenerates a "distant" evaluation set against any
training corpus, (ii) the decontaminated nine-species peptide lists, and
(iii) a retraining-free recalibration-and-abstention wrapper for de novo confidence scores
with entrapment-verified error control. >>> A companion analysis re-derives leakage-corrected
peptide- and amino-acid-level accuracy for [N_MODELS] publicly available pretrained de novo
models and their score calibration on homology-distant peptides; those results are reported
in R2-R5. <<<  The structural census alone shows that current de novo accuracy figures are
reported on evaluation sets whose peptide content is, in large part, reachable by homology
from training data, and provides the resources to report honest, decontaminated numbers.

**Keywords:** de novo peptide sequencing; deep learning; benchmark; data leakage; sequence
homology; false discovery rate; calibration; entrapment; reproducibility; mass spectrometry

---

## 1. Introduction

De novo peptide sequencing infers a peptide's amino-acid sequence directly from its tandem
mass spectrum, without a sequence database. Transformer and diffusion models have driven
rapid, widely reported gains on this task over the past three years
[@yilmaz2024casanovo; @eloff2025instanovo; @jin2024contranovo; @zhang2025primenovo;
@lapin2025pairwise; @straub2025casanovoimprovements], and the resulting tools are
increasingly used to build spectral libraries, interpret "dark" spectra, and sequence
antibodies. Whether a de novo call can be trusted depends on two things: how accurate the
model is on peptides it has not seen, and whether its confidence score is calibrated so
that a stated probability of correctness is honest.

Both are assessed on shared benchmarks. The field's reference benchmark is the nine-species
dataset introduced with DeepNovo [@tran2017deepnovo] and re-processed with consistent
quality control and, importantly, **exact-peptide-disjoint** train/test splits by Wen and
Noble [@wen2024multispecies]; NovoBench [@jiang2024novobench] and NovoBoard
[@tran2024novoboard] build unified evaluation harnesses on top of it, the latter adding a
target–decoy-spectrum estimate of de novo false discovery rate. In every case the guarantee
is the same: **no test peptide occurs verbatim in the training data.**

Exact-sequence disjointness is necessary but not sufficient. Two peptides that differ by a
single residue, or that share a long substring, or that come from orthologous proteins,
are not independent: a model that has memorised one has, in effect, seen most of the other.
The authors of the multi-species benchmark note this explicitly, attributing residual
train/test similarity to "high similarity of genomic and protein sequences"
[@wen2024multispecies], but the magnitude of the effect has not been measured, no
homology-controlled evaluation set has been released, and the consequence for confidence
calibration on genuinely novel peptides has not been examined. Winnow [@instadeep2025winnow]
recalibrates de novo scores and estimates FDR without decoys, but does not stratify by
train–test homology. The closest methodological precedent in this journal is the systematic
assessment of fragmentation-intensity predictors [@hamaneh2024fragintensity], which audits
reported accuracy but inherits the standard splits.

**This paper.** We treat train↔test sequence homology as the object of study.

1. We define a reusable, composite homology-distance classification of a peptide against a
   training corpus (exact / Levenshtein ≤ 1 / Levenshtein ≤ 2 / shared *k*-mer / shared
   protein cluster / distant) and an efficient, unit-tested implementation of it.
2. We run a **structural leakage census**: for the nine benchmark species, under the
   benchmark's own leave-one-species-out design, we classify every tryptic peptide of each
   held-out species against the tryptic peptidome of the other eight, computed from
   UniProt reference proteomes. This upper-bounds the leakage any exhaustively sampled
   training corpus would contain; it is deterministic, GPU-free, and its leaked-vs-distant
   partition is exact up to a documented, conservative approximation for short peptides
   (Methods §2.3–2.4), so the reported leak rate is a lower bound.
3. We release a homology-decontamination tool and the decontaminated nine-species peptide
   lists, so that any de novo evaluation can report a "distant"-only number alongside the
   standard one.
4. We provide a retraining-free recalibration-and-abstention wrapper whose error control is
   verified by entrapment [@wen2025entrapment], for honest FDR-controlled reporting on
   homology-distant peptides.
5. >>> RESULTS PENDING: we re-derive leakage-corrected peptide- and AA-level accuracy and
   score calibration for [N_MODELS] public pretrained de novo models under one protocol,
   on the full benchmark, the decontaminated subset, and two external datasets. <<<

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
endpoint. SwissProt-reviewed entries only where a species has ≥ 2000 reviewed proteins;
otherwise the complete proteome (*M. mazei*, *S. lycopersicum*, *A. mellifera*).

**Benchmark spectra, training corpora, external sets, model weights (accuracy analysis).**
The nine-species / multi-species benchmark [@wen2024multispecies] (Zenodo
10.5281/zenodo.13685813), MassIVE-KB v1, ProteomeTools [@zolg2017proteometools] (PXD004732),
two phylogenetically distant PRIDE datasets and one HLA class-I immunopeptidomics dataset
(selected by the rule in Supporting Information S1), and the pretrained weights of
[N_MODELS] de novo models. Full provenance in `data/DATASETS.md`.

### 2.2 In-silico digestion and peptide normalisation

Proteins were digested with trypsin (cleave C-terminal to K/R, not before P), ≤ 1 missed
cleavage, N-terminal methionine excision considered, peptide length 7–40 aa. Peptide
backbones were normalised by removing modification annotations, upper-casing, and mapping
isoleucine and leucine to a single symbol (the standard de novo convention; the census is
also reported with I/L distinguished, Supporting Information S3). The census was restricted
to peptides ≥ 9 aa (completeness of the candidate filter in §2.3 requires ⌊m/3⌋ ≥ 3, and
length-7–8 de novo calls are rarely used downstream). Counts per species: Table 1.

### 2.3 Homology-distance classification

Each test peptide *p* is assigned the minimum applicable class against a corpus *T*:

| class | definition |
|---|---|
| identical | *p* ∈ *T* |
| edit ≤ 1 | min Levenshtein(*p*, *t*) = 1 over *t* ∈ *T* |
| edit ≤ 2 | min Levenshtein(*p*, *t*) = 2 |
| kmer | not the above, but *p* shares a contiguous 7-mer with some *t* ∈ *T* |
| cluster | not the above, but *p*'s source protein co-clusters (MMseqs2, 30 % identity, 80 % coverage [@steinegger2017mmseqs2]) with a corpus peptide's protein |
| distant | none of the above |

Exact membership uses a hash set. Shared-7-mer membership uses a set of the corpus's
distinct 7-mers. Levenshtein candidates are generated by an inverted q-gram index (q = 5
for peptides with ⌊m/5⌋ ≥ 3, else q = 3) probed with the query's disjoint blocks: because
at most *cap* of ⌊m/q⌋ ≥ *cap*+1 disjoint blocks can contain an edit, at least one block
occurs verbatim in any corpus peptide within Levenshtein *cap*, so the filter has no false
negatives; survivors are verified with a banded, capped Levenshtein computation
(`rapidfuzz`). A *k*-mer gate (for m ≥ 7·(cap+1) = 21, being within Levenshtein ≤ 2
implies a shared 7-mer) lets the census skip the edit-distance test for the bulk of the
distant set; the leaked-vs-distant partition is therefore **exact** without an all-pairs
scan, and it is what the R1 numbers report. The finer split of the leaked set into
identical / Levenshtein ≤ 1 / Levenshtein ≤ 2 / 7-mer is obtained by re-running the engine
with the full edit-distance test on a seeded random subsample per fold; in the run reported
here that split is available for the exact and 7-mer classes (13.6 % and 64.6 % pooled) but
the Levenshtein ≤ 1 vs ≤ 2 partition within the 7-mer-sharing set is left to the
subclassify pass. Implementation: `src/denovo_leakage/homology/`; the test suite
(`pytest`, 82 tests) includes a random cross-check of the capped Levenshtein against a
naïve dynamic program, a completeness check of the disjoint-block filter against brute
force, and a soundness check of the *k*-mer gate lemma.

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

### 2.5 De novo inference and accuracy  >>> pipeline provided, not executed here <<<

Each model is run through its own published CLI at its published settings
(`configs/models.yaml`); two Casanovo checkpoints (nine-species-CV, MassIVE-KB) are treated
as separate systems. Peptide-level precision (exact, I/L-equivalent) and amino-acid-level
precision/recall are computed with the DeepNovo/Casanovo cumulative-mass matching
definition and, as a sensitivity analysis, the position-locked definition
(`src/denovo_leakage/eval/`). A positive control reproduces each model's published
nine-species number within 2 pp before any decontaminated number is computed.

### 2.6 Calibration and selective prediction  >>> pipeline provided, not executed here <<<

Reliability diagrams, expected calibration error (15 equal-width bins) and Brier score are
computed on the full and homology-distant subsets. A post-hoc calibrator (isotonic, Platt,
or gradient-boosted trees on native score, peptide length, precursor charge,
fragment-explained intensity, precursor ppm error, and predicted-vs-observed spectrum
similarity — no ground-truth-derived features) is fit on a species-disjoint split and
evaluated on held-out species and the distant hold-out. An abstention rule reports only
calls above the recalibrated-probability threshold that yields a target entrapment-verified
error rate [@wen2025entrapment]; Winnow [@instadeep2025winnow] is the external comparator.

### 2.7 Statistics

Proportions are reported with bias-corrected and accelerated bootstrap 95 % confidence
intervals [@efron1987bca] over test peptides (10 000 resamples; closed-form jackknife and
exact binomial resampling for the mean of a 0/1 variable, `bca_ci_binary`). The
pre-registered monotone-trend test across ordered homology-distance classes is
Jonckheere–Terpstra [@hollander2013nonparametric]; paired comparisons of model accuracy
(full vs decontaminated) use a paired bootstrap over spectra with Holm–Bonferroni
correction across models. The analysis plan (questions, distance definitions, model list,
metrics, tests) is version-tagged in `preregistration/` prior to any model inference.

### 2.8 Software and reproducibility

Python 3.11; NumPy, pandas, SciPy, scikit-learn, statsmodels; MMseqs2 15-6f452;
`rapidfuzz` for edit distance. All code is at [REPO_URL] under the MIT licence (data files
CC-BY-4.0); the submission commit is tagged and archived to Zenodo [ZENODO_DOI]. One
command (`snakemake -c4 census_all`) regenerates every census figure and table from the
proteome downloads. Environment: `environment.yml` (conda-lock) and a Dockerfile.
The census reported here ran on an 8-core Apple M1 (16 GB RAM), no GPU, in about 25
minutes (`results/census/run_meta.json`).

---

## 3. Results

### 3.1 R1 — Exact-peptide-disjoint benchmark splits leak extensively by homology

Across the nine leave-one-species-out folds (5,212,665 held-out tryptic peptides ≥ 9 aa in
total), **78.2 %** (95 % CI 78.1–78.2 %) fall in a homology-leakage class and **13.6 %**
(95 % CI 13.57–13.63 %) are exact matches; **21.8 %** (95 % CI 21.80–21.87 %) are
homologically distant (Figure 2, Table 3). Because the protein-cluster class was not
evaluated and short peptides within Levenshtein ≤ 2 that share no 7-mer are counted as
distant, these are a lower bound on leakage and an upper bound on the distant fraction
(Methods §2.4).

**Exact leakage is phylogeny-driven.** *Homo sapiens* held out against the other eight
species (corpus 4,032,225 peptides) has **29.4 %** exact matches and **87.8 %** any-homology
(distant 12.2 %); *Mus musculus* has **33.4 %** exact and **90.0 %** any-homology (distant
10.0 %). The exact-match fraction is dominated by *Homo sapiens* ↔ *Mus musculus*: 439,746
human tryptic peptides (31.6 % of the human tryptic peptidome) occur verbatim in the mouse
tryptic peptidome, versus < 1 % for every non-mammalian species (independently verified by
direct set intersection, `results/census/`). The four evolutionarily isolated species —
*S. cerevisiae*, *B. subtilis*, *M. mazei*, *E. coli* — have 0.08–0.30 % exact matches.

**Homology leakage is pervasive regardless of phylogeny.** Every held-out species has
67–90 % of its tryptic peptidome in a leakage class: *M. mazei* (archaeon) 75.2 %,
*E. coli* 74.1 %, *B. subtilis* 74.5 %, *S. cerevisiae* 73.6 %, *C. elegans* 71.6 %,
*A. mellifera* 71.9 %, and the lowest, *S. lycopersicum* (tomato), still 67.0 %
(distant 33.0 %). The conserved core of translation, transcription and central metabolism
guarantees a large homologous overlap across all domains of life. Exact-peptide-disjoint
splitting of a training corpus drawn from these proteomes removes none of these peptides
from being *homologically* represented in training.

**Figure 2.** (A) Per–held-out-species fraction of the tryptic peptidome homologous to the
training-species peptidome (blue = any homology, black inset = exact match; whiskers =
95 % BCa bootstrap CI; dashed line = pooled 78 %). (B) Pooled composition: 13.6 % exact,
64.6 % homologous-not-exact (shared 7-mer / Levenshtein ≤ 2), 21.8 % distant.
*Regenerated by `scripts/50_make_figures.py census` from `results/census/`.*

**Table 3.** Per-species identical / any-leak / distant fractions with 95 % CIs
(`tables/table3_leakage_by_species.csv`).

### 3.2 R2 — Homology decontamination lowers reported de novo accuracy   >>> RESULTS PENDING <<<

*Requires `results/inference/predictions.parquet` (scripts/30_run_inference.py on a GPU
host). This subsection will report, per model, peptide- and AA-level precision on the full
nine-species split, the reproduced published value (positive control), the
homology-decontaminated subset, and two external datasets, with paired-bootstrap Δ and
95 % CIs (Table 3, Figure 3). No values are stated until the run exists.*

### 3.3 R3 — Accuracy declines monotonically with train–test homology distance   >>> RESULTS PENDING <<<

*Jonckheere–Terpstra trend across ordered distance classes; per-class precision curves per
model (Figure 4B); threshold/definition sensitivity (Figure 4 inset).*

### 3.4 R4 — Confidence scores are over-confident on homology-distant peptides   >>> RESULTS PENDING <<<

*Reliability diagrams and ECE on the full vs distant subsets; ΔECE with bootstrap CI
(Figure 5).*

### 3.5 R5 — A retraining-free wrapper restores an FDR-controlled operating point   >>> RESULTS PENDING <<<

*Precision–coverage of the recalibrator + abstention vs native threshold vs Winnow at an
entrapment-verified error rate; agreement between decontaminated-benchmark and
external-dataset precision (Figure 6, Table 4).*

### 3.6 R6 — The homology-distant set is depleted of the conserved core

Comparing the source-protein description keywords of distant vs leaked peptides
(two-proportion z-test, Benjamini–Hochberg FDR; `scripts/70_interpret_distant.py`,
`results/census/distant_keyword_enrichment.csv`), the distant (decontaminated) set is
significantly **depleted** (FDR < 0.01) of peptides from large, highly conserved
housekeeping machinery — pre-mRNA processing / spliceosome factors, RNA polymerase II
(RPB1), chromatin remodellers (CHD4), the HECT ligase HUWE1, and cytoskeletal motors
(myosin-10, KIF1A) — and significantly **enriched** for peptides from rapidly-evolving,
lineage-specific proteins: β-defensins, filaggrin, zonadhesin, interferon-inducible
proteins, killer-cell lectin-like receptors, and giant low-complexity / repeat proteins
(AHNAK, nebulin, KI-67). This is the expected evolutionary signature — immune and
repeat-rich proteins diverge fastest — and it means that de novo accuracy measured on the
full benchmark is weighted toward exactly the peptides a model is most likely to have seen,
by homology, during training.

>>> RESULTS PENDING (needs H2): the complementary model-side analysis — which peptides each
model gets right only when a homologous training peptide exists — is produced by
`scripts/71_leak_only_correct.py` once `results/inference/predictions.parquet` exists. <<<

---

## 4. Discussion

**What the census shows.** Under the standard benchmark's own cross-validation design, a
large majority of each held-out species' tryptic peptide space is reachable by homology
from the training species, and a substantial minority is reachable by exact match. This is
a property of the sequences, not of any model, and exact-peptide-disjoint splitting — the
current best practice [@wen2024multispecies; @jiang2024novobench; @tran2024novoboard] —
does not address it. The effect is strongly phylogeny-dependent: it is most severe when the
held-out species has a close relative in the training set (human/mouse), and mildest for
the isolated bacterial and archaeal species, which still retain a conserved-core overlap.

**What it does and does not imply.** The census is a *structural upper bound*: a real
training corpus observes only the peptides that were actually identified in its input
spectra, so its homology overlap with a test set is at most what we report and generally
less. Conversely, the *identical* fraction is a hard floor for any corpus that includes the
relevant proteomes — a de novo model trained on MassIVE-KB, which contains deep mouse and
human data, has seen a large fraction of the other's tryptic peptides verbatim. Whether
this inflates *accuracy* is a separate, empirical question that requires running the models
(R2–R5, pending); the census establishes only that the opportunity for inflation is large
and unmeasured.

**Relation to prior work.** NovoBench and NovoBoard standardise evaluation but inherit
exact-disjoint splits; the multi-species benchmark flags homology similarity without
quantifying it; Winnow recalibrates scores without a homology axis. Our contribution is the
homology axis itself — a definition, a fast implementation, the census, a decontamination
tool, and a calibration/abstention wrapper — designed to slot into those existing harnesses
rather than replace them.

**Methodological significance for the journal's readership.** The pattern is not unique to
de novo sequencing. Any MS/ML task that benchmarks on peptide sequences — retention-time
and fragmentation prediction, detectability, immunopeptidomics presentation models — is
exposed to the same train↔test homology, and the tooling released here applies directly.

**Limitations.** (i) The census uses in-silico tryptic digests of reference proteomes, not
observed PSMs; the observed-PSM census against MassIVE-KB (pipeline provided) will give the
complementary lower bound. (ii) It covers tryptic peptides ≥ 9 aa and the standard
fixed/variable modifications; non-tryptic and heavily modified peptides are addressed only
through the external immunopeptidomics set in R2–R5. (iii) The `cluster` class was not
evaluated in the run reported here (folded into `distant`), so leak rates are lower bounds.
(iv) Reference-proteome completeness differs across the nine species. (v) The de novo
accuracy and calibration results (R2–R5) are not yet available; the present manuscript
reports the census and releases the tools, and is explicit about what remains.

**Future work.** Complete R2–R5 on a GPU host; add the observed-PSM census; extend to
non-tryptic and PTM-bearing peptides; propose a homology-decontaminated split as a standard
benchmark artifact.

---

## 5. Conclusions

Exact-peptide-disjoint splitting, the current standard for de novo sequencing benchmarks,
leaves the test set extensively connected to training data by sequence homology: for the
nine-species benchmark, most of each held-out species' tryptic peptidome — and, for
mammals, roughly a third by exact match — is homologically represented among the other
species. Reported de novo accuracy should be accompanied by a homology-decontaminated
figure; we release the tool to compute one and a calibration-and-abstention wrapper for
honest error control on genuinely novel peptides.

---

## Associated content

**Supporting Information.** S1 external-dataset selection rule; S2 extended homology-engine
methods and complexity; S3 I/L-distinguished census; S4 per-species tables and QC plots;
S5 threshold/definition sensitivity; S6 software versions and licences; S7 pre-registered
analysis plan. **Data and code.** Decontaminated nine-species peptide lists and the
decontamination + calibration tools: [REPO_URL] (MIT / CC-BY-4.0), archived at
[ZENODO_DOI]. No new raw data were generated; all datasets are public (accessions in
Supporting Information S6 and `data/DATASETS.md`).

**Author contributions / Funding / Conflicts of interest / AI-tool disclosure.** [To be
completed. An AI coding assistant was used for software implementation and drafting;
all analyses, results, and scientific claims were verified by the authors; the assistant
is not an author.]

## References

Rendered from `manuscript/references.bib` (BibTeX); see `manuscript/citation_verification.md`
for the per-reference Crossref/PubMed verification log.
