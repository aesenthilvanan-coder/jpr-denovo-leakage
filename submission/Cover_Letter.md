---
geometry: margin=1in
fontsize: 11pt
---

Aaryan Senthilvanan
Independent Researcher
E-mail: [corresponding-author e-mail]

9 September 2026

To the Editors, *Journal of Proteome Research*
Re: submission to the **Software Tools and Resources 2027** special issue

Dear Editors,

Please consider the enclosed manuscript, *"Homology Leakage in Deep De Novo Peptide
Sequencing Benchmarks: A Structural Census and a Decontaminated, Calibration-Aware
Evaluation Resource,"* as a **Technical Note** for the Software Tools and Resources 2027
special issue.

**Problem.** Deep-learning de novo peptide sequencing is advancing quickly, and its outputs
are increasingly used to build spectral libraries, mine "dark" spectra, and sequence
antibodies. The trustworthiness of a de novo call rests on the accuracy figures reported on
shared benchmarks and on whether the model's confidence score is calibrated. The field's
reference benchmarks — the nine-species / multi-species dataset, NovoBench, NovoBoard —
guarantee that no test peptide appears *verbatim* in training data. They do not control for
sequence *homology*: near-duplicate peptides, peptides sharing long substrings, and
peptides from orthologous proteins are not independent between train and test.

**What is new.** I treat train–test homology as the object of study. I define a reusable
composite homology-distance classification of a peptide against a training corpus and
provide an efficient, unit-tested implementation. Using it, I run a *structural leakage
census*: under the nine-species benchmark's own leave-one-species-out design, every tryptic
peptide of each held-out species is classified against the tryptic peptidome of the other
eight, computed from UniProt reference proteomes. The result is large and, to my knowledge,
has not previously been quantified: pooled across folds, at least 78.2 % of each held-out
species' tryptic peptide space is homologically represented in the training species, and
for mammals roughly a third is an exact match — none of which exact-peptide-disjoint
splitting removes. I release the decontamination tool, the decontaminated nine-species
peptide lists, and a retraining-free recalibration-and-abstention wrapper for de novo
confidence scores. A companion model-side analysis that re-derives leakage-corrected
accuracy and calibration for public pretrained models is specified and pre-registered as a
planned extension.

**Why JPR, and why this special issue.** JPR is the leading venue for computational
proteomics tools and for critical assessments of them — it has recently published Casanovo
improvements, a pairwise-attention de novo model, entrapment-based FDR methodology, and a
systematic assessment of fragmentation-intensity predictors. This work is in that lineage
and is corrective in spirit. The deliverable is a reusable benchmark artifact plus tools
that are free to editors and reviewers at submission, which is exactly what the Software
Tools and Resources issue solicits.

**Data and code.** All data are public: UniProt reference proteomes for the structural
census; the multi-species benchmark (Zenodo 10.5281/zenodo.13685813), MassIVE-KB,
ProteomeTools (PXD004732), and open pretrained model weights for the companion analysis. No
new raw data were generated and nothing simulated is presented as empirical. The code is
open under the MIT licence (data files CC-BY-4.0) at
https://github.com/aesenthilvanan-coder/jpr-denovo-leakage (release tag `v1.0-submission`;
archived at Zenodo, DOI [ZENODO_DOI]); the analysis plan is pre-registered, and one command
reproduces every census result from the raw downloads.

**Scope statement.** The manuscript reports one executed experiment — the structural
homology-leakage census — and releases the associated tools. The model-inference
experiments (accuracy and calibration on decontaminated versus full benchmarks) are
implemented, unit-tested, and pre-registered but require GPU resources and are reported
separately; the manuscript is explicit about this throughout and states no model-accuracy
numbers.

**Disclosures.** A preprint is posted at [PREPRINT_DOI] (permitted under JPR's
prior-publication policy). The work has not been published elsewhere and is not under
consideration by another journal. The author declares no competing financial interest. Use
of AI tools is disclosed in the submission form. I have no preferred reviewers to name and
defer to the editors; I request a handling editor with a computational-proteomics / de novo
sequencing remit.

Thank you for your consideration.

Sincerely,
Aaryan Senthilvanan
