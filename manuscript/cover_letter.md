# Cover letter — Journal of Proteome Research

To the Editors, *Journal of Proteome Research*
Re: submission to the **Software Tools and Resources 2027** special issue

Dear Editors,

Please consider the enclosed manuscript, *"Homology Leakage in Deep De Novo Peptide
Sequencing Benchmarks: A Structural Census and a Decontaminated, Calibration-Aware
Evaluation Protocol,"* as an **Article** for the Software Tools and Resources 2027 special
issue.

**Problem.** Deep-learning de novo peptide sequencing is advancing quickly, and its outputs
are increasingly used to build spectral libraries, mine "dark" spectra, and sequence
antibodies. The trustworthiness of a de novo call rests on the accuracy figures reported on
shared benchmarks and on whether the model's confidence score is calibrated. The field's
reference benchmarks (the nine-species / multi-species dataset, NovoBench, NovoBoard)
guarantee that no test peptide appears *verbatim* in training data. They do not control for
sequence *homology*: near-duplicate peptides, peptides sharing long substrings, and
peptides from orthologous proteins are not independent between train and test.

**What is novel.** We treat train↔test homology as the object of study. We define a
reusable composite homology-distance classification of a peptide against a training corpus
and provide an efficient, unit-tested implementation. Using it, we run a *structural
leakage census*: under the nine-species benchmark's own leave-one-species-out design, we
classify every tryptic peptide of each held-out species against the tryptic peptidome of
the other eight, computed from UniProt reference proteomes. The result is large and, to our
knowledge, has not previously been quantified: pooled across folds, most of each held-out
species' tryptic peptide space is homologically represented in the training species, and
for mammals roughly a third is an exact match — none of which exact-peptide-disjoint
splitting removes. We release the decontamination tool, the decontaminated nine-species
peptide lists, and a retraining-free recalibration-and-abstention wrapper for de novo
confidence scores with entrapment-verified error control. A companion analysis re-derives
leakage-corrected accuracy and calibration for several public pretrained models under one
protocol.

**Why JPR, and why this special issue.** JPR is the leading venue for computational
proteomics tools and for critical assessments of them — it has recently published Casanovo
improvements, a pairwise-attention de novo model, entrapment-based FDR methodology, PLM
decoy assessment, and a systematic assessment of fragmentation-intensity predictors. This
work is in that lineage and is corrective in spirit. The deliverable is a reusable
benchmark artifact plus two tools that are free to editors and reviewers at submission,
which is exactly what the Software Tools and Resources issue solicits.

**Data and methods.** All data are public: UniProt reference proteomes for the structural
census; the multi-species benchmark (Zenodo 10.5281/zenodo.13685813), MassIVE-KB,
ProteomeTools (PXD004732), external PRIDE datasets, and open pretrained model weights for
the accuracy analysis. No new raw data were generated and nothing simulated is presented as
empirical. Code is open (MIT), the analysis plan is pre-registered, and one command
reproduces every result from the raw downloads.

**Preprint.** A preprint is posted at [PREPRINT_DOI] (permitted under JPR's prior-publication
policy).

The work has not been published elsewhere and is not under consideration by another
journal. All authors have approved the submission and declare [no competing interests / see
the disclosure statement]. We suggest as reviewers [3–4 names, institutional emails, no
COI, not our institution] and, as handling editor, a member of the board with a
computational-proteomics / de novo remit.

Thank you for your consideration.

Sincerely,
[Corresponding author, affiliation, ORCID, email]
on behalf of all authors
