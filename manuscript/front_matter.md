# Front matter — templates to complete before submission

## Authors and affiliations
[Author 1]^1, [Author 2]^2, … , [Corresponding Author]^1,*
1. [Institution, City, Country]
2. [Institution, City, Country]
\* Corresponding author: aesenthilvanan@gmail.com; ORCID: [0000-0000-0000-0000]

## Author contributions (CRediT)
Conceptualization: […]; Methodology: […]; Software: […]; Formal analysis: […];
Data curation: […]; Writing – original draft: […]; Writing – review & editing: […];
Visualization: […]; Supervision: […]. All authors read and approved the final manuscript.

## Funding
[Grant numbers via the ACS FundRef tool. If none: "This research received no external
funding."]

## Conflicts of interest
[The authors declare no competing financial interest.  /  [Author X] is employed by […].]

## Acknowledgments
We thank [colleagues] for discussion. We acknowledge the developers and depositors of the
public datasets and models used here (UniProt; the nine-species / multi-species benchmark;
ProteomeTools; MassIVE-KB; PRIDE; and the de novo model authors).

## Use of AI tools (per JPR policy)
An AI coding assistant (Claude, Anthropic) was used to help implement the analysis software
in this repository and to draft portions of the manuscript text. All datasets, analyses,
numerical results, figures, and scientific claims were designed, executed, checked, and are
vouched for by the human authors; every cited reference was verified against Crossref/PubMed
(`manuscript/citation_verification.md`); every reported number is traceable to a generated
results file (`scripts/99_audit_provenance.py`). The AI tool is not an author and did not
originate the scientific hypothesis, which follows the project's pre-registered analysis
plan.

## Data availability
No new raw data were generated. All datasets are publicly available: UniProt reference
proteomes (accessions and SHA256 in `data/raw/proteomes/MANIFEST.json`); the multi-species
de novo benchmark (Zenodo 10.5281/zenodo.13685813; source PRIDE projects listed in
`data/DATASETS.md`); ProteomeTools (PXD004732); MassIVE-KB v1; external PRIDE datasets
(accessions in Supporting Information S1). Derived data — the homology-decontaminated
nine-species peptide lists — are released with the code (CC-BY-4.0) and archived at
[ZENODO_DOI].

## Code availability
All analysis code is available at [REPO_URL] under the MIT licence; the exact revision used
for this manuscript is git tag [TAG], archived at [ZENODO_DOI]. The pre-registered analysis
plan is at `preregistration/analysis_plan.md` (tag `prereg-v1`).
