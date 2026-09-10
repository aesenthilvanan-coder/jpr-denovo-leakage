# Citation verification log

Method: each DOI resolved through the Crossref REST API (`api.crossref.org/works/{doi}`)
and/or NCBI E-utilities (`esummary.fcgi`, by PMID) on **2026-09-07**. An entry is marked
VERIFIED only when the resolved **title + journal + year** match the intended work. Author
lists were checked where Crossref returned them in full; entries where the byline is
abbreviated in `references.bib` (`and others`) are flagged AUTHORS-TBC and must be
completed from the publisher page before submission.

## VERIFIED (title, journal, year confirmed)

| bibkey | DOI / arXiv | resolved title (short) | source |
|---|---|---|---|
| yilmaz2024casanovo | 10.1038/s41467-024-49731-x | Sequence-to-sequence translation from mass spectra to peptides with a transformer model — *Nat Commun* 15:6427 (2024) | Crossref + PMID 39080256 |
| straub2025casanovoimprovements | 10.1021/acs.jproteome.5c00706 | Improvements to Casanovo… — *J Proteome Res* (2025 ASAP) | Crossref |
| wen2024multispecies | 10.1038/s41597-024-04068-4 | A multi-species benchmark… — *Sci Data* 11:1207 (2024) | Crossref + PMID 39516479 |
| wen2025entrapment | 10.1038/s41592-025-02719-x | Assessment of false discovery rate control … using entrapment — *Nat Methods* (2025) | Crossref |
| tran2024novoboard | 10.1016/j.mcpro.2024.100849 | NovoBoard… — *Mol Cell Proteomics* 23(11):100849 (2024) | PMID 39321875 |
| tran2017deepnovo | 10.1073/pnas.1705691114 | De novo peptide sequencing by deep learning — *PNAS* 114:8247 (2017) | Crossref |
| eloff2025instanovo | 10.1038/s42256-025-01019-5 | InstaNovo enables diffusion-powered de novo peptide sequencing — *Nat Mach Intell* (2025) | Crossref (AUTHORS-TBC) |
| jin2024contranovo | 10.1609/aaai.v38i1.27765 | ContraNovo: A Contrastive Learning Approach… — *AAAI* 38(1) (2024) | Crossref |
| zhang2025primenovo | 10.1038/s41467-024-55021-3 | π-PrimeNovo: an accurate and efficient non-autoregressive… — *Nat Commun* (2025) | Crossref |
| lapin2025pairwise | 10.1021/acs.jproteome.5c00063 | Pairwise Attention… — *J Proteome Res* (2025) | Crossref |
| gu2025diannfdr | 10.1021/acs.jproteome.5c00036 | Evaluation of the FDR in Library-Free Search by DIA-NN… — *J Proteome Res* (2025) | Crossref |
| reznikov2026plmdecoys | 10.1021/acs.jproteome.6c00302 | Protein Language Model Decoys for Target Decoy Competition… — *J Proteome Res* (2026) | Crossref |
| hamaneh2024fragintensity | 10.1021/acs.jproteome.3c00857 | Systematic Assessment of Deep Learning-Based Predictors of Fragmentation Intensity Profiles — *J Proteome Res* (2024) | Crossref |
| martens2015managing | 10.1021/pr501318d | Managing Expectations When Publishing Tools and Methods… — *J Proteome Res* 14:2002 (2015) | Crossref |
| gessulat2019prosit | 10.1038/s41592-019-0426-7 | Prosit: proteome-wide prediction of peptide tandem mass spectra… — *Nat Methods* 16:509 (2019) | Crossref (AUTHORS-TBC) |
| zolg2017proteometools | 10.1038/nmeth.4153 | Building ProteomeTools based on a complete synthetic human proteome — *Nat Methods* 14:259 (2017) | Crossref (AUTHORS-TBC) |
| elias2007targetdecoy | 10.1038/nmeth1019 | Target-decoy search strategy… — *Nat Methods* 4:207 (2007) | Crossref |
| kall2008pep | 10.1021/pr700739d | Posterior Error Probabilities and False Discovery Rates… — *J Proteome Res* 7:40 (2008) | Crossref |
| steinegger2017mmseqs2 | 10.1038/nbt.3988 | MMseqs2 enables sensitive protein sequence searching… — *Nat Biotechnol* 35:1026 (2017) | Crossref |
| steinegger2018linclust | 10.1038/s41467-018-04964-5 | Clustering huge protein sequence sets in linear time — *Nat Commun* 9:2542 (2018) | Crossref |
| perezriverol2025pride | 10.1093/nar/gkae1011 | The PRIDE database at 20 years: 2025 update — *NAR* (2024/2025) | Crossref (AUTHORS-TBC) |
| dai2024quantms | 10.1038/s41592-024-02343-1 | quantms: a cloud-based pipeline for quantitative proteomics… — *Nat Methods* (2024) | Crossref (AUTHORS-TBC) |
| efron1987bca | 10.1080/01621459.1987.10478410 | Better Bootstrap Confidence Intervals — *JASA* 82:171 (1987) | Crossref |

## arXiv / preprint — cite by arXiv id, RE-CHECK for a journal version before submission

| bibkey | arXiv | note |
|---|---|---|
| jiang2024novobench | 2406.11906 | NeurIPS 2024 D&B; arXiv DOI 10.48550/arXiv.2406.11906 not in Crossref. Author list (`Jiang`) TBC — GitHub repo is `jingbo02/NovoBench`. |
| instadeep2025winnow | 2509.24952 | arXiv id from the strategy dossier; **not independently reverified in this session** — must confirm the id and authorship before submission. |
| xia2024adanovo | 2403.07013 | AdaNovo; Crossref 404 for the arXiv DOI (normal). |
| bittremieux2026denovoreview | 10.1002/mas.21919 | *Mass Spectrom Rev* review; landing page seen in search, Crossref not re-queried for the full record — AUTHORS-TBC. |

## EXCLUDED — could not verify, or resolved to the wrong paper

| intended | reason |
|---|---|
| "Casanovo, Nat. Methods 2024, s41592-024-02361-z" (from the dossier) | DOI resolves to *"Tissue histology in 3D"* — **wrong**. Correct paper is `yilmaz2024casanovo` (Nat Commun 2024). |
| a separate "Casanovo v1 Nat. Methods 2023" record | DOI 10.1038/s41592-023-01988-8 resolves to an unrelated fluorogenic-dimerization paper. No verified separate v1 journal record found; the ICML 2022 paper + `yilmaz2024casanovo` cover it. |
| NovoRank, DIY Antibody Sequencing, π-HelixNovo, DeepLC, MassIVE-KB paper, FDRBench software note, hollander/wolfe JT reference DOI | not needed for the argument as currently written, or DOI not verified this session. Add only after Crossref verification. |
| hollander2013nonparametric | textbook, cited for the Jonckheere–Terpstra variance formula; no DOI — standard reference, acceptable, but confirm edition/pages. |

## Action items before submission
1. Complete every AUTHORS-TBC byline from the publisher page.
2. Re-verify the three arXiv entries; swap in journal versions if published.
3. Run a reference manager pass to normalise page ranges and add any missing volume/issue.
4. Confirm the Bittremieux review record via Crossref.
