# ACS / JPR compliance audit

Checked against the JPR Author Guidelines and ACS "Preparing Your Article" pages as
described on the ACS Publishing Center (guidelines updated Aug 2026; retrieved 2026-09-07).
This is a self-audit; the authoritative check is the ACS Paragon Plus submission validator.

| Requirement | Status | Where / note |
|---|---|---|
| **Article type** declared, matches content | ✔ | Article; Software Tools & Resources 2027 special issue. Fork to Technical Note documented if R2–R5 are not run. |
| **Title**: specific, no clickbait, no non-standard abbreviations | ✔ | "Homology Leakage in Deep De Novo Peptide Sequencing Benchmarks: A Structural Census and a Decontaminated, Calibration-Aware Evaluation Protocol" |
| **Abstract** ≤ 200 words, no citations, no undefined abbreviations | ◐ | within length; contains `[PLACEHOLDER]` tokens + `>>> ... <<<` for pending results — must be finalised (no unobtained result). |
| **Keywords** ≤ 10 | ✔ | 10 listed. |
| **Fast Format** at first submission (figures at point of relevance, refs complete with titles) | ✔ | markdown draft; figures referenced inline; `references.bib` has titles + DOIs. |
| **Introduction** not a generic review | ✔ | argument-structured, explicit gap, bulleted contributions. |
| **Materials and Methods** reproducible: datasets, versions, software, parameters, stats, hardware, accessions, code availability | ◐ | complete for the census; inference/calibration methods written but marked not-executed. Software versions in `environment.yml`; hardware in `run_meta.json`. |
| **Results**: claims ↔ evidence, limited interpretation | ◐ | R1 evidence-backed; R2–R6 are `RESULTS PENDING` with no numeric claims. |
| **Discussion**: prior work, significance, limitations, future work | ✔ | present; five explicit limitations. |
| **Conclusions**: short, interpretation only | ✔ | ~1 paragraph. |
| **Associated Content / Supporting Information** statement, non-sentence style, file types | ✔ | S1–S7 listed with (PDF); data/code with DOI placeholders. |
| **Data availability** statement | ✔ | "no new raw data; all public"; accessions in SI S6 + `data/DATASETS.md`. |
| **Code availability** statement | ✔ | public GitHub (MIT), tagged release, Zenodo DOI to mint. |
| **Conflicts of interest** statement | ◐ | template present; authors to complete. |
| **Funding** via FundRef | ◐ | template present. |
| **Acknowledgments** incl. **AI-tool-use disclosure** | ✔ | disclosure drafted: AI assistant used for code + drafting; all results author-verified; not an author. |
| **Ethics statements** (human/animal) | ✔ | not applicable; explicit "no new data were generated". |
| **References**: complete, titles included, DOIs for online-only, CASSI abbreviations | ◐ | titles present; DOIs verified via Crossref/PubMed (`citation_verification.md`); AUTHORS-TBC + 3 arXiv entries flagged for completion; journal abbreviations to normalise. |
| **Figures**: 300 dpi, single/double column widths, ≥ ~4.5 pt type, colour-blind-safe, credit lines for reused panels | ◐ | Fig 2/4 script-generated to spec (Okabe–Ito + non-colour encodings); Fig 3/5/6 pending. No reused panels. |
| **Tables**: editable, captioned, units | ◐ | Table 1/3 script-generated (CSV + LaTeX); Table 4 pending. |
| **TOC / abstract graphic** (required), within size/label rules | ☐ | to be drawn (leak → decontaminate → recalibrate schematic). |
| **Author information**: full names, affiliations, ORCID for corresponding author, email | ☐ | to be completed. |
| **Nomenclature**: standard amino-acid usage, I/L convention stated | ✔ | I/L convention stated in Methods; SI S3 reports the alternative. |
| **Preprint policy**: allowed; disclose in cover letter | ✔ | cover letter has a preprint-DOI line. |
| **Word/length limits** (Article ≤ 8000 words excl. Methods carve-outs, refs, SI) | ◐ | current draft well under; recheck after R2–R5 text is added. |
| **Reviewer suggestions** (invited) | ✔ | 3–4 to list, institutional emails, no COI. |

## Not relying on a cached guideline
The audit above reflects items retrieved 2026-09-07; before submission, re-open the JPR
Author Guidelines and the special-issue call and re-tick, since ACS updates formatting and
disclosure requirements between issues.
