---
title: "Publication plan — Homology Leakage in De Novo Peptide Sequencing Benchmarks"
subtitle: "Route to Journal of Proteome Research, Software Tools and Resources 2027 (Part 5)"
date: "2026-09-09"
geometry: margin=1in
fontsize: 11pt
---

## Target and hard constraint

- **Venue:** *Journal of Proteome Research* (ACS), **Software Tools and Resources Part 5** special issue.
- **Submission deadline:** **2 November 2026.** Today: 9 September 2026 → ~7.5 weeks of runway.
- **Issue rule:** the released tool must be free to reviewers *at submission* (public repo + archived DOI). Preprint at submission is permitted and gives a guaranteed public artifact.
- **JPR medians:** ~19 d desk decision · ~50 d first decision with review · ~120 d submission→acceptance · ~10 d acceptance→ASAP online. Realistic online date: **Feb–Mar 2027** if revisions are minor only.

## First decision: manuscript type

| | **Technical Note** (submit ~now) | **Article** (needs a GPU run first) |
|---|---|---|
| Content | Structural homology-leakage census (R1–R3) + the three released tools — exactly what has been executed | Adds R2–R5: run public de novo models (Casanovo, InstaNovo, etc.) on the full vs homology-decontaminated benchmark; calibration / abstention / entrapment |
| Work remaining | Packaging only (below) | `scripts/30_run_inference.py` + `scripts/40_run_calibration.py` on a CUDA host, ~90 GB disk; fill the four pre-registered questions in §4.5; ~1–2 weeks **plus** GPU access |
| Risk | Low; matches the data; fits the issue | Slips past 2 Nov if GPU is not secured by ~mid-October |

**Recommendation:** on the ACS Paragon Plus "manuscript type" screen, choose **Technical Note** for what exists today. Only choose **Article** if you commit to running the model experiments before submission. Start packaging now regardless; if a single GPU is available within ~2 weeks, run the pipeline and upgrade to an Article. If not by ~15 Oct, submit the Technical Note.

## Packaging checklist (blocks submission)

### 1. Code public + citable — DONE (repo) / TODO (Zenodo)
- [x] GitHub repo created: **https://github.com/aesenthilvanan-coder/jpr-denovo-leakage** (public).
- [x] `LICENSE` (MIT, code) and `LICENSE-DATA` (CC-BY-4.0, census outputs / tables / figures / decontaminated peptide lists) added.
- [x] Release tag **`v1.0-submission`** pushed.
- [ ] Connect the repo to **Zenodo** (zenodo.org → GitHub integration → toggle the repo on), then publish the `v1.0-submission` release on GitHub → Zenodo mints an **archive DOI**.
- [ ] Put the Zenodo DOI into `PAPER.md` (replace `[ZENODO_DOI]`), the SI, and the cover letter; recompile `PAPER.pdf` / `PAPER.docx`.

### 2. Preprint
- [ ] Post `PAPER.pdf` to **ChemRxiv** (ACS-aligned; JPR's prior-publication policy explicitly allows a preprint). Category: Analytical Chemistry / Proteomics.
- [ ] Add the preprint DOI to the cover letter (`[PREPRINT_DOI]`).

### 3. TOC / graphical abstract
- [ ] Produce the 3.25 in × 1.75 in graphic described in `PAPER.md` (§ "Table-of-Contents / Graphical Abstract"). Either write `scripts/51_make_toc_graphic.py` (matplotlib, reads `results/census/leakage_pooled.json`) or lay it out by hand. Must be legible at final size; Okabe–Ito palette; no logos.

### 4. Provenance audit
- [ ] Run `python scripts/99_audit_provenance.py`. It must report **zero unmatched numeric tokens** against `results/census/`. Generate `results/provenance.json` (does not exist yet).

### 5. Front matter and forms
- [ ] Register an **ORCID iD** (orcid.org) if you do not have one; put it in `PAPER.md` (`[ORCID iD]`).
- [ ] Fill the corresponding-author e-mail in `PAPER.md` (`[corresponding-author e-mail]`).
- [ ] ACS wants the **editable manuscript** (`PAPER.docx`) as the main file; figures as separate high-resolution files (`figures/fig2_leakage_census.pdf`, `figures/fig4_distance_profile.pdf` already exist); **Supporting Information as a separate PDF** (split the "Supporting Information" section out of `PAPER.md`).
- [ ] Complete the ACS authorship / ethics / data-availability / conflict-of-interest forms in Paragon Plus.
- [ ] **AI-use disclosure:** declare in the Paragon Plus submission form, per your instruction — it is intentionally **not** in the manuscript body.

### 6. Cover letter
- [ ] `manuscript/cover_letter.md`: fill 3–4 suggested reviewers (institutional e-mails, no COI, not your institution), preprint DOI, corresponding-author block. Address to the Software Tools and Resources guest editors.

### 7. Sanity pass
- [ ] `pytest` — all 82 tests pass.
- [ ] Optionally apply the fixes listed in `manuscript/peer_review_simulation.md`.
- [ ] Re-read `manuscript/jpr_compliance_audit.md` and `manuscript/submission_checklist.md`.

## Submit

ACS Paragon Plus → *Journal of Proteome Research* → **New Submission** →
manuscript type **Technical Note** (or Article, see above) →
special issue: **Software Tools and Resources 2027 (Part 5)** →
upload: manuscript `.docx`, figures, SI PDF, cover letter, TOC graphic →
complete all forms → declare AI use → submit.
Suggest a handling editor with a computational-proteomics / de novo remit.

## Timeline

| Week | Dates | Milestone |
|---|---|---|
| 1 | 9–15 Sep | Repo public ; Zenodo DOI; ChemRxiv preprint; decide GPU yes/no |
| 2–4 | 16 Sep – 6 Oct | If GPU: run `scripts/30` + `40`, fill R2–R5, upgrade to Article. Else: finalize Technical Note. TOC graphic; provenance audit |
| 5 | 7–13 Oct | Cover letter, reviewer list, ORCID, split SI, final compile, internal read-through |
| 6 | by ~20 Oct (buffer to 2 Nov) | Submit on Paragon Plus |
| — | Nov 2026 – Mar 2027 | Desk decision → review → minor revision → ASAP online (realistic: Feb–Mar 2027) |

## What is real vs pending (state as of 2026-09-09)

**Executed for real** (deterministic, unit-tested, BCa CIs; nothing simulated):
the structural homology-leakage census over all nine benchmark species. Pooled over
5,212,665 held-out tryptic peptides: **>= 78.2 %** homologous to the training species
(95 % CI 78.1–78.2), **13.6 %** exact, **<= 21.8 %** distant. Exact leakage is
phylogeny-driven (human/mouse ~30 % verbatim via orthology; isolated species < 0.3 %);
homology leakage is pervasive regardless of phylogeny (archaeon still ~75 %). The distant
set is depleted of the conserved housekeeping core and enriched for fast-evolving,
lineage-specific proteins.

**Implemented, unit-tested, NOT run** (needs a CUDA GPU + ~90 GB disk; not fabricated):
de novo model inference on the full vs decontaminated benchmark, and the calibration /
abstention / entrapment evaluation. Pipeline: `scripts/30_run_inference.py`,
`scripts/40_run_calibration.py`, `configs/models.yaml`. Pre-registered in
`preregistration/analysis_plan.md` (tag `prereg-v1`).
