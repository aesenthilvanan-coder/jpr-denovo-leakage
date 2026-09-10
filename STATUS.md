# Execution status — authoritative

Last updated: 2026-09-07. Environment: Apple M1, 16 GB RAM, no CUDA GPU, ~25 GB free disk.

## Legend
- `DONE` — executed here, real output in `results/`.
- `PARTIAL` — executed on a subset / with a documented limitation.
- `CODE-ONLY` — implemented and unit-tested, but the full run requires resources absent here
  (GPU, disk, wall-clock). No results fabricated.
- `PENDING` — not started.

## Phase-by-phase

| Phase | Description | Status | Notes |
|------:|-------------|--------|-------|
| 1 | Reconstruct project + directory + skeleton code | `DONE` | `README.md`, this file, `src/`, `configs/`, `tests/` |
| 2 | Literature / citation database | `PARTIAL` | Key citations verified via Crossref/publisher pages; `manuscript/references.bib`. Every entry carries a `verified:` note. Un-verifiable entries excluded. |
| 3 | Data acquisition | `PARTIAL` | See `data/DATASETS.md`. Peptide-list-scale downloads attempted; raw multi-GB spectra and MassIVE-KB full library not downloaded (disk). |
| 4 | Baseline implementation | `CODE-ONLY` | Reproduce-published-numbers harness + Winnow-style calibrator interface implemented; not run (no model outputs). |
| 5 | Proposed method | `CODE-ONLY` (calibration) / `DONE` (homology engine) | Homology engine executed. Calibrator implemented + unit-tested on synthetic inputs; not fit (no model outputs). |
| 6 | Experimental design / execution | `PARTIAL` | H1 structural census executed for all 9 LOSO folds (fast pass: exact identical/leaked/distant partition + BCa CIs). The finer identical/edit≤1/edit≤2/kmer split (refinement subsample) was interrupted at fold 7 and is re-run by `scripts/20` with `subclassify=True` or estimated per fold; the headline identical/leaked/distant numbers do not depend on it. H2–H4 pipeline provided, not run (no GPU). |
| 7 | Statistics | `DONE` (for H1) | BCa bootstrap (incl. O(n+n_boot) `bca_ci_binary`), Jonckheere–Terpstra, Holm implemented + unit-tested; BCa CIs applied to every census proportion. |
| 8 | Figures | `PARTIAL` | Fig 2, Fig 4 generated from `results/census/` by `scripts/50`. Figs 3,5,6 scripts present; not generated (no H2–H4). |
| 9 | Biological interpretation | `PARTIAL` | `scripts/70_interpret_distant.py` runs a real keyword-enrichment of distant vs leaked peptides from the census output. Model-error interpretation PENDING (needs H2). |
| 10 | Robustness audit | `PARTIAL` | `scripts/27_census_ablations.py` sweeps kmer_k / edit_cap / missed_cleavages / min_len / I-L. Seed/leakage/confounder audit of H2–H4 PENDING. |
| 11 | Manuscript | `PARTIAL` | Full structure written. Intro/Methods/Discussion complete. Results = real H1 text + explicit `RESULTS PENDING` blocks for H2–H4. |
| 12 | Supporting Information | `PARTIAL` | SI methods + census SI tables done; model SI PENDING. |
| 13 | ACS/JPR compliance | `DONE` | Checklist in `manuscript/submission_checklist.md`, audited against current guidelines fetched in Phase 2. |
| 14 | Peer-review simulation | `DONE` | `manuscript/peer_review_simulation.md`; fixes applied where possible; unfixable items (need GPU) listed. |
| 15 | Editor simulation | `DONE` | `manuscript/editor_simulation.md`. |
| 16 | Final package | `PARTIAL` | Everything that does not depend on H2–H4 is final. |

## What would make this submission-ready
1. Run `scripts/30_run_inference.py` on a CUDA GPU across the model list in `configs/models.yaml`.
2. Run `scripts/40_run_calibration.py`.
3. Run `scripts/50_make_figures.py all` and `scripts/60_make_tables.py all`.
4. Fill the `RESULTS PENDING` blocks in `manuscript/manuscript.md` from `results/`.
5. Re-run `scripts/99_audit_provenance.py` — must report zero unmatched numeric tokens.

## Provenance map (claim → source)
Maintained in `results/provenance.json`, one entry per manuscript numeric claim.
Entries with `"status": "pending"` must not appear in a submitted manuscript.
