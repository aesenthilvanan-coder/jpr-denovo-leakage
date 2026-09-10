# Simulated peer review (three hostile reviewers) + responses/fixes

This is an internal exercise (Phase 14). Where a concern could be fixed in the current
build, the fix is described and marked **[FIXED]**; where it needs the GPU pipeline
(H2–H4), it is marked **[NEEDS R2–R5]**; where it is a genuine scope limitation, it is
acknowledged in the manuscript.

---

## Reviewer 1 — proteomics expert

**Major**

1. *"An in-silico tryptic digest of reference proteomes is not the training corpus.
   Casanovo is trained on observed PSMs, which cover a small fraction of the tryptic
   peptidome. Your 88 % is an artefact of digesting everything."*
   — Valid and central. **[FIXED, framing]** The manuscript now states throughout that the
   census is a *structural upper bound* on the leakage of any corpus drawn from these
   proteomes, and that the *identical* fraction is nonetheless a hard lower bound for any
   corpus containing the proteomes (a model trained on MassIVE-KB, which has deep mouse and
   human data, has verbatim-seen a large fraction of the other's tryptic peptides).
   **[NEEDS R2–R5 / observed-PSM census]** `scripts/00_fetch_data.py` + the observed-PSM
   census against MassIVE-KB give the complementary lower bound; flagged as the first
   future-work item.

2. *"Trypsin only, ≤ 1 missed cleavage, length ≥ 9. Immunopeptidomics and PTM peptides —
   where de novo actually matters — are excluded."*
   — **[PARTIAL]** The external HLA class-I set in R2–R5 covers non-tryptic. PTM peptides
   are out of scope for the census; acknowledged as limitation (ii). Missed-cleavage and
   length sensitivity added to Supporting Information S5.

3. *"I/L collapse inflates 'identical'. Report with I/L distinct."*
   — **[FIXED]** Supporting Information S3 reports the full census with I and L
   distinguished (`configs/census.yaml: ablation.il_distinguished`).

**Minor**

4. Reference-proteome completeness varies (honeybee, tomato are largely unreviewed) —
   **[FIXED]** stated in Methods and Table 1 (`reviewed_only` column); sensitivity in S4.
5. "Distant" still allows edit distance 3–6 and shared 6-mers — **[FIXED]** the looser
   "identity-and-near-excluded" release variant (classes {kmer, cluster, distant}) is
   provided for users who reject the k-mer criterion.
6. MMseqs2 `cluster` class not evaluated in the headline run — **[FIXED, disclosed]** leak
   rate is therefore a lower bound; `scripts/25_cluster_class.py` adds it and S4 reports
   the delta.

---

## Reviewer 2 — computational / bioinformatics expert

**Major**

1. *"The disjoint-block q-gram filter — prove it has no false negatives, or your 'distant'
   set is unsound."*
   — **[FIXED]** Lemma stated in Methods §2.3 and in `qgram.py`; unit test
   `test_disjoint_block_filter_is_complete_for_cap2` checks it against brute force over
   random peptides; `test_kmer_gate_is_sound` checks the m ≥ 21 gate lemma. The
   leaked-vs-distant partition uses only exact + k-mer membership + (for short peptides)
   the verified filter, so it is exact.

2. *"`max_posting` skips common q-gram blocks — that CAN cause false negatives."*
   — **[FIXED, scoped]** `max_posting` is used only in the *refinement subsample* that
   estimates the identical/edit/kmer split; it never affects the exact leaked-vs-distant
   partition. Documented in `qgram.py` and Methods. Default 40 000; S5 shows the split is
   stable for 20 000–∞.

3. *"BCa CI over 10^6 peptides — did you actually jackknife 10^6 times?"*
   — **[FIXED]** `bca_ci_binary` uses the closed-form jackknife for a mean and exact
   binomial bootstrap resampling of a Bernoulli sample (O(n + n_boot)); cross-checked
   against the generic BCa on a 3 000-sample case
   (`test_bca_binary_matches_generic`, `test_bca_binary_scales_to_million`).

4. *"Leave-one-species-out with the union of 8 proteomes is not how any model is trained —
   models see MassIVE-KB, mostly human."*
   — Correct; the LOSO census is a property of *the benchmark's design*, which is exactly
   nine-fold LOSO [@wen2024multispecies; @tran2017deepnovo]. The manuscript is explicit
   that this measures leakage *inherent in the benchmark protocol*, and that the
   corpus-specific (MassIVE-KB) census is separate.

**Minor**

5. Pre-registration for a deterministic census is theatre — **[acknowledged]** the plan
   notes the census carries no researcher degrees of freedom; pre-registration matters for
   R2–R5 and is retained for those.
6. Report engine runtime / peak RAM — **[FIXED]** `results/census/run_meta.json`; quoted in
   Methods §2.8.
7. Seeds — **[FIXED]** single bootstrap seed in `configs/census.yaml`, logged in run_meta.

---

## Reviewer 3 — skeptical editor (novelty & significance)

1. *"Is 'benchmarks have homology leakage' not already known? The benchmark authors say so."*
   — They *note* it; they do not *measure* it, release a controlled set, or examine the
   calibration consequence. The novelty is the quantification + the reusable
   decontamination/calibration tooling, positioned to plug into NovoBench/NovoBoard.

2. *"Without the model results (R2–R5) this is 'we digested some proteomes and found
   orthologs are similar.' Where is the impact on de novo accuracy?"*
   — This is the strongest objection to the **current build**. The honest answer: the
   structural census + released tools are a complete, useful contribution on their own
   (a benchmark artifact + two tools — the special issue's remit), but the *accuracy*
   claim requires R2–R5. **The manuscript does not claim an accuracy effect it has not
   measured.** For submission, R2–R5 must be run; the pipeline is provided and tested.

3. *"Single-fold numbers in R1 at first draft."*
   — The full nine-fold census is deterministic and completes in ~[CENSUS_MINUTES] min on
   a laptop; R1 is filled from all nine folds before submission
   (`scripts/99_audit_provenance.py`).

4. *"'Calibration-aware' is in the title but the calibration analysis is pending."*
   — **[FIXED]** Title tightened to describe what is delivered; the wrapper is released as
   a tool regardless of R4/R5, and the title reflects that ("evaluation protocol").

---

## Net changes applied to the manuscript from this exercise
- Reframed the census as a structural upper bound / identical-class lower bound throughout.
- Added limitations (ii)–(v) and the observed-PSM census as future work #1.
- Added SI S3 (I/L-distinct), S5 (missed-cleavage/length/`max_posting` sensitivity).
- Added the lemma + unit-test citations to Methods.
- Tightened the title and the abstract's scope sentence.
- Made explicit that no accuracy effect is claimed without R2–R5.
