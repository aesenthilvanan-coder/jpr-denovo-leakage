# Simulated JPR associate-editor assessment (Phase 15)

Reading the manuscript **as built now** (R1 real, R2–R5 pending) and **as it must be at
submission** (R2–R5 run).

| Question | As built now | At submission (R2–R5 done) |
|---|---|---|
| 1. Within scope? | Yes — computational methods / software tools for proteomics; fits the Software Tools & Resources issue. | Yes. |
| 2. Novelty sufficient? | Borderline. The homology-leakage *quantification* + tooling is new, but a reader may see "orthologs are similar" as expected. | Yes — first leakage-corrected accuracy + calibration numbers for public de novo models under one protocol. |
| 3. Computational contribution substantial? | Moderate: a defined homology metric, an efficient tested implementation, a released decontaminated benchmark, a calibration/abstention wrapper. | Substantial: the above + a cross-model audit + an entrapment-verified reporting protocol. |
| 4. Validation sufficient? | For the census: yes (deterministic, unit-tested, independently cross-checked, CIs). For the claims about de novo *practice*: no. | Yes, if the entrapment/synthetic-peptide/negative-control battery in §2.5–2.6 is executed. |
| 5. Biological relevance convincing? | Partial: the phylogeny-dependence of leakage is a real, interpretable finding; the "which peptides are novel" analysis is only sketched. | Yes if R6 (enrichment of the distant set; peptides recovered only when homologous) is completed. |
| 6. Likely to survive peer review? | Not as-is — Reviewer 3's objection #2 (no accuracy effect measured) is fatal for an *Article* making claims about de novo evaluation. It could survive as a **Technical Note** describing the tool + census. | Plausibly yes, with revisions, as an Article. |
| 7. What would cause desk rejection? | Overclaiming an accuracy effect not measured; unverifiable citations; placeholders left in; the tool not actually runnable by reviewers. All are controlled for (citation log, provenance audit, public repo, `RESULTS PENDING` blocks contain no numbers). | Same list; all controlled. |
| 8. What would make an editor send it to review? | A tightened claim (tool + census), the full nine-fold census, a working repo, and the calibration wrapper demonstrated on at least one model. | The complete R1–R6 with the validation battery and the decontaminated-vs-external agreement panel. |

## Editor's decision, honest

- **Current build → most likely outcome:** reject-as-Article / invite-resubmission-as-
  Technical-Note, or major revision requiring the model experiments. The census + tools are
  real and useful but do not, alone, support an Article-level claim about de novo
  evaluation practice.
- **With R2–R5 executed and the validation battery run → most likely outcome:** major
  revision then accept, contingent on (a) the observed-PSM census being added or the
  structural-only framing being airtight, (b) the accuracy effect surviving the
  ground-truth-bias sensitivity analysis, (c) at least one external dataset confirming the
  decontaminated numbers.

## Revisions applied in response to this assessment
1. Title and abstract describe a **census + evaluation protocol + tools**, not a measured
   accuracy effect.
2. Added an explicit "what this manuscript delivers vs what R2–R5 add" statement to the
   contributions list and the Discussion.
3. `STATUS.md` and the submission checklist make the Article-vs-Technical-Note fork
   explicit and tie it to whether R2–R5 are run.
4. Kept the calibration/abstention wrapper as a released tool independent of R4/R5 outcome.
