# Table-of-Contents / graphical abstract — specification

ACS requires a TOC graphic (fits within ~3.25 in × 1.75 in at final size; legible at that
size; no unfamiliar abbreviations). To be drawn as a vector figure
(`scripts/51_make_toc_graphic.py`, matplotlib) so it is reproducible.

**Content (one row, three panels, left → right):**

1. **The leak.** A train/test box labelled "exact-peptide-disjoint split ✓". An arrow
   between a training peptide `…SAMPLER` and a test peptide `…SAMPLEK` annotated
   "edit distance 1" and one from `…GSGKGGAK` to `…GSGKGGAK` annotated "identical (ortholog)".
   Caption strip: "disjoint ≠ independent".

2. **The census.** A small horizontal bar for each of the nine species showing the fraction
   of the held-out tryptic peptidome that is homologous to the training species, with the
   pooled value called out (filled from `results/census/leakage_pooled.json`).
   Caption strip: "[POOLED_LEAK]% homologous, [POOLED_DISTANT]% distant".

3. **The fix.** Two chips: "decontaminated benchmark (distant only)" and
   "recalibrate + abstain → FDR-controlled de novo". Caption strip: "report the honest
   number".

**Palette:** Okabe–Ito; no reliance on colour alone (labels + patterns).
**No photographic elements, no logos.**

The numbers in panel 2's caption are inserted by `scripts/99_audit_provenance.py`; the
graphic script reads the same JSON so the figure and text cannot disagree.
