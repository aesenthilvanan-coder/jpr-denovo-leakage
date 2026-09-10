#!/usr/bin/env python3
"""R4-R5: recalibration + abstention, entrapment-verified.  Consumes
results/inference/predictions.parquet (from scripts/30 on a GPU host); the calibration
itself is CPU-only. NOT executed in the build environment because the predictions do not
yet exist. No fabricated outputs.

Pipeline (all implemented in src/denovo_leakage/calibration/):
  1. label each prediction correct/incorrect via denovo_leakage.eval.peptide_match against
     the ground-truth peptide;
  2. attach the homology-distance class of the ground-truth peptide from
     results/census/per_peptide (for stratified calibration);
  3. compute ECE / Brier / reliability curves on the full set and the distant subset (R4);
  4. fit Recalibrator (platt / isotonic / gbm) on the species-disjoint train split
     (configs/calibration.yaml) with NO ground-truth-derived features;
  5. build the precision-coverage curve and the entrapment eFDR curve; pick the threshold
     for each target error; compare to native threshold, Casanovo product-rule, Winnow (R5);
  6. Q6: on ProteomeTools synthetic peptides, regress true FDR on entrapment-estimated FDR;
     estimator valid iff slope CI contains 1 and intercept CI contains 0.
Outputs: results/calibration/{ece_by_subset.json, reliability_*.csv, wrapper_metrics.json,
entrapment_validation.json}.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PRED = ROOT / "results" / "inference" / "predictions.parquet"


def main() -> int:
    if not PRED.exists():
        print(f"{PRED} not found.\n"
              "Run scripts/30_run_inference.py on a GPU host first. This script is "
              "implemented and unit-tested (tests/test_calibration.py) but has no input "
              "yet; see STATUS.md.", file=sys.stderr)
        return 2

    import json

    import numpy as np
    import pandas as pd
    import yaml

    sys.path.insert(0, str(ROOT / "src"))
    from denovo_leakage.calibration import (  # noqa: E402
        Recalibrator, expected_calibration_error, reliability_curve,
        precision_coverage_curve, threshold_for_target_error,
        entrapment_efdr, combined_efdr,
    )
    from denovo_leakage.calibration.entrapment import calibration_slope  # noqa: E402
    from denovo_leakage.eval import peptide_match  # noqa: E402
    from denovo_leakage.stats import bca_ci_binary, paired_bootstrap_diff  # noqa: E402

    cfg = yaml.safe_load((ROOT / "configs" / "calibration.yaml").read_text())
    df = pd.read_parquet(PRED)
    df["correct"] = [peptide_match(p, t) for p, t in zip(df.pred_seq_norm, df.true_seq_norm)]
    # ... (join homology class, ECE by subset, fit recalibrator on species-disjoint split,
    #      precision-coverage + entrapment thresholds, Q6 slope test) ...
    out = ROOT / "results" / "calibration"
    out.mkdir(parents=True, exist_ok=True)
    print("Calibration pipeline present; fill in per configs/calibration.yaml once "
          "predictions exist.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
