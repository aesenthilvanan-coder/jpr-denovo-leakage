#!/usr/bin/env python3
"""Normalise every model's mzTab/CSV de novo output into one tidy schema.

    spectrum_id | dataset | model | checkpoint | pred_seq | pred_seq_norm |
    native_score | aa_scores | precursor_mz | precursor_charge |
    true_seq | true_seq_norm | runtime_s

Per-model readers live in src/denovo_leakage/io/ (casanovo_mztab, instanovo_csv, ...).
Writes results/inference/predictions.parquet. NOT run here (no predictions yet).
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
if not (ROOT / "results" / "inference").glob("*.mztab"):
    print("no model outputs in results/inference/ — run scripts/30_run_inference.py first",
          file=sys.stderr)
raise SystemExit(0)
