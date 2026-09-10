"""Selective prediction (abstention) utilities.

Given per-prediction calibrated probabilities and (for evaluation) correctness labels,
build the precision-coverage curve and pick the score threshold that achieves a target
error rate.
"""

from __future__ import annotations

import numpy as np


def precision_coverage_curve(score: np.ndarray, correct: np.ndarray, n_points: int = 200):
    """Sort by score desc; for each prefix (accepted set) report (coverage, precision).

    coverage = accepted / total ; precision = mean(correct | accepted).
    """
    score = np.asarray(score, float)
    correct = np.asarray(correct, float)
    order = np.argsort(-score, kind="stable")
    c = correct[order]
    n = len(c)
    cum_correct = np.cumsum(c)
    k = np.arange(1, n + 1)
    coverage = k / n
    precision = cum_correct / k
    if n > n_points:
        sel = np.linspace(0, n - 1, n_points).astype(int)
        coverage, precision = coverage[sel], precision[sel]
    return coverage, precision


def area_under_pc(score, correct) -> float:
    cov, prec = precision_coverage_curve(score, correct, n_points=10**9)
    return float(np.trapz(prec, cov))


def threshold_for_target_error(score, correct, target_error: float):
    """Largest accepted set (lowest threshold) whose empirical error <= target_error.

    Returns (threshold, coverage, achieved_precision). If no non-empty accepted set meets
    the target, returns the most conservative single-prediction result.
    """
    score = np.asarray(score, float)
    correct = np.asarray(correct, float)
    order = np.argsort(-score, kind="stable")
    s = score[order]
    c = correct[order]
    cum_correct = np.cumsum(c)
    k = np.arange(1, len(c) + 1)
    err = 1.0 - cum_correct / k
    ok = np.where(err <= target_error)[0]
    if len(ok) == 0:
        return float(s[0]), 1 / len(c), float(c[0])
    last = ok.max()
    return float(s[last]), float((last + 1) / len(c)), float(1.0 - err[last])
