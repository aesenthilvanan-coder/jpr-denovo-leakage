"""Entrapment-based error estimation for de novo predictions.

Follows the combined / paired entrapment framework standardised by Wen et al.
(*Nat. Methods* 2025) and implemented in FDRBench. The ground-truth peptide space is
augmented with an *entrapment database* of the same size drawn from a foreign proteome
(or by shuffling). A de novo call that matches an entrapment sequence rather than the
true target is, by construction, an error; the rate of entrapment matches estimates the
true error rate of the accepted set.

`entrapment_efdr` implements the "combined" estimator; `combined_efdr` the paired
(1:1) variant with the r-factor correction.
"""

from __future__ import annotations

import numpy as np


def entrapment_efdr(is_entrapment: np.ndarray, score: np.ndarray, ratio: float = 1.0):
    """Combined-database entrapment eFDR as a function of a descending score threshold.

    Parameters
    ----------
    is_entrapment : bool array, True where the accepted call matched an entrapment sequence
    score         : confidence score (higher = better)
    ratio         : |entrapment DB| / |target DB|  (1.0 for an equal-size entrapment set)

    Returns (sorted_score_desc, efdr) with
        efdr(t) = (n_entrapment_above_t / ratio) / n_total_above_t
    clipped to [0, 1] and made monotone non-increasing as the threshold rises.
    """
    is_entrapment = np.asarray(is_entrapment).astype(bool)
    score = np.asarray(score, float)
    order = np.argsort(-score, kind="stable")
    e = is_entrapment[order].astype(float)
    k = np.arange(1, len(e) + 1)
    n_ent = np.cumsum(e)
    efdr = (n_ent / ratio) / k
    efdr = np.clip(efdr, 0.0, 1.0)
    # enforce monotonicity from the top (q-value style)
    efdr = np.minimum.accumulate(efdr[::-1])[::-1]
    return score[order], efdr


def combined_efdr(n_entrapment: int, n_target: int, r: float = 1.0) -> float:
    """Paired entrapment FDR point estimate:  (n_entrapment * (1 + 1/r)) / (n_target + n_entrapment).

    With r = |entrapment| / |target| = 1 this reduces to 2 * n_entrapment / (n_target + n_entrapment).
    """
    denom = n_target + n_entrapment
    if denom == 0:
        return 0.0
    return min(1.0, (n_entrapment * (1.0 + 1.0 / r)) / denom)


def calibration_slope(estimated: np.ndarray, truth: np.ndarray):
    """OLS fit truth ~ a + b*estimated; return (b, a, r2). Used for Q6 validity check."""
    estimated = np.asarray(estimated, float)
    truth = np.asarray(truth, float)
    A = np.column_stack([np.ones_like(estimated), estimated])
    coef, *_ = np.linalg.lstsq(A, truth, rcond=None)
    a, b = coef
    pred = A @ coef
    ss_res = np.sum((truth - pred) ** 2)
    ss_tot = np.sum((truth - truth.mean()) ** 2)
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return float(b), float(a), float(r2)
