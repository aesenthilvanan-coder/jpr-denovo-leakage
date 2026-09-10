"""Bootstrap confidence intervals.

`bca_ci` implements the bias-corrected and accelerated (BCa) interval (Efron 1987): the
acceleration is estimated by jackknife, the bias correction from the proportion of bootstrap
replicates below the observed statistic. Falls back to the percentile interval when the
statistic has zero jackknife variance (e.g. a constant), with a warning flag in the result.

`paired_bootstrap_diff` resamples the *unit* (row index, e.g. a spectrum) with replacement
and recomputes a difference statistic, for paired comparisons (full vs decontaminated,
model A vs model B on the same spectra).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats as _sps


@dataclass
class CI:
    point: float
    lo: float
    hi: float
    method: str
    n_boot: int
    alpha: float

    def excludes(self, value: float = 0.0) -> bool:
        return not (self.lo <= value <= self.hi)


def bca_ci(
    data: np.ndarray,
    statistic,
    n_boot: int = 10000,
    alpha: float = 0.05,
    rng: np.random.Generator | int | None = None,
) -> CI:
    """BCa CI for `statistic(data)` where `data` is a 1-D array; resamples elements."""
    rng = np.random.default_rng(rng)
    data = np.asarray(data)
    n = len(data)
    theta_hat = float(statistic(data))

    boot = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        boot[b] = statistic(data[idx])

    # bias correction
    prop = np.mean(boot < theta_hat)
    if prop <= 0 or prop >= 1:
        z0 = 0.0
    else:
        z0 = _sps.norm.ppf(prop)

    # acceleration via jackknife
    jk = np.empty(n)
    all_idx = np.arange(n)
    for i in range(n):
        jk[i] = statistic(data[all_idx != i])
    jk_mean = jk.mean()
    num = np.sum((jk_mean - jk) ** 3)
    den = 6.0 * (np.sum((jk_mean - jk) ** 2) ** 1.5)
    if den == 0:
        lo, hi = np.quantile(boot, [alpha / 2, 1 - alpha / 2])
        return CI(theta_hat, float(lo), float(hi), "percentile(degenerate)", n_boot, alpha)
    a = num / den

    z_lo, z_hi = _sps.norm.ppf(alpha / 2), _sps.norm.ppf(1 - alpha / 2)
    def adj(z):
        return _sps.norm.cdf(z0 + (z0 + z) / (1 - a * (z0 + z)))
    p_lo, p_hi = adj(z_lo), adj(z_hi)
    lo, hi = np.quantile(boot, [p_lo, p_hi])
    return CI(theta_hat, float(lo), float(hi), "BCa", n_boot, alpha)


def bca_ci_binary(
    x: np.ndarray,
    n_boot: int = 10000,
    alpha: float = 0.05,
    rng: np.random.Generator | int | None = None,
) -> CI:
    """Fast BCa interval for the mean of a 0/1 array (a proportion).

    Uses the closed-form jackknife for a mean and exact binomial bootstrap resampling of a
    Bernoulli sample, so it is O(n + n_boot) rather than O(n^2). Numerically identical in
    expectation to the generic `bca_ci(x, np.mean)` but usable at n ~ 10^6.
    """
    rng = np.random.default_rng(rng)
    x = np.asarray(x, float)
    n = len(x)
    k = float(x.sum())
    p_hat = k / n

    boot = rng.binomial(n, p_hat, n_boot) / n
    prop = np.mean(boot < p_hat)
    z0 = 0.0 if prop <= 0 or prop >= 1 else _sps.norm.ppf(prop)

    # jackknife (closed form for the mean)
    jk = (k - x) / (n - 1)
    jk_mean = jk.mean()
    d = jk_mean - jk
    den = 6.0 * (np.sum(d * d) ** 1.5)
    a = 0.0 if den == 0 else float(np.sum(d ** 3) / den)

    z_lo, z_hi = _sps.norm.ppf(alpha / 2), _sps.norm.ppf(1 - alpha / 2)
    def adj(z):
        return _sps.norm.cdf(z0 + (z0 + z) / (1 - a * (z0 + z)))
    lo, hi = np.quantile(boot, [adj(z_lo), adj(z_hi)])
    return CI(float(p_hat), float(lo), float(hi), "BCa-binary", n_boot, alpha)


def paired_bootstrap_diff(
    unit_values_a: np.ndarray,
    unit_values_b: np.ndarray,
    reducer=np.mean,
    n_boot: int = 10000,
    alpha: float = 0.05,
    rng: np.random.Generator | int | None = None,
) -> CI:
    """CI for `reducer(a) - reducer(b)` under resampling of the shared unit index.

    `unit_values_*` are per-unit contributions (e.g. 0/1 correctness of a model on each
    spectrum, restricted to the relevant subset). Arrays must be aligned and equal length.
    """
    rng = np.random.default_rng(rng)
    a = np.asarray(unit_values_a, float)
    b = np.asarray(unit_values_b, float)
    if len(a) != len(b):
        raise ValueError("paired arrays must be equal length (same units)")
    n = len(a)
    point = float(reducer(a) - reducer(b))
    boot = np.empty(n_boot)
    for k in range(n_boot):
        idx = rng.integers(0, n, n)
        boot[k] = reducer(a[idx]) - reducer(b[idx])
    lo, hi = np.quantile(boot, [alpha / 2, 1 - alpha / 2])
    # two-sided bootstrap p-value for H0: diff == 0 (Davison & Hinkley)
    p = 2 * min(np.mean(boot >= 0), np.mean(boot <= 0))
    p = min(1.0, float(p))
    ci = CI(point, float(lo), float(hi), "percentile-paired", n_boot, alpha)
    ci.pvalue = p  # type: ignore[attr-defined]
    return ci
