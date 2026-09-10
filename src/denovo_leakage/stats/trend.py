"""Jonckheere-Terpstra test for an ordered-alternative trend across k groups.

Used for Q3: does peptide-level precision decrease monotonically across the ordered
homology-distance classes {identical, edit<=1, edit<=2, kmer, cluster, distant}?

The statistic J is the sum over ordered group pairs (i < j) of the Mann-Whitney U counting
how often an observation in group j exceeds one in group i. Under H0 (no trend) J is
asymptotically normal with the mean/variance below (ties corrected). We return the
standardised statistic and a normal-approximation p-value (two-sided by default; the
pre-registered test for H1 is one-sided "decreasing", exposed via `alternative`).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats as _sps


@dataclass
class JTResult:
    J: float
    mean: float
    var: float
    z: float
    pvalue: float
    alternative: str
    n_per_group: list


def _mannwhitney_count(x: np.ndarray, y: np.ndarray) -> float:
    """Sum over b in y of  (#a in x with a < b) + 0.5 * (#a in x with a == b)."""
    xs = np.sort(x)
    lt = np.searchsorted(xs, y, side="left")     # # of x strictly < each y
    le = np.searchsorted(xs, y, side="right")    # # of x <= each y
    ties = le - lt                               # # of x == each y
    return float(lt.sum() + 0.5 * ties.sum())


def jonckheere_terpstra(groups, alternative: str = "decreasing") -> JTResult:
    """`groups`: ordered sequence of 1-D arrays (group 0 is the 'lowest' level).

    alternative:
        'decreasing' - values tend to fall as group index rises (one-sided)
        'increasing' - values tend to rise
        'two-sided'
    """
    groups = [np.asarray(g, float) for g in groups]
    k = len(groups)
    ns = [len(g) for g in groups]
    N = sum(ns)

    J = 0.0
    for i in range(k):
        for j in range(i + 1, k):
            J += _mannwhitney_count(groups[i], groups[j])

    mean = (N**2 - sum(n**2 for n in ns)) / 4.0

    # tie-corrected variance (Lehmann / Hollander-Wolfe)
    allv = np.concatenate(groups)
    _, tie_counts = np.unique(allv, return_counts=True)
    T = tie_counts
    term1 = N * (N - 1) * (2 * N + 5)
    term2 = sum(n * (n - 1) * (2 * n + 5) for n in ns)
    term3 = sum(t * (t - 1) * (2 * t + 5) for t in T)
    A = term1 - term2 - term3
    B = sum(n * (n - 1) * (n - 2) for n in ns) * sum(t * (t - 1) * (t - 2) for t in T)
    C = sum(n * (n - 1) for n in ns) * sum(t * (t - 1) for t in T)
    var = A / 72.0
    if N > 2:
        var += B / (36.0 * N * (N - 1) * (N - 2))
    if N > 1:
        var += C / (8.0 * N * (N - 1))

    z = (J - mean) / np.sqrt(var) if var > 0 else 0.0
    # large J => group j > group i => 'increasing'
    if alternative == "increasing":
        p = _sps.norm.sf(z)
    elif alternative == "decreasing":
        p = _sps.norm.cdf(z)
    elif alternative == "two-sided":
        p = 2 * _sps.norm.sf(abs(z))
    else:
        raise ValueError(alternative)
    return JTResult(J, float(mean), float(var), float(z), float(min(1.0, p)),
                    alternative, ns)
