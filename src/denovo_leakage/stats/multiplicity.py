"""Holm-Bonferroni step-down multiple-comparison control."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass
class HolmResult:
    labels: list
    pvalues: list
    adjusted: list
    reject: list
    alpha: float


def holm_bonferroni(pvalues: dict, alpha: float = 0.05) -> HolmResult:
    """`pvalues`: {label -> raw p}. Returns adjusted p-values and reject flags.

    Adjusted p for the i-th smallest raw p (0-indexed) is
    ``max_{j<=i} (m - j) * p_(j)`` clipped to 1, enforcing monotonicity.
    """
    items = sorted(pvalues.items(), key=lambda kv: kv[1])
    m = len(items)
    adj = []
    running = 0.0
    for i, (_lab, p) in enumerate(items):
        val = (m - i) * p
        running = max(running, val)
        adj.append(min(1.0, running))
    order_labels = [lab for lab, _ in items]
    reject = [a < alpha for a in adj]
    # re-map to input order
    amap = dict(zip(order_labels, adj))
    rmap = dict(zip(order_labels, reject))
    labels = list(pvalues.keys())
    return HolmResult(
        labels=labels,
        pvalues=[pvalues[l] for l in labels],
        adjusted=[amap[l] for l in labels],
        reject=[rmap[l] for l in labels],
        alpha=alpha,
    )
