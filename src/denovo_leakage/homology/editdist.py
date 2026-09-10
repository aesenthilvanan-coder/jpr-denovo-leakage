"""Capped Levenshtein distance.

`levenshtein_capped(a, b, cap)` returns the true Levenshtein (insertion / deletion /
substitution) distance if it is <= cap, otherwise `cap + 1`. It uses a banded row-DP with
an early exit as soon as every in-band cell of the current row exceeds `cap`, so it is
O(cap * min(len)) in the common "not similar" case.

If `rapidfuzz` is importable its C++ implementation is used (identical output, ~50x
faster); the pure-Python fallback below is what the unit tests pin, and the tests also
cross-check the two against each other over random peptides.
"""

from __future__ import annotations


def lev_capped_py(a: str, b: str, cap: int) -> int:
    """Pure-Python banded, capped Levenshtein. Reference implementation."""
    la, lb = len(a), len(b)
    if abs(la - lb) > cap:
        return cap + 1
    if la > lb:                     # band over the shorter string
        a, b = b, a
        la, lb = lb, la
    prev = list(range(la + 1))
    for j in range(1, lb + 1):
        cur = [j] + [cap + 1] * la
        bj = b[j - 1]
        lo = max(1, j - cap)
        hi = min(la, j + cap)
        row_min = cap + 1
        left = cur[lo - 1]
        for i in range(lo, hi + 1):
            cost = 0 if a[i - 1] == bj else 1
            v = prev[i - 1] + cost
            d = prev[i] + 1
            if d < v:
                v = d
            d = left + 1
            if d < v:
                v = d
            cur[i] = v
            left = v
            if v < row_min:
                row_min = v
        if row_min > cap:
            return cap + 1
        prev = cur
    d = prev[la]
    return d if d <= cap else cap + 1


try:  # pragma: no cover
    from rapidfuzz.distance import Levenshtein as _RF

    def levenshtein_capped(a: str, b: str, cap: int) -> int:
        d = _RF.distance(a, b, score_cutoff=cap)
        # rapidfuzz returns cap+1 when the distance exceeds score_cutoff
        return d

    _BACKEND = "rapidfuzz"
except Exception:  # pragma: no cover
    levenshtein_capped = lev_capped_py
    _BACKEND = "python"


def backend() -> str:
    return _BACKEND
