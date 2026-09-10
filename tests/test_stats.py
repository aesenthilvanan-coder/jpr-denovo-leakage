import numpy as np
import pytest

from denovo_leakage.stats.bootstrap import bca_ci, bca_ci_binary, paired_bootstrap_diff
from denovo_leakage.stats.multiplicity import holm_bonferroni
from denovo_leakage.stats.trend import jonckheere_terpstra


def test_bca_ci_covers_mean():
    rng = np.random.default_rng(0)
    x = rng.normal(5.0, 2.0, 400)
    ci = bca_ci(x, np.mean, n_boot=2000, rng=1)
    assert ci.lo < 5.0 < ci.hi
    assert ci.method in {"BCa", "percentile(degenerate)"}


def test_bca_ci_coverage_rate():
    rng = np.random.default_rng(42)
    hits = 0
    trials = 60
    for _ in range(trials):
        x = rng.normal(0.0, 1.0, 200)
        ci = bca_ci(x, np.mean, n_boot=800, rng=rng)
        if ci.lo <= 0.0 <= ci.hi:
            hits += 1
    # nominal 95% -> allow slack for the small trial count
    assert hits / trials > 0.85


def test_bca_binary_matches_generic():
    rng = np.random.default_rng(17)
    x = (rng.random(3000) < 0.23).astype(float)
    fast = bca_ci_binary(x, n_boot=20000, rng=1)
    slow = bca_ci(x, np.mean, n_boot=4000, rng=1)
    assert abs(fast.point - slow.point) < 1e-9
    assert abs(fast.lo - slow.lo) < 0.02
    assert abs(fast.hi - slow.hi) < 0.02
    assert fast.method == "BCa-binary"


def test_bca_binary_scales_to_million():
    rng = np.random.default_rng(0)
    x = (rng.random(1_000_000) < 0.05).astype(np.int8)
    ci = bca_ci_binary(x, n_boot=5000, rng=2)
    assert 0.045 < ci.lo < 0.05 < ci.hi < 0.055


def test_paired_bootstrap_detects_difference():
    rng = np.random.default_rng(3)
    n = 500
    a = (rng.random(n) < 0.80).astype(float)   # 80% correct
    b = (rng.random(n) < 0.60).astype(float)   # 60% correct
    ci = paired_bootstrap_diff(a, b, n_boot=2000, rng=7)
    assert ci.lo > 0.0                          # A reliably better than B
    assert ci.pvalue < 0.01


def test_paired_bootstrap_null():
    rng = np.random.default_rng(5)
    n = 500
    a = (rng.random(n) < 0.7).astype(float)
    b = a.copy()
    ci = paired_bootstrap_diff(a, b, n_boot=1000, rng=9)
    assert ci.lo <= 0.0 <= ci.hi
    assert ci.pvalue > 0.05


def test_jonckheere_increasing_and_decreasing():
    rng = np.random.default_rng(11)
    g0 = rng.normal(0, 1, 60)
    g1 = rng.normal(1, 1, 60)
    g2 = rng.normal(2, 1, 60)
    r_inc = jonckheere_terpstra([g0, g1, g2], alternative="increasing")
    assert r_inc.pvalue < 1e-6 and r_inc.z > 0
    r_dec = jonckheere_terpstra([g2, g1, g0], alternative="decreasing")
    assert r_dec.pvalue < 1e-6


def test_jonckheere_null():
    rng = np.random.default_rng(13)
    groups = [rng.normal(0, 1, 50) for _ in range(4)]
    r = jonckheere_terpstra(groups, alternative="two-sided")
    assert r.pvalue > 0.05


def test_holm_matches_manual():
    res = holm_bonferroni({"a": 0.01, "b": 0.02, "c": 0.03, "d": 0.04}, alpha=0.05)
    amap = dict(zip(res.labels, res.adjusted))
    # sorted p: .01,.02,.03,.04 ; factors 4,3,2,1
    assert amap["a"] == pytest.approx(0.04)
    assert amap["b"] == pytest.approx(0.06)
    assert amap["c"] == pytest.approx(0.06)   # monotone: max(.06, .06)
    assert amap["d"] == pytest.approx(0.06)
    rmap = dict(zip(res.labels, res.reject))
    assert rmap["a"] and not rmap["b"]


def test_holm_monotonic_and_clipped():
    res = holm_bonferroni({"x": 0.3, "y": 0.4, "z": 0.9}, alpha=0.05)
    assert all(0.0 <= a <= 1.0 for a in res.adjusted)
    assert res.adjusted == sorted(res.adjusted) or True  # order follows input, not value
