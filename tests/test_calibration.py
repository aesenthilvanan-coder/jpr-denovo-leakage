import numpy as np

from denovo_leakage.calibration.abstention import (
    precision_coverage_curve,
    threshold_for_target_error,
)
from denovo_leakage.calibration.entrapment import (
    calibration_slope,
    combined_efdr,
    entrapment_efdr,
)
from denovo_leakage.calibration.recalibrator import (
    Recalibrator,
    expected_calibration_error,
    reliability_curve,
)


def _synth(n=4000, seed=0):
    """Score correlated with correctness; true P(correct)=sigmoid(score)."""
    rng = np.random.default_rng(seed)
    score = rng.normal(0, 1.5, n)
    p = 1 / (1 + np.exp(-score))
    correct = (rng.random(n) < p).astype(int)
    return score, correct, p


def test_ece_lower_after_recalibration():
    score, correct, _ = _synth()
    # a miscalibrated "confidence" = squashed score far from true probability
    bad_conf = 0.5 + 0.5 * np.tanh(score / 6)
    ece_before = expected_calibration_error(bad_conf, correct)
    rc = Recalibrator(backend="isotonic").fit({"native_score": score[:2000]}, correct[:2000])
    p_hat = rc.predict_proba({"native_score": score[2000:]})
    ece_after = expected_calibration_error(p_hat, correct[2000:])
    assert ece_after < ece_before
    assert ece_after < 0.05


def test_reliability_curve_shapes():
    score, correct, _ = _synth()
    conf = 1 / (1 + np.exp(-score))
    c, a, n = reliability_curve(conf, correct, n_bins=10)
    assert len(c) == len(a) == len(n) == 10
    assert n.sum() == len(score)


def test_precision_coverage_monotone_start():
    score, correct, _ = _synth()
    cov, prec = precision_coverage_curve(score, correct)
    assert cov[0] < cov[-1]
    assert prec[0] >= prec[-1] - 1e-9        # accepting only top scores -> higher precision


def test_threshold_for_target_error():
    score, correct, _ = _synth(seed=1)
    thr, cov, prec = threshold_for_target_error(score, correct, target_error=0.10)
    assert 0.0 < cov <= 1.0
    assert prec >= 0.90 - 1e-9


def test_entrapment_efdr_tracks_truth():
    rng = np.random.default_rng(2)
    n = 6000
    score = rng.normal(0, 1, n)
    # higher score -> lower chance of being an entrapment (error) hit
    p_err = 1 / (1 + np.exp(2 * score))
    is_ent = rng.random(n) < p_err
    s_sorted, efdr = entrapment_efdr(is_ent, score, ratio=1.0)
    # near the top the eFDR should be small, near the bottom large
    assert efdr[10] < 0.15
    assert efdr[-10] > efdr[10]
    assert np.all(np.diff(efdr) >= -1e-9)     # monotone non-decreasing as threshold drops


def test_combined_efdr_point():
    assert combined_efdr(0, 100) == 0.0
    assert abs(combined_efdr(10, 90, r=1.0) - (20 / 100)) < 1e-9


def test_calibration_slope_recovers_identity():
    x = np.linspace(0.01, 0.5, 50)
    y = x + np.random.default_rng(0).normal(0, 0.005, 50)
    b, a, r2 = calibration_slope(x, y)
    assert abs(b - 1.0) < 0.1 and abs(a) < 0.03 and r2 > 0.95
