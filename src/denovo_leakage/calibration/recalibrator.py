"""Retraining-free recalibration of de novo confidence scores.

`Recalibrator` maps a feature vector -> estimated P(prediction is correct). Supported
backends:

* ``platt``     - logistic regression on the raw native score only (1 feature);
* ``isotonic``  - isotonic regression on the raw native score only (monotone, non-param);
* ``gbm``       - gradient-boosted trees on the full feature set:
                  {native score, peptide length, precursor charge, fragment-explained
                   intensity fraction, absolute precursor ppm error, predicted-vs-observed
                   spectrum similarity}.

The GBM feature set deliberately excludes anything derived from the *ground-truth* peptide
(which is unavailable at inference time). It is fit on a species-disjoint training split and
evaluated on held-out species and the distant hold-out, so the calibrator is held to the
same anti-leakage standard as the audit itself.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import LogisticRegression

FEATURES_GBM = [
    "native_score",
    "peptide_length",
    "precursor_charge",
    "frag_explained_frac",
    "abs_ppm_error",
    "spec_sim",
]


@dataclass
class Recalibrator:
    backend: str = "gbm"
    random_state: int = 20260907
    _model: object = field(default=None, repr=False)
    _cols: list = field(default_factory=list, repr=False)

    def fit(self, X, y):
        y = np.asarray(y).astype(int)
        if self.backend == "platt":
            x = np.asarray(X["native_score"]).reshape(-1, 1)
            self._model = LogisticRegression(max_iter=1000).fit(x, y)
            self._cols = ["native_score"]
        elif self.backend == "isotonic":
            x = np.asarray(X["native_score"]).astype(float)
            self._model = IsotonicRegression(out_of_bounds="clip").fit(x, y)
            self._cols = ["native_score"]
        elif self.backend == "gbm":
            self._cols = [c for c in FEATURES_GBM if c in X]
            mat = np.column_stack([np.asarray(X[c], float) for c in self._cols])
            self._model = GradientBoostingClassifier(
                random_state=self.random_state, n_estimators=300, max_depth=3,
                learning_rate=0.05, subsample=0.8,
            ).fit(mat, y)
        else:
            raise ValueError(self.backend)
        return self

    def predict_proba(self, X) -> np.ndarray:
        if self.backend == "isotonic":
            return np.asarray(self._model.predict(np.asarray(X["native_score"], float)))
        mat = np.column_stack([np.asarray(X[c], float) for c in self._cols])
        if self.backend == "platt":
            return self._model.predict_proba(mat)[:, 1]
        return self._model.predict_proba(mat)[:, 1]


def reliability_curve(p_pred: np.ndarray, correct: np.ndarray, n_bins: int = 15):
    """Return (bin_centre, empirical_accuracy, bin_count) using equal-width bins on [0,1]."""
    p_pred = np.asarray(p_pred, float)
    correct = np.asarray(correct, float)
    edges = np.linspace(0, 1, n_bins + 1)
    idx = np.clip(np.digitize(p_pred, edges) - 1, 0, n_bins - 1)
    centres, accs, counts = [], [], []
    for b in range(n_bins):
        m = idx == b
        counts.append(int(m.sum()))
        centres.append((edges[b] + edges[b + 1]) / 2)
        accs.append(float(correct[m].mean()) if m.any() else np.nan)
    return np.array(centres), np.array(accs), np.array(counts)


def expected_calibration_error(p_pred, correct, n_bins: int = 15) -> float:
    p_pred = np.asarray(p_pred, float)
    correct = np.asarray(correct, float)
    edges = np.linspace(0, 1, n_bins + 1)
    idx = np.clip(np.digitize(p_pred, edges) - 1, 0, n_bins - 1)
    n = len(p_pred)
    ece = 0.0
    for b in range(n_bins):
        m = idx == b
        if not m.any():
            continue
        conf = p_pred[m].mean()
        acc = correct[m].mean()
        ece += (m.sum() / n) * abs(acc - conf)
    return float(ece)
