"""De novo accuracy metrics.

We follow the convention established by DeepNovo (Tran et al. 2017) and used by Casanovo
and the nine-species benchmark:

* **Amino-acid match** at a position: the predicted residue mass equals the ground-truth
  residue mass within ``aa_tol`` Da **and** the cumulative mass from the N-terminus up to
  that residue matches within ``prefix_tol`` Da.  This aligns predictions to ground truth
  even when an early insertion/deletion shifts positions.
* **Amino-acid precision** = (# matched positions) / (# predicted positions);
  **recall** = (# matched positions) / (# ground-truth positions).
* **Peptide precision** = fraction of predictions that match the ground-truth peptide
  exactly (same length, every position an AA match).  With I/L collapsed by default.

Two AA-match variants appear in the literature (position-locked vs cumulative-mass); both
are provided (`mode="prefix"` is the DeepNovo/Casanovo default, `mode="strict"` requires
identical length and position-by-position identity).  The manuscript reports both.
"""

from __future__ import annotations

from dataclasses import dataclass

# monoisotopic residue masses (Da); I and L share a mass (isobaric)
AA_MONO_MASS = {
    "G": 57.02146, "A": 71.03711, "S": 87.03203, "P": 97.05276, "V": 99.06841,
    "T": 101.04768, "C": 103.00919, "L": 113.08406, "I": 113.08406, "J": 113.08406,
    "N": 114.04293, "D": 115.02694, "Q": 128.05858, "K": 128.09496, "E": 129.04259,
    "M": 131.04049, "H": 137.05891, "F": 147.06841, "R": 156.10111, "Y": 163.06333,
    "W": 186.07931,
}


def _masses(seq: str) -> list[float]:
    return [AA_MONO_MASS[c] for c in seq]


@dataclass
class AAResult:
    n_match: int
    n_pred: int
    n_true: int

    @property
    def precision(self) -> float:
        return self.n_match / self.n_pred if self.n_pred else 0.0

    @property
    def recall(self) -> float:
        return self.n_match / self.n_true if self.n_true else 0.0


def aa_match(
    pred: str,
    true: str,
    aa_tol: float = 0.1,
    prefix_tol: float = 0.5,
    mode: str = "prefix",
) -> list[bool]:
    """Return a per-*predicted*-position list of booleans (matched ground truth or not)."""
    if mode == "strict":
        if len(pred) != len(true):
            return [False] * len(pred)
        return [p == t for p, t in zip(pred, true)]

    pm, tm = _masses(pred), _masses(true)
    i = j = 0
    pre_p = pre_t = 0.0
    out = [False] * len(pred)
    while i < len(pred) and j < len(true):
        if abs((pre_p + pm[i]) - (pre_t + tm[j])) < prefix_tol:
            matched = abs(pm[i] - tm[j]) < aa_tol
            out[i] = matched
            pre_p += pm[i]
            pre_t += tm[j]
            i += 1
            j += 1
        elif pre_p + pm[i] < pre_t + tm[j]:
            pre_p += pm[i]
            i += 1
        else:
            pre_t += tm[j]
            j += 1
    return out


def aa_precision_recall(pred: str, true: str, **kw) -> AAResult:
    flags = aa_match(pred, true, **kw)
    return AAResult(n_match=sum(flags), n_pred=len(pred), n_true=len(true))


def peptide_match(pred: str, true: str, aa_tol: float = 0.1, prefix_tol: float = 0.5) -> bool:
    if len(pred) != len(true):
        return False
    return all(aa_match(pred, true, aa_tol=aa_tol, prefix_tol=prefix_tol))


def peptide_precision(preds, trues, **kw) -> float:
    preds, trues = list(preds), list(trues)
    if not preds:
        return 0.0
    hits = sum(peptide_match(p, t, **kw) for p, t in zip(preds, trues))
    return hits / len(preds)
