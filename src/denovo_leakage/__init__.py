"""Homology-leakage and calibration audit of deep de novo peptide sequencing.

Public entry points:
    denovo_leakage.peptides       peptide-string normalisation
    denovo_leakage.homology       leakage engine (exact / edit-distance / k-mer / cluster)
    denovo_leakage.eval           accuracy metrics (peptide- and AA-level)
    denovo_leakage.stats          BCa bootstrap, Jonckheere-Terpstra, Holm
    denovo_leakage.calibration    recalibrator + abstention + entrapment eFDR
"""

__version__ = "0.1.0"
