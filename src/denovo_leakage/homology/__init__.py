"""Homology-leakage engine.

Given a set of *test* peptide backbones and one or more *training* corpora of peptide
backbones, assign each test peptide the minimum-distance leakage class against each corpus:

    0 identical   test peptide occurs verbatim in the corpus
    1 edit<=1     Levenshtein distance exactly 1 to some corpus peptide
    2 edit<=2     Levenshtein distance exactly 2 to some corpus peptide
    3 kmer        shares a contiguous k-mer (default k=7) with some corpus peptide
    4 cluster     source protein shares an MMseqs2 cluster with a corpus peptide's protein
    5 distant     none of the above  -> eligible for the decontaminated benchmark

Classes 0-3 are computed here (string-only, no external tools). Class 4 requires
`mmseqs` and source-protein mapping; see `denovo_leakage.homology.cluster`.
"""

from .editdist import levenshtein_capped
from .engine import LeakageEngine, LeakageClass, classify

__all__ = ["levenshtein_capped", "LeakageEngine", "LeakageClass", "classify"]
