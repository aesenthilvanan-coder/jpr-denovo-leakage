"""Peptide-string normalisation.

The homology census compares *sequence backbones*. We deliberately discard modification
state and (by convention) the isoleucine/leucine distinction, because:

* de novo models and the standard benchmarks score peptide identity with I/L treated as
  equivalent (they are isobaric and indistinguishable by MS/MS without diagnostic ions);
* leakage is a property of the underlying sequence, not of a particular PTM assignment.

Every normalisation step is explicit and reversible-in-principle (the raw string is kept
alongside the normalised one in the pipeline), so nothing is silently altered.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

# ProForma / common bracket-mod notations: [+15.9949], (ox), {Phospho}, +57.02146, etc.
_MOD_BRACKETS = re.compile(r"[\(\[\{][^\)\]\}]*[\)\]\}]")
_MOD_INLINE_MASS = re.compile(r"[+\-]\d+\.\d+")
_NONAA = re.compile(r"[^A-Z]")

AA20 = set("ACDEFGHIKLMNPQRSTVWY")


@dataclass(frozen=True)
class NormConfig:
    collapse_il: bool = True      # map I and L -> J
    strip_mods: bool = True       # remove bracketed / inline-mass modifications
    upper: bool = True


DEFAULT = NormConfig()


def normalize(seq: str, cfg: NormConfig = DEFAULT) -> str:
    """Return the normalised backbone of a peptide string.

    >>> normalize("DLC[+57.02]M(ox)K")
    'DJCMK'
    >>> normalize("n[+42.01]SEQVENCE")
    'SEQVENCE'
    """
    s = seq.strip()
    if cfg.upper:
        s = s.upper()
    if cfg.strip_mods:
        s = _MOD_BRACKETS.sub("", s)
        s = _MOD_INLINE_MASS.sub("", s)
    s = _NONAA.sub("", s)
    if cfg.collapse_il:
        s = s.replace("I", "J").replace("L", "J")
    return s


def is_canonical_aa(seq: str) -> bool:
    """True if every character is one of the 20 standard amino acids (pre-I/L-collapse)."""
    return len(seq) > 0 and all(c in AA20 for c in seq)


def normalize_series(seqs, cfg: NormConfig = DEFAULT):
    """Vectorised-ish helper for pandas Series / iterables. Returns a list."""
    return [normalize(s, cfg) for s in seqs]
