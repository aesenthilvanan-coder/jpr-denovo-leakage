"""In-silico protease digestion of a proteome FASTA.

Used for the *structural* homology-leakage census: the tryptic peptidome of each species,
with a source-protein map so the MMseqs2 ``cluster`` class can be evaluated.

Rules (trypsin, standard): cleave C-terminal to K or R, not before P; configurable missed
cleavages; peptide length window; optional N-terminal-Met excision.  These match the
digest settings used to build de novo training corpora from MassIVE-KB / ProteomeTools.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

_TRYPSIN = re.compile(r"(?<=[KR])(?!P)")


def read_fasta(path: str | Path, reviewed_only: bool = False) -> Iterator[tuple[str, str]]:
    """Yield (accession, sequence). If `reviewed_only`, keep only UniProt `sp|` entries."""
    acc, seq, keep = None, [], True
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if acc is not None and keep:
                    yield acc, "".join(seq)
                header = line[1:].strip()
                # UniProt: >sp|P12345|NAME_ORG ...  -> take the accession field
                parts = header.split("|")
                acc = parts[1] if len(parts) >= 3 else header.split()[0]
                db = parts[0] if len(parts) >= 3 else ""
                keep = (db == "sp") or (not reviewed_only)
                seq = []
            else:
                seq.append(line.strip())
        if acc is not None and keep:
            yield acc, "".join(seq)


def count_reviewed(path: str | Path) -> int:
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">sp|"):
                n += 1
    return n


@dataclass
class DigestConfig:
    missed_cleavages: int = 2
    min_len: int = 6
    max_len: int = 40
    excise_nterm_met: bool = True
    keep_only_canonical_aa: bool = True


_AA20 = set("ACDEFGHIKLMNPQRSTVWY")


def _cut_sites(seq: str) -> list[str]:
    return [p for p in _TRYPSIN.split(seq) if p]


def digest_protein(seq: str, cfg: DigestConfig) -> set[str]:
    seq = seq.upper().replace("*", "")
    out: set[str] = set()
    variants = [seq]
    if cfg.excise_nterm_met and seq.startswith("M") and len(seq) > 1:
        variants.append(seq[1:])
    for s in variants:
        frags = _cut_sites(s)
        for i in range(len(frags)):
            pep = ""
            for m in range(cfg.missed_cleavages + 1):
                if i + m >= len(frags):
                    break
                pep = pep + frags[i + m]
                if cfg.min_len <= len(pep) <= cfg.max_len:
                    if not cfg.keep_only_canonical_aa or set(pep) <= _AA20:
                        out.add(pep)
    return out


def digest_fasta(path: str | Path, cfg: DigestConfig | None = None,
                 reviewed_only: bool = False):
    """Yield (peptide, source_accession). A peptide may be yielded for several proteins;
    the caller decides how to resolve the source-protein map (we keep the first)."""
    cfg = cfg or DigestConfig()
    for acc, seq in read_fasta(path, reviewed_only=reviewed_only):
        for pep in digest_protein(seq, cfg):
            yield pep, acc
