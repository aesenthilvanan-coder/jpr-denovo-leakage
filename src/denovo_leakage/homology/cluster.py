"""Protein-level homology (class ``cluster``) via MMseqs2.

Given (a) a FASTA of the source proteins of the *test* peptides and (b) a FASTA of the
source proteins of the *training* corpus peptides, cluster the union with MMseqs2 at
30 % identity / 80 % coverage and return the set of test peptides whose source protein
shares a cluster with at least one training-corpus protein.

Requires the ``mmseqs`` executable on PATH. If it is absent, `cluster_hits` returns an
empty set and the caller records class ``cluster`` as "not evaluated" (documented, never
silently treated as ``distant``).
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

MMSEQS = shutil.which("mmseqs")


def available() -> bool:
    return MMSEQS is not None


def _write_fasta(path: Path, id2seq: dict[str, str]) -> None:
    with path.open("w") as fh:
        for pid, seq in id2seq.items():
            fh.write(f">{pid}\n{seq}\n")


def cluster_union(
    test_proteins: dict[str, str],
    train_proteins: dict[str, str],
    min_seq_id: float = 0.30,
    coverage: float = 0.80,
    cov_mode: int = 1,
    threads: int = 4,
    workdir: str | None = None,
) -> dict[str, str]:
    """Return {protein_id -> cluster_representative_id} for the union of the two sets.

    Protein ids are prefixed ``T|`` (test) and ``K|`` (training) so membership is recoverable.
    """
    if not available():
        raise RuntimeError("mmseqs not found on PATH")
    tmp = Path(workdir or tempfile.mkdtemp(prefix="mmseqs_"))
    tmp.mkdir(parents=True, exist_ok=True)
    fasta = tmp / "union.fasta"
    merged = {f"T|{k}": v for k, v in test_proteins.items()}
    merged.update({f"K|{k}": v for k, v in train_proteins.items()})
    _write_fasta(fasta, merged)

    db = tmp / "DB"
    clu = tmp / "CLU"
    subprocess.run([MMSEQS, "createdb", str(fasta), str(db)], check=True, capture_output=True)
    subprocess.run(
        [
            MMSEQS, "cluster", str(db), str(clu), str(tmp / "tmp"),
            "--min-seq-id", str(min_seq_id),
            "-c", str(coverage),
            "--cov-mode", str(cov_mode),
            "--threads", str(threads),
        ],
        check=True,
        capture_output=True,
    )
    tsv = tmp / "clusters.tsv"
    subprocess.run(
        [MMSEQS, "createtsv", str(db), str(db), str(clu), str(tsv)],
        check=True,
        capture_output=True,
    )
    rep_of: dict[str, str] = {}
    for line in tsv.read_text().splitlines():
        rep, member = line.split("\t")[:2]
        rep_of[member] = rep
    return rep_of


def cluster_hits_from_mapping(
    rep_of: dict[str, str],
    test_peptide_to_protein: dict[str, str],
    train_protein_ids: set[str],
) -> set[str]:
    """Test peptides whose source protein's cluster also contains a training protein."""
    train_reps = {rep_of.get(f"K|{p}") for p in train_protein_ids}
    train_reps.discard(None)
    hits = set()
    for pep, prot in test_peptide_to_protein.items():
        rep = rep_of.get(f"T|{prot}")
        if rep is not None and rep in train_reps:
            hits.add(pep)
    return hits
