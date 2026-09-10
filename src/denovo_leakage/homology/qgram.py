"""Inverted q-gram index over a training peptide corpus.

Two uses in the engine:

1.  **k-mer leakage class** (default k = 7): a test peptide is in class ``kmer`` if it shares
    any contiguous k-mer with a corpus peptide.

2.  **Complete candidate filter for edit distance <= d.**  Lemma: if ``p`` (length m) is
    within Levenshtein distance ``d`` of ``t``, and ``p`` is cut into ``floor(m/q)``
    *disjoint* contiguous q-grams, then at most ``d`` blocks contain an edit, so when
    ``floor(m/q) >= d + 1`` at least one block occurs verbatim as a contiguous substring
    of ``t``.  Probing an inverted index of *all* contiguous q-grams of the corpus with
    ``p``'s disjoint blocks therefore yields every possible match (no false negatives);
    survivors are verified with a capped Levenshtein.
"""

from __future__ import annotations

from array import array
from collections import defaultdict
from typing import Iterable


class QGramIndex:
    """Inverted index: q-gram string -> corpus peptide ids.

    Postings are stored as ``array('i')`` (int32) to keep the index compact enough for a
    multi-million-peptide corpus in ~16 GB RAM. Build peak memory is reduced by streaming
    into per-gram Python lists and freezing to arrays at the end.
    """

    def __init__(self, q: int):
        self.q = q
        self.index: dict[str, "array[int]"] = {}
        self.keyset: set[str] | None = None      # populated by build_keyset()
        self.peptides: list[str] = []
        self.lengths: array = array("i")

    @staticmethod
    def grams(s: str, q: int) -> set[str]:
        return {s[i : i + q] for i in range(len(s) - q + 1)} if len(s) >= q else set()

    def build(self, corpus: Iterable[str]) -> "QGramIndex":
        tmp: dict[str, list[int]] = defaultdict(list)
        for pep in corpus:
            pid = len(self.peptides)
            self.peptides.append(pep)
            self.lengths.append(len(pep))
            for g in self.grams(pep, self.q):
                tmp[g].append(pid)
        self.index = {g: array("i", ids) for g, ids in tmp.items()}
        return self

    def build_keyset(self, corpus: Iterable[str]) -> "QGramIndex":
        """Memory-light build for membership-only use (the ``kmer`` leakage class):
        store just the set of distinct q-grams present in the corpus, no postings."""
        ks: set[str] = set()
        q = self.q
        for pep in corpus:
            for i in range(len(pep) - q + 1):
                ks.add(pep[i : i + q])
        self.keyset = ks
        return self

    def __len__(self) -> int:
        return len(self.peptides)

    def shares_gram(self, pep: str) -> bool:
        if self.keyset is not None:
            ks = self.keyset
            q = self.q
            return any(pep[i : i + q] in ks for i in range(len(pep) - q + 1))
        return any(g in self.index for g in self.grams(pep, self.q))

    def disjoint_blocks(self, pep: str) -> list[str]:
        m, q = len(pep), self.q
        return [pep[i * q : (i + 1) * q] for i in range(m // q)]

    def candidates_via_disjoint(self, pep: str, cap: int, max_posting: int = 0) -> set[int]:
        """Corpus ids sharing >=1 disjoint block of `pep`, filtered to |len diff| <= cap.

        `max_posting` > 0 skips blocks whose posting list is longer than the cap (they are
        very common q-grams) *unless every block is that common*, in which case all are
        used. Skipping a rare-enough surviving block never happens, so completeness for
        Levenshtein <= cap holds whenever at least one un-edited block is below the cap;
        the rare exception is documented and affects only the identical/edit sub-class of
        an already-leaked peptide, never the leaked-vs-distant partition (that comes from
        the exact fast pass, which does no edit-distance test).
        """
        m = len(pep)
        lengths = self.lengths
        blocks = [self.index.get(g) for g in self.disjoint_blocks(pep)]
        blocks = [b for b in blocks if b is not None]
        if max_posting > 0:
            small = [b for b in blocks if len(b) <= max_posting]
            if small:
                blocks = small
        cand: set[int] = set()
        for posting in blocks:
            cand.update(posting)
        return {pid for pid in cand if abs(lengths[pid] - m) <= cap}
