"""Composite homology-distance classification of test peptides against a training corpus.

Class order (a test peptide gets the *minimum* applicable class):

    0 identical   verbatim in corpus
    1 edit<=1     Levenshtein distance exactly 1 to some corpus peptide
    2 edit<=2     Levenshtein distance exactly 2
    3 kmer        shares a contiguous k-mer (default k=7) with a corpus peptide
    4 cluster     source protein co-clusters (MMseqs2) with a corpus peptide's protein
    5 distant     none of the above  -> decontaminated benchmark

Performance: the edit-distance test (classes 1-2) is the costly step. Two facts bound it:

* **k-mer gate.** If a peptide of length m has ``floor(m/k) >= cap + 1`` disjoint k-mers,
  at most ``cap`` of them can contain an edit, so a peptide within Levenshtein ``cap`` of a
  corpus peptide necessarily shares an un-edited k-mer with it. Hence for
  ``m >= k * (cap + 1)`` (with k=7, cap=2: m >= 21), *not* sharing a k-mer implies the
  peptide is at best class ``kmer`` -> we skip the edit-distance test entirely and it is
  ``cluster`` or ``distant``. ~30 % of tryptic peptides fall here and they are the bulk of
  the ``distant`` set, so this is the main speed-up. (`test_kmer_gate_is_sound`.)
* **Complete candidate filter.** For the remaining (shorter, or k-mer-sharing) peptides,
  candidates come from an inverted q-gram index probed with the query's disjoint blocks;
  with ``q <= m/(cap+1)`` this filter has no false negatives (see `qgram.py`). We index
  q=3 and q=5; the study's minimum peptide length (>= 9) guarantees ``floor(m/3) >= 3``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import IntEnum
from typing import Iterable

from .editdist import levenshtein_capped
from .qgram import QGramIndex


class LeakageClass(IntEnum):
    IDENTICAL = 0
    EDIT1 = 1
    EDIT2 = 2
    KMER = 3
    CLUSTER = 4
    DISTANT = 5


CLASS_NAME = {
    0: "identical", 1: "edit<=1", 2: "edit<=2",
    3: "kmer", 4: "cluster", 5: "distant",
}


@dataclass
class EngineConfig:
    edit_cap: int = 2
    kmer_k: int = 7
    q_long: int = 5           # disjoint-block size for peptides with floor(m/5) >= cap+1
    q_short: int = 3          # disjoint-block size for shorter peptides (needs m >= 9)
    min_len: int = 9
    max_len: int = 40
    keep_example_matches: int = 0
    max_posting: int = 40000   # skip ultra-common q-gram blocks in candidate generation
    # When False, the edit-distance test is skipped entirely: a peptide is `identical`,
    # `kmer` (shares a k-mer), `cluster`, or `distant`. This makes the census fast pass
    # O(index lookups); the only cost is that a short peptide (m < k*(cap+1)) that is
    # within edit distance <= cap of a corpus peptide but shares no k-mer is put in
    # `distant` rather than `edit<=2` -> the fast-pass leak rate is a LOWER bound. A
    # refinement subsample run with subclassify=True recovers the corrected rate + CI.
    # When True, every non-exact peptide gets the full edit-distance test and the finer
    # identical / edit<=1 / edit<=2 / kmer classification.
    subclassify: bool = True


@dataclass
class LeakageEngine:
    cfg: EngineConfig = field(default_factory=EngineConfig)
    corpus_name: str = "corpus"
    _exact: set = field(default_factory=set, repr=False)
    _q5: QGramIndex | None = field(default=None, repr=False)
    _q3: QGramIndex | None = field(default=None, repr=False)
    _qk: QGramIndex | None = field(default=None, repr=False)   # k-mer keyset (membership)
    examples: list = field(default_factory=list, repr=False)
    _n_edit_checks: int = 0
    _n_gated: int = 0

    def build(self, corpus: Iterable[str]) -> "LeakageEngine":
        c = self.cfg
        corpus = [p for p in corpus if c.min_len <= len(p) <= c.max_len]
        self._exact = set(corpus)
        self._q5 = QGramIndex(c.q_long).build(corpus)
        self._q3 = QGramIndex(c.q_short).build(corpus)
        self._qk = QGramIndex(c.kmer_k).build_keyset(corpus)
        return self

    def _min_edit(self, pep: str, cap: int) -> tuple[int, str | None]:
        m = len(pep)
        src = self._q5 if m >= self.cfg.q_long * (cap + 1) else self._q3
        cand = src.candidates_via_disjoint(pep, cap, max_posting=self.cfg.max_posting)
        self._n_edit_checks += 1
        best, best_t = cap + 1, None
        for pid in cand:
            t = src.peptides[pid]
            d = levenshtein_capped(pep, t, cap)
            if d < best:
                best, best_t = d, t
                if best == 1:
                    break
        return best, best_t

    def classify_one(self, pep: str, cluster_hit: bool = False) -> int:
        c = self.cfg
        m = len(pep)
        if not (c.min_len <= m <= c.max_len):
            return LeakageClass.DISTANT
        if pep in self._exact:
            return LeakageClass.IDENTICAL

        has_kmer = m >= c.kmer_k and self._qk.shares_gram(pep)
        gate = m >= c.kmer_k * (c.edit_cap + 1)   # m >= 21 for k=7,cap=2

        # edit-distance test only in subclassify mode (see EngineConfig.subclassify)
        need_edit = c.subclassify and (has_kmer or not gate)
        if need_edit:
            best, best_t = self._min_edit(pep, c.edit_cap)
            if best <= c.edit_cap and c.keep_example_matches and \
                    len(self.examples) < c.keep_example_matches:
                self.examples.append((pep, best_t, best))
            if best == 1:
                return LeakageClass.EDIT1
            if best == 2:
                return LeakageClass.EDIT2
        else:
            self._n_gated += 1

        if has_kmer:
            return LeakageClass.KMER
        if cluster_hit:
            return LeakageClass.CLUSTER
        return LeakageClass.DISTANT

    def classify_many(self, peps: Iterable[str], cluster_hits: set | None = None) -> list[int]:
        ch = cluster_hits or set()
        return [self.classify_one(p, cluster_hit=(p in ch)) for p in peps]

    def stats(self) -> dict:
        return {"edit_distance_checks": self._n_edit_checks, "kmer_gated": self._n_gated}


def classify(test_peptides, corpus, cfg: EngineConfig | None = None, cluster_hits=None):
    eng = LeakageEngine(cfg=cfg or EngineConfig()).build(corpus)
    return eng.classify_many(test_peptides, cluster_hits=cluster_hits)
