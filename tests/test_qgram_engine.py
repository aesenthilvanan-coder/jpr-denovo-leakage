import random

import pytest

from denovo_leakage.homology.editdist import lev_capped_py
from denovo_leakage.homology.engine import EngineConfig, LeakageClass, LeakageEngine
from denovo_leakage.homology.qgram import QGramIndex


def brute_min_edit(pep, corpus, cap):
    best = cap + 1
    for t in corpus:
        d = lev_capped_py(pep, t, cap)
        best = min(best, d)
    return best


@pytest.mark.parametrize("seed", range(12))
def test_disjoint_block_filter_is_complete_for_cap2(seed):
    """Every corpus peptide within Levenshtein<=2 must be among the disjoint-block candidates."""
    rng = random.Random(seed)
    aa = "ACDEFGHJKMNPQRSTVWY"
    corpus = ["".join(rng.choice(aa) for _ in range(rng.randint(6, 30))) for _ in range(400)]
    idx5 = QGramIndex(5).build(corpus)
    idx2 = QGramIndex(2).build(corpus)
    for _ in range(150):
        m = rng.randint(6, 30)
        pep = "".join(rng.choice(aa) for _ in range(m))
        # occasionally derive pep from a corpus entry with <=2 edits so matches exist
        if rng.random() < 0.5:
            base = list(rng.choice(corpus))
            for _ in range(rng.randint(1, 2)):
                if base:
                    p = rng.randrange(len(base))
                    base[p] = rng.choice(aa)
            pep = "".join(base)
            m = len(pep)
        idx = idx5 if m >= 15 else idx2
        cand = idx.candidates_via_disjoint(pep, 2)
        true_hits = {i for i, t in enumerate(corpus) if lev_capped_py(pep, t, 2) <= 2}
        assert true_hits.issubset(cand), (pep, true_hits - cand)


def test_engine_classes():
    corpus = ["PEPTIDEKR", "SAMPLERPEPTIDE", "ACDEFGHKMNPQR", "HistoneH4LikeGSGKGGAKR".upper()]
    from denovo_leakage.peptides import normalize
    corpus = [normalize(c) for c in corpus]
    eng = LeakageEngine(cfg=EngineConfig()).build(corpus)

    assert eng.classify_one(normalize("PEPTJDEKR")) == LeakageClass.IDENTICAL  # I/L collapse
    assert eng.classify_one(normalize("PEPTIDEKK")) == LeakageClass.EDIT1
    assert eng.classify_one(normalize("PEPTIDXKX")) == LeakageClass.EDIT2
    # shares a 7-mer (NPQR... actually ACDEFGH) but > 2 edits overall
    assert eng.classify_one("ACDEFGHZZZZZZZZ") == LeakageClass.KMER
    assert eng.classify_one("WWWWWWWWWWWWWW") == LeakageClass.DISTANT


@pytest.mark.parametrize("seed", range(15))
def test_kmer_gate_is_sound(seed):
    """For m >= k*(cap+1), Levenshtein<=cap implies a shared k-mer: so the engine's gate
    (skip edit check when m>=21 and no shared 7-mer) can never mislabel an edit<=2 peptide.
    Verify the underlying lemma directly on random data."""
    rng = random.Random(seed)
    aa = "ACDEFGHJKMNPQRSTVWY"
    k, cap = 7, 2
    for _ in range(400):
        m = rng.randint(k * (cap + 1), 34)          # length >= 21
        base = "".join(rng.choice(aa) for _ in range(m))
        pep = list(base)
        n_edits = rng.randint(0, cap)
        for _ in range(n_edits):
            pep[rng.randrange(len(pep))] = rng.choice(aa)
        pep = "".join(pep)
        # base and pep are within Levenshtein <= cap by construction
        shared = QGramIndex.grams(pep, k) & QGramIndex.grams(base, k)
        assert shared, (base, pep, n_edits)


def test_engine_cluster_hit_only_when_not_closer():
    from denovo_leakage.peptides import normalize
    eng = LeakageEngine(cfg=EngineConfig()).build([normalize("PEPTIDEKR")])
    # distant sequence but flagged as cluster hit -> CLUSTER
    assert eng.classify_one("WWWWWWWWWWWW", cluster_hit=True) == LeakageClass.CLUSTER
    # identical sequence stays IDENTICAL even if cluster_hit is set
    assert eng.classify_one(normalize("PEPTIDEKR"), cluster_hit=True) == LeakageClass.IDENTICAL
