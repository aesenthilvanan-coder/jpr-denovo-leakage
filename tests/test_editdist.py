import random

import pytest

from denovo_leakage.homology.editdist import lev_capped_py, levenshtein_capped, backend


def naive_lev(a, b):
    m, n = len(a), len(b)
    d = list(range(n + 1))
    for i in range(1, m + 1):
        prev = d[0]
        d[0] = i
        for j in range(1, n + 1):
            cur = d[j]
            cost = 0 if a[i - 1] == b[j - 1] else 1
            d[j] = min(d[j] + 1, d[j - 1] + 1, prev + cost)
            prev = cur
    return d[n]


def test_known_values():
    assert lev_capped_py("PEPTIDE", "PEPTIDE", 2) == 0
    assert lev_capped_py("PEPTIDE", "PEPTIDR", 2) == 1
    assert lev_capped_py("PEPTIDE", "PEPTID", 2) == 1
    assert lev_capped_py("PEPTIDE", "EPTIDE", 2) == 1
    assert lev_capped_py("PEPTIDE", "PXPTXDE", 2) == 2
    assert lev_capped_py("PEPTIDE", "AAAAAAA", 2) == 3  # capped -> cap+1


def test_cap_behaviour():
    assert lev_capped_py("ABCDEF", "UVWXYZ", 2) == 3
    assert lev_capped_py("ABCDEF", "ABCDEF", 0) == 0
    assert lev_capped_py("ABCDEF", "ABCDEG", 0) == 1  # cap+1


@pytest.mark.parametrize("seed", range(25))
def test_random_matches_naive(seed):
    rng = random.Random(seed)
    aa = "ACDEFGHJKMNPQRSTVWY"
    for _ in range(200):
        a = "".join(rng.choice(aa) for _ in range(rng.randint(4, 25)))
        b = "".join(rng.choice(aa) for _ in range(rng.randint(4, 25)))
        for cap in (1, 2, 3):
            true = naive_lev(a, b)
            expect = true if true <= cap else cap + 1
            assert lev_capped_py(a, b, cap) == expect
            assert levenshtein_capped(a, b, cap) == expect  # active backend agrees


def test_backend_reported():
    assert backend() in {"rapidfuzz", "python"}
