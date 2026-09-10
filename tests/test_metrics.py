from denovo_leakage.eval.metrics import (
    aa_match,
    aa_precision_recall,
    peptide_match,
    peptide_precision,
)


def test_exact_match():
    assert peptide_match("PEPTIDEK", "PEPTIDEK")
    r = aa_precision_recall("PEPTIDEK", "PEPTIDEK")
    assert r.precision == 1.0 and r.recall == 1.0


def test_il_equivalent():
    # I/L isobaric: prefix-mode match should treat them as equal
    assert peptide_match("PEPTIDEIK", "PEPTIDELK")
    assert all(aa_match("LLL", "III"))


def test_single_substitution():
    flags = aa_match("PEPTIDEK", "PEPTIDER")  # last residue wrong (K vs R, different mass)
    assert flags[:-1] == [True] * 7
    assert flags[-1] is False
    r = aa_precision_recall("PEPTIDEK", "PEPTIDER")
    assert r.n_match == 7 and r.n_pred == 8 and r.n_true == 8


def test_length_mismatch_peptide_fails():
    assert not peptide_match("PEPTIDE", "PEPTIDEK")


def test_mass_neutral_prefix_realigns_tail():
    # GG (2 x 57.02146 = 114.04292) is ~isobaric with N (114.04293): a mass-neutral
    # mis-split at the N-terminus -> the cumulative-mass alignment recovers and the
    # 8-residue tail still matches, even though the two G's match no single true residue.
    pred = "GGPEPTIDEK"
    true = "NPEPTIDEK"
    flags = aa_match(pred, true)
    assert flags[0] is False and flags[1] is False
    assert sum(flags[2:]) == 8


def test_mass_changing_prefix_error_breaks_downstream():
    # a plain substitution that changes total mass (G->A) is never compensated, so the
    # cumulative-mass alignment cannot recover: nothing downstream matches.
    flags = aa_match("APEPTIDEK", "GPEPTIDEK")
    assert sum(flags) == 0


def test_strict_mode():
    assert aa_match("PEPTIDEK", "PEPTIDEKR", mode="strict") == [False] * 8
    assert aa_match("PEPTIDEK", "PEPTIDEK", mode="strict") == [True] * 8


def test_peptide_precision_aggregate():
    preds = ["PEPTIDEK", "SAMPLER", "AAAA"]
    trues = ["PEPTIDEK", "SAMPLER", "CCCC"]
    assert peptide_precision(preds, trues) == 2 / 3
