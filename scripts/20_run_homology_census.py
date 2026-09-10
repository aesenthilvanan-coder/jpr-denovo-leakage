#!/usr/bin/env python3
"""Structural homology-leakage census (H1 / Q1).

Leave-one-species-out over the nine benchmark species. For each held-out species S:

    corpus = union of the tryptic peptidomes of the other eight species
             (a proxy for what a de novo model is trained on when S is held out)
    test   = the tryptic peptidome of S

Two passes:
  * FAST pass (engine subclassify=False): assigns every test peptide to
    identical / leaked / distant exactly (the k-mer gate lemma makes the
    leaked-vs-distant partition exact without an all-pairs edit-distance scan).
  * REFINEMENT sample: a seeded random subsample re-classified with the full
    edit-distance test, to estimate the finer identical / edit<=1 / edit<=2 / kmer
    split with sampling CIs.

This is the *structural* leak inherent in the benchmark's cross-validation design,
computed from real UniProt reference sequences. It is an upper bound on what a fully
exhaustive training corpus could memorise for a held-out species; the observed-PSM-level
census against the actual MassIVE-KB / ProteomeTools corpora (scripts/00_fetch_data.py)
gives a complementary lower bound.

Outputs -> results/census/  (leakage_by_species.csv, leakage_pooled.json,
per_peptide/<sp>.parquet, refinement.json, run_meta.json).
"""

from __future__ import annotations

import json
import platform
import resource
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from denovo_leakage import __version__ as pkg_version  # noqa: E402
from denovo_leakage.homology.editdist import backend as ed_backend  # noqa: E402
from denovo_leakage.homology import cluster as clustermod  # noqa: E402
from denovo_leakage.homology.engine import (  # noqa: E402
    CLASS_NAME, EngineConfig, LeakageEngine,
)
from denovo_leakage.stats.bootstrap import bca_ci_binary  # noqa: E402

COARSE = ["identical", "leaked_near_or_kmer", "distant"]


def load_peptides(interim: Path, sp: str, min_len: int) -> list[str]:
    return [p for p in interim.joinpath(f"{sp}.peptides.txt").read_text().split()
            if len(p) >= min_len]


def rss_mb() -> float:
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1e6 if sys.platform == "darwin" else r / 1e3


def main(cfg_path: str) -> int:
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    interim = ROOT / cfg["paths"]["interim"]
    resdir = ROOT / cfg["paths"]["results"]
    (resdir / "per_peptide").mkdir(parents=True, exist_ok=True)
    species = cfg["species"]
    e = cfg["engine"]
    base_ecfg = dict(edit_cap=e["edit_cap"], kmer_k=e["kmer_k"], q_long=e["q_long"],
                     q_short=e["q_short"], min_len=e["min_len"], max_len=e["max_len"])
    seed = int(cfg["bootstrap_seed"])
    n_boot = int(cfg["n_boot"])
    refine_n = int(cfg.get("refine_n", 40000))
    min_len = e["min_len"]

    peps = {sp: load_peptides(interim, sp, min_len) for sp in species}
    rows, refine_rows = [], []
    pooled_leak, pooled_dist, pooled_ident = [], [], []
    refine_classes_all = []
    pooled_recover = []          # (n_fast_distant_in_sample, n_recovered_as_edit)
    meta_species = {}
    t0 = time.time()

    for held in species:
        ts = time.time()
        corpus = [p for other in species if other != held for p in peps[other]]
        eng = LeakageEngine(
            cfg=EngineConfig(**base_ecfg, subclassify=False), corpus_name=f"not-{held}"
        ).build(corpus)
        del corpus

        test = peps[held]
        n = len(test)
        cls_fast = np.fromiter(eng.classify_many(test), dtype=np.int8, count=n)
        ident = (cls_fast == 0).astype(np.int8)
        dist = (cls_fast == 5).astype(np.int8)
        leak = 1 - dist

        leak_ci = bca_ci_binary(leak, n_boot=n_boot, rng=seed)
        dist_ci = bca_ci_binary(dist, n_boot=n_boot, rng=seed + 1)
        ident_ci = bca_ci_binary(ident, n_boot=n_boot, rng=seed + 2)
        for name, arr, ci in [("identical", ident, ident_ci),
                              ("ANY_LEAK", leak, leak_ci),
                              ("distant", dist, dist_ci)]:
            rows.append(dict(held_out=held, metric=name, count=int(arr.sum()),
                             n_test=n, frac=float(arr.mean()),
                             ci_lo=ci.lo, ci_hi=ci.hi))
        pooled_leak.append(leak)
        pooled_dist.append(dist)
        pooled_ident.append(ident)

        # ---- refinement sample: full edit-distance sub-classification ----
        # recovers the fraction of fast-pass `distant` peptides that are actually within
        # Levenshtein <= cap (short peptides that share no k-mer), i.e. the correction from
        # the fast-pass LOWER bound to the point estimate.
        rng = np.random.default_rng(seed + hash(held) % 10_000)
        k = min(refine_n, n)
        idx = rng.choice(n, size=k, replace=False)
        eng_full = LeakageEngine(cfg=EngineConfig(**base_ecfg, subclassify=True))
        eng_full._exact = eng._exact
        eng_full._q5, eng_full._q3, eng_full._qk = eng._q5, eng._q3, eng._qk
        sample = [test[i] for i in idx]
        cls_ref = np.fromiter(eng_full.classify_many(sample), dtype=np.int8, count=k)
        cls_fast_sample = cls_fast[idx]
        refine_classes_all.append(cls_ref)

        # among sampled peptides the fast pass called `distant`, how many are really <=cap?
        fast_dist_mask = cls_fast_sample == 5
        n_fast_dist_s = int(fast_dist_mask.sum())
        recovered = int(np.isin(cls_ref[fast_dist_mask], (1, 2)).sum())
        recover_frac = recovered / n_fast_dist_s if n_fast_dist_s else 0.0

        rc = np.bincount(cls_ref, minlength=6)
        for c in range(6):
            ind = (cls_ref == c).astype(np.int8)
            ci = bca_ci_binary(ind, n_boot=n_boot, rng=seed + 10 + c)
            refine_rows.append(dict(held_out=held, cls=CLASS_NAME[c], count=int(rc[c]),
                                    n_sample=k, frac=float(ind.mean()),
                                    ci_lo=ci.lo, ci_hi=ci.hi))
        refine_rows.append(dict(held_out=held, cls="_recover_frac_of_fastdistant",
                                count=recovered, n_sample=n_fast_dist_s,
                                frac=recover_frac, ci_lo=float("nan"), ci_hi=float("nan")))
        meta_recover = recover_frac
        pooled_recover.append((n_fast_dist_s, recovered))
        del eng, eng_full

        pd.DataFrame({"peptide": test, "cls_coarse": cls_fast}).to_parquet(
            resdir / "per_peptide" / f"{held}.parquet", index=False)

        leak_corrected = float(leak.mean()) + float(dist.mean()) * meta_recover
        meta_species[held] = dict(
            n_test=n,
            n_corpus=sum(len(peps[o]) for o in species if o != held),
            seconds=round(time.time() - ts, 1),
            leak_rate_fast_lb=float(leak.mean()),
            leak_rate_corrected=leak_corrected,
            distant_rate_fast_ub=float(dist.mean()),
            identical_rate=float(ident.mean()),
            recover_frac_of_fast_distant=meta_recover,
        )
        print(f"[{held:9s}] n={n:>8d} corpus={meta_species[held]['n_corpus']:>9d}  "
              f"ident={ident.mean():6.3%}  leak={leak.mean():6.2%} "
              f"[{leak_ci.lo:.3f},{leak_ci.hi:.3f}]  distant={dist.mean():6.2%}  "
              f"({meta_species[held]['seconds']}s, rss={rss_mb():.0f}MB)", flush=True)

    pd.DataFrame(rows).to_csv(resdir / "leakage_by_species.csv", index=False)
    pd.DataFrame(refine_rows).to_csv(resdir / "refinement_by_species.csv", index=False)

    PL = np.concatenate(pooled_leak); PD_ = np.concatenate(pooled_dist)
    PI = np.concatenate(pooled_ident); RC = np.concatenate(refine_classes_all)
    plc = bca_ci_binary(PL, n_boot=n_boot, rng=seed)
    pdc = bca_ci_binary(PD_, n_boot=n_boot, rng=seed + 1)
    pic = bca_ci_binary(PI, n_boot=n_boot, rng=seed + 2)
    rc_tot = np.bincount(RC, minlength=6)
    rec_den = sum(a for a, _ in pooled_recover)
    rec_num = sum(b for _, b in pooled_recover)
    rec_frac = rec_num / rec_den if rec_den else 0.0
    leak_corrected = float(PL.mean()) + float(PD_.mean()) * rec_frac
    pooled = dict(
        total_test_peptides=int(PL.size),
        leak_rate_fast_lower_bound=float(PL.mean()), leak_rate_lb_ci95=[plc.lo, plc.hi],
        leak_rate_corrected=leak_corrected,
        recover_frac_of_fast_distant=rec_frac,
        distant_rate_fast_upper_bound=float(PD_.mean()), distant_rate_ub_ci95=[pdc.lo, pdc.hi],
        distant_rate_corrected=1.0 - leak_corrected,
        identical_rate=float(PI.mean()), identical_rate_ci95=[pic.lo, pic.hi],
        refinement_sample_size=int(RC.size),
        refinement_class_frac={CLASS_NAME[c]: float(rc_tot[c] / RC.size) for c in range(6)},
    )
    (resdir / "leakage_pooled.json").write_text(json.dumps(pooled, indent=2))

    meta = dict(
        package_version=pkg_version, python=platform.python_version(),
        numpy=np.__version__, pandas=pd.__version__, editdist_backend=ed_backend(),
        mmseqs_available=clustermod.available(),
        cluster_class_evaluated=False,
        note="cluster class disabled -> folded into distant; leak rate is a lower bound",
        config=cfg, n_boot=n_boot, bootstrap_seed=seed, refine_n=refine_n,
        total_seconds=round(time.time() - t0, 1), peak_rss_mb=round(rss_mb(), 0),
        species_meta=meta_species, host=platform.platform(),
    )
    (resdir / "run_meta.json").write_text(json.dumps(meta, indent=2, default=str))
    print(f"\nPOOLED  leak={pooled['leak_rate']:.2%} "
          f"CI[{plc.lo:.3f},{plc.hi:.3f}]  distant={pooled['distant_rate']:.2%} "
          f"identical={pooled['identical_rate']:.2%}")
    print("refinement class frac:", {k: round(v, 4)
          for k, v in pooled["refinement_class_frac"].items()})
    print(f"wrote -> {resdir}")
    return 0


if __name__ == "__main__":
    cfg = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "configs" / "census.yaml")
    raise SystemExit(main(cfg))
