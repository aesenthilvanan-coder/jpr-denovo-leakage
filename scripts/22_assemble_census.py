#!/usr/bin/env python3
"""Assemble the census summary from per-fold per_peptide parquets, running any missing
folds (fast pass) first.

The main census script (20) writes leakage_by_species.csv / leakage_pooled.json only at the
very end; this script rebuilds those from the per-fold `results/census/per_peptide/*.parquet`
(each row: peptide, cls_coarse) so an interrupted run is not lost, and completes folds whose
parquet is absent.

cls_coarse codes (fast pass, subclassify=False):
  0 identical | 3 kmer | 4 cluster | 5 distant | (1,2 only for short no-kmer peptides)
Leaked = cls_coarse != 5. This partition is exact except that a short (<21 aa) peptide
within Levenshtein <=2 that shares no 7-mer is put in `distant` -> reported leak is a
LOWER bound (see scripts/20 docstring).
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from denovo_leakage.homology.engine import CLASS_NAME, EngineConfig, LeakageEngine  # noqa: E402
from denovo_leakage.stats.bootstrap import bca_ci_binary  # noqa: E402


def load_peps(interim: Path, sp: str, min_len: int):
    return [p for p in interim.joinpath(f"{sp}.peptides.txt").read_text().split()
            if len(p) >= min_len]


def main(cfg_path: str) -> int:
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    interim = ROOT / cfg["paths"]["interim"]
    resdir = ROOT / cfg["paths"]["results"]
    ppdir = resdir / "per_peptide"
    ppdir.mkdir(parents=True, exist_ok=True)
    species = cfg["species"]
    e = cfg["engine"]
    ecfg = EngineConfig(edit_cap=e["edit_cap"], kmer_k=e["kmer_k"], q_long=e["q_long"],
                        q_short=e["q_short"], min_len=e["min_len"], max_len=e["max_len"],
                        subclassify=False)
    seed = int(cfg["bootstrap_seed"])
    n_boot = int(cfg["n_boot"])
    min_len = e["min_len"]

    # complete missing folds (fast pass)
    peps = None
    for held in species:
        pq = ppdir / f"{held}.parquet"
        if pq.exists():
            continue
        if peps is None:
            peps = {sp: load_peps(interim, sp, min_len) for sp in species}
        t = time.time()
        corpus = [p for o in species if o != held for p in peps[o]]
        eng = LeakageEngine(cfg=ecfg).build(corpus)
        del corpus
        test = peps[held]
        cls = np.fromiter(eng.classify_many(test), dtype=np.int8, count=len(test))
        del eng
        pd.DataFrame({"peptide": test, "cls_coarse": cls}).to_parquet(pq, index=False)
        print(f"[filled {held}] n={len(test)} leak={(cls!=5).mean():.4f} "
              f"({time.time()-t:.0f}s)", flush=True)

    # assemble
    rows = []
    pooled_leak, pooled_dist, pooled_ident = [], [], []
    comp = np.zeros(6, dtype=np.int64)
    meta = {}
    for held in species:
        pq = ppdir / f"{held}.parquet"
        if not pq.exists():
            print(f"  WARNING: {held} parquet missing, skipped", file=sys.stderr)
            continue
        cls = pd.read_parquet(pq)["cls_coarse"].to_numpy()
        n = len(cls)
        ident = (cls == 0).astype(np.int8)
        dist = (cls == 5).astype(np.int8)
        leak = (cls != 5).astype(np.int8)
        comp += np.bincount(cls, minlength=6)
        for name, arr in [("identical", ident), ("ANY_LEAK", leak), ("distant", dist)]:
            ci = bca_ci_binary(arr, n_boot=n_boot, rng=seed)
            rows.append(dict(held_out=held, metric=name, count=int(arr.sum()), n_test=n,
                             frac=float(arr.mean()), ci_lo=ci.lo, ci_hi=ci.hi))
        pooled_leak.append(leak); pooled_dist.append(dist); pooled_ident.append(ident)
        meta[held] = dict(n_test=n, leak_rate=float(leak.mean()),
                          distant_rate=float(dist.mean()), identical_rate=float(ident.mean()))
        print(f"[{held:9s}] n={n:>8d} ident={ident.mean():7.3%} leak={leak.mean():7.3%} "
              f"distant={dist.mean():7.3%}")

    pd.DataFrame(rows).to_csv(resdir / "leakage_by_species.csv", index=False)
    PL = np.concatenate(pooled_leak); PD_ = np.concatenate(pooled_dist)
    PI = np.concatenate(pooled_ident)
    plc = bca_ci_binary(PL, n_boot=n_boot, rng=seed)
    pdc = bca_ci_binary(PD_, n_boot=n_boot, rng=seed + 1)
    pic = bca_ci_binary(PI, n_boot=n_boot, rng=seed + 2)
    pooled = dict(
        folds=sorted(meta), n_folds=len(meta),
        total_test_peptides=int(PL.size),
        leak_rate_fast_lower_bound=float(PL.mean()), leak_rate_lb_ci95=[plc.lo, plc.hi],
        distant_rate_fast_upper_bound=float(PD_.mean()), distant_rate_ub_ci95=[pdc.lo, pdc.hi],
        identical_rate=float(PI.mean()), identical_rate_ci95=[pic.lo, pic.hi],
        fast_pass_class_frac={CLASS_NAME[c]: float(comp[c] / comp.sum()) for c in range(6)},
        note=("cls composition is the fast pass: `kmer` is not split into edit<=1/edit<=2 "
              "here (needs the subclassify refinement in scripts/20). `cluster` folded into "
              "`distant`. leak rate is a lower bound."),
    )
    (resdir / "leakage_pooled.json").write_text(json.dumps(pooled, indent=2))
    (resdir / "run_meta.json").write_text(json.dumps(
        dict(assembled_from="per_peptide parquets", species_meta=meta,
             engine_config=vars(ecfg), n_boot=n_boot, bootstrap_seed=seed), indent=2, default=str))
    print(f"\nPOOLED ({len(meta)} folds)  leak>={pooled['leak_rate_fast_lower_bound']:.2%} "
          f"CI[{plc.lo:.3f},{plc.hi:.3f}]  distant<={pooled['distant_rate_fast_upper_bound']:.2%}  "
          f"identical={pooled['identical_rate']:.2%}")
    return 0


if __name__ == "__main__":
    cfg = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "configs" / "census.yaml")
    raise SystemExit(main(cfg))
