#!/usr/bin/env python3
"""Sensitivity of the census to engine/digest parameters (Supporting Information S3, S5).

Reruns the LOSO census for each setting in `configs/census.yaml: ablation` and records the
pooled distant / leak / identical rates. The headline conclusion (most of each held-out
tryptic peptidome is homologous to the training species) must hold across all reasonable
settings for H1 to stand.

This uses the same engine as scripts/20; for speed it runs the FAST pass only (exact
partition) plus a small refinement, per setting. Output: results/census/ablations.json.
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from denovo_leakage.homology.engine import EngineConfig, LeakageEngine  # noqa: E402
from denovo_leakage.digest import DigestConfig, digest_fasta, count_reviewed  # noqa: E402
from denovo_leakage.peptides import NormConfig, normalize  # noqa: E402


def digest_species(cfg, dcfg: DigestConfig, il_collapse: bool):
    prot = ROOT / cfg["paths"]["proteomes"]
    nc = NormConfig(collapse_il=il_collapse, strip_mods=True, upper=True)
    out = {}
    for sp in cfg["species"]:
        f = prot / f"{sp}.fasta"
        rev = cfg["digest"].get("reviewed_only", False) and \
            count_reviewed(f) >= cfg["digest"].get("reviewed_fallback_min", 2000)
        s = set()
        for pep, _ in digest_fasta(f, dcfg, reviewed_only=rev):
            n = normalize(pep, nc)
            if len(n) >= dcfg.min_len:
                s.add(n)
        out[sp] = sorted(s)
    return out


def loso_pooled(peps, ecfg: EngineConfig):
    leak, dist, ident = [], [], []
    for held in peps:
        corpus = [p for o in peps if o != held for p in peps[o]]
        eng = LeakageEngine(cfg=ecfg).build(corpus)
        cls = np.fromiter(eng.classify_many(peps[held]), dtype=np.int8, count=len(peps[held]))
        del eng, corpus
        leak.append(np.mean(cls != 5)); dist.append(np.mean(cls == 5))
        ident.append(np.mean(cls == 0))
    return dict(leak=float(np.mean(leak)), distant=float(np.mean(dist)),
               identical=float(np.mean(ident)))


def main(cfg_path: str) -> int:
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    abl = cfg["ablation"]
    base_d = cfg["digest"]
    results = []
    t0 = time.time()

    grid = []
    for mc in abl.get("missed_cleavages", [base_d["missed_cleavages"]]):
        for ml in abl.get("min_len", [cfg["engine"]["min_len"]]):
            for il in abl.get("il_distinguished", [False]):
                for k in abl.get("kmer_k", [cfg["engine"]["kmer_k"]]):
                    for cap in abl.get("edit_cap", [cfg["engine"]["edit_cap"]]):
                        grid.append((mc, ml, il, k, cap))

    for (mc, ml, il, k, cap) in grid:
        dcfg = DigestConfig(missed_cleavages=mc, min_len=ml,
                            max_len=base_d["max_len"],
                            excise_nterm_met=base_d["excise_nterm_met"],
                            keep_only_canonical_aa=True)
        peps = digest_species(cfg, dcfg, il_collapse=not il)
        q_short = 3 if ml >= 9 else 2
        ecfg = EngineConfig(edit_cap=cap, kmer_k=k, q_long=5, q_short=q_short,
                            min_len=ml, max_len=base_d["max_len"], subclassify=False)
        r = loso_pooled(peps, ecfg)
        row = dict(missed_cleavages=mc, min_len=ml, il_distinguished=il,
                   kmer_k=k, edit_cap=cap, **r)
        results.append(row)
        print(f"mc={mc} ml={ml} il_distinct={il} k={k} cap={cap} -> "
              f"leak={r['leak']:.3f} distant={r['distant']:.3f} ident={r['identical']:.3f}",
              flush=True)

    out = dict(seconds=round(time.time() - t0, 1), rows=results,
               note="FAST-pass (exact partition) only; cluster class not included")
    (ROOT / "results" / "census" / "ablations.json").write_text(json.dumps(out, indent=2))
    print("wrote results/census/ablations.json")
    return 0


if __name__ == "__main__":
    cfg = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "configs" / "census.yaml")
    raise SystemExit(main(cfg))
