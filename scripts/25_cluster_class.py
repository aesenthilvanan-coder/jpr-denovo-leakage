#!/usr/bin/env python3
"""Add the MMseqs2 `cluster` leakage class to the census (Supporting Information S4c).

For each held-out species, cluster the union of (its source proteins) and (the other eight
species' source proteins) with MMseqs2 at 30 % identity / 80 % coverage, and mark a test
peptide `cluster` if its source protein co-clusters with a corpus peptide's protein AND the
peptide was `distant` in the main census (i.e. the cluster class only ever *reduces* the
distant set).

Output: results/census/cluster_hits.json  {species: {n_distant_before, n_moved_to_cluster,
distant_rate_after}} and an updated pooled distant rate.

Requires `mmseqs` on PATH. Memory: clusters only the source proteins actually hit by
peptides (far fewer than the full proteomes); on a 16 GB host the union is capped
(`configs/census.yaml: cluster.max_proteins`) and the result is reported as a bound.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from denovo_leakage.digest import read_fasta  # noqa: E402
from denovo_leakage.homology import cluster as cm  # noqa: E402


def main(cfg_path: str) -> int:
    if not cm.available():
        print("mmseqs not found on PATH — cannot evaluate the cluster class", file=sys.stderr)
        return 2
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    interim = ROOT / cfg["paths"]["interim"]
    prot_dir = ROOT / cfg["paths"]["proteomes"]
    resdir = ROOT / cfg["paths"]["results"]
    cc = cfg["cluster"]
    species = cfg["species"]

    def pep2prot(sp):
        d = {}
        for line in interim.joinpath(f"{sp}.pep2prot.tsv").read_text().splitlines():
            a, b = line.split("\t")
            d[a] = b
        return d

    def seqs_for(sp, ids):
        return {a: s for a, s in read_fasta(prot_dir / f"{sp}.fasta") if a in ids}

    out = {}
    pooled_before = pooled_after = pooled_n = 0
    for held in species:
        pp = resdir / "per_peptide" / f"{held}.parquet"
        cls = pd.read_parquet(pp)
        p2p = pep2prot(held)
        distant_mask = cls["cls_coarse"] == 5
        distant_peps = set(cls.loc[distant_mask, "peptide"])
        test_ids = {p2p[p] for p in distant_peps if p in p2p}
        test_seqs = seqs_for(held, test_ids)

        train_seqs = {}
        train_ids = set()
        for o in species:
            if o == held:
                continue
            ids = set(pep2prot(o).values())
            for a, s in read_fasta(prot_dir / f"{o}.fasta"):
                if a in ids:
                    train_seqs[f"{o}:{a}"] = s
                    train_ids.add(f"{o}:{a}")

        cap = int(cc.get("max_proteins", 0) or 0)
        capped = False
        if cap and len(test_seqs) + len(train_seqs) > cap:
            capped = True
            rng = np.random.default_rng(int(cfg["seed"]))
            keep = max(1000, cap - len(test_seqs))
            tk = list(train_seqs); rng.shuffle(tk)
            train_seqs = {k: train_seqs[k] for k in tk[:keep]}

        rep_of = cm.cluster_union(test_seqs, train_seqs,
                                  min_seq_id=cc["min_seq_id"], coverage=cc["coverage"],
                                  cov_mode=cc["cov_mode"], threads=cc["threads"])
        hits = cm.cluster_hits_from_mapping(
            rep_of, {p: p2p[p] for p in distant_peps if p in p2p}, set(train_seqs))
        n_before = int(distant_mask.sum())
        n_moved = len(hits & distant_peps)
        n_after = n_before - n_moved
        out[held] = dict(n_test=len(cls), n_distant_before=n_before,
                         n_moved_to_cluster=n_moved,
                         distant_rate_before=n_before / len(cls),
                         distant_rate_after=n_after / len(cls),
                         mmseqs_capped=capped)
        pooled_before += n_before; pooled_after += n_after; pooled_n += len(cls)
        print(f"[{held:9s}] distant {n_before} -> {n_after}  (-{n_moved} to cluster)"
              f"{'  [capped]' if capped else ''}", flush=True)

    out["_pooled"] = dict(distant_rate_before=pooled_before / pooled_n,
                          distant_rate_after=pooled_after / pooled_n)
    (resdir / "cluster_hits.json").write_text(json.dumps(out, indent=2))
    print(f"pooled distant: {out['_pooled']['distant_rate_before']:.3f} -> "
          f"{out['_pooled']['distant_rate_after']:.3f}")
    return 0


if __name__ == "__main__":
    cfg = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "configs" / "census.yaml")
    raise SystemExit(main(cfg))
