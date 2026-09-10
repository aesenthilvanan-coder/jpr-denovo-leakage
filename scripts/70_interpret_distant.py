#!/usr/bin/env python3
"""R6 (partial, real): what distinguishes the homology-distant peptides from the leaked ones?

Uses only the census output + the FASTA headers (UniProt protein descriptions / gene
names). For each held-out species we compare the leaked vs distant peptide sets by the
frequency of description keywords of their source proteins, and report the keywords most
depleted in / most enriched in the distant set with a two-proportion z-test and
Benjamini-Hochberg FDR.

This is a lightweight, transparent enrichment (no GO/pathway database dependency); it
supports statements like "the distant set is depleted of ribosomal/histone/conserved
metabolic peptides". A full GO/domain enrichment is left as `scripts/71_go_enrichment.py`
(needs a GO annotation file) for the revision.

Output: results/census/distant_keyword_enrichment.csv, and a short text summary.
"""

from __future__ import annotations

import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats as sps

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from denovo_leakage.digest import read_fasta  # noqa: E402
from denovo_leakage.peptides import normalize  # noqa: E402

STOP = set("the a an of and or to in for with from is by on protein putative uncharacterized "
           "domain containing family member subunit type isoform like related probable "
           "os ox gn pe sv".split())
WORD = re.compile(r"[A-Za-z][A-Za-z0-9-]{2,}")


def desc_keywords(header: str) -> set[str]:
    # UniProt: sp|ACC|NAME_ORG Description ... OS=... -> take the Description
    parts = header.split(None, 1)
    desc = parts[1] if len(parts) > 1 else ""
    desc = desc.split(" OS=")[0]
    return {w.lower() for w in WORD.findall(desc) if w.lower() not in STOP}


def main(cfg_path: str) -> int:
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    interim = ROOT / cfg["paths"]["interim"]
    prot_dir = ROOT / cfg["paths"]["proteomes"]
    resdir = ROOT / cfg["paths"]["results"]
    species = cfg["species"]

    all_rows = []
    for sp in species:
        pp = resdir / "per_peptide" / f"{sp}.parquet"
        if not pp.exists():
            continue
        cls = pd.read_parquet(pp)
        # pep2prot
        p2p = {}
        for line in interim.joinpath(f"{sp}.pep2prot.tsv").read_text().splitlines():
            a, b = line.split("\t")
            p2p[a] = b
        # acc -> description keywords (from FASTA headers)
        acc_desc = {}
        with open(prot_dir / f"{sp}.fasta") as fh:
            for line in fh:
                if line.startswith(">"):
                    h = line[1:].strip()
                    pr = h.split("|")
                    acc = pr[1] if len(pr) >= 3 else h.split()[0]
                    acc_desc[acc] = desc_keywords(h)

        cls["prot"] = cls["peptide"].map(p2p)
        cls["kw"] = cls["prot"].map(lambda a: acc_desc.get(a, set()))
        distant = cls["cls_coarse"] == 5
        kw_dist = Counter()
        kw_leak = Counter()
        for kws, d in zip(cls["kw"], distant):
            (kw_dist if d else kw_leak).update(kws)
        n_d = int(distant.sum())
        n_l = int((~distant).sum())
        vocab = {k for k, v in (kw_dist + kw_leak).items() if v >= 200}
        for k in vocab:
            a, b = kw_dist[k], kw_leak[k]
            # two-proportion z-test: P(keyword | distant) vs P(keyword | leaked)
            p1, p2 = a / n_d, b / n_l
            p = (a + b) / (n_d + n_l)
            se = np.sqrt(p * (1 - p) * (1 / n_d + 1 / n_l))
            z = (p1 - p2) / se if se > 0 else 0.0
            all_rows.append(dict(species=sp, keyword=k, p_distant=p1, p_leaked=p2,
                                 log2_ratio=np.log2((p1 + 1e-9) / (p2 + 1e-9)),
                                 z=z, pval=2 * sps.norm.sf(abs(z))))
    if not all_rows:
        print("no per-peptide census output found", file=sys.stderr)
        return 1
    df = pd.DataFrame(all_rows)
    # BH-FDR
    df = df.sort_values("pval")
    m = len(df)
    df["fdr"] = (df["pval"] * m / (np.arange(m) + 1)).clip(upper=1.0)[::-1].cummin()[::-1]
    df.to_csv(ROOT / "results" / "census" / "distant_keyword_enrichment.csv", index=False)

    dep = df[(df["fdr"] < 0.01) & (df["log2_ratio"] < -0.5)].sort_values("log2_ratio")
    enr = df[(df["fdr"] < 0.01) & (df["log2_ratio"] > 0.5)].sort_values("log2_ratio",
                                                                       ascending=False)
    print("Most DEPLETED in the distant (decontaminated) set (keyword, species, log2 ratio):")
    for _, r in dep.head(20).iterrows():
        print(f"  {r.keyword:22s} {r.species:9s} {r.log2_ratio:+.2f}  FDR={r.fdr:.1e}")
    print("\nMost ENRICHED in the distant set:")
    for _, r in enr.head(20).iterrows():
        print(f"  {r.keyword:22s} {r.species:9s} {r.log2_ratio:+.2f}  FDR={r.fdr:.1e}")
    print("\nwrote results/census/distant_keyword_enrichment.csv")
    return 0


if __name__ == "__main__":
    cfg = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "configs" / "census.yaml")
    raise SystemExit(main(cfg))
