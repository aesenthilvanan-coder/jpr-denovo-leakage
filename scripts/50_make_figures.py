#!/usr/bin/env python3
"""Publication figures, regenerated from results/ — no hand-entered numbers.

    python scripts/50_make_figures.py census      # Fig 2, Fig 4  (real, from the census)
    python scripts/50_make_figures.py all         # + Figs 3,5,6   (needs H2-H4 results)

Works from results/census/{leakage_by_species.csv, leakage_pooled.json, per_peptide/*.parquet}.
The finer identical/edit<=1/edit<=2/kmer split is used when
results/census/refinement_by_species.csv exists (full scripts/20 run); otherwise the
fast-pass split (identical / near / kmer / distant) is shown.

Style: 300 dpi, <= 7 in wide, Okabe-Ito palette + non-colour encodings, theme-neutral.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

matplotlib.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 300, "font.size": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "census"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)

CB = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9", "#F0E442", "#000000"]
FINE = ["identical", "edit<=1", "edit<=2", "kmer", "cluster", "distant"]
COARSE = {0: "identical", 1: "near (edit<=2)", 2: "near (edit<=2)", 3: "kmer",
          4: "cluster", 5: "distant"}
COARSE_ORDER = ["identical", "near (edit<=2)", "kmer", "cluster", "distant"]
COARSE_COL = {"identical": CB[7], "near (edit<=2)": CB[1], "kmer": CB[0],
              "cluster": CB[2], "distant": CB[5]}


def _species_order(by):
    return list(dict.fromkeys(by["held_out"]))


def fig2():
    by = pd.read_csv(RES / "leakage_by_species.csv")
    pooled = json.loads((RES / "leakage_pooled.json").read_text())
    species = _species_order(by)
    leak_pooled = pooled.get("leak_rate_fast_lower_bound", pooled.get("leak_rate", 0))

    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.3), gridspec_kw={"width_ratios": [2, 1]})

    ax = axes[0]
    sub = by[by["metric"] == "ANY_LEAK"].set_index("held_out").loc[species]
    idr = by[by["metric"] == "identical"].set_index("held_out").loc[species, "frac"]
    y = np.arange(len(species))
    ax.barh(y, sub["frac"], color=CB[0], height=0.62, label="any homology")
    ax.barh(y, idr.values, color=CB[7], height=0.62, label="exact match")
    ax.errorbar(sub["frac"], y,
                xerr=[sub["frac"] - sub["ci_lo"], sub["ci_hi"] - sub["frac"]],
                fmt="none", ecolor="black", elinewidth=0.8, capsize=2)
    ax.axvline(leak_pooled, color=CB[4], ls="--", lw=1,
               label=f"pooled = {leak_pooled:.0%}")
    ax.set_yticks(y); ax.set_yticklabels(species)
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("fraction of held-out tryptic peptidome\nhomologous to the training species")
    ax.set_title(f"A  Leave-one-species-out leakage  (n={pooled.get('n_folds','?')} folds; "
                 f"lower bound)", loc="left", fontsize=8)
    ax.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.28),
              ncol=3, frameon=False)

    ax = axes[1]
    frac = _pooled_composition(pooled)
    bottom = 0.0
    for name in COARSE_ORDER:
        v = frac.get(name, 0.0)
        if v <= 0:
            continue
        ax.bar(0, v, bottom=bottom, width=0.6, color=COARSE_COL[name],
               label=f"{name} ({v:.0%})")
        bottom += v
    ax.set_xticks([]); ax.set_ylim(0, 1)
    ax.set_ylabel("fraction of test peptides (pooled)")
    ax.set_title("B  Composition", loc="left", fontsize=8)
    ax.legend(fontsize=6, loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig2_leakage_census.{ext}", bbox_inches="tight")
    plt.close(fig)
    print("wrote figures/fig2_leakage_census.pdf/.png")


def _pooled_composition(pooled) -> dict:
    ref = RES / "refinement_by_species.csv"
    if ref.exists():
        d = pooled.get("refinement_class_frac")
        if d:
            out = {"identical": d.get("identical", 0),
                   "near (edit<=2)": d.get("edit<=1", 0) + d.get("edit<=2", 0),
                   "kmer": d.get("kmer", 0), "cluster": d.get("cluster", 0),
                   "distant": d.get("distant", 0)}
            return out
    fp = pooled.get("fast_pass_class_frac", {})
    return {"identical": fp.get("identical", 0),
            "near (edit<=2)": fp.get("edit<=1", 0) + fp.get("edit<=2", 0),
            "kmer": fp.get("kmer", 0), "cluster": fp.get("cluster", 0),
            "distant": fp.get("distant", 0)}


def fig4():
    """Per-species stacked homology-class composition from the per_peptide parquets."""
    pqs = sorted((RES / "per_peptide").glob("*.parquet"))
    if not pqs:
        print("no per_peptide parquets", file=sys.stderr)
        return
    species, mat = [], []
    for pq in pqs:
        cls = pd.read_parquet(pq)["cls_coarse"].to_numpy()
        n = len(cls)
        row = {name: 0.0 for name in COARSE_ORDER}
        for c in range(6):
            row[COARSE[c]] += float(np.mean(cls == c))
        species.append(pq.stem)
        mat.append([row[name] for name in COARSE_ORDER])
    mat = np.array(mat)
    order = np.argsort(mat[:, COARSE_ORDER.index("distant")])
    species = [species[i] for i in order]; mat = mat[order]

    fig, ax = plt.subplots(figsize=(7.0, 3.3))
    x = np.arange(len(species)); bottom = np.zeros(len(species))
    for j, name in enumerate(COARSE_ORDER):
        ax.bar(x, mat[:, j], bottom=bottom, width=0.7, color=COARSE_COL[name], label=name)
        bottom += mat[:, j]
    ax.set_xticks(x); ax.set_xticklabels(species, rotation=30, ha="right")
    ax.set_ylabel("fraction of held-out tryptic peptidome")
    ax.set_ylim(0, 1)
    ax.set_title("Homology-distance composition by held-out species "
                 "(ordered by distant fraction)", loc="left", fontsize=8)
    ax.legend(fontsize=6, ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.22),
              frameon=False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig4_distance_profile.{ext}", bbox_inches="tight")
    plt.close(fig)
    print("wrote figures/fig4_distance_profile.pdf/.png")


def main(which: str) -> int:
    if which in ("census", "all"):
        if not (RES / "leakage_pooled.json").exists():
            print("run scripts/20 or scripts/22 first", file=sys.stderr)
            return 1
        fig2()
        fig4()
    if which == "all":
        print("Figs 3,5,6 need H2-H4 results — see STATUS.md. Skipped.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1] if len(sys.argv) > 1 else "census"))
