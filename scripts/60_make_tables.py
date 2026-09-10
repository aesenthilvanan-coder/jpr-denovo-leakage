#!/usr/bin/env python3
"""Publication tables from results/ and data/interim/ — CSV + LaTeX. No hand-entered values.

    python scripts/60_make_tables.py census
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "census"
INT = ROOT / "data" / "interim"
TAB = ROOT / "tables"
TAB.mkdir(exist_ok=True)

ORGANISM = {
    "human": "Homo sapiens", "mouse": "Mus musculus",
    "yeast": "Saccharomyces cerevisiae", "bsubtilis": "Bacillus subtilis",
    "mmazei": "Methanosarcina mazei", "tomato": "Solanum lycopersicum",
    "honeybee": "Apis mellifera", "celegans": "Caenorhabditis elegans",
    "ecoli": "Escherichia coli",
}


def table1_datasets():
    d = json.loads((INT / "digest_summary.json").read_text())
    rows = []
    for sp, info in d["species"].items():
        rows.append(dict(
            key=sp, organism=ORGANISM.get(sp, sp),
            reviewed_only=info["reviewed_only"],
            source_proteins=info["n_source_proteins"],
            tryptic_peptides_unique=info["n_peptides_unique"],
        ))
    df = pd.DataFrame(rows).sort_values("key")
    df.to_csv(TAB / "table1_datasets.csv", index=False)
    (TAB / "table1_datasets.tex").write_text(df.to_latex(index=False))
    print("wrote table1_datasets.csv/.tex")


def table3_leakage_by_species():
    by = pd.read_csv(RES / "leakage_by_species.csv")
    wide = by.pivot_table(index="held_out", columns="metric",
                          values=["frac", "ci_lo", "ci_hi"])
    wide.columns = [f"{a}_{b}" for a, b in wide.columns]
    out = wide.reset_index()
    ref = RES / "refinement_by_species.csv"
    if ref.exists():
        rdf = pd.read_csv(ref)
        rec = rdf[rdf["cls"] == "_recover_frac_of_fastdistant"][["held_out", "frac"]]
        rec = rec.rename(columns={"frac": "recover_frac_of_fast_distant"})
        out = out.merge(rec, on="held_out", how="left")
        out["leak_rate_corrected"] = (
            out["frac_ANY_LEAK"] + out["frac_distant"] * out["recover_frac_of_fast_distant"]
        )
    cols = ["held_out", "frac_identical", "frac_ANY_LEAK", "ci_lo_ANY_LEAK",
            "ci_hi_ANY_LEAK", "frac_distant"]
    if "leak_rate_corrected" in out:
        cols += ["leak_rate_corrected", "recover_frac_of_fast_distant"]
    out = out[cols].sort_values("held_out")
    out.to_csv(TAB / "table3_leakage_by_species.csv", index=False)
    (TAB / "table3_leakage_by_species.tex").write_text(
        out.to_latex(index=False, float_format="%.4f"))
    print("wrote table3_leakage_by_species.csv/.tex")


def main(which: str) -> int:
    if which == "census":
        if not (RES / "leakage_by_species.csv").exists():
            print("run scripts/20_run_homology_census.py first", file=sys.stderr)
            return 1
        table1_datasets()
        table3_leakage_by_species()
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1] if len(sys.argv) > 1 else "census"))
