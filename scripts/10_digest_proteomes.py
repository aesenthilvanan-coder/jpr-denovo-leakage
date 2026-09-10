#!/usr/bin/env python3
"""Tryptic digest of the nine reference proteomes -> per-species peptide lists + protein map.

Outputs (under data/interim/):
    <species>.peptides.txt          one normalised backbone per line (I/L collapsed)
    <species>.pep2prot.tsv          peptide <tab> first source-protein accession
    digest_summary.json             counts, config, checksums
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from denovo_leakage.digest import DigestConfig, count_reviewed, digest_fasta  # noqa: E402
from denovo_leakage.peptides import NormConfig, normalize  # noqa: E402


def main(cfg_path: str) -> int:
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    d = cfg["digest"]
    dc = DigestConfig(
        missed_cleavages=d["missed_cleavages"],
        min_len=d["min_len"],
        max_len=d["max_len"],
        excise_nterm_met=d["excise_nterm_met"],
        keep_only_canonical_aa=d["keep_only_canonical_aa"],
    )
    want_reviewed = d.get("reviewed_only", False)
    fallback_min = d.get("reviewed_fallback_min", 2000)
    nc = NormConfig(collapse_il=True, strip_mods=True, upper=True)
    prot_dir = ROOT / cfg["paths"]["proteomes"]
    out_dir = ROOT / cfg["paths"]["interim"]
    out_dir.mkdir(parents=True, exist_ok=True)

    summary = {"digest_config": d, "species": {}}
    for sp in cfg["species"]:
        fasta = prot_dir / f"{sp}.fasta"
        if not fasta.exists():
            print(f"[MISS] {sp}: {fasta} not found — skipping", file=sys.stderr)
            continue
        use_reviewed = want_reviewed and count_reviewed(fasta) >= fallback_min
        pep2prot: dict[str, str] = {}
        for pep, acc in digest_fasta(fasta, dc, reviewed_only=use_reviewed):
            npep = normalize(pep, nc)
            if len(npep) < dc.min_len:
                continue
            pep2prot.setdefault(npep, acc)
        peps = sorted(pep2prot)
        (out_dir / f"{sp}.peptides.txt").write_text("\n".join(peps) + "\n")
        with (out_dir / f"{sp}.pep2prot.tsv").open("w") as fh:
            for p in peps:
                fh.write(f"{p}\t{pep2prot[p]}\n")
        summary["species"][sp] = {
            "fasta": str(fasta.relative_to(ROOT)),
            "reviewed_only": use_reviewed,
            "n_reviewed_proteins": count_reviewed(fasta),
            "n_peptides_unique": len(peps),
            "n_source_proteins": len(set(pep2prot.values())),
        }
        print(f"[ok ] {sp:10s} {len(peps):>9d} unique tryptic peptides "
              f"from {len(set(pep2prot.values())):>7d} proteins "
              f"(reviewed_only={use_reviewed})")
    (out_dir / "digest_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\nwrote {out_dir/'digest_summary.json'}")
    return 0


if __name__ == "__main__":
    cfg = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "configs" / "census.yaml")
    raise SystemExit(main(cfg))
