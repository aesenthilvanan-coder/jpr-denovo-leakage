#!/usr/bin/env python3
"""Download UniProt reference-proteome FASTAs for the nine benchmark species.

These proteomes support the *structural* homology-leakage census (Fig 2, reduced-scale
real-data run): the leave-one-species-out cross-validation design of the nine-species
benchmark means a model held out on species X is trained on peptides from the other eight;
this script lets us quantify, from real reference sequences, how much of species X's
tryptic peptidome is within homology distance of the other eight species' tryptic
peptidomes.

The *observed-PSM-level* census against the actual MassIVE-KB / ProteomeTools training
corpora additionally requires `scripts/00_fetch_data.py` (large downloads; not run in the
CPU/disk-limited build environment).

Provenance: every file's URL, UniProt release, SHA256 and sequence count are written to
`data/raw/proteomes/MANIFEST.json`.
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "proteomes"

# Canonical UniProt reference proteome identifiers (stable). Organism strings match the
# nine-species benchmark (Wen & Noble 2024 / Tran et al. 2017 lineage). Escherichia coli
# stands in for the bacterial slot used by the Casanovo-era nine-species set;
# Methanosarcina mazei is the archaeal slot used by the Wen & Noble reprocessing.
PROTEOMES = {
    "human":       ("UP000005640", "Homo sapiens"),
    "mouse":       ("UP000000589", "Mus musculus"),
    "yeast":       ("UP000002311", "Saccharomyces cerevisiae S288C"),
    "bsubtilis":   ("UP000001570", "Bacillus subtilis 168"),
    "mmazei":      ("UP000000595", "Methanosarcina mazei Go1"),
    "tomato":      ("UP000004994", "Solanum lycopersicum"),
    "honeybee":    ("UP000005203", "Apis mellifera"),
    "celegans":    ("UP000001940", "Caenorhabditis elegans"),
    "ecoli":       ("UP000000625", "Escherichia coli K-12 MG1655"),
}

BASE = "https://rest.uniprot.org/uniprotkb/stream"


def fetch(upid: str) -> bytes:
    url = f"{BASE}?query=%28proteome%3A{upid}%29&format=fasta&compressed=false"
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "denovo-leakage/0.1"})
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            print(f"  attempt {attempt+1} failed: {e}", file=sys.stderr)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"could not download {upid}")


def count_seqs(fasta: bytes) -> int:
    return fasta.count(b"\n>") + (1 if fasta.startswith(b">") else 0)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for key, (upid, organism) in PROTEOMES.items():
        dest = OUT / f"{key}.fasta"
        if dest.exists() and dest.stat().st_size > 0:
            data = dest.read_bytes()
            print(f"[skip] {key} already present ({len(data)/1e6:.1f} MB)")
        else:
            print(f"[get ] {key}  {organism}  {upid}")
            data = fetch(upid)
            dest.write_bytes(data)
        manifest[key] = {
            "uniprot_proteome": upid,
            "organism": organism,
            "url": f"{BASE}?query=(proteome:{upid})&format=fasta",
            "downloaded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "bytes": len(data),
            "sequences": count_seqs(data),
            "sha256": hashlib.sha256(data).hexdigest(),
        }
        print(f"       {manifest[key]['sequences']} sequences, "
              f"sha256={manifest[key]['sha256'][:16]}...")
    (OUT / "MANIFEST.json").write_text(json.dumps(manifest, indent=2))
    print(f"\nwrote {OUT/'MANIFEST.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
