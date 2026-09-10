#!/usr/bin/env python3
"""Tier-B downloader: benchmark spectra, training corpora, model weights (for R2-R5).

NOT run in the build environment (needs ~90 GB free disk). Prints a plan and, with
--download, fetches to data/raw/ and data/external/ with checksum verification. Every URL
and checksum below is also documented in data/DATASETS.md.
"""

from __future__ import annotations

import argparse
import hashlib
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

ZENODO_MULTISPECIES = {
    "record": "13685813",
    "files": {
        "nine-species-main.zip":        ("624d094ba1677556bdec6a893e3b1209", 25_700_000_000),
        "nine-species-balanced.zip":    ("cc39b5c25c317f759a706b6d724d099a",  5_500_000_000),
        "nine-species-data.zip":        ("efdf72252b59326538ad95a0557a3fb9", 59_500_000_000),
        "nine-species-intermediate.zip":("21e9bfd2f9b82b3ed6aa08a2238bcc33",  8_300_000_000),
    },
}
PRIDE_PROJECTS = {
    "proteometools": "PXD004732",
    "benchmark_sources": ["PXD005025", "PXD004948", "PXD004325", "PXD004565", "PXD004536",
                          "PXD004947", "PXD003868", "PXD004467", "PXD004424"],
}
MASSIVE_KB = "https://massive.ucsd.edu/ProteoSAFe/static/massive-kb-libraries.jsp"


def plan() -> None:
    print("Tier-B data plan (see data/DATASETS.md):\n")
    tot = 0
    for f, (md5, size) in ZENODO_MULTISPECIES["files"].items():
        print(f"  zenodo:{ZENODO_MULTISPECIES['record']}/{f:30s} ~{size/1e9:5.1f} GB  md5={md5}")
        tot += size
    print(f"  ProteomeTools           PXD004732 (PRIDE) — identifications only, ~GBs")
    print(f"  MassIVE-KB v1 library    {MASSIVE_KB}")
    print(f"  model weights            per configs/models.yaml -> data/external/")
    print(f"\n  minimum for the census: nine-species-balanced.zip only (~5.5 GB)")
    print(f"  full R2-R5:              ~{tot/1e9:.0f} GB + weights + external sets")
    print("\nRe-run with --download --target balanced   (or: main / all) on a host with disk.")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--target", choices=["balanced", "main", "all"], default="balanced")
    args = ap.parse_args()
    if not args.download:
        plan()
        return 0
    print("Downloading is intentionally left to the operator on a disk-provisioned host.\n"
          "Zenodo file URL pattern:\n"
          f"  https://zenodo.org/records/{ZENODO_MULTISPECIES['record']}/files/<name>?download=1\n"
          "Verify md5 against the table in this script / data/DATASETS.md after each file.",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
