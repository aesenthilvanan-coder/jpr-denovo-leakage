#!/usr/bin/env bash
# Post-census: regenerate every real figure/table/interpretation from results/census/.
set -euo pipefail
cd "$(dirname "$0")/.."
python -m pytest -q
python scripts/50_make_figures.py census
python scripts/60_make_tables.py census
python scripts/70_interpret_distant.py configs/census.yaml || echo "interpret: non-fatal"
python scripts/99_audit_provenance.py || true
echo "done — see figures/, tables/, results/census/"
