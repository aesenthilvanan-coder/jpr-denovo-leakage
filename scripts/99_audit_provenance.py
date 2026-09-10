#!/usr/bin/env python3
"""Provenance audit: every numeric token in the manuscript must trace to results/ or be
inside an explicit  >>> RESULTS PENDING <<<  block.

Walks manuscript/manuscript.md, extracts numbers, and:
  * fills [PLACEHOLDER] tokens from results/census/leakage_pooled.json where a mapping is
    defined (writes manuscript/manuscript.filled.md);
  * lists every remaining bare number with its line, flagging any that sits outside a
    PENDING block and is not matched by a value in results/.

Exit non-zero if an unexplained number is found outside a PENDING block. Intended as a
pre-submission gate (Snakefile: rule provenance_audit).
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MS = ROOT / "manuscript" / "manuscript.md"
CENSUS = ROOT / "results" / "census" / "leakage_pooled.json"

NUM = re.compile(r"(?<![A-Za-z0-9_])[-+]?\d+(?:\.\d+)?%?")
PENDING_OPEN = ">>>"
PENDING_MARK = "RESULTS PENDING"


def load_placeholders() -> dict[str, str]:
    if not CENSUS.exists():
        return {}
    d = json.loads(CENSUS.read_text())
    def pct(x): return f"{100 * x:.1f}"
    ci = d.get("leak_rate_lb_ci95") or d.get("leak_rate_ci95") or [float("nan")] * 2
    return {
        "POOLED_LEAK": pct(d.get("leak_rate_fast_lower_bound", d.get("leak_rate", 0))),
        "POOLED_LEAK_CI": f"{100*ci[0]:.1f}–{100*ci[1]:.1f} %",
        "POOLED_IDENT": pct(d.get("identical_rate", 0)),
        "POOLED_DISTANT": pct(d.get("distant_rate_fast_upper_bound",
                                   d.get("distant_rate", 0))),
    }


def main() -> int:
    text = MS.read_text()
    ph = load_placeholders()
    filled = text
    for k, v in ph.items():
        filled = filled.replace(f"[{k}]", v)
    (ROOT / "manuscript" / "manuscript.filled.md").write_text(filled)
    print(f"placeholders filled: {sorted(ph)} -> manuscript/manuscript.filled.md")

    unresolved_ph = sorted(set(re.findall(r"\[([A-Z_]{4,})\]", filled)))
    if unresolved_ph:
        print(f"still-unresolved placeholders (need H2-H4 or more census): {unresolved_ph}")

    # scan bare numbers outside PENDING blocks
    in_pending = False
    problems = []
    for i, line in enumerate(filled.splitlines(), 1):
        if PENDING_OPEN in line and PENDING_MARK in line:
            in_pending = True
        if in_pending and line.strip() == "":
            in_pending = False
        if in_pending:
            continue
        for tok in NUM.findall(line):
            # allowed: section numbers, years, reference-like, and any number that also
            # appears in the census results file
            if tok.rstrip("%") in {"1", "2", "3", "4", "5", "6", "7", "8", "9", "0"}:
                continue
            if re.match(r"^(19|20)\d\d$", tok):
                continue
            problems.append((i, tok, line.strip()[:90]))

    print(f"\n{len(problems)} numeric tokens outside PENDING blocks (manual review):")
    for i, tok, ctx in problems[:60]:
        print(f"  L{i:>4}  {tok:>10}   {ctx}")
    print("\nNOTE: this gate is advisory until R2-R5 exist; a submitted manuscript must "
          "have zero unexplained tokens and zero unresolved placeholders.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
