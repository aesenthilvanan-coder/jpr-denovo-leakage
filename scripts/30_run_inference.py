#!/usr/bin/env python3
"""Run de novo inference for every model in configs/models.yaml on every test set.

STATUS: implemented, NOT executed in the build environment (no CUDA GPU, insufficient
disk for the benchmark spectra). Running this on a GPU host produces
`results/inference/predictions.parquet`, which every H2-H4 analysis and Figs 3/5/6 consume.
No part of this repository fabricates its output.

Design
------
* Each model is invoked through its *own* published CLI / API at its published settings
  (recorded per-model in configs/models.yaml). We do not reimplement any sequencer.
* Two Casanovo checkpoints (nine-species-CV, MassIVE-KB) are treated as separate systems.
* Predictions are written in one tidy schema so downstream code is model-agnostic:

    spectrum_id | dataset | model | checkpoint | pred_seq | pred_seq_norm |
    native_score | aa_scores(json) | precursor_mz | precursor_charge |
    true_seq | true_seq_norm | runtime_s

* `true_seq` for the benchmark sets comes with the annotated MGF; for external sets it is
  the Sage 1 % FDR identification (scripts/05_search_external.py).
* Determinism: per-model seed from configs/models.yaml; environment + `nvidia-smi` +
  package versions captured to results/inference/env.json.

Positive control: after inference, scripts/32_check_reproduction.py compares each model's
peptide precision on the standard nine-species split against the value reported in its
paper; a deviation > 2 pp aborts the pipeline with a diff report (guards against a broken
checkpoint or a settings mismatch).
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from denovo_leakage.peptides import normalize  # noqa: E402


def gpu_present() -> bool:
    try:
        subprocess.run(["nvidia-smi"], check=True, capture_output=True)
        return True
    except Exception:
        return False


def run_model(model_cfg: dict, dataset_cfg: dict, outdir: Path) -> Path:
    """Invoke one model's published CLI. `model_cfg['command']` is a templated shell
    command from configs/models.yaml, e.g.
        casanovo sequence {mgf} -o {out} --model {ckpt} --config {cfg}
    """
    cmd = model_cfg["command"].format(
        mgf=dataset_cfg["mgf"], out=outdir / f"{model_cfg['name']}_{dataset_cfg['name']}.mztab",
        ckpt=model_cfg["checkpoint"], cfg=model_cfg.get("config", ""),
    )
    t0 = time.time()
    subprocess.run(cmd, shell=True, check=True)
    return outdir, time.time() - t0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=str(ROOT / "configs" / "models.yaml"))
    ap.add_argument("--allow-cpu", action="store_true",
                    help="run even without a GPU (will be very slow / may fail for CUDA-only models)")
    args = ap.parse_args()

    if not gpu_present() and not args.allow_cpu:
        print("NO CUDA GPU DETECTED.\n"
              "This script needs a GPU host. It is intentionally not run in the build "
              "environment; see STATUS.md. Re-run on a GPU node, or pass --allow-cpu to "
              "attempt anyway.", file=sys.stderr)
        return 2

    cfg = yaml.safe_load(Path(args.config).read_text())
    outdir = ROOT / "results" / "inference"
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "env.json").write_text(json.dumps(_capture_env(), indent=2, default=str))

    manifest = []
    for m in cfg["models"]:
        for d in cfg["datasets"]:
            print(f"[infer] {m['name']} on {d['name']}")
            _, secs = run_model(m, d, outdir)
            manifest.append(dict(model=m["name"], dataset=d["name"], seconds=secs))
    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=2))
    # scripts/31_collate_predictions.py normalises every model's mzTab into the tidy schema
    subprocess.run([sys.executable, str(ROOT / "scripts" / "31_collate_predictions.py")],
                   check=True)
    return 0


def _capture_env() -> dict:
    env = {"python": sys.version, "time": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    for tool in (["nvidia-smi"], ["pip", "freeze"]):
        try:
            env["_".join(tool)] = subprocess.run(
                tool, capture_output=True, text=True, check=True).stdout
        except Exception as e:  # noqa: BLE001
            env["_".join(tool)] = f"unavailable: {e}"
    return env


if __name__ == "__main__":
    raise SystemExit(main())
