"""Single-Entry Zero-Dependency Exact Verification Suite for P59 v4.2 (`verify_all.py`).

Uses strictly Python standard library modules (`fractions.Fraction`, `hashlib`, `json`):
  1. Executes all 6 active exact rational verifiers (`Run09`, `Run10`, `Run11`,
     `Run13`, `Run14`, `Run15`) and verifies each exits with code 0;
  2. Verifies SHA-256 checksums for all frozen assets in `artifacts/FREEZE_MANIFEST_v4.2.json`.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "artifacts" / "FREEZE_MANIFEST_v4.2.json"

VERIFIERS = [
    ("Run09 (3D FEM Multi-Observable Sweep)", ROOT / "runs" / "09_v3_fem_physics" / "verify_run09.py"),
    ("Run10 (Min-Spacing d_min & Fixed-Load BnB)", ROOT / "runs" / "10_v3_continuous_bnb" / "verify_run10.py"),
    ("Run11 (Deprioritized 4-Task Emergence)", ROOT / "runs" / "11_v3_emergence_ablation" / "verify_run11.py"),
    ("Run13 (Joint (F,c) Full O(N) Tree BnB)", ROOT / "runs" / "13_v4_joint_fc_cert" / "verify_run13.py"),
    ("Run14 (Equal-NFE, Hotspot & Gain-Noise)", ROOT / "runs" / "14_v4_fair_baselines_and_noise" / "verify_run14.py"),
    ("Run15 (FEM 5-Metric, Hertz64 & Regimes)", ROOT / "runs" / "15_v4_fem_audit_and_hertz" / "verify_run15.py"),
]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 80)
    print("P59 v4.2 — Unified Zero-Dependency Verification Suite (`verify_all.py`)")
    print("=" * 80)
    all_ok = True

    for label, script in VERIFIERS:
        t1 = time.perf_counter()
        res = subprocess.run([sys.executable, str(script)], capture_output=True, text=True)
        dt = time.perf_counter() - t1
        ok = res.returncode == 0
        all_ok = all_ok and ok
        print(f"[{'PASS' if ok else 'FAIL'}] {label:<44} | {dt:5.2f}s | {script.relative_to(ROOT).as_posix()}")
        if not ok:
            print(res.stdout)
            print(res.stderr)

    data = json.loads(MANIFEST.read_text(encoding="utf-8"))
    n_ok = 0
    for entry in data["files"]:
        p = ROOT / entry["path"]
        ok = p.exists() and _sha256(p) == entry["sha256"]
        if ok:
            n_ok += 1
        else:
            all_ok = False
            print(f"[FAIL] SHA-256 mismatch or missing: {entry['path']}")

    print(f"[{'PASS' if n_ok == data['n_files'] else 'FAIL'}] SHA-256 Freeze Manifest v4.2: {n_ok}/{data['n_files']} exact match")
    print("-" * 80)
    print(f"OVERALL P59 v4.2 AUDIT: {'ALL PASS' if all_ok else 'FAILED'} ({time.perf_counter() - t0:.2f}s)")
    print("=" * 80)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
