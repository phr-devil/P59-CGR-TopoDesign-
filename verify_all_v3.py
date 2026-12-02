"""One-click zero-dependency exact rational verification entrypoint for P59 v3.0.

Strictly Python standard library (`fractions`, `hashlib`, `json`, `pathlib`,
`subprocess`, `sys`, `time`). Zero third-party packages required.

Performs two independent audit stages:
  1. Reads `artifacts/FREEZE_MANIFEST_v3.json` and verifies SHA-256 digests for
     all 27 v3.0 frozen deliverables (THEORY_FREEZE_v3.0, Run09-Run12 scripts,
     JSON results, audit reports, and fig1_v3..fig5_v3 PDF + 300 DPI PNG).
  2. Executes all 4 v3.0 exact rational verifier scripts (Run09 -> Run12) in
     isolated subprocesses and confirms exit code 0 for every suite.

Exits with status 0 iff all 27 SHA-256 checks and all 4 verifiers PASS.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MANIFEST_PATH = ROOT / "artifacts" / "FREEZE_MANIFEST_v3.json"

VERIFIERS_V3: list[tuple[str, str]] = [
    ("Run09 (FEM Physics & Local Cert)", "runs/09_v3_fem_physics/verify_run09.py"),
    ("Run10 (Min-Spacing & Cont. BnB)", "runs/10_v3_continuous_bnb/verify_run10.py"),
    ("Run11 (Emergence Ablation 5-Seed)", "runs/11_v3_emergence_ablation/verify_run11.py"),
    ("Run12 (6 Strong Baselines Matrix)", "runs/12_v3_strong_baselines/verify_run12.py"),
]


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "matplotlib", "sympy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_all_v3.py: {loaded}")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    _assert_zero_third_party()
    t0 = time.perf_counter()

    print("=" * 78)
    print("P59 v3.0 — One-Click Zero-Dependency Exact Verification Suite (verify_all_v3.py)")
    print("=" * 78)

    # Stage 1: SHA-256 integrity audit
    print("\n[Stage 1/2] SHA-256 Frozen Asset Integrity (artifacts/FREEZE_MANIFEST_v3.json):")
    if not MANIFEST_PATH.exists():
        print(f"  [FAIL] Manifest missing: {MANIFEST_PATH}")
        return 1

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    entries = manifest.get("files", [])
    sha_pass = 0
    sha_failures: list[str] = []
    for entry in entries:
        rel_path = entry["path"]
        target = ROOT / rel_path
        if not target.exists():
            sha_failures.append(f"MISSING: {rel_path}")
            continue
        if _sha256(target) == entry["sha256"]:
            sha_pass += 1
        else:
            sha_failures.append(f"MISMATCH: {rel_path}")

    if sha_failures:
        for msg in sha_failures:
            print(f"  [FAIL] {msg}")
    else:
        print(f"  [PASS] All {sha_pass}/{len(entries)} v3.0 frozen files match SHA-256 checksums exactly.")

    # Stage 2: Execute Run09 -> Run12 exact rational verifiers
    print("\n[Stage 2/2] Exact Rational Verifiers (Run09 -> Run12):")
    v_pass = 0
    for label, rel_script in VERIFIERS_V3:
        ts = time.perf_counter()
        proc = subprocess.run(
            [sys.executable, str(ROOT / rel_script)],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
        )
        dt = time.perf_counter() - ts
        ok = proc.returncode == 0
        if ok:
            v_pass += 1
        print(f"  [{'PASS' if ok else 'FAIL':<4}] {label:<36} | {dt:5.2f}s | {rel_script}")
        if not ok:
            for line in (proc.stdout + "\n" + proc.stderr).strip().splitlines()[-8:]:
                print(f"         {line}")

    _assert_zero_third_party()
    elapsed = time.perf_counter() - t0
    all_ok = (sha_pass == len(entries) and len(entries) > 0 and v_pass == len(VERIFIERS_V3))

    print("\n" + "=" * 78)
    print(f"SHA-256   : {sha_pass}/{len(entries)} PASS")
    print(f"VERIFIERS : {v_pass}/{len(VERIFIERS_V3)} PASS")
    print(f"ELAPSED   : {elapsed:.2f}s")
    print(f"DEPS      : none (pure Python stdlib)")
    print(f"OVERALL   : {'ALL PASS (EXACT VERIFIED)' if all_ok else 'FAIL'}")
    print("=" * 78)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
