"""One-click zero-dependency exact rational verification entrypoint for P59 v2.0.

Strictly Python standard library (`fractions`, `hashlib`, `json`, `pathlib`,
`subprocess`, `sys`, `time`). Zero third-party packages required.

Performs two independent audit stages (idempotent and read-only on frozen files):
  1. Reads `artifacts/FREEZE_MANIFEST.json` and recomputes SHA-256 digests for
     all 28 frozen deliverables (theory handoffs, verified JSON results,
     exact audit reports, and publication figures fig1..fig5 PDF + 300 DPI PNG).
  2. Executes all 8 exact rational verifier scripts (Run01-Run08) in isolated
     subprocesses, verifying exit code 0 for every suite while confirming that
     timestamped JSON reports (`t02_report.json`, `t03_report.json`) remain
     mathematically identical to the frozen baseline.

Exits with status 0 iff all 28 SHA-256 checks and all 8 verifiers PASS.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MANIFEST_PATH = ROOT / "artifacts" / "FREEZE_MANIFEST.json"

VERIFIERS: list[tuple[str, str]] = [
    ("Run01 (T01 Minimax & Farkas)", "runs/01_t01_regression/verify_t01.py"),
    ("Run02 (T02 Spatial & T-R2)", "runs/02_t02_spatial/verify_t02.py"),
    ("Run03 (T03 TPD & Counterexamples)", "runs/03_t03_tpd/verify_t03.py"),
    ("Run04 (B1 Breakdown & 3D FEM)", "runs/04_ablation_and_baselines/verify_run04.py"),
    ("Run05 (CGR-TopoDesign N=6)", "runs/05_cgr_topodesign/verify_run05.py"),
    ("Run06 (Soft-Saturation Envelope)", "runs/06_soft_saturation/verify_run06.py"),
    ("Run07 (Hertz Contact & k=1 Fault)", "runs/07_hertz_and_fault/verify_run07.py"),
    ("Run08 (N=16, 36 Bio Emergence)", "runs/08_scale_bio_emergence/verify_run08.py"),
]

# Reports whose standalone verifier embeds a fresh wall-clock timestamp when invoked.
TIMESTAMPED_REPORTS: tuple[str, ...] = (
    "runs/02_t02_spatial/t02_report.json",
    "runs/03_t03_tpd/t03_report.json",
)


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "matplotlib", "sympy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_all.py: {loaded}")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _strip_timestamp(raw_bytes: bytes) -> dict:
    obj = json.loads(raw_bytes.decode("utf-8"))
    obj.pop("timestamp", None)
    return obj


def main() -> int:
    _assert_zero_third_party()
    t0 = time.perf_counter()

    print("=" * 78)
    print("P59 v2.0 — One-Click Zero-Dependency Exact Verification Suite (verify_all.py)")
    print("=" * 78)

    # Stage 1: SHA-256 integrity audit against artifacts/FREEZE_MANIFEST.json
    print("\n[Stage 1/2] SHA-256 Frozen Asset Integrity (artifacts/FREEZE_MANIFEST.json):")
    if not MANIFEST_PATH.exists():
        print(f"  [FAIL] Manifest missing: {MANIFEST_PATH}")
        return 1

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    entries = manifest.get("files", [])
    sha_pass = 0
    sha_failures: list[str] = []
    for entry in entries:
        rel_path = entry["path"]
        expected_sha = entry["sha256"]
        target = ROOT / rel_path
        if not target.exists():
            sha_failures.append(f"MISSING: {rel_path}")
            continue
        actual_sha = _sha256(target)
        if actual_sha == expected_sha:
            sha_pass += 1
        else:
            sha_failures.append(
                f"MISMATCH: {rel_path} (expected {expected_sha[:12]}..., got {actual_sha[:12]}...)"
            )

    if sha_failures:
        for msg in sha_failures:
            print(f"  [FAIL] {msg}")
    else:
        print(f"  [PASS] All {sha_pass}/{len(entries)} frozen files match SHA-256 checksums exactly.")

    # Snapshot frozen timestamped JSON reports so running verifiers remains idempotent
    snapshots: dict[Path, bytes] = {}
    for rel in TIMESTAMPED_REPORTS:
        p = ROOT / rel
        if p.exists():
            snapshots[p] = p.read_bytes()

    # Stage 2: Execute all 8 pure-stdlib exact rational verifiers
    print("\n[Stage 2/2] Exact Rational Verifiers (Run01 -> Run08):")
    verifier_pass = 0
    semantic_match_ok = True
    try:
        for label, rel_script in VERIFIERS:
            script_path = ROOT / rel_script
            if not script_path.exists():
                print(f"  [FAIL] {label:<36} | MISSING: {rel_script}")
                continue
            ts = time.perf_counter()
            proc = subprocess.run(
                [sys.executable, str(script_path)],
                cwd=str(ROOT),
                capture_output=True,
                text=True,
            )
            dt = time.perf_counter() - ts
            ok = proc.returncode == 0
            if ok:
                verifier_pass += 1
            status = "PASS" if ok else f"FAIL (exit={proc.returncode})"
            print(f"  [{status:<4}] {label:<36} | {dt:5.2f}s | {rel_script}")
            if not ok:
                tail = (proc.stdout + "\n" + proc.stderr).strip().splitlines()[-10:]
                for line in tail:
                    print(f"         {line}")

        # Verify mathematical identity of regenerated timestamped reports before restoring frozen bytes
        for p, orig_bytes in snapshots.items():
            if _strip_timestamp(p.read_bytes()) != _strip_timestamp(orig_bytes):
                semantic_match_ok = False
                print(f"  [FAIL] Regenerated content mismatch (excluding timestamp): {p.relative_to(ROOT)}")
    finally:
        for p, orig_bytes in snapshots.items():
            p.write_bytes(orig_bytes)

    _assert_zero_third_party()
    elapsed = time.perf_counter() - t0
    all_ok = (
        sha_pass == len(entries)
        and len(entries) > 0
        and verifier_pass == len(VERIFIERS)
        and semantic_match_ok
    )

    print("\n" + "=" * 78)
    print(f"SHA-256   : {sha_pass}/{len(entries)} PASS")
    print(f"VERIFIERS : {verifier_pass}/{len(VERIFIERS)} PASS")
    print(f"ELAPSED   : {elapsed:.2f}s")
    print(f"DEPS      : none (pure Python stdlib)")
    print(f"OVERALL   : {'ALL PASS (EXACT VERIFIED)' if all_ok else 'FAIL'}")
    print("=" * 78)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
