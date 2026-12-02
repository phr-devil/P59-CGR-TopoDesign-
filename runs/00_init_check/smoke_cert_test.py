"""Run00 Task 4.3: End-to-end synthetic collision certification smoke test.

Verifies the strict compute-vs-verify separation pipeline:
  0. `src.verify_cert` has ZERO third-party dependencies (stdlib only).
  1. Synthetic ghost-collision (`linear_gap`) -> HiGHS candidate (`exact_verified=False`)
     -> exact rational JSON round-trip -> `verify_cert.py` (`COLLISION`, `exact_verified=True`).
  2. 3D FEM kernel ghost-collision (`safe_vs_danger`) -> `verify_cert.py` (`COLLISION`, `exact_verified=True`).
  3. Sub-tolerance (`1e-12`) tampering rejection -> `verify_cert.py` returns `UNRESOLVED` (`exact_verified=False`).
  4. Primal-infeasible instance -> `UNRESOLVED` (`exact_verified=False`) with T01 Farkas dual hook populated
     (NEVER falsely labeled `SEPARATED`).
"""

from __future__ import annotations

import datetime
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.collision_cert import find_collision_candidate
from src.elastic_kernel import build_kernel_matrix
from src.schemas import (
    CertStatus,
    CertificationResult,
    KernelSpec,
    TaskRiskSpec,
    matrix_to_rational_strings,
    to_rational_str,
    vector_to_rational_strings,
)
from src.verify_cert import verify_collision_certificate


def test_zero_third_party_deps() -> str:
    """Confirm importing `src.verify_cert` pulls in zero third-party packages."""
    code = (
        "import sys\n"
        f"sys.path.insert(0, {str(ROOT)!r})\n"
        "import src.verify_cert\n"
        "forbidden = ['numpy', 'scipy', 'torch', 'skfem', 'sympy', 'cvxpy', 'pulp']\n"
        "loaded = [m for m in forbidden if m in sys.modules]\n"
        "assert not loaded, f'Forbidden third-party imports in verify_cert: {loaded}'\n"
        "print('OK: zero third-party modules loaded')\n"
    )
    out = subprocess.check_output([sys.executable, "-c", code], text=True).strip()
    assert "OK:" in out, f"Unexpected subprocess output: {out}"
    return out


def test_synthetic_ghost_collision_linear_gap() -> dict:
    """Synthetic rank-deficient kernel with an exact ghost collision."""
    # Two coarse sensors observing 4 load sites:
    # Sensor 0 = 0.5*p0 + 0.5*p1 + 0.1*p2 + 0.1*p3
    # Sensor 1 = 0.1*p0 + 0.1*p1 + 0.5*p2 + 0.5*p3
    # Sites (0, 1) are indistinguishable to both sensors, yet risk weights separate site 0 vs site 1.
    K_exact_strs = [
        ["1/2", "1/2", "1/10", "1/10"],
        ["1/10", "1/10", "1/2", "1/2"],
    ]
    K_float = np.array([[float(Fraction(s)) for s in row] for row in K_exact_strs], dtype=np.float64)
    kappa_strs = ["1/20", "1/10"]
    kappa_float = np.array([float(Fraction(s)) for s in kappa_strs], dtype=np.float64)
    eps_str = "1/100"
    eps_float = float(Fraction(eps_str))

    risk_spec = TaskRiskSpec.from_numeric(
        mode="linear_gap",
        risk_weights=[1, 0, 0, 0],  # site 0 carries critical load, site 1 does not
        total_load_min="1",
        total_load_max="1",
        risk_margin="1/2",
        description="Synthetic nullspace ghost collision between load sites 0 and 1",
    )

    candidate = find_collision_candidate(K_float, kappa_float, eps_float, risk_spec)
    assert candidate.exact_verified is False, "Candidate solver must NEVER set exact_verified=True"
    assert candidate.status == CertStatus.UNRESOLVED, "Unverified candidate status must remain UNRESOLVED"
    assert candidate.candidate_status == CertStatus.COLLISION, "Expected COLLISION candidate"

    # Verify lossless JSON round-trip of exact rational strings
    roundtripped = CertificationResult.from_json(candidate.to_json())
    assert roundtripped.p1_rational == candidate.p1_rational
    assert roundtripped.p2_rational == candidate.p2_rational

    # Independent zero-dependency exact verification
    verified = verify_collision_certificate(
        K_rational=K_exact_strs,
        kappa_rational=kappa_strs,
        epsilon_rational=eps_str,
        risk_spec=risk_spec,
        candidate=roundtripped,
    )
    assert verified.status == CertStatus.COLLISION, f"Expected COLLISION, got {verified}"
    assert verified.exact_verified is True, f"Expected exact_verified=True, got {verified}"
    assert verified.verification_log["all_checks_passed"] is True

    return {
        "p1": verified.p1_rational,
        "p2": verified.p2_rational,
        "metrics": verified.verification_log["exact_metrics"],
    }


def test_fem3d_ghost_collision_safe_vs_danger() -> dict:
    """End-to-end collision certification on a 3D FEM kernel (`safe_vs_danger`)."""
    spec = KernelSpec(
        kernel_type="fem_3d",
        domain_size=(0.04, 0.04),
        thickness=0.005,
        youngs_modulus=1.0e5,
        poissons_ratio=0.45,
        load_grid=(3, 3),  # 9 load sites
        sensor_grid=(2, 2),  # 4 coarse sensors -> underdetermined
        mesh_nx=4,
        mesh_ny=4,
        mesh_nz=2,
        observable="uz",
    )
    K_float = build_kernel_matrix(spec)
    K_rat = matrix_to_rational_strings(K_float.tolist())

    m, n = K_float.shape
    kappa_float = np.linspace(1e-5, 4e-5, m)
    kappa_rat = vector_to_rational_strings(kappa_float.tolist())
    # Set noise bound relative to kernel scale
    eps_float = float(0.05 * np.max(np.abs(K_float)))
    eps_rat = to_rational_str(eps_float)

    # Center site (index 4 in 3x3 grid) is the danger zone
    c_weights = [0] * n
    c_weights[4] = 1
    risk_spec = TaskRiskSpec.from_numeric(
        mode="safe_vs_danger",
        risk_weights=c_weights,
        total_load_min="1",
        total_load_max="1",
        safe_upper="1/10",
        danger_lower="6/10",
        description="3D FEM underdetermined array: safe periphery vs dangerous center load",
    )

    candidate = find_collision_candidate(K_float, kappa_float, eps_float, risk_spec)
    assert candidate.exact_verified is False
    assert candidate.candidate_status == CertStatus.COLLISION

    verified = verify_collision_certificate(
        K_rational=K_rat,
        kappa_rational=kappa_rat,
        epsilon_rational=eps_rat,
        risk_spec=risk_spec,
        candidate=candidate,
    )
    assert verified.status == CertStatus.COLLISION
    assert verified.exact_verified is True
    return {
        "kernel_shape": list(K_float.shape),
        "eps": eps_rat,
        "metrics": verified.verification_log["exact_metrics"],
    }


def test_tampered_witness_rejected() -> dict:
    """A witness violating |K p1 - K p2|_inf <= 2*eps by 1e-12 MUST be rejected."""
    K_exact_strs = [["1", "0"], ["0", "1"]]
    kappa_strs = ["0", "0"]
    eps_str = "1/10"  # 2*eps = 1/5 = 0.2
    risk_spec = TaskRiskSpec.from_numeric(
        mode="linear_gap",
        risk_weights=[1, 0],
        total_load_min="1",
        total_load_max="1",
        risk_margin="1/5",
    )
    # p1 - p2 = [1/5 + 1/10^12, -(1/5 + 1/10^12)] -> |K(p1-p2)|_inf = 1/5 + 10^-12 > 2*eps
    tiny = Fraction(1, 10**12)
    p1 = [Fraction(3, 5) + tiny, Fraction(2, 5) - tiny]
    p2 = [Fraction(2, 5), Fraction(3, 5)]
    tampered = CertificationResult(
        status=CertStatus.UNRESOLVED,
        exact_verified=False,
        candidate_status=CertStatus.COLLISION,
        p1_rational=vector_to_rational_strings(p1),
        p2_rational=vector_to_rational_strings(p2),
        epsilon_rational=eps_str,
        kappa_rational=kappa_strs,
    )
    out = verify_collision_certificate(K_exact_strs, kappa_strs, eps_str, risk_spec, tampered)
    assert out.status == CertStatus.UNRESOLVED, f"Tampered witness was NOT rejected: {out}"
    assert out.exact_verified is False
    assert out.verification_log["checks"]["obs_indistinguishable_linf_le_2eps"] is False
    return out.verification_log["checks"]


def test_infeasible_abstains_with_dual_hook() -> dict:
    """Infeasible instance MUST abstain as UNRESOLVED and populate T01 Farkas dual hook."""
    K_exact_strs = [["1", "0"], ["0", "1"]]
    K_float = np.eye(2, dtype=np.float64)
    kappa_strs = ["0", "0"]
    kappa_float = np.zeros(2, dtype=np.float64)
    eps_str = "1/100"  # 2*eps = 0.02
    eps_float = float(Fraction(eps_str))
    risk_spec = TaskRiskSpec.from_numeric(
        mode="linear_gap",
        risk_weights=[1, 0],
        total_load_min="1",
        total_load_max="1",
        risk_margin="1/2",  # impossible since |p1[0] - p2[0]| <= 0.02 < 0.5
    )

    candidate = find_collision_candidate(K_float, kappa_float, eps_float, risk_spec)
    assert candidate.status == CertStatus.UNRESOLVED
    assert candidate.candidate_status == CertStatus.UNRESOLVED
    assert candidate.exact_verified is False
    assert candidate.dual_multipliers_rational is not None
    assert "ineq_farkas_y" in candidate.dual_multipliers_rational

    verified = verify_collision_certificate(
        K_rational=K_exact_strs,
        kappa_rational=kappa_strs,
        epsilon_rational=eps_str,
        risk_spec=risk_spec,
        candidate=candidate,
    )
    assert verified.status == CertStatus.UNRESOLVED
    assert verified.exact_verified is False
    return {
        "status": verified.status.value,
        "exact_verified": verified.exact_verified,
        "dual_hook_keys": list(verified.dual_multipliers_rational.keys())
        if verified.dual_multipliers_rational
        else [],
        "phase1_min_slack": verified.solver_info.get("farkas_dual_hook", {}).get(
            "phase1_min_slack"
        ),
    }


def main() -> None:
    now = datetime.datetime.now().isoformat(timespec="seconds")
    lines = [
        "=" * 72,
        "P59 Run00 Collision Certification Smoke Test Report",
        f"Timestamp: {now}",
        "=" * 72,
    ]

    r0 = test_zero_third_party_deps()
    lines.append(f"\n[Test 0] verify_cert.py zero third-party deps : PASS ({r0})")

    r1 = test_synthetic_ghost_collision_linear_gap()
    lines.append("\n[Test 1] Synthetic ghost collision (linear_gap) -> exact_verified=True : PASS")
    lines.append(f"  p1              : {r1['p1']}")
    lines.append(f"  p2              : {r1['p2']}")
    lines.append(f"  max_obs_diff    : {r1['metrics']['max_obs_diff_linf']} (<= 2*eps={r1['metrics']['allowed_2eps']})")
    lines.append(f"  risk            : {r1['metrics']['risk']}")

    r2 = test_fem3d_ghost_collision_safe_vs_danger()
    lines.append("\n[Test 2] 3D FEM kernel ghost collision (safe_vs_danger) -> exact_verified=True : PASS")
    lines.append(f"  kernel_shape    : {r2['kernel_shape']}")
    lines.append(f"  max_obs_diff    : {r2['metrics']['max_obs_diff_linf']} (<= 2*eps={r2['metrics']['allowed_2eps']})")
    lines.append(f"  risk            : {r2['metrics']['risk']}")

    r3 = test_tampered_witness_rejected()
    lines.append("\n[Test 3] Sub-tolerance (1e-12) tampered witness rejected -> UNRESOLVED : PASS")
    lines.append(f"  checks          : {r3}")

    r4 = test_infeasible_abstains_with_dual_hook()
    lines.append("\n[Test 4] Infeasible instance safe abstention + T01 Farkas dual hook : PASS")
    lines.append(f"  result          : {r4}")

    lines.append("\nOVERALL STATUS: ALL 5 TESTS PASSED")
    lines.append("=" * 72)

    report = "\n".join(lines) + "\n"
    out_path = Path(__file__).resolve().parent / "smoke_cert_report.txt"
    out_path.write_text(report, encoding="utf-8")
    print(report)
    print(f"Saved report to: {out_path}")


if __name__ == "__main__":
    main()
