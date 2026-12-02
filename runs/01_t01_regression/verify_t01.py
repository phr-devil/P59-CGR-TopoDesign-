"""Run01: Independent zero-dependency T01 6-case exact rational verifier.

Strictly Python standard library (`fractions.Fraction`, `json`, `re`, `sys`, `pathlib`)
+ `src/verify_cert.py`. Zero NumPy/SciPy imports, zero floating-point tolerances.
Rebuilds every branch specification directly from `theory/T01_handoff.md` and verifies:
  1. Direct saturating forward model y_i(F) = min(1, F / (3 T_i)) at witness (F1, F2).
  2. Two-sided minimax sandwich optimality (lower bound witness + upper bound dual tree).
  3. Zero-error alignment with frozen theory ground truths: |R_calc - R_theory| == Fraction(0).
  4. For every SEPARATED case: complete Farkas branch-tree infeasibility of (F2 - F1)/2 >= tau.
"""

from __future__ import annotations

import json
import re
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Optional, Sequence

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.schemas import CertStatus, CertificationResult, to_rational_str
from src.verify_cert import verify_minimax_optimality, verify_separated_certificate

T01_PATH = ROOT / "theory" / "T01_handoff.md"
RESULTS_PATH = Path(__file__).resolve().parent / "t01_results.json"
REPORT_PATH = Path(__file__).resolve().parent / "t01_verify_report.txt"


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "sympy", "cvxpy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_t01.py: {loaded}")


def load_t01_contract() -> dict[str, Any]:
    text = T01_PATH.read_text(encoding="utf-8")
    m = re.search(r"```json\s*(\{.*?\})\s*```", text, re.DOTALL)
    if not m:
        raise RuntimeError(f"No JSON contract block found in {T01_PATH}")
    return json.loads(m.group(1))


def rebuild_t01_spec(
    thresholds: Sequence[Fraction],
    kernel_vals: Sequence[Fraction],
    F_min: Fraction,
    F_max: Fraction,
    delta: Fraction,
    *,
    extra_collision_tau: Optional[Fraction] = None,
) -> dict[str, Any]:
    seen: set[tuple[Fraction, Fraction]] = set()
    active_indices: list[int] = []
    for i, (ki, ti) in enumerate(zip(kernel_vals, thresholds)):
        if (ki, ti) not in seen:
            seen.add((ki, ti))
            active_indices.append(i)

    base_A = [["-1", "0"], ["0", "1"], ["1", "-1"]]
    base_b = [to_rational_str(-F_min), to_rational_str(F_max), "0"]
    if extra_collision_tau is not None:
        base_A.append(["1/2", "-1/2"])
        base_b.append(to_rational_str(-extra_collision_tau))

    branches: dict[str, Any] = {}
    two_delta = Fraction(2) * delta
    for i in active_indices:
        S_i = thresholds[i] / kernel_vals[i]
        branches[f"s{i}_f2"] = {
            "split_row": {"a": ["0", "1"], "t": to_rational_str(S_i)},
            "below": {"A_ub": [["-1", "1"]], "b_ub": [to_rational_str(two_delta * S_i)]},
            "above": {"A_ub": [["-1", "0"]], "b_ub": [to_rational_str(-S_i * (Fraction(1) - two_delta))]},
        }
    return {
        "n_vars": 2,
        "free_vars": [],
        "base": {"A_ub": base_A, "b_ub": base_b},
        "branches": branches,
        "objective": ["-1/2", "1/2"],
    }


def obs_t01_exact(
    F: Fraction,
    kernel_vals: Sequence[Fraction],
    thresholds: Sequence[Fraction],
) -> list[Fraction]:
    """Exact saturating observation y_i(F) = min(1, K_i * F / T_i)."""
    one = Fraction(1)
    return [min(one, ki * F / ti) for ki, ti in zip(kernel_vals, thresholds)]


def main() -> int:
    _assert_zero_third_party()
    contract = load_t01_contract()
    results = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))

    # Independently verify K(x_i, 0) = 1 / (1 + ||x_i||^2) == 1/3 for all 4 sensors
    coords = [(Fraction(x), Fraction(y)) for x, y in contract["sensor_coords"]]
    K_vals = [Fraction(1, 1 + x * x + y * y) for x, y in coords]
    assert K_vals == [Fraction(v) for v in contract["kernel_at_origin"]], "Kernel mismatch at origin"

    tau = Fraction(contract["tau_risk"])
    res_by_id = {c["id"]: c for c in results["cases"]}

    lines = [
        "=" * 78,
        "P59 Run01 — verify_t01.py Exact Rational Regression Report (stdlib Fraction only)",
        "=" * 78,
    ]
    all_ok = True

    for ref in contract["cases"]:
        cid = ref["id"]
        cand = res_by_id[cid]
        T_vals = [Fraction(v) for v in contract["profiles"][ref["profile"]]]
        assert sum(T_vals, Fraction(0)) == Fraction(contract["budget"]), f"Budget mismatch in {cid}"

        F_min = Fraction(ref["F_min"])
        F_max = Fraction(ref["F_max"])
        delta = Fraction(ref["delta"])
        R_theory = Fraction(ref["R_star"])
        R_calc = Fraction(cand["computed_R_star"])
        diff = abs(R_calc - R_theory)

        # 1. Direct exact observation check at both computed witness and handoff witness
        w_calc = [Fraction(v) for v in cand["computed_witness"]]
        y1_c = obs_t01_exact(w_calc[0], K_vals, T_vals)
        y2_c = obs_t01_exact(w_calc[1], K_vals, T_vals)
        linf_c = max(abs(a - b) for a, b in zip(y1_c, y2_c))
        direct_witness_ok = (
            F_min <= w_calc[0] <= w_calc[1] <= F_max
            and linf_c <= Fraction(2) * delta
            and (w_calc[1] - w_calc[0]) / 2 == R_calc
        )

        # Also check the handoff's reference witness directly
        w_ref = [Fraction(v) for v in ref["witness"]]
        y1_r = obs_t01_exact(w_ref[0], K_vals, T_vals)
        y2_r = obs_t01_exact(w_ref[1], K_vals, T_vals)
        linf_r = max(abs(a - b) for a, b in zip(y1_r, y2_r))
        ref_witness_ok = (
            F_min <= w_ref[0] <= w_ref[1] <= F_max
            and linf_r <= Fraction(2) * delta
            and (w_ref[1] - w_ref[0]) / 2 == R_theory
        )

        # 2. Two-sided minimax sandwich optimality check via src/verify_cert.py
        mm_spec = rebuild_t01_spec(T_vals, K_vals, F_min, F_max, delta)
        mm_res = verify_minimax_optimality(
            mm_spec, cand["computed_R_star"], cand["computed_witness"], cand["minimax_tree"]
        )
        mm_ok = bool(mm_res["verified"])

        # 3. Decision status & SEPARATED Farkas certificate check
        status_match = cand["computed_cert_status"] == ref["cert_status"]
        farkas_ok = True
        farkas_detail = "N/A (COLLISION)"
        if ref["cert_status"] == "SEPARATED":
            sep_spec = rebuild_t01_spec(T_vals, K_vals, F_min, F_max, delta, extra_collision_tau=tau)
            sep_cert = CertificationResult(
                status=CertStatus.UNRESOLVED,
                dual_certificate=cand["separated_farkas_tree"],
            )
            sep_ver = verify_separated_certificate(sep_spec, sep_cert)
            farkas_ok = bool(sep_ver.status == CertStatus.SEPARATED and sep_ver.exact_verified)
            farkas_detail = (
                f"SEPARATED exact_verified={sep_ver.exact_verified} "
                f"(leaves={sep_ver.verification_log['leaves']}, "
                f"internal={sep_ver.verification_log['internal_nodes']})"
            )

        case_ok = (
            diff == Fraction(0)
            and direct_witness_ok
            and ref_witness_ok
            and mm_ok
            and status_match
            and farkas_ok
        )
        all_ok = all_ok and case_ok
        lines.append(
            f"[{'PASS' if case_ok else 'FAIL'}] {cid:<18} | "
            f"R_th={to_rational_str(R_theory):<7} R_calc={to_rational_str(R_calc):<7} "
            f"diff={to_rational_str(diff)} | {ref['handoff_label']:<8} ({cand['computed_cert_status']:<9}) | "
            f"mm={mm_ok} | {farkas_detail}"
        )

    _assert_zero_third_party()
    lines.append("")
    lines.append(f"OVERALL T01 REGRESSION : {'6/6 PASS (ZERO ERROR)' if all_ok else 'FAIL'}")
    lines.append("Third-party modules    : none (pure Python stdlib fractions.Fraction)")
    lines.append("=" * 78)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
