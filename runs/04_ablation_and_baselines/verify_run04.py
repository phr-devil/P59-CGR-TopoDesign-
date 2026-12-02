"""Batch 2 (Run04): Zero-dependency exact rational verifier (`fractions.Fraction` only).

Strictly Python standard library (`fractions.Fraction`, `json`, `sys`, `pathlib`).
Zero NumPy/SciPy imports and zero floating-point tolerances.
Independently verifies `runs/04_ablation_and_baselines/run04_results.json`:
  1. Three-same constraints across all 5 configs (UG-U, UG-H, BIO-U, BIO-H, B1-Dopt):
     N == 6, all coordinates in [-1, 1]^2, exact threshold budget sum(T_i) == 6.
  2. Analytical hard-saturation adversarial breakdown:
     d^2(c_A, c_B) > 1, linf(B1-Dopt) <= 1/25 (COLLISION), linf(BIO-H) > 1/25 (SEPARATED).
  3. 3D FEM 5-level H/pitch sweep:
     - Force-balance error < 1e-10 at all 5 thickness levels;
     - T-R2 exact rational bound delta_eff == delta + F_max * eps_K / T_min and
       empirical_max_obs_diff <= delta_eff - delta at all 5 thickness levels;
     - Exact Fraction verification of every recorded 3D FEM B1-Dopt vs BIO-H breakdown witness.
Outputs `runs/04_ablation_and_baselines/run04_verify_report.txt`.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path
from typing import Sequence

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.schemas import to_rational_str

RESULTS_PATH = Path(__file__).resolve().parent / "run04_results.json"
REPORT_PATH = Path(__file__).resolve().parent / "run04_verify_report.txt"

Point = tuple[Fraction, Fraction]
TWO_DELTA = Fraction(1, 25)
ONE = Fraction(1)


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "sympy", "cvxpy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_run04.py: {loaded}")


def _d2(a: Point, b: Point) -> Fraction:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def _obs_lorentz(nodes: Sequence[Point], thr: Sequence[Fraction], F: Fraction, c: Point) -> list[Fraction]:
    return [min(ONE, F / ((ONE + _d2(xi, c)) * ti)) for xi, ti in zip(nodes, thr)]


def _linf(u: Sequence[Fraction], v: Sequence[Fraction]) -> Fraction:
    return max(abs(a - b) for a, b in zip(u, v))


def main() -> int:
    _assert_zero_third_party()
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))

    lines = [
        "=" * 78,
        "P59 Batch 2 (Run04) — verify_run04.py Exact Rational Audit (stdlib Fraction only)",
        "=" * 78,
    ]
    all_ok = True

    # 1. Three-same constraints across all 5 configs
    required = ("UG-U", "UG-H", "BIO-U", "BIO-H", "B1-Dopt")
    nodes_by_name: dict[str, list[Point]] = {}
    thr_by_name: dict[str, list[Fraction]] = {}
    configs_ok = True
    for name in required:
        cfg = data["configs"][name]
        pts = [(Fraction(x), Fraction(y)) for x, y in cfg["coords"]]
        thr = [Fraction(t) for t in cfg["thresholds"]]
        nodes_by_name[name] = pts
        thr_by_name[name] = thr
        n_ok = len(pts) == 6 and len(thr) == 6
        box_ok = all(Fraction(-1) <= x <= ONE and Fraction(-1) <= y <= ONE for x, y in pts)
        bud_ok = sum(thr, Fraction(0)) == Fraction(6) and all(t > 0 for t in thr)
        ok = n_ok and box_ok and bud_ok
        configs_ok = configs_ok and ok
        lines.append(
            f"[{'PASS' if ok else 'FAIL'}] Config {name:<8} | N={len(pts)}, "
            f"in_[-1,1]^2={box_ok}, sum(T)={to_rational_str(sum(thr, Fraction(0)))}"
        )
    all_ok = all_ok and configs_ok

    # 2. Analytical hard-saturation adversarial breakdown (canonical F=5 + min-force witness)
    ana = data["analytical_b1_audit"]
    for label, w_block, is_canon in [
        ("Canonical F=5 witness", ana["canonical_witness_F5"], True),
        ("Min-force breakdown witness", ana["min_force_breakdown_witness"], False),
    ]:
        if w_block is None:
            lines.append(f"[FAIL] {label}: missing")
            all_ok = False
            continue
        F = Fraction(w_block["F"])
        cA: Point = (Fraction(w_block["c_A"][0]), Fraction(w_block["c_A"][1]))
        cB: Point = (Fraction(w_block["c_B"][0]), Fraction(w_block["c_B"][1]))
        d2 = _d2(cA, cB)
        l_b1 = _linf(
            _obs_lorentz(nodes_by_name["B1-Dopt"], thr_by_name["B1-Dopt"], F, cA),
            _obs_lorentz(nodes_by_name["B1-Dopt"], thr_by_name["B1-Dopt"], F, cB),
        )
        l_bh = _linf(
            _obs_lorentz(nodes_by_name["BIO-H"], thr_by_name["BIO-H"], F, cA),
            _obs_lorentz(nodes_by_name["BIO-H"], thr_by_name["BIO-H"], F, cB),
        )
        ok = d2 > ONE and l_b1 <= TWO_DELTA and l_bh > TWO_DELTA
        if is_canon:
            ok = ok and (d2 == Fraction(36, 25)) and (l_b1 == Fraction(0)) and (l_bh == Fraction(23, 148))
        all_ok = all_ok and ok
        lines.append(
            f"[{'PASS' if ok else 'FAIL'}] {label:<28} | F={to_rational_str(F)}, d2={to_rational_str(d2)} > 1 | "
            f"B1-Dopt linf={to_rational_str(l_b1)} <= 1/25 (COLLISION) vs "
            f"BIO-H linf={to_rational_str(l_bh)} > 1/25 (SEPARATED)"
        )

    # 3. 3D FEM 5-level H/pitch sweep: force balance, T-R2 delta_eff exact inequality, & FEM witnesses
    sweep = data["fem_5level_sweep"]
    sweep_len_ok = len(sweep) == 5
    all_ok = all_ok and sweep_len_ok
    fem_witness_verified_count = 0
    lines.append("\n[3D FEM 5-Level H/pitch Audit]")
    for rec in sweep:
        hp = rec["H_over_pitch"]
        bal_ok = bool(rec["force_balance"]["passed"]) and (
            Fraction(str(rec["force_balance"]["rel_err_z"])) < Fraction(1, 10**10)
        )

        # Exact T-R2 bound check in pure Fraction
        tr2 = rec["tr2_delta_eff_audit"]
        delta = Fraction(tr2["delta"])
        F_max = Fraction(tr2["F_max"])
        T_min = Fraction(tr2["T_min"])
        eps_K = Fraction(tr2["eps_K_upper_rational"])
        delta_eff_calc = delta + F_max * eps_K / T_min
        delta_eff_rep = Fraction(tr2["delta_eff_rational"])
        two_delta_eff_rep = Fraction(tr2["two_delta_eff_rational"])
        emp_err = Fraction(tr2["empirical_max_obs_diff_rational"])
        tr2_ok = (
            delta_eff_calc == delta_eff_rep
            and Fraction(2) * delta_eff_calc == two_delta_eff_rep
            and emp_err <= (delta_eff_calc - delta)
        )

        # Optional 3D FEM hard-saturation witness exact Fraction check
        fw = rec["fem_b1_breakdown_witness"]
        fw_str = "none"
        fw_ok = True
        if fw is not None:
            F_fw = Fraction(fw["F"])
            d2_fw = _d2(
                (Fraction(fw["c_A"][0]), Fraction(fw["c_A"][1])),
                (Fraction(fw["c_B"][0]), Fraction(fw["c_B"][1])),
            )
            yA_b1 = [min(ONE, F_fw * Fraction(k) / t) for k, t in zip(fw["K_fem_B1_A"], thr_by_name["B1-Dopt"])]
            yB_b1 = [min(ONE, F_fw * Fraction(k) / t) for k, t in zip(fw["K_fem_B1_B"], thr_by_name["B1-Dopt"])]
            yA_bh = [min(ONE, F_fw * Fraction(k) / t) for k, t in zip(fw["K_fem_BIOH_A"], thr_by_name["BIO-H"])]
            yB_bh = [min(ONE, F_fw * Fraction(k) / t) for k, t in zip(fw["K_fem_BIOH_B"], thr_by_name["BIO-H"])]
            l_b1 = _linf(yA_b1, yB_b1)
            l_bh = _linf(yA_bh, yB_bh)
            fw_ok = (
                d2_fw > ONE
                and l_b1 <= TWO_DELTA
                and l_bh > TWO_DELTA
                and l_b1 == Fraction(fw["B1_linf"])
                and l_bh == Fraction(fw["BIOH_linf"])
            )
            if fw_ok:
                fem_witness_verified_count += 1
            fw_str = f"F={fw['F']}, B1={to_rational_str(l_b1)}<=1/25 < BIOH={to_rational_str(l_bh)}"

        lvl_ok = bal_ok and tr2_ok and fw_ok
        all_ok = all_ok and lvl_ok
        lines.append(
            f"[{'PASS' if lvl_ok else 'FAIL'}] H/p={hp:>3} | bal={rec['force_balance']['rel_err_z']:.2e} | "
            f"delta_eff={to_rational_str(delta_eff_calc)} (emp_err={to_rational_str(emp_err)} <= "
            f"{to_rational_str(delta_eff_calc - delta)}) | FEM_witness: {fw_str}"
        )

    # Require at least one verified 3D FEM breakdown witness across the sweep
    all_ok = all_ok and (fem_witness_verified_count >= 1)
    _assert_zero_third_party()

    lines.append("")
    lines.append(f"Verified 3D FEM B1-Dopt breakdown levels : {fem_witness_verified_count}/5")
    lines.append(f"OVERALL RUN04 AUDIT                      : {'ALL PASS (EXACT VERIFIED)' if all_ok else 'FAIL'}")
    lines.append("Third-party modules                      : none (pure Python stdlib fractions.Fraction)")
    lines.append("=" * 78)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
