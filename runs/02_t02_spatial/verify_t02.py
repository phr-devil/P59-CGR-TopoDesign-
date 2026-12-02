"""Run02: Pure stdlib `fractions.Fraction` verifier for T02 / T-R1.1 & T-R2.

Zero third-party dependencies (no NumPy/SciPy) and zero floating-point tolerances.
Verifies directly against `theory/T02_handoff.md`:
  1. Same-aperture contract invariants (N=6, nodes in [-1,1]^2, budget B=6).
  2. T-R1.1 high-load saturation separation: UG-U linf=0 (COLLISION) vs BIO-H linf=23/148 > 1/25 (SEPARATED).
  3. Core region boundary: ||c||_2 <= 1/4 => d^2(c1, c2) <= 1/4 < 1.
  4. Corner negative result: F=1/2, c=(7/4, 7/4) => UG-6 node (1,1) signal == 4/17.
  5. T-R2 kernel perturbation propagation bound: delta_eff == 13/150, 2*delta_eff == 13/75.
Outputs `runs/02_t02_spatial/t02_report.json`.
"""

from __future__ import annotations

import datetime
import json
import re
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Sequence

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.schemas import to_rational_str

T02_PATH = ROOT / "theory" / "T02_handoff.md"
OUT_JSON = Path(__file__).resolve().parent / "t02_report.json"

Point = tuple[Fraction, Fraction]


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "sympy", "cvxpy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_t02.py: {loaded}")


def load_t02_contract() -> dict[str, Any]:
    text = T02_PATH.read_text(encoding="utf-8")
    m = re.search(r"```json\s*(\{.*?\})\s*```", text, re.DOTALL)
    if not m:
        raise RuntimeError(f"No JSON contract block found in {T02_PATH}")
    return json.loads(m.group(1))


def d2_q(a: Point, b: Point) -> Fraction:
    """Exact squared Euclidean distance in Q^2."""
    dx = a[0] - b[0]
    dy = a[1] - b[1]
    return dx * dx + dy * dy


def kernel_q(x_i: Point, c: Point, sigma: Fraction = Fraction(1)) -> Fraction:
    """Exact rational Lorentzian kernel K(x_i, c) = 1 / (1 + ||x_i - c||^2 / sigma^2)."""
    return Fraction(1, 1) / (Fraction(1, 1) + d2_q(x_i, c) / (sigma * sigma))


def signal_q(nodes: Sequence[Point], F: Fraction, c: Point, sigma: Fraction = Fraction(1)) -> list[Fraction]:
    return [F * kernel_q(xi, c, sigma) for xi in nodes]


def obs_q(
    nodes: Sequence[Point],
    thresholds: Sequence[Fraction],
    F: Fraction,
    c: Point,
    sigma: Fraction = Fraction(1),
) -> list[Fraction]:
    one = Fraction(1)
    return [min(one, s / t) for s, t in zip(signal_q(nodes, F, c, sigma), thresholds)]


def linf_q(u: Sequence[Fraction], v: Sequence[Fraction]) -> Fraction:
    return max(abs(a - b) for a, b in zip(u, v))


def main() -> int:
    _assert_zero_third_party()
    c = load_t02_contract()

    sigma = Fraction(c["sigma"])
    two_delta = Fraction(c["two_delta"])
    two_tau_c_sq = Fraction(c["two_tau_c_sq"])
    budget = Fraction(c["budget"])

    layouts: dict[str, list[Point]] = {
        name: [(Fraction(x), Fraction(y)) for x, y in pts]
        for name, pts in c["layouts"].items()
    }
    thresholds: dict[str, list[Fraction]] = {
        name: [Fraction(v) for v in vals]
        for name, vals in c["thresholds"].items()
    }

    # 1. Contract invariants: N=6, nodes in [-1, 1]^2, budget == 6
    aperture_ok = all(
        len(pts) == int(c["n_sensors"])
        and all(Fraction(-1) <= x <= Fraction(1) and Fraction(-1) <= y <= Fraction(1) for x, y in pts)
        for pts in layouts.values()
    )
    budget_ok = all(
        len(t) == int(c["n_sensors"]) and sum(t, Fraction(0)) == budget
        for t in thresholds.values()
    )

    # 2. T-R1.1 High-load saturation separation
    hl = c["high_load_tr11"]
    F_hl = Fraction(hl["F"])
    c_A: Point = (Fraction(hl["c_A"][0]), Fraction(hl["c_A"][1]))
    c_B: Point = (Fraction(hl["c_B"][0]), Fraction(hl["c_B"][1]))
    d2_AB = d2_q(c_A, c_B)

    y_ug_A = obs_q(layouts["UG-6"], thresholds["UG-U"], F_hl, c_A, sigma)
    y_ug_B = obs_q(layouts["UG-6"], thresholds["UG-U"], F_hl, c_B, sigma)
    linf_ug = linf_q(y_ug_A, y_ug_B)

    y_bioh_A = obs_q(layouts["BIO-6"], thresholds["BIO-H"], F_hl, c_A, sigma)
    y_bioh_B = obs_q(layouts["BIO-6"], thresholds["BIO-H"], F_hl, c_B, sigma)
    linf_bioh = linf_q(y_bioh_A, y_bioh_B)

    # Diagnostic check for BIO-U and BIO-H-orig on the same pair
    linf_biou = linf_q(
        obs_q(layouts["BIO-6"], thresholds["BIO-U"], F_hl, c_A, sigma),
        obs_q(layouts["BIO-6"], thresholds["BIO-U"], F_hl, c_B, sigma),
    )
    linf_bioh_orig = linf_q(
        obs_q(layouts["BIO-6"], thresholds["BIO-H-orig"], F_hl, c_A, sigma),
        obs_q(layouts["BIO-6"], thresholds["BIO-H-orig"], F_hl, c_B, sigma),
    )

    tr11_ok = (
        d2_AB == Fraction(hl["expected_d2"])
        and d2_AB > two_tau_c_sq
        and all(v == Fraction(1) for v in y_ug_A)
        and all(v == Fraction(1) for v in y_ug_B)
        and linf_ug == Fraction(hl["expected_ug_u_linf"])
        and linf_ug <= two_delta
        and y_bioh_A[1] == Fraction(hl["expected_bio_h_node1_A"])
        and y_bioh_B[1] == Fraction(hl["expected_bio_h_node1_B"])
        and linf_bioh == Fraction(hl["expected_bio_h_linf"])
        and linf_bioh > two_delta
    )

    # 3. Core region boundary: ||c||_2 <= 1/4 => d^2(c1, c2) <= (1/4 + 1/4)^2 = 1/4 < 1
    r_core = Fraction(c["core_region"]["radius"])
    r_core_sq = Fraction(c["core_region"]["radius_sq"])
    max_core_d2 = (Fraction(2) * r_core) ** 2
    # Exhaustive rational sample grid inside disk x^2 + y^2 <= 1/16 (step 1/16)
    grid_vals = [Fraction(k, 16) for k in range(-4, 5)]
    disk_pts = [(x, y) for x in grid_vals for y in grid_vals if x * x + y * y <= r_core_sq]
    sampled_max_d2 = max(d2_q(p, q) for p in disk_pts for q in disk_pts)
    core_ok = (
        r_core * r_core == r_core_sq
        and max_core_d2 == Fraction(c["core_region"]["max_pair_d2"])
        and max_core_d2 < two_tau_c_sq
        and sampled_max_d2 == max_core_d2
    )

    # 4. Corner negative result: F=1/2, c=(7/4, 7/4) -> UG-6 node (1,1) signal == 4/17
    cn = c["corner_negative"]
    F_cn = Fraction(cn["F"])
    c_cn: Point = (Fraction(cn["c"][0]), Fraction(cn["c"][1]))
    idx_cn = int(cn["ug6_corner_node_index"])
    s_ug_cn = signal_q(layouts["UG-6"], F_cn, c_cn, sigma)
    s_bio_cn = signal_q(layouts["BIO-6"], F_cn, c_cn, sigma)
    corner_ok = (
        layouts["UG-6"][idx_cn] == (Fraction(cn["ug6_corner_node"][0]), Fraction(cn["ug6_corner_node"][1]))
        and s_ug_cn[idx_cn] == Fraction(cn["expected_signal"])
    )

    # 5. T-R2 Kernel perturbation propagation bound
    kp = c["kernel_perturbation_tr2"]
    delta_eff = Fraction(kp["delta"]) + Fraction(kp["F_max"]) * Fraction(kp["eps_K"]) / Fraction(kp["T_min"])
    two_delta_eff = Fraction(2) * delta_eff
    tr2_ok = (
        delta_eff == Fraction(kp["expected_delta_eff"])
        and two_delta_eff == Fraction(kp["expected_two_delta_eff"])
    )

    all_ok = aperture_ok and budget_ok and tr11_ok and core_ok and corner_ok and tr2_ok
    _assert_zero_third_party()

    report = {
        "contract": c["contract"],
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "overall_pass": all_ok,
        "third_party_modules": [],
        "checks": {
            "aperture_and_budget": {"pass": aperture_ok and budget_ok, "aperture_ok": aperture_ok, "budget_ok": budget_ok},
            "tr11_high_load_separation": {
                "pass": tr11_ok,
                "F": to_rational_str(F_hl),
                "c_A": [to_rational_str(c_A[0]), to_rational_str(c_A[1])],
                "c_B": [to_rational_str(c_B[0]), to_rational_str(c_B[1])],
                "d2_AB": to_rational_str(d2_AB),
                "UG-U": {
                    "obs_A": [to_rational_str(v) for v in y_ug_A],
                    "obs_B": [to_rational_str(v) for v in y_ug_B],
                    "linf": to_rational_str(linf_ug),
                    "status": "COLLISION" if linf_ug <= two_delta else "SEPARATED",
                },
                "BIO-H": {
                    "obs_A": [to_rational_str(v) for v in y_bioh_A],
                    "obs_B": [to_rational_str(v) for v in y_bioh_B],
                    "node1_A": to_rational_str(y_bioh_A[1]),
                    "node1_B": to_rational_str(y_bioh_B[1]),
                    "linf": to_rational_str(linf_bioh),
                    "status": "COLLISION" if linf_bioh <= two_delta else "SEPARATED",
                },
                "diagnostics": {
                    "BIO-U_linf": to_rational_str(linf_biou),
                    "BIO-H-orig_linf": to_rational_str(linf_bioh_orig),
                },
            },
            "core_region": {
                "pass": core_ok,
                "radius": to_rational_str(r_core),
                "radius_sq": to_rational_str(r_core_sq),
                "max_pair_d2": to_rational_str(max_core_d2),
                "sampled_disk_points": len(disk_pts),
                "sampled_max_d2": to_rational_str(sampled_max_d2),
            },
            "corner_negative": {
                "pass": corner_ok,
                "F": to_rational_str(F_cn),
                "c": [to_rational_str(c_cn[0]), to_rational_str(c_cn[1])],
                "ug6_corner_node": [to_rational_str(layouts["UG-6"][idx_cn][0]), to_rational_str(layouts["UG-6"][idx_cn][1])],
                "ug6_corner_signal": to_rational_str(s_ug_cn[idx_cn]),
                "ug6_all_signals": [to_rational_str(v) for v in s_ug_cn],
                "bio6_all_signals": [to_rational_str(v) for v in s_bio_cn],
                "bio6_max_signal": to_rational_str(max(s_bio_cn)),
            },
            "tr2_kernel_perturbation": {
                "pass": tr2_ok,
                "delta_eff": to_rational_str(delta_eff),
                "two_delta_eff": to_rational_str(two_delta_eff),
            },
        },
    }
    OUT_JSON.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")

    print("=" * 76)
    print("P59 Run02 — verify_t02.py Exact Rational Validation (stdlib Fraction only)")
    print("=" * 76)
    print(f"[{'PASS' if (aperture_ok and budget_ok) else 'FAIL'}] Invariants: N=6, aperture [-1,1]^2, budget B=6")
    print(
        f"[{'PASS' if tr11_ok else 'FAIL'}] T-R1.1 High-load (F=5, d2={to_rational_str(d2_AB)}): "
        f"UG-U linf={to_rational_str(linf_ug)} (COLLISION) vs "
        f"BIO-H node1=({to_rational_str(y_bioh_A[1])}, {to_rational_str(y_bioh_B[1])}), "
        f"linf={to_rational_str(linf_bioh)} > 1/25 (SEPARATED)"
    )
    print(
        f"[{'PASS' if core_ok else 'FAIL'}] Core region (||c||<=1/4): "
        f"max d^2={to_rational_str(max_core_d2)} < 1 (sampled {len(disk_pts)} rational pts)"
    )
    print(
        f"[{'PASS' if corner_ok else 'FAIL'}] Corner negative (F=1/2, c=(7/4,7/4)): "
        f"UG-6 (1,1) s={to_rational_str(s_ug_cn[idx_cn])}, BIO-6 max s={to_rational_str(max(s_bio_cn))}"
    )
    print(
        f"[{'PASS' if tr2_ok else 'FAIL'}] T-R2 Kernel perturbation: "
        f"delta_eff={to_rational_str(delta_eff)}, 2*delta_eff={to_rational_str(two_delta_eff)}"
    )
    print(f"\nOVERALL T02/T-R1.1/T-R2: {'ALL 5 CHECKS PASS' if all_ok else 'FAIL'}")
    print(f"Saved report to: {OUT_JSON}")
    print("=" * 76)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
