"""P59 v3.0 (Run12): Zero-dependency exact rational verifier for the 6-baseline
comparison matrix against CGR-16-v3.

Strictly Python stdlib (`fractions.Fraction`, `json`, `sys`, `pathlib`).
Verifies:
  1. All 7 compared methods satisfy strict manufacturable three-same constraints:
     N == 16, coords in [-1, 1]^2, sum(T_i) == 16, min pairwise d^2 >= 1/16.
  2. Exact Fraction recomputation of worst-case hard-saturation witnesses for
     every method, confirming Opt-X+Uniform-T fails (linf <= 1/25) while
     CGR-16-v3 stays strictly separated (> 1/25) across all witnesses.
Outputs `runs/12_v3_strong_baselines/run12_verify_report.txt`.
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

RESULTS_PATH = Path(__file__).resolve().parent / "run12_results.json"
REPORT_PATH = Path(__file__).resolve().parent / "run12_verify_report.txt"

ZERO = Fraction(0)
ONE = Fraction(1)
TWO_DELTA = Fraction(1, 25)


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "matplotlib", "sympy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_run12.py: {loaded}")


def _area_obs_hard(
    pts: Sequence[tuple[Fraction, Fraction]],
    thrs: Sequence[Fraction],
    r_sens: Fraction,
    quad: Sequence[tuple[Fraction, Fraction, Fraction]],
    F: Fraction,
    c: tuple[Fraction, Fraction],
) -> list[Fraction]:
    out = []
    for xi, ti in zip(pts, thrs):
        k_acc = ZERO
        for qx, qy, wq in quad:
            px, py = xi[0] + r_sens * qx, xi[1] + r_sens * qy
            d2 = (px - c[0]) ** 2 + (py - c[1]) ** 2
            k_acc += wq / (ONE + d2)
        out.append(min(ONE, max(ZERO, (F * k_acc) / ti)))
    return out


def _linf(u: Sequence[Fraction], v: Sequence[Fraction]) -> Fraction:
    return max(abs(a - b) for a, b in zip(u, v))


def main() -> int:
    _assert_zero_third_party()
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))

    n_s = int(data["n_sensors"])
    d_min = Fraction(data["d_min"])
    r_sens = Fraction(data["r_sens"])
    quad = [(Fraction(qx), Fraction(qy), Fraction(w)) for qx, qy, w in data["sens_quadrature"]]

    lines = [
        "=" * 80,
        "P59 v3.0 (Run12) — verify_run12.py Exact Rational Audit (stdlib Fraction only)",
        "=" * 80,
    ]
    all_ok = True

    parsed: dict[str, tuple[list[tuple[Fraction, Fraction]], list[Fraction]]] = {}
    for m in data["methods"]:
        name = m["name"]
        cfg = m["config"]
        pts = [(Fraction(x), Fraction(y)) for x, y in cfg["coords"]]
        thrs = [Fraction(t) for t in cfg["thresholds"]]
        parsed[name] = (pts, thrs)
        in_box = all(Fraction(-1) <= x <= ONE and Fraction(-1) <= y <= ONE for x, y in pts)
        bud_ok = len(pts) == n_s and len(thrs) == n_s and all(t > ZERO for t in thrs) and sum(thrs, ZERO) == Fraction(n_s)
        min_d2 = min(
            (pts[i][0] - pts[j][0]) ** 2 + (pts[i][1] - pts[j][1]) ** 2
            for i in range(n_s)
            for j in range(i + 1, n_s)
        )
        sp_ok = min_d2 >= d_min * d_min

        # Verify method's own worst-case witness
        w = m["worst_hard_witness"]
        Fw = Fraction(w["F"])
        cA = (Fraction(w["c_A"][0]), Fraction(w["c_A"][1]))
        cB = (Fraction(w["c_B"][0]), Fraction(w["c_B"][1]))
        d2_w = (cA[0] - cB[0]) ** 2 + (cA[1] - cB[1]) ** 2
        l_exact = _linf(_area_obs_hard(pts, thrs, r_sens, quad, Fw, cA), _area_obs_hard(pts, thrs, r_sens, quad, Fw, cB))
        match_ok = d2_w >= ONE and abs(float(l_exact) - float(w["linf_float"])) < 1e-4
        ok = in_box and bud_ok and sp_ok and match_ok
        if name == "Opt-X+Uniform-T":
            ok = ok and (l_exact <= TWO_DELTA)
        if name == "CGR-16-v3":
            ok = ok and (l_exact > TWO_DELTA) and bool(m["bnb_hard_certified_all"]) and bool(m["bnb_soft_certified_all"])
        all_ok = all_ok and ok
        lines.append(
            f"[{'PASS' if ok else 'FAIL'}] {name:<16} | sum(T)=16, min_d2={float(min_d2):.4f}>=0.0625 | "
            f"worst_linf={float(l_exact):.4f} ({'COL' if l_exact <= TWO_DELTA else 'SEP'})"
        )

    # Cross-check CGR-16-v3 stays strictly separated on EVERY baseline's collision witness
    cgr_pts, cgr_thrs = parsed["CGR-16-v3"]
    cross_ok = True
    for m in data["methods"]:
        if m["name"] == "CGR-16-v3":
            continue
        w = m["worst_hard_witness"]
        Fw = Fraction(w["F"])
        cA = (Fraction(w["c_A"][0]), Fraction(w["c_A"][1]))
        cB = (Fraction(w["c_B"][0]), Fraction(w["c_B"][1]))
        l_cgr = _linf(_area_obs_hard(cgr_pts, cgr_thrs, r_sens, quad, Fw, cA), _area_obs_hard(cgr_pts, cgr_thrs, r_sens, quad, Fw, cB))
        if not (l_cgr > TWO_DELTA):
            cross_ok = False
    all_ok = all_ok and cross_ok
    lines.append(f"[{'PASS' if cross_ok else 'FAIL'}] CGR-16-v3 strictly separated (> 1/25) on all 6 baselines' worst-case witnesses")

    _assert_zero_third_party()
    lines.append("")
    lines.append(f"OVERALL RUN12 AUDIT : {'ALL PASS (EXACT VERIFIED)' if all_ok else 'FAIL'}")
    lines.append("Third-party modules : none (pure Python stdlib fractions.Fraction)")
    lines.append("=" * 80)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
