"""P59 v3.0 (Run11): Zero-dependency exact rational verifier for deprioritized
emergence ablation layouts, minimum spacing, budget conservation, and dual-load
TPD (F_total = 1/2 and F_total = 1) exact rational witnesses.

Strictly Python stdlib (`fractions.Fraction`, `json`, `sys`, `pathlib`).
Outputs `runs/11_v3_emergence_ablation/run11_verify_report.txt`.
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

RESULTS_PATH = Path(__file__).resolve().parent / "run11_results.json"
REPORT_PATH = Path(__file__).resolve().parent / "run11_verify_report.txt"

ZERO = Fraction(0)
ONE = Fraction(1)
TWO_DELTA = Fraction(1, 25)


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "matplotlib", "sympy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_run11.py: {loaded}")


def _area_k(
    xi: tuple[Fraction, Fraction],
    c: tuple[Fraction, Fraction],
    r_sens: Fraction,
    quad: Sequence[tuple[Fraction, Fraction, Fraction]],
) -> Fraction:
    acc = ZERO
    for qx, qy, wq in quad:
        px, py = xi[0] + r_sens * qx, xi[1] + r_sens * qy
        d2 = (px - c[0]) ** 2 + (py - c[1]) ** 2
        acc += wq / (ONE + d2)
    return acc


def _dual_tpd_linf(
    pts: Sequence[tuple[Fraction, Fraction]],
    thrs: Sequence[Fraction],
    r_sens: Fraction,
    quad: Sequence[tuple[Fraction, Fraction, Fraction]],
    c1: tuple[Fraction, Fraction],
    c2: tuple[Fraction, Fraction],
    c0: tuple[Fraction, Fraction],
    F_tot: Fraction,
) -> Fraction:
    half_F = F_tot / 2
    diffs = []
    for xi, ti in zip(pts, thrs):
        k1 = _area_k(xi, c1, r_sens, quad)
        k2 = _area_k(xi, c2, r_sens, quad)
        k0 = _area_k(xi, c0, r_sens, quad)
        y_tp = min(ONE, max(ZERO, (half_F * k1 + half_F * k2) / ti))
        y_sp = min(ONE, max(ZERO, (F_tot * k0) / ti))
        diffs.append(abs(y_tp - y_sp))
    return max(diffs)


def main() -> int:
    _assert_zero_third_party()
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))

    d_min = Fraction(data["d_min"])
    r_sens = Fraction(data["r_sens"])
    quad = [(Fraction(qx), Fraction(qy), Fraction(w)) for qx, qy, w in data["sens_quadrature"]]

    lines = [
        "=" * 80,
        "P59 v3.0 (Run11) — verify_run11.py Exact Rational Audit (stdlib Fraction only)",
        "=" * 80,
    ]
    all_ok = True

    c1_w = (Fraction(-2, 5), ZERO)
    c2_w = (Fraction(2, 5), ZERO)
    c0_w = (ZERO, ZERO)

    for n_s in (16, 36):
        sblk = data["scales"][f"N={n_s}"]
        lines.append(f"--- Scale N={n_s} ---")
        for cond, cblk in sblk.items():
            cfg = cblk["representative_config"]
            pts = [(Fraction(x), Fraction(y)) for x, y in cfg["coords"]]
            thrs = [Fraction(t) for t in cfg["thresholds"]]
            in_box = all(Fraction(-1) <= x <= ONE and Fraction(-1) <= y <= ONE for x, y in pts)
            bud_ok = len(pts) == n_s and len(thrs) == n_s and all(t > ZERO for t in thrs) and sum(thrs, ZERO) == Fraction(n_s)
            min_d2 = min(
                (pts[i][0] - pts[j][0]) ** 2 + (pts[i][1] - pts[j][1]) ** 2
                for i in range(n_s)
                for j in range(i + 1, n_s)
            )
            sp_ok = min_d2 >= d_min * d_min
            l_05 = _dual_tpd_linf(pts, thrs, r_sens, quad, c1_w, c2_w, c0_w, Fraction(1, 2))
            l_10 = _dual_tpd_linf(pts, thrs, r_sens, quad, c1_w, c2_w, c0_w, ONE)
            tpd_ok = (l_05 > TWO_DELTA) and (l_10 > TWO_DELTA)
            ok = in_box and bud_ok and sp_ok and tpd_ok and len(cblk["seeds"]) == 5
            all_ok = all_ok and ok
            lines.append(
                f"[{'PASS' if ok else 'FAIL'}] {cond:<19} | sum(T)={to_rational_str(sum(thrs, ZERO))}, "
                f"min_d2={float(min_d2):.4f}>=0.0625 | TPD(0.5)={float(l_05):.4f}>0.04, TPD(1.0)={float(l_10):.4f}>0.04"
            )

    _assert_zero_third_party()
    lines.append("")
    lines.append(f"OVERALL RUN11 AUDIT : {'ALL PASS (EXACT VERIFIED)' if all_ok else 'FAIL'}")
    lines.append("Third-party modules : none (pure Python stdlib fractions.Fraction)")
    lines.append("=" * 80)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
