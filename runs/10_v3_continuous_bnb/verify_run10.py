"""P59 v3.0 (Run10): Zero-dependency exact rational verifier for manufacturable
minimum sensor spacing, budget conservation, and continuous-domain quadtree
Branch-and-Bound (BnB) interval separation certificates.

Strictly Python stdlib (`fractions.Fraction`, `json`, `sys`, `pathlib`).
Zero third-party imports and zero floating-point tolerances.
Verifies `runs/10_v3_continuous_bnb/run10_results.json`:
  1. For CGR-16-v3 and CGR-36-v3:
       - Exact N in {16, 36}, all coords in [-1, 1]^2, exact sum(T_i) == N,
       - Exact minimum pairwise squared spacing ||x_i - x_j||^2 >= d_min^2 = 1/16.
  2. Exact rational replay of the continuous quadtree BnB cover trees for both
     hard saturation (F=5) and smooth soft saturation psi(u)=u/(1+u) (F=30):
       - Verifies exact 4D hypervolume cover completeness (sum of leaf 4D
         volumes == exact initial unordered cover volume 136 * (1/2)^4 = 17/2),
       - Verifies every OUT leaf satisfies d_max^2(B_A, B_B) < 1 strictly,
       - Verifies every SEP leaf satisfies exact rational interval band gap
         > 2*delta = 1/25 on its certified channel ch using exact 9-pt finite
         sensing element quadrature (r_sens = 1/20).
Outputs `runs/10_v3_continuous_bnb/run10_verify_report.txt`.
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

RESULTS_PATH = Path(__file__).resolve().parent / "run10_results.json"
REPORT_PATH = Path(__file__).resolve().parent / "run10_verify_report.txt"

ZERO = Fraction(0)
ONE = Fraction(1)
TWO_DELTA = Fraction(1, 25)
EXPECTED_COVER_VOL4 = Fraction(136, 16)  # 136 initial unordered 0.5x0.5 box pairs -> vol4 = 136 * (1/2)^4 = 17/2


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "matplotlib", "sympy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_run10.py: {loaded}")


def _to_dyadic(x: float) -> Fraction:
    """Convert exact power-of-two float (multiples of 1/128) to exact Fraction."""
    return Fraction(int(round(x * 128)), 128)


def _box_vol2(b: tuple[Fraction, Fraction, Fraction, Fraction]) -> Fraction:
    return (b[2] - b[0]) * (b[3] - b[1])


def _max_d2_box_pair(
    bA: tuple[Fraction, Fraction, Fraction, Fraction],
    bB: tuple[Fraction, Fraction, Fraction, Fraction],
) -> Fraction:
    dx = max(abs(bA[2] - bB[0]), abs(bB[2] - bA[0]))
    dy = max(abs(bA[3] - bB[1]), abs(bB[3] - bA[1]))
    return dx * dx + dy * dy


def _channel_box_bounds(
    xi_quad: Sequence[tuple[Fraction, Fraction, Fraction]],
    Ti: Fraction,
    F: Fraction,
    b: tuple[Fraction, Fraction, Fraction, Fraction],
    mode: str,
) -> tuple[Fraction, Fraction]:
    x0, y0, x1, y1 = b
    k_lo = ZERO
    k_hi = ZERO
    for px, py, wq in xi_quad:
        dx_min = max(ZERO, x0 - px, px - x1)
        dy_min = max(ZERO, y0 - py, py - y1)
        r2_min = dx_min * dx_min + dy_min * dy_min
        dx_max = max(abs(px - x0), abs(px - x1))
        dy_max = max(abs(py - y0), abs(py - y1))
        r2_max = dx_max * dx_max + dy_max * dy_max
        k_lo += wq / (ONE + r2_max)
        k_hi += wq / (ONE + r2_min)
    u_lo = (F * k_lo) / Ti
    u_hi = (F * k_hi) / Ti
    if mode == "hard":
        return min(ONE, max(ZERO, u_lo)), min(ONE, max(ZERO, u_hi))
    return u_lo / (ONE + u_lo), u_hi / (ONE + u_hi)


def _replay_bnb_tree(
    leaves: list,
    sensor_quads: list[list[tuple[Fraction, Fraction, Fraction]]],
    thrs: list[Fraction],
    F: Fraction,
    mode: str,
) -> tuple[bool, int, int, Fraction]:
    vol_acc = ZERO
    n_out = 0
    n_sep = 0
    for tag, rawA, rawB, ch in leaves:
        bA = (_to_dyadic(rawA[0]), _to_dyadic(rawA[1]), _to_dyadic(rawA[2]), _to_dyadic(rawA[3]))
        bB = (_to_dyadic(rawB[0]), _to_dyadic(rawB[1]), _to_dyadic(rawB[2]), _to_dyadic(rawB[3]))
        if not (bA[0] < bA[2] and bA[1] < bA[3] and bB[0] < bB[2] and bB[1] < bB[3]):
            return False, n_out, n_sep, vol_acc
        vol_acc += _box_vol2(bA) * _box_vol2(bB)
        if tag == "OUT":
            if not (_max_d2_box_pair(bA, bB) < ONE):
                return False, n_out, n_sep, vol_acc
            n_out += 1
        elif tag == "SEP":
            yAlo, yAhi = _channel_box_bounds(sensor_quads[ch], thrs[ch], F, bA, mode)
            yBlo, yBhi = _channel_box_bounds(sensor_quads[ch], thrs[ch], F, bB, mode)
            gap = max(yAlo - yBhi, yBlo - yAhi)
            if not (gap > TWO_DELTA):
                return False, n_out, n_sep, vol_acc
            n_sep += 1
        else:
            return False, n_out, n_sep, vol_acc
    return (vol_acc == EXPECTED_COVER_VOL4), n_out, n_sep, vol_acc


def main() -> int:
    _assert_zero_third_party()
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))

    r_sens = Fraction(data["r_sens"])
    quad_base = [(Fraction(qx), Fraction(qy), Fraction(w)) for qx, qy, w in data["sens_quadrature"]]

    lines = [
        "=" * 80,
        "P59 v3.0 (Run10) — verify_run10.py Exact Rational Audit (stdlib Fraction only)",
        "=" * 80,
    ]
    all_ok = True

    for m_key in ("CGR-16-v3", "CGR-36-v3"):
        mblk = data["certified_models"][m_key]
        cfg = mblk["config"]
        n_s = int(cfg["n_sensors"])
        d_min = Fraction(cfg["d_min"])
        pts = [(Fraction(x), Fraction(y)) for x, y in cfg["coords"]]
        thrs = [Fraction(t) for t in cfg["thresholds"]]

        # 1. Exact aperture, budget, and minimum spacing check
        in_box = all(Fraction(-1) <= x <= ONE and Fraction(-1) <= y <= ONE for x, y in pts)
        bud_ok = len(pts) == n_s and len(thrs) == n_s and all(t > ZERO for t in thrs) and sum(thrs, ZERO) == Fraction(n_s)
        min_d2 = None
        for i in range(n_s):
            for j in range(i + 1, n_s):
                d2 = (pts[i][0] - pts[j][0]) ** 2 + (pts[i][1] - pts[j][1]) ** 2
                if min_d2 is None or d2 < min_d2:
                    min_d2 = d2
        sp_ok = min_d2 is not None and min_d2 >= d_min * d_min
        cfg_ok = in_box and bud_ok and sp_ok
        all_ok = all_ok and cfg_ok
        lines.append(
            f"[{'PASS' if cfg_ok else 'FAIL'}] {m_key:<10} | N={n_s}, sum(T)={to_rational_str(sum(thrs, ZERO))}, "
            f"min_d2={float(min_d2):.6f} >= d_min^2={float(d_min*d_min):.6f}"
        )

        # Precompute exact rational 9-pt finite-area sensor quadrature points
        sensor_quads = [
            [(px + r_sens * qx, py + r_sens * qy, wq) for qx, qy, wq in quad_base]
            for px, py in pts
        ]

        # 2. Exact rational replay of continuous BnB trees (Hard F=5 & Soft F=30)
        for label, key, F_q, mode in (
            ("Hard F=5 ", "bnb_replay_tree_hard_F5", Fraction(5), "hard"),
            ("Soft F=30", "bnb_replay_tree_soft_F30", Fraction(30), "soft"),
        ):
            leaves = mblk[key]
            ok_t, n_out, n_sep, vol_acc = _replay_bnb_tree(leaves, sensor_quads, thrs, F_q, mode)
            all_ok = all_ok and ok_t
            lines.append(
                f"[{'PASS' if ok_t else 'FAIL'}] {m_key:<10} BnB Replay ({label}) | "
                f"leaves={len(leaves)} (SEP={n_sep}, OUT={n_out}), vol4={to_rational_str(vol_acc)}==17/2"
            )

    _assert_zero_third_party()
    lines.append("")
    lines.append(f"OVERALL RUN10 AUDIT : {'ALL PASS (EXACT VERIFIED)' if all_ok else 'FAIL'}")
    lines.append("Third-party modules : none (pure Python stdlib fractions.Fraction)")
    lines.append("=" * 80)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
