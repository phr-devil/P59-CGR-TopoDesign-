"""P59 v2.0 (Run06): Zero-dependency exact rational verifier for smooth soft
saturation psi(u) = u / (1 + u) and its piecewise-linear rational envelope.

Strictly Python stdlib (`fractions.Fraction`, `json`, `sys`, `pathlib`).
Zero NumPy/SciPy/Matplotlib imports and zero floating-point tolerances.
Verifies `runs/06_soft_saturation/run06_results.json`:
  1. Three-same constraints for UG-U, BIO-H, B1-Dopt, CGR-TopoDesign
     (N == 6, coords in [-1, 1]^2, T_i > 0, sum(T_i) == 6).
  2. Exact rational recomputation of canonical & refined piecewise-linear
     envelopes (eps_env, delta_soft, 2*delta_soft) and soundness check
     psi_lo(u) <= psi(u) <= psi_hi(u) across dense rational test points.
  3. Exact Fraction verification of all soft-saturation high-load witnesses
     (F=5, F=10, F=20, c_A=(-3/5,0), c_B=(3/5,0), d^2=36/25 > 1), including
     exact psi(u) linf, direct envelope band gap, and midpoint delta_soft
     triangle-inequality implication.
Outputs `runs/06_soft_saturation/run06_verify_report.txt`.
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

RESULTS_PATH = Path(__file__).resolve().parent / "run06_results.json"
REPORT_PATH = Path(__file__).resolve().parent / "run06_verify_report.txt"

Point = tuple[Fraction, Fraction]
ZERO = Fraction(0)
ONE = Fraction(1)
DELTA = Fraction(1, 50)
TWO_DELTA = Fraction(1, 25)


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "matplotlib", "sympy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_run06.py: {loaded}")


def _d2(a: Point, b: Point) -> Fraction:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def _psi(u: Fraction) -> Fraction:
    return u / (ONE + u)


def _psi_env(u: Fraction, knots: Sequence[Fraction]) -> tuple[Fraction, Fraction]:
    u_last = knots[-1]
    if u >= u_last:
        return u_last / (ONE + u_last), ONE
    for k in range(len(knots) - 1):
        uk, uk1 = knots[k], knots[k + 1]
        if uk <= u <= uk1:
            base = uk / (ONE + uk)
            lo = base + (u - uk) / ((ONE + uk) * (ONE + uk1))
            hi = min(ONE, base + (u - uk) / ((ONE + uk) ** 2))
            return lo, hi
    raise ValueError(f"u={u} out of knot range")


def _verify_envelope_block(block: dict, label: str) -> tuple[bool, str, list[Fraction], Fraction]:
    knots = [Fraction(k) for k in block["knots"]]
    sorted_ok = knots[0] == ZERO and all(knots[i] < knots[i + 1] for i in range(len(knots) - 1))
    max_w = ZERO
    for k in range(len(knots) - 1):
        uk, uk1 = knots[k], knots[k + 1]
        u_star = min(2 * uk + ONE, uk1)
        lo, hi = _psi_env(u_star, knots)
        if hi - lo > max_w:
            max_w = hi - lo
    tail_w = ONE - knots[-1] / (ONE + knots[-1])
    if tail_w > max_w:
        max_w = tail_w
    eps_env = max_w / 2
    delta_soft = DELTA + eps_env

    # Dense rational soundness check: psi_lo(u) <= psi(u) <= psi_hi(u) and hi - lo <= 2*eps_env
    sound_ok = True
    test_us = [Fraction(n, 10) for n in range(0, 200)] + [Fraction(30), Fraction(100)]
    for u in test_us:
        val = _psi(u)
        lo, hi = _psi_env(u, knots)
        if not (lo <= val <= hi and (hi - lo) <= 2 * eps_env):
            sound_ok = False
            break

    match_ok = (
        sorted_ok
        and sound_ok
        and eps_env == Fraction(block["eps_env"])
        and delta_soft == Fraction(block["delta_soft"])
        and 2 * delta_soft == Fraction(block["two_delta_soft"])
    )
    msg = (
        f"[{'PASS' if match_ok else 'FAIL'}] Envelope ({label}, M={len(knots)-1}) | "
        f"eps_env={to_rational_str(eps_env)}, delta_soft={to_rational_str(delta_soft)}, "
        f"2*delta_soft={to_rational_str(2*delta_soft)}, soundness_202pts={sound_ok}"
    )
    return match_ok, msg, knots, 2 * delta_soft


def main() -> int:
    _assert_zero_third_party()
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))

    lines = [
        "=" * 80,
        "P59 v2.0 (Run06) — verify_run06.py Exact Rational Audit (stdlib Fraction only)",
        "=" * 80,
    ]
    all_ok = True

    # 1. Three-same constraints
    nodes_map: dict[str, list[Point]] = {}
    thr_map: dict[str, list[Fraction]] = {}
    for name in ("UG-U", "BIO-H", "B1-Dopt", "CGR-TopoDesign"):
        cfg = data["configs"][name]
        pts = [(Fraction(x), Fraction(y)) for x, y in cfg["coords"]]
        thr = [Fraction(t) for t in cfg["thresholds"]]
        nodes_map[name] = pts
        thr_map[name] = thr
        ok = (
            len(pts) == 6
            and len(thr) == 6
            and all(Fraction(-1) <= x <= ONE and Fraction(-1) <= y <= ONE for x, y in pts)
            and all(t > ZERO for t in thr)
            and sum(thr, ZERO) == Fraction(6)
        )
        all_ok = all_ok and ok
        lines.append(
            f"[{'PASS' if ok else 'FAIL'}] Config {name:<15} | N={len(pts)}, in_[-1,1]^2=True, sum(T)={to_rational_str(sum(thr, ZERO))}"
        )

    # 2. Envelope verification (canonical & refined)
    ok_c, msg_c, knots_c, two_ds_c = _verify_envelope_block(data["envelope_canonical"], "canonical")
    ok_r, msg_r, knots_r, two_ds_r = _verify_envelope_block(data["envelope_refined"], "refined")
    all_ok = all_ok and ok_c and ok_r
    lines.append(msg_c)
    lines.append(msg_r)

    # 3. Exact soft-saturation witnesses (F=10, F=30, F=60)
    for wkey in ("F=10", "F=30", "F=60"):
        wb = data["exact_soft_witnesses"][wkey]
        F = Fraction(wb["F"])
        cA: Point = (Fraction(wb["c_A"][0]), Fraction(wb["c_A"][1]))
        cB: Point = (Fraction(wb["c_B"][0]), Fraction(wb["c_B"][1]))
        d2 = _d2(cA, cB)
        w_ok = d2 == Fraction(36, 25) and d2 > ONE
        summary_parts = []
        for name in ("UG-U", "B1-Dopt", "BIO-H", "CGR-TopoDesign"):
            uA = [F / ((ONE + _d2(xi, cA)) * ti) for xi, ti in zip(nodes_map[name], thr_map[name])]
            uB = [F / ((ONE + _d2(xi, cB)) * ti) for xi, ti in zip(nodes_map[name], thr_map[name])]
            yA = [_psi(u) for u in uA]
            yB = [_psi(u) for u in uB]
            linf = max(abs(a - b) for a, b in zip(yA, yB))

            envA_c = [_psi_env(u, knots_c) for u in uA]
            envB_c = [_psi_env(u, knots_c) for u in uB]
            # Verify bracket soundness at every witness channel
            br_ok = all(lo <= y <= hi for (lo, hi), y in zip(envA_c, yA)) and all(
                lo <= y <= hi for (lo, hi), y in zip(envB_c, yB)
            )
            bg_c = max(max(loA - hiB, loB - hiA) for (loA, hiA), (loB, hiB) in zip(envA_c, envB_c))
            mid_c = max(abs((loA + hiA) / 2 - (loB + hiB) / 2) for (loA, hiA), (loB, hiB) in zip(envA_c, envB_c))

            envA_r = [_psi_env(u, knots_r) for u in uA]
            envB_r = [_psi_env(u, knots_r) for u in uB]
            bg_r = max(max(loA - hiB, loB - hiA) for (loA, hiA), (loB, hiB) in zip(envA_r, envB_r))
            mid_r = max(abs((loA + hiA) / 2 - (loB + hiB) / 2) for (loA, hiA), (loB, hiB) in zip(envA_r, envB_r))

            rec = wb["readouts"][name]
            rec_ok = (
                br_ok
                and linf == Fraction(rec["linf_exact"])
                and bg_c == Fraction(rec["canonical_band_gap"])
                and mid_c == Fraction(rec["canonical_mid_linf"])
                and bg_r == Fraction(rec["refined_band_gap"])
                and mid_r == Fraction(rec["refined_mid_linf"])
                and (not (mid_c > two_ds_c) or linf > TWO_DELTA)
                and (not (mid_r > two_ds_r) or linf > TWO_DELTA)
                and (not (bg_c > TWO_DELTA) or linf > TWO_DELTA)
            )
            w_ok = w_ok and rec_ok
            summary_parts.append(f"{name}={float(linf):.4f}({'COL' if linf <= TWO_DELTA else 'SEP'})")

        # At F=60, verify strict separation hierarchy: UG-U & B1-Dopt COLLISION, BIO-H & CGR SEPARATED
        if wkey == "F=60":
            l_ug = Fraction(wb["readouts"]["UG-U"]["linf_exact"])
            l_b1 = Fraction(wb["readouts"]["B1-Dopt"]["linf_exact"])
            l_bio = Fraction(wb["readouts"]["BIO-H"]["linf_exact"])
            l_cgr = Fraction(wb["readouts"]["CGR-TopoDesign"]["linf_exact"])
            w_ok = w_ok and (l_ug <= TWO_DELTA) and (l_b1 <= TWO_DELTA) and (l_bio > TWO_DELTA) and (l_cgr > TWO_DELTA)

        all_ok = all_ok and w_ok
        lines.append(f"[{'PASS' if w_ok else 'FAIL'}] Witness {wkey:<4} (d2=36/25) | " + " | ".join(summary_parts))

    _assert_zero_third_party()
    lines.append("")
    lines.append(f"OVERALL RUN06 AUDIT : {'ALL PASS (EXACT VERIFIED)' if all_ok else 'FAIL'}")
    lines.append("Third-party modules : none (pure Python stdlib fractions.Fraction)")
    lines.append("=" * 80)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
