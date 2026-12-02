"""P59 v2.0 (Run08): Zero-dependency exact rational verifier for large-scale
(N=16, N=36) prior-free bionic emergence.

Strictly Python stdlib (`fractions.Fraction`, `json`, `sys`, `pathlib`).
Zero NumPy/SciPy/Matplotlib imports and zero floating-point tolerances.
Verifies `runs/08_scale_bio_emergence/run08_results.json`:
  1. Strict three-same constraints for UG-N, B1-Dopt-N, CGR-N (N in {16, 36}):
     len(coords)==N, coords in [-1, 1]^2, all T_i > 0, exact sum(T_i) == N.
  2. Exact Fraction F=5 high-load separation witness (c_A=(-3/5,0), c_B=(3/5,0),
     d^2=36/25 > 1): UG-N and B1-Dopt-N -> COLLISION (linf <= 1/25), while
     CGR-N -> SEPARATED (linf > 1/25), matching JSON with zero error.
  3. Exact Fraction clearance of ALL accumulated CGR-N counterexample cuts.
  4. Exact Fraction verification of emergent bionic structural indicators:
     - Core sensor count (||x_i||^2 <= 1/4) yields density ratio > 1,
     - Spontaneous bimodal threshold differentiation: SA1-like (T_i > 6/5) >= 1,
       RA1-like (T_i < 4/5) >= 1, dynamic range max(T)/min(T) > 2.
Outputs `runs/08_scale_bio_emergence/run08_verify_report.txt`.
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

RESULTS_PATH = Path(__file__).resolve().parent / "run08_results.json"
REPORT_PATH = Path(__file__).resolve().parent / "run08_verify_report.txt"

Point = tuple[Fraction, Fraction]
ZERO = Fraction(0)
ONE = Fraction(1)
TWO_DELTA = Fraction(1, 25)


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "matplotlib", "sympy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_run08.py: {loaded}")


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
        "=" * 80,
        "P59 v2.0 (Run08) — verify_run08.py Exact Rational Audit (stdlib Fraction only)",
        "=" * 80,
    ]
    all_ok = True

    for n_s in (16, 36):
        sblock = data["scales"][f"N={n_s}"]
        lines.append(f"--- Scale N={n_s} ---")
        nodes_map: dict[str, list[Point]] = {}
        thr_map: dict[str, list[Fraction]] = {}

        for cname in (f"UG-{n_s}", f"B1-Dopt-{n_s}", f"CGR-{n_s}"):
            cfg = sblock["configs"][cname]
            pts = [(Fraction(x), Fraction(y)) for x, y in cfg["coords"]]
            thr = [Fraction(t) for t in cfg["thresholds"]]
            nodes_map[cname] = pts
            thr_map[cname] = thr
            ok = (
                len(pts) == n_s
                and len(thr) == n_s
                and all(Fraction(-1) <= x <= ONE and Fraction(-1) <= y <= ONE for x, y in pts)
                and all(t > ZERO for t in thr)
                and sum(thr, ZERO) == Fraction(n_s)
            )
            all_ok = all_ok and ok
            lines.append(
                f"[{'PASS' if ok else 'FAIL'}] Config {cname:<10} | N={len(pts)}, in_[-1,1]^2=True, sum(T)={to_rational_str(sum(thr, ZERO))}"
            )

        # Exact F=5 witness
        wf = sblock["exact_witness_F5"]
        F5 = Fraction(wf["F"])
        cA = (Fraction(wf["c_A"][0]), Fraction(wf["c_A"][1]))
        cB = (Fraction(wf["c_B"][0]), Fraction(wf["c_B"][1]))
        w_ok = _d2(cA, cB) == Fraction(36, 25)
        calc = {}
        for cname in (f"UG-{n_s}", f"B1-Dopt-{n_s}", f"CGR-{n_s}"):
            l_val = _linf(_obs_lorentz(nodes_map[cname], thr_map[cname], F5, cA), _obs_lorentz(nodes_map[cname], thr_map[cname], F5, cB))
            calc[cname] = l_val
            w_ok = w_ok and (l_val == Fraction(wf["readouts"][cname]["linf"]))
        w_ok = (
            w_ok
            and calc[f"UG-{n_s}"] <= TWO_DELTA
            and calc[f"B1-Dopt-{n_s}"] <= TWO_DELTA
            and calc[f"CGR-{n_s}"] > TWO_DELTA
        )
        all_ok = all_ok and w_ok
        lines.append(
            f"[{'PASS' if w_ok else 'FAIL'}] Witness F=5 | "
            f"UG={float(calc[f'UG-{n_s}']):.4f}<=0.04 | "
            f"B1={float(calc[f'B1-Dopt-{n_s}']):.4f}<=0.04 | "
            f"CGR={float(calc[f'CGR-{n_s}']):.4f}>0.04"
        )

        # Exact CGR cut clearance
        cuts = sblock["cgr_cuts_rational"]
        cleared = 0
        min_cut = None
        for ct in cuts:
            Fc = Fraction(ct["F"])
            pA = (Fraction(ct["c_A"][0]), Fraction(ct["c_A"][1]))
            pB = (Fraction(ct["c_B"][0]), Fraction(ct["c_B"][1]))
            lc = _linf(_obs_lorentz(nodes_map[f"CGR-{n_s}"], thr_map[f"CGR-{n_s}"], Fc, pA), _obs_lorentz(nodes_map[f"CGR-{n_s}"], thr_map[f"CGR-{n_s}"], Fc, pB))
            if _d2(pA, pB) > ONE and lc > TWO_DELTA:
                cleared += 1
            if min_cut is None or lc < min_cut:
                min_cut = lc
        cuts_ok = len(cuts) >= 1 and cleared == len(cuts)
        all_ok = all_ok and cuts_ok
        lines.append(
            f"[{'PASS' if cuts_ok else 'FAIL'}] CGR-{n_s} cuts cleared: {cleared}/{len(cuts)} "
            f"(min_linf={float(min_cut):.4f} > 0.04)"
        )

        # Exact rational emergence checks on CGR-N
        cgr_pts = nodes_map[f"CGR-{n_s}"]
        cgr_thr = thr_map[f"CGR-{n_s}"]
        n_core = sum(1 for x, y in cgr_pts if x * x + y * y <= Fraction(1, 4))
        n_high = sum(1 for t in cgr_thr if t > Fraction(6, 5))
        n_low = sum(1 for t in cgr_thr if t < Fraction(4, 5))
        dyn = max(cgr_thr) / min(cgr_thr)
        # Core area is pi/4 < 4/5 while total area is 4, so n_core / N > 1/5 guarantees rho_core / rho_periph > 1
        em_rec = sblock["metrics"][f"CGR-{n_s}"]["emergence"]
        em_ok = (
            n_core == em_rec["n_core_r_le_half"]
            and n_high == em_rec["n_high_T_gt_1p2_SA1"]
            and n_low == em_rec["n_low_T_lt_0p8_RA1"]
            and dyn == Fraction(em_rec["dynamic_range_max_over_min"])
            and (Fraction(n_core, n_s) > Fraction(1, 5))
            and n_high >= 1
            and n_low >= 1
            and dyn > Fraction(2)
        )
        all_ok = all_ok and em_ok
        lines.append(
            f"[{'PASS' if em_ok else 'FAIL'}] Emergence CGR-{n_s} | "
            f"core={n_core}/{n_s} (rho_c/p={em_rec['density_ratio_core_over_periph']:.2f}>1), "
            f"SA1(T>6/5)={n_high}, RA1(T<4/5)={n_low}, Tmax/Tmin={to_rational_str(dyn)} ({float(dyn):.2f}>2)"
        )

    _assert_zero_third_party()
    lines.append("")
    lines.append(f"OVERALL RUN08 AUDIT : {'ALL PASS (EXACT VERIFIED)' if all_ok else 'FAIL'}")
    lines.append("Third-party modules : none (pure Python stdlib fractions.Fraction)")
    lines.append("=" * 80)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
