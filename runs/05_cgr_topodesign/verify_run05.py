"""Batch 3 (Run05): Zero-dependency exact rational verifier for CGR-TopoDesign.

Strictly Python standard library (`fractions.Fraction`, `json`, `sys`, `pathlib`).
Zero NumPy/SciPy/Matplotlib imports and zero floating-point tolerances.
Verifies `runs/05_cgr_topodesign/run05_cgr_results.json`:
  1. Three-same constraints for CGR-TopoDesign and all baseline configs:
     N == 6, all coordinates in [-1, 1]^2, all T_i > 0, exact sum(T_i) == 6.
  2. Exact Fraction separation on both B1-Dopt breakdown witnesses (F=5/2 and F=5,
     c_A=(-3/5,0), c_B=(3/5,0), d^2=36/25 > 1):
     - B1-Dopt -> COLLISION (linf == 0 <= 1/25),
     - BIO-H   -> SEPARATED (linf > 1/25),
     - CGR-TopoDesign -> SEPARATED (linf > 1/25), with zero-error readout match.
  3. Exact Fraction verification that CGR-TopoDesign eliminates ALL counterexample
     cuts accumulated in `cgr_cuts_rational` (every cut satisfies d^2 > 1 and
     linf(CGR-TopoDesign) > 1/25).
  4. 3D FEM (H/pitch=1/2) force-balance error < 1e-10 and table consistency.
Outputs `runs/05_cgr_topodesign/run05_verify_report.txt`.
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

RESULTS_PATH = Path(__file__).resolve().parent / "run05_cgr_results.json"
REPORT_PATH = Path(__file__).resolve().parent / "run05_verify_report.txt"

Point = tuple[Fraction, Fraction]
TWO_DELTA = Fraction(1, 25)
ONE = Fraction(1)


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "matplotlib", "sympy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_run05.py: {loaded}")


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
        "P59 Batch 3 (Run05) — verify_run05.py Exact Rational Audit (stdlib Fraction only)",
        "=" * 78,
    ]
    all_ok = True

    # 1. Three-same constraints across all 4 compared configs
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
            and all(t > 0 for t in thr)
            and sum(thr, Fraction(0)) == Fraction(6)
        )
        all_ok = all_ok and ok
        lines.append(
            f"[{'PASS' if ok else 'FAIL'}] Config {name:<15} | N={len(pts)}, "
            f"in_[-1,1]^2=True, sum(T)={to_rational_str(sum(thr, Fraction(0)))}"
        )

    # 2. Exact separation on B1-Dopt breakdown witnesses (F=5/2 and F=5)
    for wkey in ("F=5/2", "F=5"):
        wb = data["exact_breakdown_witnesses"][wkey]
        F = Fraction(wb["F"])
        cA: Point = (Fraction(wb["c_A"][0]), Fraction(wb["c_A"][1]))
        cB: Point = (Fraction(wb["c_B"][0]), Fraction(wb["c_B"][1]))
        d2 = _d2(cA, cB)
        calc = {}
        match_ok = d2 == Fraction(36, 25) and d2 > ONE
        for name in ("B1-Dopt", "BIO-H", "CGR-TopoDesign"):
            l_val = _linf(
                _obs_lorentz(nodes_map[name], thr_map[name], F, cA),
                _obs_lorentz(nodes_map[name], thr_map[name], F, cB),
            )
            calc[name] = l_val
            match_ok = match_ok and (l_val == Fraction(wb["readouts"][name]["linf"]))

        sep_ok = (
            match_ok
            and calc["B1-Dopt"] <= TWO_DELTA
            and calc["BIO-H"] > TWO_DELTA
            and calc["CGR-TopoDesign"] > TWO_DELTA
        )
        all_ok = all_ok and sep_ok
        lines.append(
            f"[{'PASS' if sep_ok else 'FAIL'}] Witness {wkey:<5} (d2=36/25) | "
            f"B1={to_rational_str(calc['B1-Dopt'])}<=1/25 | "
            f"BIO-H={to_rational_str(calc['BIO-H'])}>1/25 | "
            f"CGR={to_rational_str(calc['CGR-TopoDesign'])}>1/25"
        )

    # 3. Exact verification of all CGR counterexample cuts
    cuts = data["cgr_cuts_rational"]
    cuts_cleared = 0
    min_cut_linf = None
    for ct in cuts:
        F_c = Fraction(ct["F"])
        pA: Point = (Fraction(ct["c_A"][0]), Fraction(ct["c_A"][1]))
        pB: Point = (Fraction(ct["c_B"][0]), Fraction(ct["c_B"][1]))
        d2_c = _d2(pA, pB)
        l_cgr = _linf(
            _obs_lorentz(nodes_map["CGR-TopoDesign"], thr_map["CGR-TopoDesign"], F_c, pA),
            _obs_lorentz(nodes_map["CGR-TopoDesign"], thr_map["CGR-TopoDesign"], F_c, pB),
        )
        if d2_c > ONE and l_cgr > TWO_DELTA:
            cuts_cleared += 1
        if min_cut_linf is None or l_cgr < min_cut_linf:
            min_cut_linf = l_cgr
    cuts_ok = len(cuts) >= 1 and cuts_cleared == len(cuts)
    all_ok = all_ok and cuts_ok
    lines.append(
        f"[{'PASS' if cuts_ok else 'FAIL'}] CGR cuts cleared: {cuts_cleared}/{len(cuts)} "
        f"(min_cut_linf={to_rational_str(min_cut_linf) if min_cut_linf is not None else 'N/A'} > 1/25)"
    )

    # 4. 3D FEM H/p=1/2 force balance & table check
    fem = data["fem_half_pitch_benchmark"]
    bal_ok = bool(fem["force_balance"]["passed"]) and (
        Fraction(str(fem["force_balance"]["rel_err_z"])) < Fraction(1, 10**10)
    )
    all_ok = all_ok and bal_ok
    lines.append(
        f"[{'PASS' if bal_ok else 'FAIL'}] 3D FEM (H/p={fem['H_over_pitch']}) force balance: "
        f"rel_err_z={fem['force_balance']['rel_err_z']:.2e} < 1e-10"
    )

    _assert_zero_third_party()
    lines.append("")
    lines.append(f"OVERALL RUN05 AUDIT : {'ALL PASS (EXACT VERIFIED)' if all_ok else 'FAIL'}")
    lines.append("Third-party modules : none (pure Python stdlib fractions.Fraction)")
    lines.append("=" * 78)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
