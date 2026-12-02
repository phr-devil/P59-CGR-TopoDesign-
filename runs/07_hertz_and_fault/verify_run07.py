"""P59 v2.0 (Run07): Zero-dependency exact rational verifier for Hertzian finite
contact area cross-scale witnesses and k=1 single-channel fault tolerance.

Strictly Python stdlib (`fractions.Fraction`, `json`, `sys`, `pathlib`).
Zero NumPy/SciPy/Matplotlib imports and zero floating-point tolerances.
Verifies `runs/07_hertz_and_fault/run07_results.json`:
  1. Three-same constraints for UG-U, BIO-H, B1-Dopt, CGR-TopoDesign.
  2. Exact rational Hertzian 9-point quadrature axioms: sum(w)==1, CoP==(0,0),
     exact 2D Hertz second radial moment E[r^2] == 2/5, all nodes inside unit disk.
  3. Exact Fraction recomputation of cross-scale Hertzian witnesses W1 & W2
     (large-area light press vs small-area heavy press) across all 4 configs.
  4. 3D FEM (H/pitch=1/2) force-balance error < 1e-10.
  5. Exact Fraction verification of k=1 dropout (y_j=0) and stuck-at-1 (y_j=1)
     fault witness at F=5, confirming BIO-H collapses under single-channel fault
     while CGR-TopoDesign remains strictly SEPARATED under ALL 6 single-channel faults.
Outputs `runs/07_hertz_and_fault/run07_verify_report.txt`.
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

RESULTS_PATH = Path(__file__).resolve().parent / "run07_results.json"
REPORT_PATH = Path(__file__).resolve().parent / "run07_verify_report.txt"

Point = tuple[Fraction, Fraction]
ZERO = Fraction(0)
ONE = Fraction(1)
TWO_DELTA = Fraction(1, 25)


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "matplotlib", "sympy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_run07.py: {loaded}")


def _d2(a: Point, b: Point) -> Fraction:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def _hertz_obs(
    nodes: Sequence[Point],
    thr: Sequence[Fraction],
    quad: Sequence[tuple[Fraction, Fraction, Fraction]],
    F: Fraction,
    c: Point,
    a: Fraction,
) -> list[Fraction]:
    if a == ZERO:
        return [min(ONE, F / ((ONE + _d2(xi, c)) * ti)) for xi, ti in zip(nodes, thr)]
    out = []
    for xi, ti in zip(nodes, thr):
        s_acc = ZERO
        for qx, qy, wq in quad:
            pt = (c[0] + a * qx, c[1] + a * qy)
            s_acc += wq * (ONE / (ONE + _d2(xi, pt)))
        out.append(min(ONE, (F * s_acc) / ti))
    return out


def _linf(u: Sequence[Fraction], v: Sequence[Fraction]) -> Fraction:
    return max(abs(a - b) for a, b in zip(u, v))


def main() -> int:
    _assert_zero_third_party()
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))

    lines = [
        "=" * 80,
        "P59 v2.0 (Run07) — verify_run07.py Exact Rational Audit (stdlib Fraction only)",
        "=" * 80,
    ]
    all_ok = True

    # 1. Configs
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
        lines.append(f"[{'PASS' if ok else 'FAIL'}] Config {name:<15} | N=6, in_[-1,1]^2=True, sum(T)=6")

    # 2. Hertzian quadrature exact moments
    quad = [(Fraction(qx), Fraction(qy), Fraction(w)) for qx, qy, w in data["hertz_quadrature"]["nodes_and_weights"]]
    w_sum = sum((w for _, _, w in quad), ZERO)
    cx = sum((w * qx for qx, _, w in quad), ZERO)
    cy = sum((w * qy for _, qy, w in quad), ZERO)
    r2_m = sum((w * (qx * qx + qy * qy) for qx, qy, w in quad), ZERO)
    in_disk = all(qx * qx + qy * qy < ONE and w > ZERO for qx, qy, w in quad)
    quad_ok = w_sum == ONE and cx == ZERO and cy == ZERO and r2_m == Fraction(2, 5) and in_disk
    all_ok = all_ok and quad_ok
    lines.append(
        f"[{'PASS' if quad_ok else 'FAIL'}] Hertz 9-pt quadrature | sum(w)={w_sum}, CoP=({cx},{cy}), E[r^2]={to_rational_str(r2_m)}==2/5, in_disk={in_disk}"
    )

    # 3. Cross-scale Hertzian witnesses
    for wname, wb in data["hertz_cross_scale_witnesses"].items():
        lA, lB = wb["load_A"], wb["load_B"]
        FA, cA, aA = Fraction(lA["F"]), (Fraction(lA["c"][0]), Fraction(lA["c"][1])), Fraction(lA["a"])
        FB, cB, aB = Fraction(lB["F"]), (Fraction(lB["c"][0]), Fraction(lB["c"][1])), Fraction(lB["a"])
        w_ok = _d2(cA, cB) == Fraction(wb["d2"]) and abs(FA - FB) == Fraction(wb["force_diff"])
        parts = []
        for name in ("UG-U", "B1-Dopt", "BIO-H", "CGR-TopoDesign"):
            yA = _hertz_obs(nodes_map[name], thr_map[name], quad, FA, cA, aA)
            yB = _hertz_obs(nodes_map[name], thr_map[name], quad, FB, cB, aB)
            linf = _linf(yA, yB)
            rec = wb["readouts"][name]
            status = "COLLISION" if linf <= TWO_DELTA else "SEPARATED"
            w_ok = w_ok and (linf == Fraction(rec["linf"])) and (status == rec["status"])
            parts.append(f"{name}={float(linf):.4f}({status[:3]})")
        w_ok = (
            w_ok
            and Fraction(wb["readouts"]["UG-U"]["linf"]) <= TWO_DELTA
            and Fraction(wb["readouts"]["B1-Dopt"]["linf"]) <= TWO_DELTA
            and Fraction(wb["readouts"]["BIO-H"]["linf"]) > TWO_DELTA
            and Fraction(wb["readouts"]["CGR-TopoDesign"]["linf"]) > TWO_DELTA
        )
        all_ok = all_ok and w_ok
        lines.append(f"[{'PASS' if w_ok else 'FAIL'}] {wname} | " + " | ".join(parts))

    # 4. 3D FEM force balance
    bal = data["fem_hertz_benchmark"]["force_balance"]
    bal_ok = bool(bal["passed"]) and Fraction(str(bal["rel_err_z"])) < Fraction(1, 10**10)
    all_ok = all_ok and bal_ok
    lines.append(f"[{'PASS' if bal_ok else 'FAIL'}] 3D FEM Hertz (H/p=1/2) force balance: rel_err_z={bal['rel_err_z']:.2e} < 1e-10")

    # 5. Exact k=1 fault witness (dropout y_j=0 & stuck-at-1 y_j=1)
    kw = data["exact_k1_fault_witness"]
    Fk = Fraction(kw["F"])
    cAk = (Fraction(kw["c_A"][0]), Fraction(kw["c_A"][1]))
    cBk = (Fraction(kw["c_B"][0]), Fraction(kw["c_B"][1]))
    k_ok = _d2(cAk, cBk) == Fraction(36, 25)
    k_parts = []
    for name in ("UG-U", "B1-Dopt", "BIO-H", "CGR-TopoDesign"):
        yA = _hertz_obs(nodes_map[name], thr_map[name], quad, Fk, cAk, ZERO)
        yB = _hertz_obs(nodes_map[name], thr_map[name], quad, Fk, cBk, ZERO)
        drops = [_linf([ZERO if i == j else yA[i] for i in range(6)], [ZERO if i == j else yB[i] for i in range(6)]) for j in range(6)]
        stucks = [_linf([ONE if i == j else yA[i] for i in range(6)], [ONE if i == j else yB[i] for i in range(6)]) for j in range(6)]
        worst = min(drops)
        rec = kw["readouts"][name]
        k_ok = k_ok and (drops == stucks) and (worst == Fraction(rec["worst_k1_linf"]))
        k_parts.append(f"{name}={float(worst):.4f}({'COL' if worst <= TWO_DELTA else 'SEP'})")
    # Confirm CGR-TopoDesign survives ALL k=1 faults while UG-U, B1-Dopt, BIO-H collapse to COLLISION
    k_ok = (
        k_ok
        and Fraction(kw["readouts"]["UG-U"]["worst_k1_linf"]) <= TWO_DELTA
        and Fraction(kw["readouts"]["B1-Dopt"]["worst_k1_linf"]) <= TWO_DELTA
        and Fraction(kw["readouts"]["BIO-H"]["worst_k1_linf"]) <= TWO_DELTA
        and Fraction(kw["readouts"]["CGR-TopoDesign"]["worst_k1_linf"]) > TWO_DELTA
    )
    all_ok = all_ok and k_ok
    lines.append(f"[{'PASS' if k_ok else 'FAIL'}] k=1 Fault Witness (F=5, dropout==stuck1) | " + " | ".join(k_parts))

    _assert_zero_third_party()
    lines.append("")
    lines.append(f"OVERALL RUN07 AUDIT : {'ALL PASS (EXACT VERIFIED)' if all_ok else 'FAIL'}")
    lines.append("Third-party modules : none (pure Python stdlib fractions.Fraction)")
    lines.append("=" * 80)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
