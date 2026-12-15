"""P59 v3.0 (Run09): Zero-dependency exact rational verifier for FEM readout
clipping bounds, force equilibrium, and clamped-contraction local cross-model
interval certificates.

Strictly Python stdlib (`fractions.Fraction`, `json`, `sys`, `pathlib`).
Zero third-party imports and zero floating-point tolerances.
Verifies `runs/09_v3_fem_physics/run09_results.json`:
  1. All FEM mesh convergence and 5-level thickness sweep force-balance errors
     strictly < 1e-10.
  2. All clipped Hertzian W1/W2 and thickness-sweep readouts and linf diffs
     lie strictly inside [0, 1].
  3. Exact Fraction recomputation of all clamped-contraction local cross-model
     witnesses: verifies sound enclosure y_lo <= y_fem <= y_hi on every channel,
     clamped contraction to [0, 1], and exact band gap > 2*delta = 1/25.
Outputs `runs/09_v3_fem_physics/run09_verify_report.txt`.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.schemas import to_rational_str

RESULTS_PATH = Path(__file__).resolve().parent / "run09_results.json"
REPORT_PATH = Path(__file__).resolve().parent / "run09_verify_report.txt"

ZERO = Fraction(0)
ONE = Fraction(1)
TWO_DELTA = Fraction(1, 25)
BAL_TOL = Fraction(1, 10**10)


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "matplotlib", "sympy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_run09.py: {loaded}")


def _clip01(q: Fraction) -> Fraction:
    return min(ONE, max(ZERO, q))


def main() -> int:
    _assert_zero_third_party()
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))

    lines = [
        "=" * 80,
        "P59 v3.0 (Run09) — verify_run09.py Exact Rational Audit (stdlib Fraction only)",
        "=" * 80,
    ]
    all_ok = True

    # 1. Mesh convergence force balance & readout bounds
    mc = data["mesh_convergence_hp05"]["levels"]
    mc_ok = True
    for lvl in ("Coarse", "Medium", "Fine"):
        blk = mc[lvl]
        bal = blk["force_balance"]
        bal_ok = bool(bal["passed"]) and Fraction(str(bal["rel_err_z"])) < BAL_TOL
        rng_ok = all(
            ZERO <= Fraction(str(v["readout_range"][0])) <= Fraction(str(v["readout_range"][1])) <= ONE
            and ZERO <= Fraction(str(v["max_pair_linf"])) <= ONE
            for v in blk["uz_layouts"].values()
        )
        mc_ok = mc_ok and bal_ok and rng_ok
    all_ok = all_ok and mc_ok
    lines.append(
        f"[{'PASS' if mc_ok else 'FAIL'}] Mesh convergence (Coarse/Medium/Fine) | "
        f"all bal < 1e-10, all clipped readouts & diffs in [0, 1]"
    )

    # 2. Clipped Hertzian FEM W1/W2 unit-interval bounds
    hz = data["hertz_clipped_fem_hp05"]
    hz_ok = True
    for w_lbl, w_blk in hz.items():
        for m, rec in w_blk.items():
            ya_ok = all(ZERO <= Fraction(str(v)) <= ONE for v in rec["y_A_clipped"])
            yb_ok = all(ZERO <= Fraction(str(v)) <= ONE for v in rec["y_B_clipped"])
            l_ok = ZERO <= Fraction(str(rec["linf"])) <= ONE
            hz_ok = hz_ok and ya_ok and yb_ok and l_ok
    all_ok = all_ok and hz_ok
    lines.append(f"[{'PASS' if hz_ok else 'FAIL'}] Clipped FEM Hertzian W1 & W2 | all channel readouts & linf in [0, 1]")

    # 3. 5-level unified-reference sweep (3 observables: uz, eps_zz, sigma_zz)
    unif = data["unified_ref_thickness_sweep"]["levels"]
    u_ok = len(unif) == 5
    for lv in unif:
        bal = lv["force_balance"]
        u_ok = u_ok and bool(bal["passed"]) and Fraction(str(bal["rel_err_z"])) < BAL_TOL
        for obs in ("uz", "eps_zz", "sigma_zz"):
            for rec in lv["observables"][obs]["layouts"].values():
                u_ok = (
                    u_ok
                    and ZERO <= Fraction(str(rec["readout_range"][0])) <= Fraction(str(rec["readout_range"][1])) <= ONE
                    and ZERO <= Fraction(str(rec["max_pair_linf"])) <= ONE
                )
    all_ok = all_ok and u_ok
    lines.append(f"[{'PASS' if u_ok else 'FAIL'}] 5-level unified-ref sweep (uz, eps_zz, sigma_zz) | 5/5 bal < 1e-10, all in [0, 1]")

    # 4. Exact Fraction clamped-contraction local cross-model witnesses
    cert = data["clamped_contraction_local_cert"]
    wits = cert["exact_rational_witnesses"]
    cgr_T = [Fraction(t) for t in data["configs"]["CGR-TopoDesign"]["thresholds"]]
    w_pass = 0
    for w in wits:
        sA = [Fraction(v) for v in w["s_ana_A"]]
        dA = [Fraction(v) for v in w["delta_s_A"]]
        sB = [Fraction(v) for v in w["s_ana_B"]]
        dB = [Fraction(v) for v in w["delta_s_B"]]
        yFA = [Fraction(v) for v in w["y_fem_A"]]
        yFB = [Fraction(v) for v in w["y_fem_B"]]

        yAlo = [_clip01((sa - ds) / t) for sa, ds, t in zip(sA, dA, cgr_T)]
        yAhi = [_clip01((sa + ds) / t) for sa, ds, t in zip(sA, dA, cgr_T)]
        yBlo = [_clip01((sb - ds) / t) for sb, ds, t in zip(sB, dB, cgr_T)]
        yBhi = [_clip01((sb + ds) / t) for sb, ds, t in zip(sB, dB, cgr_T)]

        enc_ok = all(lo <= yf <= hi for lo, yf, hi in zip(yAlo, yFA, yAhi)) and all(
            lo <= yf <= hi for lo, yf, hi in zip(yBlo, yFB, yBhi)
        )
        bg = max(max(a_lo - b_hi, b_lo - a_hi) for a_lo, a_hi, b_lo, b_hi in zip(yAlo, yAhi, yBlo, yBhi))
        fem_gap = max(abs(a - b) for a, b in zip(yFA, yFB))
        # Exact mathematical implication: band_gap > 1/25 => true physical FEM gap > 1/25
        ok_w = enc_ok and bg == Fraction(w["exact_band_gap"]) and bg > TWO_DELTA and fem_gap >= bg
        if ok_w:
            w_pass += 1
    wits_ok = len(wits) >= 4 and w_pass == len(wits)
    all_ok = all_ok and wits_ok
    lines.append(
        f"[{'PASS' if wits_ok else 'FAIL'}] Clamped-contraction exact rational witnesses: {w_pass}/{len(wits)} PASS "
        f"(enclosure & band_gap > 1/25 => fem_gap >= band_gap)"
    )

    _assert_zero_third_party()
    lines.append("")
    lines.append(f"OVERALL RUN09 AUDIT : {'ALL PASS (EXACT VERIFIED)' if all_ok else 'FAIL'}")
    lines.append("Third-party modules : none (pure Python stdlib fractions.Fraction)")
    lines.append("=" * 80)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
