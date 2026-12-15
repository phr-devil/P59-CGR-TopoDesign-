"""Pure-stdlib exact rational verifier for P59 v4.2 Run14.

Independently verifies with zero third-party dependencies (`fractions.Fraction`):
  1. Budget conservation (sum T_i == 16), aperture [-1, 1]^2, and d_min >= 1/4 for all 7 uniform
     designs and all 4 hotspot 2x2 factorial arms;
  2. [P1-02] Hard NFE cap per seed (`5000 <= opt_nfe <= 80000` for every optimized seed; `opt_nfe == 0`
     for fixed baseline `Grid+Uniform-T`), plus monotonic common NFE checkpoint trajectories;
  3. [N04] Exact rational gain-noise witness sorted by per-channel EXCESS MARGIN
     e_i = |y_i(p) - y_i(q)| - 2 * delta_i(T_i).
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN14_JSON = ROOT / "runs" / "14_v4_fair_baselines_and_noise" / "run14_results.json"
REPORT_TXT = ROOT / "runs" / "14_v4_fair_baselines_and_noise" / "run14_verify_report.txt"

ZERO = Fraction(0)
ONE = Fraction(1)
R_SENS = Fraction(1, 20)
D_MIN_SQ = Fraction(1, 16)
NFE_MIN = 5000
NFE_MAX = 80000
CPS = ["10000", "20000", "40000", "60000", "80000"]

SENS_QUAD = [
    (Fraction(0), Fraction(0), Fraction(11, 60)),
    (Fraction(1, 2), Fraction(0), Fraction(1, 10)),
    (Fraction(-1, 2), Fraction(0), Fraction(1, 10)),
    (Fraction(0), Fraction(1, 2), Fraction(1, 10)),
    (Fraction(0), Fraction(-1, 2), Fraction(1, 10)),
    (Fraction(3, 5), Fraction(3, 5), Fraction(5, 48)),
    (Fraction(-3, 5), Fraction(3, 5), Fraction(5, 48)),
    (Fraction(3, 5), Fraction(-3, 5), Fraction(5, 48)),
    (Fraction(-3, 5), Fraction(-3, 5), Fraction(5, 48)),
]


def _f(s: str) -> Fraction:
    return Fraction(s)


def _obs_q(coords, thr, F_q, c_q):
    out = []
    for xi, ti in zip(coords, thr):
        acc = ZERO
        for qx, qy, wq in SENS_QUAD:
            px = xi[0] + R_SENS * qx
            py = xi[1] + R_SENS * qy
            d2 = (px - c_q[0]) ** 2 + (py - c_q[1]) ** 2
            acc += wq / (ONE + d2)
        u = (F_q * acc) / ti
        out.append(min(ONE, max(ZERO, u)))
    return out


def _check_design_q(cfg: dict) -> tuple[bool, Fraction, Fraction]:
    coords = [(_f(x), _f(y)) for x, y in cfg["coords"]]
    thr = [_f(t) for t in cfg["thresholds"]]
    ok_b = sum(thr) == Fraction(16) and all(t > ZERO for t in thr)
    ok_a = all(-ONE <= x <= ONE and -ONE <= y <= ONE for x, y in coords)
    min_d2 = min(
        (coords[i][0] - coords[j][0]) ** 2 + (coords[i][1] - coords[j][1]) ** 2
        for i in range(16)
        for j in range(i + 1, 16)
    )
    return ok_b and ok_a and (min_d2 >= D_MIN_SQ), sum(thr), min_d2


def _check_monotone_curve(curve: dict) -> bool:
    if not all(cp in curve for cp in CPS):
        return False
    vals = [float(curve[cp]) for cp in CPS]
    return all(vals[i] <= vals[i + 1] + 1e-9 for i in range(len(vals) - 1))


def _ug16():
    pts = [Fraction(-1) + Fraction(2 * k, 3) for k in range(4)]
    return [(x, y) for x in pts for y in pts], [ONE for _ in range(16)]


def main() -> int:
    data = json.loads(RUN14_JSON.read_text(encoding="utf-8"))
    lines = ["=== P59 v4.2 Run14 Pure-Stdlib Exact Rational Audit ==="]
    all_ok = True

    # 1. Uniform equal-NFE-cap showdown
    for name, entry in data["equal_nfe_baselines"].items():
        ok_g, s_t, min_d2 = _check_design_q(entry["best_design_rational"])
        seeds_detail = entry["seeds_detail"]
        ok_nfe = (len(seeds_detail) == 5) and all(NFE_MIN <= int(sr["opt_nfe"]) <= NFE_MAX for sr in seeds_detail)
        ok_cp = all(_check_monotone_curve(sr["nfe_curve"]) for sr in seeds_detail)
        ok = ok_g and ok_nfe and ok_cp
        all_ok = all_ok and ok
        lines.append(
            f"[{'PASS' if ok else 'FAIL'}] Uniform {name:16s} | sum_T={s_t} | d_min_sq={float(min_d2):.5f} | "
            f"opt_nfe_max={entry['opt_nfe_max']}<=80000 | mono_cp={ok_cp} | "
            f"Cert={entry['certified_sep_rate']['mean']:.4f} | TPD(1.0)={entry['tpd_F10_rate']['mean']:.4f}"
        )

    # 2. [P0-03] Hotspot 2x2 factorial arms
    for arm, entry in data["hotspot_2x2_factorial"].items():
        ok_g, s_t, min_d2 = _check_design_q(entry["best_design_rational"])
        seeds_detail = entry["seeds_detail"]
        if arm == "Grid+Uniform-T":
            ok_nfe = (len(seeds_detail) == 5) and all(int(sr["opt_nfe"]) == 0 for sr in seeds_detail)
        else:
            ok_nfe = (len(seeds_detail) == 5) and all(NFE_MIN <= int(sr["opt_nfe"]) <= NFE_MAX for sr in seeds_detail)
        ok_cp = all(_check_monotone_curve(sr["nfe_curve"]) for sr in seeds_detail)
        ok = ok_g and ok_nfe and ok_cp
        all_ok = all_ok and ok
        lines.append(
            f"[{'PASS' if ok else 'FAIL'}] Hot-2x2 {arm:25s} | opt_nfe_max={entry['opt_nfe_max']:5d}<=80000 | "
            f"rho={entry['hotspot_density_ratio']['mean']:.2f} | "
            f"HotMargin={entry['hotspot_weighted_sep_margin']['mean']:+.4f} | "
            f"HotTPD(0.5/1.0)={entry['hotspot_tpd_F05_rate']['mean']:.4f}/{entry['hotspot_tpd_F10_rate']['mean']:.4f} | "
            f"Cert={entry['certified_sep_rate']['mean']:.4f}"
        )

    # 3. [N04] Gain-noise excess-margin witness
    w = data["gain_noise_witness"]
    pF, pc = _f(w["p"]["F"]), (_f(w["p"]["c"][0]), _f(w["p"]["c"][1]))
    qF, qc = _f(w["q"]["F"]), (_f(w["q"]["c"][0]), _f(w["q"]["c"][1]))
    dg_ok = (abs(pF - qF) >= ONE) or ((pc[0] - qc[0]) ** 2 + (pc[1] - qc[1]) ** 2 >= ONE)

    ug_c, ug_t = _ug16()
    y_ug_p = _obs_q(ug_c, ug_t, pF, pc)
    y_ug_q = _obs_q(ug_c, ug_t, qF, qc)
    e_ug_sorted = sorted(
        [abs(a - b) - Fraction(2) * (Fraction(1, 100) + Fraction(1, 100) / t) for a, b, t in zip(y_ug_p, y_ug_q, ug_t)],
        reverse=True,
    )

    cgr_cfg = data["equal_nfe_baselines"]["CGR-16-v4"]["best_design_rational"]
    cg_c = [(_f(x), _f(y)) for x, y in cgr_cfg["coords"]]
    cg_t = [_f(t) for t in cgr_cfg["thresholds"]]
    y_cg_p = _obs_q(cg_c, cg_t, pF, pc)
    y_cg_q = _obs_q(cg_c, cg_t, qF, qc)
    e_cg_sorted = sorted(
        [abs(a - b) - Fraction(2) * (Fraction(1, 100) + Fraction(1, 100) / t) for a, b, t in zip(y_cg_p, y_cg_q, cg_t)],
        reverse=True,
    )

    ok_w = dg_ok and (e_ug_sorted[0] <= ZERO) and (e_cg_sorted[0] > ZERO)
    all_ok = all_ok and ok_w
    lines.append(
        f"[{'PASS' if ok_w else 'FAIL'}] Gain-noise excess-margin witness: d_g>=2={dg_ok}, "
        f"UG-16 e_(1)={float(e_ug_sorted[0]):.6f} <= 0, CGR-16-v4 e_(1)={float(e_cg_sorted[0]):.6f} > 0 "
        f"(e_(2)={float(e_cg_sorted[1]):.6f}, e_(3)={float(e_cg_sorted[2]):.6f})"
    )
    lines.append(f"OVERALL: {'ALL PASS' if all_ok else 'FAILED'}")

    report = "\n".join(lines) + "\n"
    REPORT_TXT.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
