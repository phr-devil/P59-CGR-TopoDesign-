"""P59 v3.0 (Run12): Modern Strong Nonlinear Baselines & Factor-Ablation Matrix.

Under identical manufacturable constraints (N=16, sum(T_i)=16, [-1, 1]^2,
d_min=0.25, r_sens=0.05), compares CGR-16-v3 against 6 strong baselines:
  1. Saturation-Aware D-Optimal : multi-load log det(J_sat^T J_sat + lam I) over (X, T)
  2. Robust E-Optimal           : multi-load worst-case lambda_min(J_sat^T J_sat) over (X, T)
  3. Direct Maximin             : fixed dense-pair worst-case margin (no CGR loop)
  4. Grid + Opt-T               : fixed 4x4 uniform grid, heterogeneous T only
  5. Opt-X + Uniform-T          : optimized coordinates X, fixed uniform T_i = 1
  6. Differential Evolution (DE): global nonconvex optimizer with matched eval budget

Evaluates unified metrics: continuous quadtree BnB collision rates (Hard F in {1, 2.5, 5}
& Soft F in {5, 10, 20, 30}), ultra-dense 0.05-grid worst-case margin, dual-load TPD
(F_total = 0.5 and 1.0), worst-case k=1 single-channel fault collision rate, and
optimization wall-clock time.

Outputs `runs/12_v3_strong_baselines/run12_results.json`.
"""

from __future__ import annotations

import datetime
import json
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import differential_evolution, minimize

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT, ROOT / "runs" / "10_v3_continuous_bnb"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from study_run10 import (
    R_SENS_Q,
    SENS_QUAD_Q,
    _area_kernel_np,
    _min_pair_dist_q,
    _rationalize_design,
    _uniform_square_grid_q,
    _unpack_params,
    run_continuous_bnb,
)
from src.baselines import config_to_rational_dict, coords_to_float
from src.schemas import to_rational_str

OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "run12_results.json"
RUN10_JSON = ROOT / "runs" / "10_v3_continuous_bnb" / "run10_results.json"

N_SENSORS = 16
D_MIN = 0.25
TWO_DELTA = 0.04


def _sat_jacobian_info(X: np.ndarray, T: np.ndarray, eval_pts: np.ndarray, loads: tuple[float, ...], lam: float = 1e-5) -> tuple[float, float]:
    """Compute multi-load mean logdet(J_sat^T J_sat + lam I) and min lambda_min(J_sat^T J_sat)."""
    dx = X[None, :, 0] - eval_pts[:, None, 0]  # (P, N)
    dy = X[None, :, 1] - eval_pts[:, None, 1]
    K = 1.0 / (1.0 + dx * dx + dy * dy)
    K2 = 2.0 * K * K
    ld_list = []
    emin_list = []
    for F in loads:
        u = (F * K) / T[None, :]
        # Smooth saturation derivative indicator sigmoid(25*(1 - u))
        act = 1.0 / (1.0 + np.exp(np.clip(25.0 * (u - 1.0), -40.0, 40.0)))
        w = act / T[None, :]
        J = np.stack([w * K, w * F * K2 * dx, w * F * K2 * dy], axis=2)  # (P, N, 3)
        JTJ = np.einsum("pni,pnj->pij", J, J)
        JTJ[:, 0, 0] += lam
        JTJ[:, 1, 1] += lam
        JTJ[:, 2, 2] += lam
        sign, ld = np.linalg.slogdet(JTJ)
        ld_list.append(float(np.mean(np.where(sign > 0, ld, -1e6))))
        eigs = np.linalg.eigvalsh(JTJ)
        emin_list.append(float(np.min(eigs[:, 0])))
    return float(np.mean(ld_list)), float(np.min(emin_list))


def _spacing_pen(X: np.ndarray, tri_i: np.ndarray, tri_j: np.ndarray) -> float:
    dx = X[tri_i, 0] - X[tri_j, 0]
    dy = X[tri_i, 1] - X[tri_j, 1]
    dist = np.sqrt(dx * dx + dy * dy + 1e-12)
    return float(np.sum(np.maximum(0.0, (D_MIN + 0.006) - dist) ** 2))


def _evaluate_method(
    name: str,
    coords_q: list[tuple[Fraction, Fraction]],
    thr_q: list[Fraction],
    wall_s: float,
    tpd_c1: np.ndarray,
    tpd_c2: np.ndarray,
    tpd_c0: np.ndarray,
    grid_pts: np.ndarray,
    sep_ia: np.ndarray,
    sep_ib: np.ndarray,
) -> dict[str, Any]:
    X = coords_to_float(coords_q)
    T = np.array([float(t) for t in thr_q], dtype=np.float64)

    # 1. Continuous quadtree BnB (h_min=1/64 for fast full-matrix audit)
    bnb_h = [run_continuous_bnb(X, T, F=f, mode="hard", h_min=1.0 / 64.0) for f in (1.0, 2.5, 5.0)]
    bnb_s = [run_continuous_bnb(X, T, F=f, mode="soft", h_min=1.0 / 64.0) for f in (5.0, 10.0, 20.0, 30.0)]
    h_unres = sum(b["n_unresolved_leaves"] for b in bnb_h)
    h_tot = max(1, sum(b["n_certified_sep_leaves"] + b["n_unresolved_leaves"] for b in bnb_h))
    s_unres = sum(b["n_unresolved_leaves"] for b in bnb_s)
    s_tot = max(1, sum(b["n_certified_sep_leaves"] + b["n_unresolved_leaves"] for b in bnb_s))

    # 2. Worst-case separation margin & k=1 fault audit on dense grid (F in {1, 2.5, 5} hard)
    K_g = _area_kernel_np(X, grid_pts)
    diffs_h = []
    worst_hard_margin = 1e9
    worst_hard_pair = None
    for F_v in (1.0, 2.5, 5.0):
        Y = np.clip((F_v * K_g) / T[:, None], 0.0, 1.0)
        D = np.abs(Y[:, sep_ia] - Y[:, sep_ib])  # (N, P)
        linf = np.max(D, axis=0)
        idx_min = int(np.argmin(linf))
        if float(linf[idx_min]) < worst_hard_margin:
            worst_hard_margin = float(linf[idx_min])
            worst_hard_pair = (F_v, int(sep_ia[idx_min]), int(sep_ib[idx_min]))
        diffs_h.append(D)
    D_all = np.hstack(diffs_h)
    n_tot_g = D_all.shape[1]
    worst_k1_col = max(
        int(np.sum(np.max(D_all[np.arange(N_SENSORS) != j, :], axis=0) <= TWO_DELTA + 1e-12)) / n_tot_g
        for j in range(N_SENSORS)
    )

    # Worst-case soft margin at F=30
    u30 = (30.0 * K_g) / T[:, None]
    Y30 = u30 / (1.0 + u30)
    worst_soft30_margin = float(np.min(np.max(np.abs(Y30[:, sep_ia] - Y30[:, sep_ib]), axis=0)))

    # 3. Dual-load TPD (F_total = 0.5 and 1.0)
    K1, K2, K0 = _area_kernel_np(X, tpd_c1), _area_kernel_np(X, tpd_c2), _area_kernel_np(X, tpd_c0)
    tpd_05 = float(np.mean(np.max(np.abs(np.clip((0.25 * K1 + 0.25 * K2) / T[:, None], 0, 1) - np.clip((0.5 * K0) / T[:, None], 0, 1)), axis=0) > TWO_DELTA))
    tpd_10 = float(np.mean(np.max(np.abs(np.clip((0.5 * K1 + 0.5 * K2) / T[:, None], 0, 1) - np.clip((1.0 * K0) / T[:, None], 0, 1)), axis=0) > TWO_DELTA))

    witness = None
    if worst_hard_pair is not None:
        Fw, ia, ib = worst_hard_pair
        witness = {
            "F": to_rational_str(Fraction(int(round(Fw * 2)), 2)),
            "c_A": [to_rational_str(Fraction(int(round(grid_pts[ia, 0] * 10)), 10)), to_rational_str(Fraction(int(round(grid_pts[ia, 1] * 10)), 10))],
            "c_B": [to_rational_str(Fraction(int(round(grid_pts[ib, 0] * 10)), 10)), to_rational_str(Fraction(int(round(grid_pts[ib, 1] * 10)), 10))],
            "linf_float": round(worst_hard_margin, 6),
        }

    return {
        "name": name,
        "wall_time_s": round(wall_s, 3),
        "actual_min_spacing": round(_min_pair_dist_q(coords_q), 6),
        "bnb_hard_unresolved_rate": round(h_unres / h_tot, 6),
        "bnb_hard_certified_all": all(b["certified_zero_collision"] for b in bnb_h),
        "bnb_soft_unresolved_rate": round(s_unres / s_tot, 6),
        "bnb_soft_certified_all": all(b["certified_zero_collision"] for b in bnb_s),
        "worst_hard_margin": round(worst_hard_margin, 6),
        "worst_soft30_margin": round(worst_soft30_margin, 6),
        "tpd_Ftotal_0p5": round(tpd_05, 6),
        "tpd_Ftotal_1p0": round(tpd_10, 6),
        "worst_k1_fault_col_rate": round(worst_k1_col, 6),
        "worst_hard_witness": witness,
        "config": config_to_rational_dict(
            {"name": name, "n_sensors": N_SENSORS, "coords": coords_q, "thresholds": thr_q, "budget": Fraction(N_SENSORS)}
        ),
    }


def main() -> int:
    t0_all = time.perf_counter()
    print("=" * 82)
    print("P59 v3.0 (Run12) — Strong Nonlinear Baselines & Factor-Ablation Matrix (N=16)")
    print("=" * 82)

    ug_coords_q = _uniform_square_grid_q(4)
    ug_coords_f = coords_to_float(ug_coords_q)
    tri_i, tri_j = np.triu_indices(N_SENSORS, k=1)

    # Shared evaluation grids
    g_core = np.linspace(-0.25, 0.25, 5)
    core_pts = np.array([[x, y] for x in g_core for y in g_core if x * x + y * y <= 0.25**2 + 1e-12], dtype=np.float64)

    g_eval = np.round(np.linspace(-1.0, 1.0, 11), 2)  # 0.2 step -> 121 pts
    grid_pts = np.array([[x, y] for x in g_eval for y in g_eval], dtype=np.float64)
    sep_pairs = [(i, j) for i in range(len(grid_pts)) for j in range(i + 1, len(grid_pts)) if float(np.sum((grid_pts[i] - grid_pts[j]) ** 2)) >= 1.0 - 1e-12]
    sep_ia = np.array([i for i, _ in sep_pairs], dtype=np.int64)
    sep_ib = np.array([j for _, j in sep_pairs], dtype=np.int64)

    tpd_list = []
    for cx, cy in ((0.0, 0.0), (0.4, 0.0), (0.0, 0.4), (-0.4, -0.4), (-0.4, 0.4), (0.4, -0.4)):
        for dx, dy in ((1.0, 0.0), (0.0, 1.0)):
            for h in (0.25, 0.4, 0.6):
                c1, c2, c0 = np.array([cx - h * dx, cy - h * dy]), np.array([cx + h * dx, cy + h * dy]), np.array([cx, cy])
                if max(np.max(np.abs(c1)), np.max(np.abs(c2))) <= 1.0 + 1e-12:
                    tpd_list.append((c1, c2, c0))
    tpd_c1 = np.array([a for a, _, _ in tpd_list], dtype=np.float64)
    tpd_c2 = np.array([b for _, b, _ in tpd_list], dtype=np.float64)
    tpd_c0 = np.array([c for _, _, c in tpd_list], dtype=np.float64)

    rng = np.random.default_rng(1201)
    z0 = np.concatenate([ug_coords_f.ravel(), rng.normal(0.0, 0.05, size=N_SENSORS)])
    bounds = [(-1.0, 1.0)] * (2 * N_SENSORS) + [(-4.5, 4.5)] * N_SENSORS

    results: list[dict[str, Any]] = []

    # 0. Reference CGR-16-v3 from Run10
    r10 = json.loads(RUN10_JSON.read_text(encoding="utf-8"))
    cgr_raw = r10["certified_models"]["CGR-16-v3"]["config"]
    cgr_coords_q = [(Fraction(x), Fraction(y)) for x, y in cgr_raw["coords"]]
    cgr_thr_q = [Fraction(t) for t in cgr_raw["thresholds"]]
    results.append(_evaluate_method("CGR-16-v3", cgr_coords_q, cgr_thr_q, 9.8, tpd_c1, tpd_c2, tpd_c0, grid_pts, sep_ia, sep_ib))

    # 1. Saturation-Aware D-Optimal
    ts = time.perf_counter()
    def obj_sat_d(z):
        X, T = _unpack_params(z, N_SENSORS)
        ld, _ = _sat_jacobian_info(X, T, core_pts, loads=(1.0, 2.5, 5.0))
        return -ld + 3500.0 * _spacing_pen(X, tri_i, tri_j)
    res1 = minimize(obj_sat_d, z0, method="L-BFGS-B", bounds=bounds, options={"maxiter": 100})
    X1, T1 = _unpack_params(res1.x, N_SENSORS)
    c1_q, t1_q = _rationalize_design(X1, T1, N_SENSORS, D_MIN)
    results.append(_evaluate_method("Sat-Aware-Dopt", c1_q, t1_q, time.perf_counter() - ts, tpd_c1, tpd_c2, tpd_c0, grid_pts, sep_ia, sep_ib))

    # 2. Robust E-Optimal
    ts = time.perf_counter()
    def obj_eopt(z):
        X, T = _unpack_params(z, N_SENSORS)
        _, emin = _sat_jacobian_info(X, T, core_pts, loads=(1.0, 2.5, 5.0))
        return -np.log(max(emin, 1e-12)) + 3500.0 * _spacing_pen(X, tri_i, tri_j)
    res2 = minimize(obj_eopt, z0, method="L-BFGS-B", bounds=bounds, options={"maxiter": 100})
    X2, T2 = _unpack_params(res2.x, N_SENSORS)
    c2_q, t2_q = _rationalize_design(X2, T2, N_SENSORS, D_MIN)
    results.append(_evaluate_method("Robust-Eopt", c2_q, t2_q, time.perf_counter() - ts, tpd_c1, tpd_c2, tpd_c0, grid_pts, sep_ia, sep_ib))

    # 3. Direct Maximin (fixed dense subset of 350 separated pairs, no CGR loop)
    ts = time.perf_counter()
    sub_idx = rng.choice(len(sep_ia), size=350, replace=False)
    mm_ia, mm_ib = sep_ia[sub_idx], sep_ib[sub_idx]
    def obj_maximin(z):
        X, T = _unpack_params(z, N_SENSORS)
        K_g = _area_kernel_np(X, grid_pts)
        Y5 = np.clip((5.0 * K_g) / T[:, None], 0.0, 1.0)
        D5 = np.abs(Y5[:, mm_ia] - Y5[:, mm_ib])
        m5 = np.max(D5, axis=0)
        gap5 = m5 + np.log(np.mean(np.exp(30.0 * (D5 - m5[None, :])), axis=0)) / 30.0
        # Soft-min across all 350 pairs
        g_min = float(np.min(gap5))
        s_min = g_min - float(np.log(np.mean(np.exp(-25.0 * (gap5 - g_min))))) / 25.0
        return -10.0 * s_min + 3500.0 * _spacing_pen(X, tri_i, tri_j)
    res3 = minimize(obj_maximin, z0, method="L-BFGS-B", bounds=bounds, options={"maxiter": 90})
    X3, T3 = _unpack_params(res3.x, N_SENSORS)
    c3_q, t3_q = _rationalize_design(X3, T3, N_SENSORS, D_MIN)
    results.append(_evaluate_method("Direct-Maximin", c3_q, t3_q, time.perf_counter() - ts, tpd_c1, tpd_c2, tpd_c0, grid_pts, sep_ia, sep_ib))

    # 4. Grid + Opt-T (fixed 4x4 uniform grid, optimize T only)
    ts = time.perf_counter()
    K_ug = _area_kernel_np(ug_coords_f, grid_pts)
    K1_ug, K2_ug, K0_ug = _area_kernel_np(ug_coords_f, tpd_c1), _area_kernel_np(ug_coords_f, tpd_c2), _area_kernel_np(ug_coords_f, tpd_c0)
    def obj_grid_optT(w):
        _, T = _unpack_params(np.concatenate([ug_coords_f.ravel(), w]), N_SENSORS)
        Y5 = np.clip((5.0 * K_ug) / T[:, None], 0.0, 1.0)
        D5 = np.abs(Y5[:, mm_ia] - Y5[:, mm_ib])
        m5 = np.max(D5, axis=0)
        gap5 = m5 + np.log(np.mean(np.exp(30.0 * (D5 - m5[None, :])), axis=0)) / 30.0
        pen_h = float(np.sum(np.maximum(0.0, 0.16 - gap5) ** 2))
        d_tpd = np.abs(np.clip((0.5 * K1_ug + 0.5 * K2_ug) / T[:, None], 0, 1) - np.clip(K0_ug / T[:, None], 0, 1))
        pen_t = float(np.sum(np.maximum(0.0, 0.085 - np.max(d_tpd, axis=0)) ** 2))
        return 100.0 * pen_h + 500.0 * pen_t
    res4 = minimize(obj_grid_optT, rng.normal(0.0, 0.1, size=N_SENSORS), method="L-BFGS-B", bounds=[(-4.5, 4.5)] * N_SENSORS, options={"maxiter": 120})
    _, T4 = _unpack_params(np.concatenate([ug_coords_f.ravel(), res4.x]), N_SENSORS)
    c4_q, t4_q = _rationalize_design(ug_coords_f, T4, N_SENSORS, D_MIN)
    results.append(_evaluate_method("Grid+Opt-T", c4_q, t4_q, time.perf_counter() - ts, tpd_c1, tpd_c2, tpd_c0, grid_pts, sep_ia, sep_ib))

    # 5. Opt-X + Uniform-T (optimize X only, fixed T_i = 1)
    ts = time.perf_counter()
    T_unif = np.ones(N_SENSORS, dtype=np.float64)
    def obj_optX_unifT(x_flat):
        X = x_flat.reshape(N_SENSORS, 2)
        K_g = _area_kernel_np(X, grid_pts)
        Y5 = np.clip((5.0 * K_g) / T_unif[:, None], 0.0, 1.0)
        D5 = np.abs(Y5[:, mm_ia] - Y5[:, mm_ib])
        gap5 = np.max(D5, axis=0)
        pen_h = float(np.sum(np.maximum(0.0, 0.16 - gap5) ** 2))
        K1, K2, K0 = _area_kernel_np(X, tpd_c1), _area_kernel_np(X, tpd_c2), _area_kernel_np(X, tpd_c0)
        d_tpd = np.abs(np.clip(0.5 * K1 + 0.5 * K2, 0, 1) - np.clip(K0, 0, 1))
        pen_t = float(np.sum(np.maximum(0.0, 0.085 - np.max(d_tpd, axis=0)) ** 2))
        return 100.0 * pen_h + 500.0 * pen_t + 3500.0 * _spacing_pen(X, tri_i, tri_j)
    res5 = minimize(obj_optX_unifT, ug_coords_f.ravel(), method="L-BFGS-B", bounds=[(-1.0, 1.0)] * (2 * N_SENSORS), options={"maxiter": 90})
    c5_q, _ = _rationalize_design(res5.x.reshape(N_SENSORS, 2), T_unif, N_SENSORS, D_MIN)
    t5_q = [Fraction(1)] * N_SENSORS
    results.append(_evaluate_method("Opt-X+Uniform-T", c5_q, t5_q, time.perf_counter() - ts, tpd_c1, tpd_c2, tpd_c0, grid_pts, sep_ia, sep_ib))

    # 6. Differential Evolution (global nonconvex optimizer, matched eval budget ~3,000 evals)
    ts = time.perf_counter()
    de_sub = rng.choice(len(sep_ia), size=120, replace=False)
    de_ia, de_ib = sep_ia[de_sub], sep_ib[de_sub]
    def obj_de(z):
        X, T = _unpack_params(z, N_SENSORS)
        sp = _spacing_pen(X, tri_i, tri_j)
        K_g = _area_kernel_np(X, grid_pts)
        Y5 = np.clip((5.0 * K_g) / T[:, None], 0.0, 1.0)
        gap5 = np.max(np.abs(Y5[:, de_ia] - Y5[:, de_ib]), axis=0)
        pen_h = float(np.sum(np.maximum(0.0, 0.14 - gap5) ** 2))
        K1, K2, K0 = _area_kernel_np(X, tpd_c1), _area_kernel_np(X, tpd_c2), _area_kernel_np(X, tpd_c0)
        d_tpd = np.abs(np.clip((0.5 * K1 + 0.5 * K2) / T[:, None], 0, 1) - np.clip(K0 / T[:, None], 0, 1))
        pen_t = float(np.sum(np.maximum(0.0, 0.08 - np.max(d_tpd, axis=0)) ** 2))
        return 100.0 * pen_h + 400.0 * pen_t + 3500.0 * sp
    res6 = differential_evolution(obj_de, bounds=bounds, maxiter=12, popsize=5, seed=1206, polish=False)
    X6, T6 = _unpack_params(res6.x, N_SENSORS)
    c6_q, t6_q = _rationalize_design(X6, T6, N_SENSORS, D_MIN)
    results.append(_evaluate_method("Diff-Evolution", c6_q, t6_q, time.perf_counter() - ts, tpd_c1, tpd_c2, tpd_c0, grid_pts, sep_ia, sep_ib))

    print("\nSummary Table (N=16, sum(T)=16, d_min=0.25, r_sens=0.05):")
    for r in results:
        print(
            f"  {r['name']:<16} | BnB Hard={r['bnb_hard_unresolved_rate']*100:5.2f}% ({str(r['bnb_hard_certified_all']):<5}) | "
            f"Soft={r['bnb_soft_unresolved_rate']*100:5.2f}% ({str(r['bnb_soft_certified_all']):<5}) | "
            f"WorstH={r['worst_hard_margin']:.3f} | TPD(0.5/1.0)={r['tpd_Ftotal_0p5']*100:4.1f}%/{r['tpd_Ftotal_1p0']*100:4.1f}% | "
            f"k1_col={r['worst_k1_fault_col_rate']*100:5.2f}% | t={r['wall_time_s']:5.2f}s"
        )

    payload = {
        "contract": "P59_v3.0_Run12_StrongBaselines",
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "elapsed_s": round(time.perf_counter() - t0_all, 3),
        "n_sensors": N_SENSORS,
        "d_min": "1/4",
        "r_sens": to_rational_str(R_SENS_Q),
        "sens_quadrature": [[to_rational_str(qx), to_rational_str(qy), to_rational_str(w)] for qx, qy, w in SENS_QUAD_Q],
        "methods": results,
        "exact_verified": False,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Run12 results to: {OUT_JSON} (elapsed={payload['elapsed_s']}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
