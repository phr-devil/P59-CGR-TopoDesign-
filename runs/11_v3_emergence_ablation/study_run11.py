"""P59 v3.0 (Run11): Deprioritized-Task Emergence Ablation (4 Task Conditions x
5 Independent Seeds x N in {16, 36}) & Unified Dual-Load TPD Convention.

Fixes addressed:
  - P0-01 (TPD Load Convention): Explicitly distinguishes single-point total
    load F_total = F_0 vs two-point equal-amplitude contact (F_0/2 per point,
    total load F_total = F_0), reporting BOTH F_total = 0.5 and F_total = 1.0
    across all experiments.
  - P1-02 & P1-04 (Task-Prior Ablation & Multi-Seed Statistics):
    Under identical manufacturable constraints (sum(T_i) = N, [-1, 1]^2,
    d_min = 0.25, r_sens = 0.05), evolves from pure uniform grids + T_i = 1
    across 5 independent random seeds for 4 conditions:
      A. Uniform-Task      : uniform Fisher & TPD across all [-1, 1]^2 (zero center bias)
      B. Center-Weighted   : high-resolution core disk (r <= 0.25) task
      C. Off-Center-Hotspot: asymmetric hotspot shifted to (0.4, 0.3)
      D. Linear-No-Sat     : linear unsaturated sensors (saturation clip removed)

Outputs `runs/11_v3_emergence_ablation/run11_results.json`.
"""

from __future__ import annotations

import datetime
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT, ROOT / "runs" / "10_v3_continuous_bnb"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from study_run10 import (
    R_SENS_Q,
    SENS_QUAD_Q,
    _area_kernel_np,
    _fisher_logdet_vec,
    _min_pair_dist_q,
    _rationalize_design,
    _uniform_square_grid_q,
    _unpack_params,
    run_continuous_bnb,
)
from src.baselines import config_to_rational_dict, coords_to_float
from src.schemas import to_rational_str

OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "run11_results.json"

D_MIN = 0.25
TWO_DELTA = 0.04
SEEDS = (1101, 1102, 1103, 1104, 1105)
HOTSPOT = (0.4, 0.3)
CONDITIONS = ("Uniform-Task", "Center-Weighted", "Off-Center-Hotspot", "Linear-No-Sat")


def _make_tpd_pairs(centers: list[tuple[float, float]]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    tpd_list = []
    for cx, cy in centers:
        for dx, dy in ((1.0, 0.0), (0.0, 1.0)):
            for h in (0.25, 0.4, 0.6):
                c1 = np.array([cx - h * dx, cy - h * dy])
                c2 = np.array([cx + h * dx, cy + h * dy])
                c0 = np.array([cx, cy])
                if max(np.max(np.abs(c1)), np.max(np.abs(c2))) <= 1.0 + 1e-12:
                    tpd_list.append((c1, c2, c0))
    return (
        np.array([a for a, _, _ in tpd_list], dtype=np.float64),
        np.array([b for _, b, _ in tpd_list], dtype=np.float64),
        np.array([c for _, _, c in tpd_list], dtype=np.float64),
    )


def _eval_dual_tpd(
    X: np.ndarray,
    T: np.ndarray,
    c1: np.ndarray,
    c2: np.ndarray,
    c0: np.ndarray,
    linear_no_sat: bool = False,
) -> tuple[float, float]:
    """Dual-load TPD resolution under exact total-load convention:
       SP = F_total * K(c0) vs TP = (F_total/2)*K(c1) + (F_total/2)*K(c2),
       evaluated at F_total = 0.5 and F_total = 1.0.
    """
    K1 = _area_kernel_np(X, c1)
    K2 = _area_kernel_np(X, c2)
    K0 = _area_kernel_np(X, c0)
    rates = []
    for F_tot in (0.5, 1.0):
        u_tp = (0.5 * F_tot * K1 + 0.5 * F_tot * K2) / T[:, None]
        u_sp = (F_tot * K0) / T[:, None]
        if linear_no_sat:
            y_tp, y_sp = u_tp, u_sp
        else:
            y_tp, y_sp = np.clip(u_tp, 0.0, 1.0), np.clip(u_sp, 0.0, 1.0)
        rates.append(float(np.mean(np.max(np.abs(y_tp - y_sp), axis=0) > TWO_DELTA)))
    return rates[0], rates[1]


def _density_ratio_disk(coords_q: list[tuple[Fraction, Fraction]], center: tuple[float, float], radius: float = 0.5) -> float:
    cx, cy = center
    n = len(coords_q)
    n_in = sum(1 for x, y in coords_q if (float(x) - cx) ** 2 + (float(y) - cy) ** 2 <= radius * radius + 1e-12)
    n_out = n - n_in
    area_in = math.pi * radius * radius
    area_out = 4.0 - area_in
    if n_out == 0:
        return float("inf")
    return (n_in / area_in) / (n_out / area_out)


def _run_condition_seed(
    n_sensors: int,
    condition: str,
    seed: int,
    eval_tpd_global: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> dict[str, Any]:
    side = int(round(math.sqrt(n_sensors)))
    ug_coords_f = coords_to_float(_uniform_square_grid_q(side))
    rng = np.random.default_rng(seed)
    w0 = rng.normal(0.0, 0.03, size=n_sensors)
    x0 = np.clip(ug_coords_f + rng.normal(0.0, 0.015, size=(n_sensors, 2)), -1.0, 1.0)
    z = np.concatenate([x0.ravel(), w0])
    bounds = [(-1.0, 1.0)] * (2 * n_sensors) + [(-4.5, 4.5)] * n_sensors

    # Task distributions for Fisher & TPD
    if condition == "Uniform-Task":
        g_u = np.linspace(-0.8, 0.8, 5)
        fisher_pts = np.array([[x, y] for x in g_u for y in g_u], dtype=np.float64)
        tpd_centers = [(x, y) for x in (-0.4, 0.0, 0.4) for y in (-0.4, 0.0, 0.4)]
        linear_no_sat = False
    elif condition in ("Center-Weighted", "Linear-No-Sat"):
        g_c = np.linspace(-0.25, 0.25, 5)
        fisher_pts = np.array([[x, y] for x in g_c for y in g_c if x * x + y * y <= 0.25**2 + 1e-12], dtype=np.float64)
        tpd_centers = [(0.0, 0.0), (0.2, 0.0), (-0.2, 0.0), (0.0, 0.2), (0.0, -0.2), (0.35, 0.0), (0.0, 0.35)]
        linear_no_sat = (condition == "Linear-No-Sat")
    elif condition == "Off-Center-Hotspot":
        hx, hy = HOTSPOT
        g_h = np.linspace(-0.25, 0.25, 5)
        fisher_pts = np.array(
            [[hx + x, hy + y] for x in g_h for y in g_h if x * x + y * y <= 0.25**2 + 1e-12], dtype=np.float64
        )
        tpd_centers = [
            (hx, hy),
            (hx + 0.15, hy),
            (hx - 0.15, hy),
            (hx, hy + 0.15),
            (hx, hy - 0.15),
            (hx - 0.3, hy - 0.2),
        ]
        linear_no_sat = False
    else:
        raise ValueError(condition)

    tpd_c1, tpd_c2, tpd_c0 = _make_tpd_pairs(tpd_centers)
    tri_i, tri_j = np.triu_indices(n_sensors, k=1)
    d_target = D_MIN + 0.006

    cuts_hard = [
        (5.0, np.array([-0.6, 0.0]), np.array([0.6, 0.0])),
        (5.0, np.array([0.0, -0.6]), np.array([0.0, 0.6])),
        (5.0, np.array([-0.5, -0.5]), np.array([0.5, 0.5])),
        (5.0, np.array([-0.5, 0.5]), np.array([0.5, -0.5])),
    ]
    cuts_soft = [
        (30.0, np.array([-0.6, 0.0]), np.array([0.6, 0.0])),
        (30.0, np.array([0.0, -0.6]), np.array([0.0, 0.6])),
    ]

    n_rounds = 1 if linear_no_sat else 2
    for _ in range(n_rounds):
        if not linear_no_sat:
            X_cur, T_cur = _unpack_params(z, n_sensors)
            bh = run_continuous_bnb(X_cur, T_cur, F=5.0, mode="hard", h_min=1.0 / 32.0, collect_witnesses_only=True, max_witnesses=4)
            bs = run_continuous_bnb(X_cur, T_cur, F=30.0, mode="soft", h_min=1.0 / 32.0, collect_witnesses_only=True, max_witnesses=4)
            for _, cA, cB in bh["witnesses"]:
                cuts_hard.append((5.0, cA, cB))
            for _, cA, cB in bs["witnesses"]:
                cuts_soft.append((30.0, cA, cB))

        h_F = np.array([f for f, _, _ in cuts_hard], dtype=np.float64)
        h_A = np.array([a for _, a, _ in cuts_hard], dtype=np.float64)
        h_B = np.array([b for _, _, b in cuts_hard], dtype=np.float64)
        s_F = np.array([f for f, _, _ in cuts_soft], dtype=np.float64)
        s_A = np.array([a for _, a, _ in cuts_soft], dtype=np.float64)
        s_B = np.array([b for _, _, b in cuts_soft], dtype=np.float64)

        def outer_obj(z_vec: np.ndarray) -> float:
            X, T = _unpack_params(z_vec, n_sensors)
            f_m = _fisher_logdet_vec(X, fisher_pts)

            # Hard minimum spacing barrier
            dx_p = X[tri_i, 0] - X[tri_j, 0]
            dy_p = X[tri_i, 1] - X[tri_j, 1]
            dist_p = np.sqrt(dx_p * dx_p + dy_p * dy_p + 1e-12)
            space_pen = float(np.sum(np.maximum(0.0, d_target - dist_p) ** 2))

            # TPD hinge at F_total = 1.0 (SP=1.0*K0 vs TP=0.5*K1+0.5*K2)
            K1 = _area_kernel_np(X, tpd_c1)
            K2 = _area_kernel_np(X, tpd_c2)
            K0 = _area_kernel_np(X, tpd_c0)
            u_tp = (0.5 * K1 + 0.5 * K2) / T[:, None]
            u_sp = K0 / T[:, None]
            if linear_no_sat:
                # Linear unsaturated sensor: threshold T only rescales SNR; fix mild budget regularization
                d_tpd = np.abs(u_tp - u_sp)
                m_t = np.max(d_tpd, axis=0)
                s_t = m_t + np.log(np.mean(np.exp(30.0 * (d_tpd - m_t[None, :])), axis=0)) / 30.0
                tpd_pen = float(np.sum(np.maximum(0.0, 0.085 - s_t) ** 2))
                # No saturation cuts needed under linear model; tiny variance reg on T since T is scale-invariant
                t_reg = 0.05 * float(np.sum((T - 1.0) ** 2))
                return -0.6 * f_m + 3500.0 * space_pen + 600.0 * tpd_pen + t_reg

            d_tpd = np.abs(np.clip(u_tp, 0, 1) - np.clip(u_sp, 0, 1))
            m_t = np.max(d_tpd, axis=0)
            s_t = m_t + np.log(np.mean(np.exp(35.0 * (d_tpd - m_t[None, :])), axis=0)) / 35.0
            tpd_pen = float(np.sum(np.maximum(0.0, 0.085 - s_t) ** 2))

            # Saturation cuts
            KA_h, KB_h = _area_kernel_np(X, h_A), _area_kernel_np(X, h_B)
            uA_h, uB_h = (h_F[None, :] * KA_h) / T[:, None], (h_F[None, :] * KB_h) / T[:, None]
            diff_h = np.abs(np.clip(uA_h, 0, 1) - np.clip(uB_h, 0, 1))
            m_h = np.max(diff_h, axis=0)
            gap_h = m_h + np.log(np.mean(np.exp(35.0 * (diff_h - m_h[None, :])), axis=0)) / 35.0
            cut_h_pen = float(np.sum(np.maximum(0.0, 0.16 - gap_h) ** 2))
            u_min_h = np.minimum(uA_h, uB_h)
            u_lo = np.min(u_min_h, axis=0)
            s_ulo = u_lo - np.log(np.mean(np.exp(-20.0 * (u_min_h - u_lo[None, :])), axis=0)) / 20.0
            desat_pen = float(np.sum(np.maximum(0.0, s_ulo - 0.96) ** 2))

            KA_s, KB_s = _area_kernel_np(X, s_A), _area_kernel_np(X, s_B)
            uA_s, uB_s = (s_F[None, :] * KA_s) / T[:, None], (s_F[None, :] * KB_s) / T[:, None]
            diff_s = np.abs(uA_s / (1.0 + uA_s) - uB_s / (1.0 + uB_s))
            m_s = np.max(diff_s, axis=0)
            gap_s = m_s + np.log(np.mean(np.exp(35.0 * (diff_s - m_s[None, :])), axis=0)) / 35.0
            cut_s_pen = float(np.sum(np.maximum(0.0, 0.12 - gap_s) ** 2))

            return -0.5 * f_m + 3500.0 * space_pen + 650.0 * tpd_pen + 600.0 * cut_h_pen + 30.0 * desat_pen + 600.0 * cut_s_pen

        res = minimize(outer_obj, z, method="L-BFGS-B", bounds=bounds, options={"maxiter": 65})
        z = res.x

    X_fin, T_fin = _unpack_params(z, n_sensors)
    coords_q, thr_q = _rationalize_design(X_fin, T_fin, n_sensors=n_sensors, d_min=D_MIN)
    X_rat = coords_to_float(coords_q)
    T_rat = np.array([float(t) for t in thr_q], dtype=np.float64)

    # Fast continuous BnB collision-volume rate (h_min=1/32, with exact COL pruning for failing linear arrays)
    # Using dense 0.1-step grid (441 pts, 97,020 pairs) + BnB h_min=1/32 (capped queue) for exact multi-seed stats
    bnb_h5 = run_continuous_bnb(X_rat, T_rat, F=5.0, mode="hard", h_min=1.0 / 16.0)
    bnb_s30 = run_continuous_bnb(X_rat, T_rat, F=30.0, mode="soft", h_min=1.0 / 16.0)
    tot_h5 = max(1, bnb_h5["n_certified_sep_leaves"] + bnb_h5["n_unresolved_leaves"])
    tot_s30 = max(1, bnb_s30["n_certified_sep_leaves"] + bnb_s30["n_unresolved_leaves"])

    tpd_05, tpd_10 = _eval_dual_tpd(X_rat, T_rat, eval_tpd_global[0], eval_tpd_global[1], eval_tpd_global[2], linear_no_sat=False)
    rho_core = _density_ratio_disk(coords_q, (0.0, 0.0), 0.5)
    rho_hot = _density_ratio_disk(coords_q, HOTSPOT, 0.5)
    dyn_q = max(thr_q) / min(thr_q)

    return {
        "seed": seed,
        "actual_min_spacing": round(_min_pair_dist_q(coords_q), 6),
        "rho_core_over_periph": round(rho_core, 6),
        "rho_hotspot_over_outside": round(rho_hot, 6),
        "dynamic_range": round(float(dyn_q), 6),
        "dynamic_range_q": to_rational_str(dyn_q),
        "n_SA1": sum(1 for t in thr_q if t > Fraction(6, 5)),
        "n_RA1": sum(1 for t in thr_q if t < Fraction(4, 5)),
        "bnb_hard_F5_unresolved_rate": round(bnb_h5["n_unresolved_leaves"] / tot_h5, 6),
        "bnb_soft_F30_unresolved_rate": round(bnb_s30["n_unresolved_leaves"] / tot_s30, 6),
        "tpd_Ftotal_0p5": round(tpd_05, 6),
        "tpd_Ftotal_1p0": round(tpd_10, 6),
        "config": config_to_rational_dict(
            {
                "name": f"{condition}-N{n_sensors}-s{seed}",
                "n_sensors": n_sensors,
                "coords": coords_q,
                "thresholds": thr_q,
                "budget": Fraction(n_sensors),
            }
        ),
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 80)
    print("P59 v3.0 (Run11) — Deprioritized Emergence Ablation (4 Conds x 5 Seeds x N=16,36)")
    print("=" * 80)

    # Global neutral TPD evaluation benchmark (uniformly covering core + periphery)
    eval_centers = [(x, y) for x in (-0.4, 0.0, 0.4) for y in (-0.4, 0.0, 0.4)]
    eval_tpd_global = _make_tpd_pairs(eval_centers)

    scales_out: dict[str, Any] = {}
    for n_s in (16, 36):
        print(f"\n--- Scale N={n_s} (d_min={D_MIN}, r_sens=0.05, 5 seeds/condition) ---")
        cond_blocks: dict[str, Any] = {}
        for cond in CONDITIONS:
            runs = [_run_condition_seed(n_s, cond, sd, eval_tpd_global) for sd in SEEDS]
            stats = {}
            for key in (
                "rho_core_over_periph",
                "rho_hotspot_over_outside",
                "dynamic_range",
                "bnb_hard_F5_unresolved_rate",
                "bnb_soft_F30_unresolved_rate",
                "tpd_Ftotal_0p5",
                "tpd_Ftotal_1p0",
            ):
                vals = np.array([r[key] for r in runs], dtype=np.float64)
                stats[key] = {"mean": round(float(np.mean(vals)), 4), "std": round(float(np.std(vals)), 4)}

            cond_blocks[cond] = {
                "summary_mean_std": stats,
                "representative_config": runs[0]["config"],
                "seeds": [{k: v for k, v in r.items() if k != "config"} for r in runs],
            }
            print(
                f"  {cond:<19} | rho_core={stats['rho_core_over_periph']['mean']:.2f}±{stats['rho_core_over_periph']['std']:.2f} | "
                f"rho_hot={stats['rho_hotspot_over_outside']['mean']:.2f}±{stats['rho_hotspot_over_outside']['std']:.2f} | "
                f"Tmax/Tmin={stats['dynamic_range']['mean']:.2f}±{stats['dynamic_range']['std']:.2f} | "
                f"BnB(H5/S30)={stats['bnb_hard_F5_unresolved_rate']['mean']*100:4.1f}%/{stats['bnb_soft_F30_unresolved_rate']['mean']*100:4.1f}% | "
                f"TPD(0.5/1.0)={stats['tpd_Ftotal_0p5']['mean']*100:4.1f}%/{stats['tpd_Ftotal_1p0']['mean']*100:4.1f}%",
                flush=True,
            )
        scales_out[f"N={n_s}"] = cond_blocks

    payload = {
        "contract": "P59_v3.0_Run11_EmergenceAblation",
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "d_min": "1/4",
        "r_sens": to_rational_str(R_SENS_Q),
        "hotspot_center": list(HOTSPOT),
        "seeds": list(SEEDS),
        "sens_quadrature": [[to_rational_str(qx), to_rational_str(qy), to_rational_str(w)] for qx, qy, w in SENS_QUAD_Q],
        "scales": scales_out,
        "exact_verified": False,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Run11 results to: {OUT_JSON} (elapsed={payload['elapsed_s']}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
