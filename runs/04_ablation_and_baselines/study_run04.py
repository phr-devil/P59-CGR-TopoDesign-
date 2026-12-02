"""Batch 2 (Run04): 3D FEM 2x2 ablation, Fisher D-optimal strong baseline adversarial
breakdown, 5-level H/pitch mechanical low-pass scaling law, and T-R2 delta_eff audit.

Compute/verify separation:
- This script performs optimization (`B1-Dopt`), 3D `scikit-fem` elasticity solves,
  multi-load/TPD sweeps, and adversarial search.
- All audited configurations, witnesses, rationalized FEM kernel slices, and
  delta_eff audit quantities are serialized as exact rational strings to
  `runs/04_ablation_and_baselines/run04_results.json` for zero-dependency
  verification by `verify_run04.py`.
"""

from __future__ import annotations

import datetime
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Sequence

import numpy as np
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.baselines import (
    config_to_rational_dict,
    coords_to_float,
    fisher_d_optimal_layout,
    lorentzian_fisher_logdet,
    make_frozen_2x2_configs,
)
from src.elastic_kernel import check_fem_force_balance, make_sensor_response_fn
from src.schemas import KernelSpec, to_rational_str

OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "run04_results.json"

H_OVER_PITCH = [Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(2)]
DELTA = Fraction(1, 50)
TWO_DELTA = Fraction(1, 25)
F_MIN = Fraction(1, 4)
F_MAX = Fraction(6)
PITCH_M = 0.01  # 10 mm pitch; normalized [-1,1]^2 maps into interior [p, 3p]^2 of 4p x 4p slab


def _rat_str(val: float, max_den: int = 10**6) -> str:
    return to_rational_str(Fraction(float(val)).limit_denominator(max_den))


def _rat_ceil(val: float, den: int = 10**6) -> Fraction:
    """Exact rational upper bound >= val (outward rounding for safe epsilon_K)."""
    return Fraction(math.ceil(float(val) * den), den)


def _d2_q(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> Fraction:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def _k_lorentz_q(x_i: tuple[Fraction, Fraction], c: tuple[Fraction, Fraction]) -> Fraction:
    return Fraction(1) / (Fraction(1) + _d2_q(x_i, c))


def _obs_lorentz_q(
    nodes: Sequence[tuple[Fraction, Fraction]],
    thresholds: Sequence[Fraction],
    F: Fraction,
    c: tuple[Fraction, Fraction],
) -> list[Fraction]:
    one = Fraction(1)
    return [min(one, F * _k_lorentz_q(xi, c) / ti) for xi, ti in zip(nodes, thresholds)]


def _linf_q(u: Sequence[Fraction], v: Sequence[Fraction]) -> Fraction:
    return max(abs(a - b) for a, b in zip(u, v))


def exact_origin_minimax_force_error(
    k_origin: Sequence[float],
    thresholds: Sequence[float],
    F_min: float = 0.25,
    F_max: float = 6.0,
    two_delta: float = 0.04,
) -> float:
    """Compute exact worst-case (F2 - F1)/2 for F_min <= F1 <= F2 <= F_max
    with max_i |min(1, F2*k_i/T_i) - min(1, F1*k_i/T_i)| <= two_delta.
    """
    # Positive channels only (channels with k_i <= 0 give zero sensitivity)
    S_vals = [T_i / k_i for k_i, T_i in zip(k_origin, thresholds) if k_i > 1e-12]
    if not S_vals:
        return 0.5 * (F_max - F_min)

    # Candidate critical F2 values: F_max, each saturation threshold S_i, and F_min
    cand_f2 = sorted(set([F_min, F_max] + [s for s in S_vals if F_min <= s <= F_max]))
    # Also evaluate fine grid to capture any piecewise slope transition cleanly
    grid_f2 = np.unique(np.concatenate([cand_f2, np.linspace(F_min, F_max, 401)]))
    best_err = 0.0
    for f2 in grid_f2:
        # Lower bound on F1 from each sensor i:
        # if f2 <= S_i: f1 >= f2 - two_delta * S_i
        # if f2 >  S_i: f1 >= S_i * (1 - two_delta)
        f1_lb = F_min
        for S_i in S_vals:
            if f2 <= S_i:
                lb = f2 - two_delta * S_i
            else:
                lb = S_i * (1.0 - two_delta)
            if lb > f1_lb:
                f1_lb = lb
        if f1_lb <= f2 + 1e-15:
            err = 0.5 * max(0.0, f2 - f1_lb)
            if err > best_err:
                best_err = err
    return float(best_err)


def run_analytical_b1_adversarial_audit(
    configs: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Verify B1-Dopt beats UG/BIO on linear Fisher D-optimality, yet suffers exact
    hard-saturation COLLISION where BIO-H remains strictly SEPARATED.
    """
    g = np.linspace(-0.25, 0.25, 7)
    core_pts = np.array([[x, y] for x in g for y in g if x * x + y * y <= 0.25**2 + 1e-12])

    fisher_summary = {}
    for name, cfg in configs.items():
        m_ld, min_ld = lorentzian_fisher_logdet(coords_to_float(cfg["coords"]), core_pts)
        fisher_summary[name] = {"mean_logdet": round(m_ld, 6), "min_logdet": round(min_ld, 6)}

    # 1. Canonical T-R1.1 witness: F=5, c_A=(-3/5, 0), c_B=(3/5, 0)
    F_canon = Fraction(5)
    cA_canon = (Fraction(-3, 5), Fraction(0))
    cB_canon = (Fraction(3, 5), Fraction(0))
    canon_readouts = {}
    for name, cfg in configs.items():
        yA = _obs_lorentz_q(cfg["coords"], cfg["thresholds"], F_canon, cA_canon)
        yB = _obs_lorentz_q(cfg["coords"], cfg["thresholds"], F_canon, cB_canon)
        linf = _linf_q(yA, yB)
        canon_readouts[name] = {
            "y_A": [to_rational_str(v) for v in yA],
            "y_B": [to_rational_str(v) for v in yB],
            "linf": to_rational_str(linf),
            "status": "COLLISION" if linf <= TWO_DELTA else "SEPARATED",
        }

    # 2. Search for minimum-force exact rational witness breaking B1-Dopt while BIO-H is SEPARATED
    b1 = configs["B1-Dopt"]
    bioh = configs["BIO-H"]
    min_force_witness = None
    pts_grid = [
        (Fraction(ix, 5), Fraction(iy, 5))
        for ix in (-4, -3, -2, 0, 2, 3, 4)
        for iy in (-3, 0, 3)
    ]
    for F_try in (Fraction(2), Fraction(5, 2), Fraction(3), Fraction(7, 2), Fraction(4), Fraction(5)):
        best_at_F = None
        for i, cA in enumerate(pts_grid):
            for cB in pts_grid[i + 1 :]:
                d2 = _d2_q(cA, cB)
                if d2 <= Fraction(1):
                    continue
                yA_b1 = _obs_lorentz_q(b1["coords"], b1["thresholds"], F_try, cA)
                yB_b1 = _obs_lorentz_q(b1["coords"], b1["thresholds"], F_try, cB)
                linf_b1 = _linf_q(yA_b1, yB_b1)
                if linf_b1 > TWO_DELTA:
                    continue
                yA_bh = _obs_lorentz_q(bioh["coords"], bioh["thresholds"], F_try, cA)
                yB_bh = _obs_lorentz_q(bioh["coords"], bioh["thresholds"], F_try, cB)
                linf_bh = _linf_q(yA_bh, yB_bh)
                if linf_bh <= TWO_DELTA:
                    continue
                if best_at_F is None or linf_bh > best_at_F["_linf_bh"]:
                    best_at_F = {
                        "F": to_rational_str(F_try),
                        "c_A": [to_rational_str(cA[0]), to_rational_str(cA[1])],
                        "c_B": [to_rational_str(cB[0]), to_rational_str(cB[1])],
                        "d2": to_rational_str(d2),
                        "B1-Dopt": {
                            "y_A": [to_rational_str(v) for v in yA_b1],
                            "y_B": [to_rational_str(v) for v in yB_b1],
                            "linf": to_rational_str(linf_b1),
                            "status": "COLLISION",
                        },
                        "BIO-H": {
                            "y_A": [to_rational_str(v) for v in yA_bh],
                            "y_B": [to_rational_str(v) for v in yB_bh],
                            "linf": to_rational_str(linf_bh),
                            "status": "SEPARATED",
                        },
                        "_linf_bh": linf_bh,
                    }
        if best_at_F is not None:
            del best_at_F["_linf_bh"]
            min_force_witness = best_at_F
            break

    return {
        "fisher_core_d_optimality": fisher_summary,
        "canonical_witness_F5": {
            "F": to_rational_str(F_canon),
            "c_A": [to_rational_str(cA_canon[0]), to_rational_str(cA_canon[1])],
            "c_B": [to_rational_str(cB_canon[0]), to_rational_str(cB_canon[1])],
            "d2": to_rational_str(_d2_q(cA_canon, cB_canon)),
            "readouts": canon_readouts,
        },
        "min_force_breakdown_witness": min_force_witness,
    }


def _norm_to_phys(xy_norm: np.ndarray) -> np.ndarray:
    """Map normalized [-1, 1]^2 into interior [p, 3p]^2 of a 4p x 4p physical elastic slab."""
    return (xy_norm + 2.0) * PITCH_M


def run_fem_5level_sweep(configs: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    """Run 3D linear elasticity FEM sweep across 5 dimensionless H/pitch levels."""
    # Evaluation contact sets in normalized [-1, 1]^2:
    # 1) 5x5 grid (25 pts) for spatial centroid collision rate & kernel comparison
    g5 = np.linspace(-0.8, 0.8, 5)
    grid25 = np.array([[x, y] for x in g5 for y in g5], dtype=np.float64)
    # 2) Special points: origin (0,0), c_A=(-0.6,0), c_B=(0.6,0)
    special_pts = np.array([[0.0, 0.0], [-0.6, 0.0], [0.6, 0.0]], dtype=np.float64)
    # 3) TPD ensemble: 4 centers x 2 orientations x 3 half-separations = 24 pairs
    tpd_centers = [(0.0, 0.0), (0.4, 0.0), (0.0, 0.4), (-0.4, -0.4)]
    tpd_pairs_idx: list[tuple[int, int, int]] = []  # indices into combined contact list
    tpd_pts_list: list[list[float]] = []

    base_offset = len(grid25) + len(special_pts)
    for cx, cy in tpd_centers:
        for dx, dy in ((1.0, 0.0), (0.0, 1.0)):
            for h in (0.2, 0.4, 0.6):
                c1 = [cx - h * dx, cy - h * dy]
                c2 = [cx + h * dx, cy + h * dy]
                c0 = [cx, cy]
                if max(abs(c1[0]), abs(c1[1]), abs(c2[0]), abs(c2[1])) > 1.0 + 1e-12:
                    continue
                i1 = base_offset + len(tpd_pts_list)
                tpd_pts_list.extend([c1, c2, c0])
                tpd_pairs_idx.append((i1, i1 + 1, i1 + 2))

    all_contacts_norm = np.vstack([grid25, special_pts, np.array(tpd_pts_list, dtype=np.float64)])
    all_contacts_phys = _norm_to_phys(all_contacts_norm)

    # Precompute separated pair indices on grid25 (d^2 > 1)
    sep_pairs = []
    for i in range(len(grid25)):
        for j in range(i + 1, len(grid25)):
            d2 = float(np.sum((grid25[i] - grid25[j]) ** 2))
            if d2 > 1.0 + 1e-12:
                sep_pairs.append((i, j))

    # Sensor arrays in physical coordinates
    sensor_norm = {name: coords_to_float(cfg["coords"]) for name, cfg in configs.items()}
    sensor_phys = {name: _norm_to_phys(X) for name, X in sensor_norm.items()}
    thr_float = {name: np.array([float(t) for t in cfg["thresholds"]], dtype=np.float64) for name, cfg in configs.items()}

    idx_origin = len(grid25) + 0
    idx_cA = len(grid25) + 1
    idx_cB = len(grid25) + 2

    sweep_records: list[dict[str, Any]] = []
    for ratio in H_OVER_PITCH:
        t0 = time.perf_counter()
        H_m = float(ratio) * PITCH_M
        nz = int(min(6, max(2, math.ceil(2.0 * float(ratio)))))
        spec = KernelSpec(
            kernel_type="fem_3d",
            domain_size=(4.0 * PITCH_M, 4.0 * PITCH_M),
            thickness=H_m,
            youngs_modulus=1.0e5,
            poissons_ratio=0.45,
            load_points=[(float(x), float(y)) for x, y in all_contacts_phys],
            mesh_nx=12,
            mesh_ny=12,
            mesh_nz=nz,
            observable="uz",
        )

        # 1. Force-balance conservation check (< 1e-10 required)
        bal = check_fem_force_balance(spec, load_xy=None, fz=-1.0, tol=1e-10)
        assert bal["passed"], f"Force balance failed at H/pitch={ratio}: {bal}"

        # 2. Single 3D FEM LU solve for all contact points
        f_fem = make_sensor_response_fn(spec)
        t_fem = time.perf_counter() - t0

        # Peak self-response at origin (0,0) for dimensionless normalization K_tilde(0,0) = 1
        k_peak = float(f_fem(_norm_to_phys(np.array([[0.0, 0.0]])))[0, idx_origin])
        assert k_peak > 0.0

        K_norm_by_layout = {name: f_fem(X_p) / k_peak for name, X_p in sensor_phys.items()}

        # 3. Fit effective Lorentzian width sigma_eff(H) on UG-6 + BIO-6 over grid25
        X_union = np.vstack([sensor_norm["UG-U"], sensor_norm["BIO-U"]])
        K_union_fem = np.vstack([K_norm_by_layout["UG-U"][:, : len(grid25)], K_norm_by_layout["BIO-U"][:, : len(grid25)]])
        r2_union = np.sum((X_union[:, None, :] - grid25[None, :, :]) ** 2, axis=2)

        def max_err_for_sigma(sig: float) -> float:
            K_ana = 1.0 / (1.0 + r2_union / (sig * sig))
            return float(np.max(np.abs(K_union_fem - K_ana)))

        opt_sig = minimize_scalar(max_err_for_sigma, bounds=(0.15, 3.0), method="bounded")
        sigma_eff = float(opt_sig.x)
        eps_K_fit = float(opt_sig.fun)
        eps_K_sig1 = max_err_for_sigma(1.0)

        # Exact rational outward-rounded upper bound for eps_K_fit & T-R2 delta_eff audit
        T_min = Fraction(4, 5)
        eps_K_rat = _rat_ceil(eps_K_fit, den=10**6)
        delta_eff_rat = DELTA + F_MAX * eps_K_rat / T_min
        two_delta_eff_rat = Fraction(2) * delta_eff_rat

        # Empirical worst-case observation error |y_FEM - y_analytic(sigma_eff)| over F in {1, 3, 6}
        K_ana_fit = 1.0 / (1.0 + r2_union / (sigma_eff * sigma_eff))
        T_union = np.concatenate([thr_float["UG-H"], thr_float["BIO-H"]])[:, None]
        max_emp_obs_err = 0.0
        for F_val in (1.0, 3.0, 6.0):
            y_fem = np.minimum(1.0, F_val * K_union_fem / T_union)
            y_ana = np.minimum(1.0, F_val * K_ana_fit / T_union)
            err = float(np.max(np.abs(y_fem - y_ana)))
            if err > max_emp_obs_err:
                max_emp_obs_err = err
        emp_obs_err_rat = _rat_ceil(max_emp_obs_err, den=10**6)

        # 4. Evaluate all 5 layouts on force minimax, spatial collision rate, and TPD resolution rate
        layout_metrics: dict[str, Any] = {}
        for name in configs:
            K_m = K_norm_by_layout[name]
            T_v = thr_float[name]

            # (a) Total-force minimax error at origin (F in [0.25, 6], 2*delta = 0.04)
            r_force = exact_origin_minimax_force_error(K_m[:, idx_origin], T_v)

            # (b) Spatial centroid collision rate over sep_pairs x F in {1, 3, 5}
            n_col = 0
            n_tot = len(sep_pairs) * 3
            for F_val in (1.0, 3.0, 5.0):
                Y_g = np.minimum(1.0, (F_val * K_m[:, : len(grid25)]) / T_v[:, None])
                for i, j in sep_pairs:
                    if float(np.max(np.abs(Y_g[:, i] - Y_g[:, j]))) <= 0.04 + 1e-15:
                        n_col += 1
            col_rate = n_col / n_tot

            # (c) TPD resolution rate over tpd_pairs_idx at F0 = 0.5
            n_res = 0
            for i1, i2, i0 in tpd_pairs_idx:
                y_tp = np.minimum(1.0, (0.5 * K_m[:, i1] + 0.5 * K_m[:, i2]) / T_v)
                y_sp = np.minimum(1.0, (1.0 * K_m[:, i0]) / T_v)
                if float(np.max(np.abs(y_tp - y_sp))) > 0.04:
                    n_res += 1
            tpd_res_rate = n_res / len(tpd_pairs_idx)

            layout_metrics[name] = {
                "origin_minimax_force_err": round(r_force, 6),
                "spatial_collision_rate": round(col_rate, 6),
                "spatial_collisions": f"{n_col}/{n_tot}",
                "tpd_resolution_rate": round(tpd_res_rate, 6),
                "tpd_resolved": f"{n_res}/{len(tpd_pairs_idx)}",
            }

        # 5. Extract exact rationalized 3D FEM B1-Dopt COLLISION vs BIO-H SEPARATED witness
        # Search separated pairs on grid25 (d^2 > 1) plus canonical (-3/5,0) vs (3/5,0)
        fem_witness = None
        T_b1 = configs["B1-Dopt"]["thresholds"]
        T_bh = configs["BIO-H"]["thresholds"]
        K_b1_all = K_norm_by_layout["B1-Dopt"]
        K_bh_all = K_norm_by_layout["BIO-H"]
        cand_fem_pairs = [(idx_cA, idx_cB)] + sep_pairs
        for F_try in (Fraction(1), Fraction(3), Fraction(5), Fraction(8), Fraction(12)):
            F_f = float(F_try)
            for ia, ib in cand_fem_pairs:
                # Fast float pre-filter before exact Fraction check
                yA_b1_f = np.minimum(1.0, F_f * K_b1_all[:, ia] / thr_float["B1-Dopt"])
                yB_b1_f = np.minimum(1.0, F_f * K_b1_all[:, ib] / thr_float["B1-Dopt"])
                if float(np.max(np.abs(yA_b1_f - yB_b1_f))) > 0.04:
                    continue
                yA_bh_f = np.minimum(1.0, F_f * K_bh_all[:, ia] / thr_float["BIO-H"])
                yB_bh_f = np.minimum(1.0, F_f * K_bh_all[:, ib] / thr_float["BIO-H"])
                if float(np.max(np.abs(yA_bh_f - yB_bh_f))) <= 0.04:
                    continue
                # Exact Fraction check on rationalized FEM kernel slice
                K_b1_A_r = [Fraction(float(v)).limit_denominator(10**6) for v in K_b1_all[:, ia]]
                K_b1_B_r = [Fraction(float(v)).limit_denominator(10**6) for v in K_b1_all[:, ib]]
                K_bh_A_r = [Fraction(float(v)).limit_denominator(10**6) for v in K_bh_all[:, ia]]
                K_bh_B_r = [Fraction(float(v)).limit_denominator(10**6) for v in K_bh_all[:, ib]]
                yA_b1 = [min(Fraction(1), F_try * k / t) for k, t in zip(K_b1_A_r, T_b1)]
                yB_b1 = [min(Fraction(1), F_try * k / t) for k, t in zip(K_b1_B_r, T_b1)]
                yA_bh = [min(Fraction(1), F_try * k / t) for k, t in zip(K_bh_A_r, T_bh)]
                yB_bh = [min(Fraction(1), F_try * k / t) for k, t in zip(K_bh_B_r, T_bh)]
                l_b1 = _linf_q(yA_b1, yB_b1)
                l_bh = _linf_q(yA_bh, yB_bh)
                if l_b1 <= TWO_DELTA and l_bh > TWO_DELTA:
                    pA = (Fraction(float(all_contacts_norm[ia, 0])).limit_denominator(100),
                          Fraction(float(all_contacts_norm[ia, 1])).limit_denominator(100))
                    pB = (Fraction(float(all_contacts_norm[ib, 0])).limit_denominator(100),
                          Fraction(float(all_contacts_norm[ib, 1])).limit_denominator(100))
                    fem_witness = {
                        "F": to_rational_str(F_try),
                        "c_A": [to_rational_str(pA[0]), to_rational_str(pA[1])],
                        "c_B": [to_rational_str(pB[0]), to_rational_str(pB[1])],
                        "d2": to_rational_str(_d2_q(pA, pB)),
                        "K_fem_B1_A": [to_rational_str(v) for v in K_b1_A_r],
                        "K_fem_B1_B": [to_rational_str(v) for v in K_b1_B_r],
                        "K_fem_BIOH_A": [to_rational_str(v) for v in K_bh_A_r],
                        "K_fem_BIOH_B": [to_rational_str(v) for v in K_bh_B_r],
                        "B1_linf": to_rational_str(l_b1),
                        "BIOH_linf": to_rational_str(l_bh),
                    }
                    break
            if fem_witness is not None:
                break

        sweep_records.append(
            {
                "H_over_pitch": to_rational_str(ratio),
                "thickness_m": H_m,
                "mesh": [spec.mesh_nx, spec.mesh_ny, spec.mesh_nz],
                "fem_setup_s": round(t_fem, 3),
                "force_balance": {
                    "passed": bal["passed"],
                    "rel_err_z": bal["relative_balance_error_z"],
                    "rel_err_l2": bal["relative_balance_error_l2"],
                    "moment_rel_err": bal["moment_relative_error"],
                },
                "k_peak_uz_m_per_N": k_peak,
                "mechanical_lowpass": {
                    "sigma_eff_fit": round(sigma_eff, 6),
                    "eps_K_fit_float": round(eps_K_fit, 6),
                    "eps_K_sig1_float": round(eps_K_sig1, 6),
                },
                "tr2_delta_eff_audit": {
                    "delta": to_rational_str(DELTA),
                    "F_max": to_rational_str(F_MAX),
                    "T_min": to_rational_str(T_min),
                    "eps_K_upper_rational": to_rational_str(eps_K_rat),
                    "delta_eff_rational": to_rational_str(delta_eff_rat),
                    "two_delta_eff_rational": to_rational_str(two_delta_eff_rat),
                    "empirical_max_obs_diff_rational": to_rational_str(emp_obs_err_rat),
                    "bound_rhs_delta_eff_minus_delta": to_rational_str(delta_eff_rat - DELTA),
                    "bound_holds": bool(emp_obs_err_rat <= delta_eff_rat - DELTA),
                },
                "layouts": layout_metrics,
                "fem_b1_breakdown_witness": fem_witness,
                "elapsed_s": round(time.perf_counter() - t0, 3),
            }
        )
        print(
            f"  [H/p={to_rational_str(ratio):>3}] bal={bal['relative_balance_error_z']:.2e} | "
            f"sigma_eff={sigma_eff:.3f} | eps_K={eps_K_fit:.4f} | "
            f"BIO-H col={layout_metrics['BIO-H']['spatial_collision_rate']:.3f} vs "
            f"B1 col={layout_metrics['B1-Dopt']['spatial_collision_rate']:.3f} | "
            f"TPD(BIO-H)={layout_metrics['BIO-H']['tpd_resolution_rate']:.3f} | "
            f"FEM witness={'YES(F='+fem_witness['F']+')' if fem_witness else 'none'} | "
            f"{time.perf_counter() - t0:.1f}s"
        )
    return sweep_records


def main() -> int:
    print("=" * 76)
    print("P59 Batch 2 (Run04) — study_run04.py")
    print("=" * 76)

    configs = make_frozen_2x2_configs()
    b1 = fisher_d_optimal_layout(n_sensors=6, sigma=1.0, core_radius=0.25, coord_den=1000, n_restarts=8, seed=42)
    configs["B1-Dopt"] = b1

    print("[1/2] Running analytical Fisher D-optimality & hard-saturation breakdown audit...")
    ana_audit = run_analytical_b1_adversarial_audit(configs)
    for name, fs in ana_audit["fisher_core_d_optimality"].items():
        print(f"  {name:<8} core Fisher mean_logdet={fs['mean_logdet']:+.4f}, min_logdet={fs['min_logdet']:+.4f}")
    cw = ana_audit["canonical_witness_F5"]["readouts"]
    print(
        f"  Canonical F=5 witness: B1-Dopt linf={cw['B1-Dopt']['linf']} ({cw['B1-Dopt']['status']}) "
        f"vs BIO-H linf={cw['BIO-H']['linf']} ({cw['BIO-H']['status']})"
    )
    if ana_audit["min_force_breakdown_witness"]:
        mw = ana_audit["min_force_breakdown_witness"]
        print(
            f"  Min-force breakdown: F={mw['F']}, d2={mw['d2']}, "
            f"B1-Dopt linf={mw['B1-Dopt']['linf']} vs BIO-H linf={mw['BIO-H']['linf']}"
        )

    print("\n[2/2] Running 5-level 3D FEM H/pitch sweep & T-R2 delta_eff audit...")
    fem_sweep = run_fem_5level_sweep(configs)

    payload = {
        "contract": "THEORY_FREEZE_v1.0",
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "configs": {k: config_to_rational_dict(v) for k, v in configs.items()},
        "analytical_b1_audit": ana_audit,
        "fem_5level_sweep": fem_sweep,
        "exact_verified": False,  # Must be verified by stdlib-only verify_run04.py
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Run04 results to: {OUT_JSON}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
