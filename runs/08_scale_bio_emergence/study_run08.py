"""P59 v2.0 (Run08): Large-Scale (N=16, N=36) Prior-Free Spontaneous Emergence
of Bionic Tactile Architecture via Scalable CGR-TopoDesign.

Breaks the N=6 scale limitation under strict three-same constraints:
  - N in {16, 36}, coordinates (x_i, y_i) in [-1, 1]^2,
  - Exact rational threshold budget sum_{i=1}^N T_i == N, T_i > 0.

Zero bionic prior:
  - Initialized purely from the uniform square grid (4x4 for N=16, 6x6 for N=36)
    with uniform thresholds T_i = 1 (plus tiny zero-mean symmetry-breaking noise
    1e-2 on unconstrained logits so L-BFGS-B leaves the exact saddle).
  - No center-surround template, no radial density prior, no threshold-split prior.
  - Scalable NumPy-vectorized inner adversarial oracle + historical witness cut
    pool + outer L-BFGS-B co-design, followed by exact Fraction rationalization.

Benchmarks UG-N, B1-Dopt-N, and CGR-N on:
  1. Hard-saturation spatial collision rate (F in {1, 5/2, 5}, d^2 > 1),
  2. Two-point discrimination (TPD) resolution rate (F0 = 1/2),
  3. k=1 single-channel fault tolerance (worst-case collision & TPD retention),
  4. Spontaneous bionic emergence metrics:
       - Spatial density gradient rho_core / rho_periph (||x||_2 <= 1/2 vs > 1/2),
       - Threshold differentiation: SA1-like high-threshold (T_i > 1.2) &
         RA1-like low-threshold (T_i < 0.8) fractions, dynamic range max(T)/min(T).

Outputs `runs/08_scale_bio_emergence/run08_results.json`.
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
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.baselines import config_to_rational_dict, coords_to_float
from src.schemas import to_rational_str

OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "run08_results.json"

ZERO = Fraction(0)
ONE = Fraction(1)
TWO_DELTA = Fraction(1, 25)
T_MIN_FLOOR = 0.55


def _d2_q(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> Fraction:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def _obs_lorentz_q(
    nodes: Sequence[tuple[Fraction, Fraction]],
    thr: Sequence[Fraction],
    F: Fraction,
    c: tuple[Fraction, Fraction],
) -> list[Fraction]:
    return [min(ONE, F / ((ONE + _d2_q(xi, c)) * ti)) for xi, ti in zip(nodes, thr)]


def _linf_q(u: Sequence[Fraction], v: Sequence[Fraction]) -> Fraction:
    return max(abs(a - b) for a, b in zip(u, v))


def _uniform_square_grid_q(side: int) -> list[tuple[Fraction, Fraction]]:
    """Exact rational side x side uniform grid spanning [-1, 1]^2."""
    vals = [Fraction(-1) + Fraction(2 * k, side - 1) for k in range(side)]
    return [(x, y) for y in vals for x in vals]


def _fisher_logdet_vec(X: np.ndarray, eval_pts: np.ndarray, lam: float = 1e-6) -> tuple[float, float]:
    """Fully vectorized mean & min log det(J^T J + lam I_3) across eval_pts."""
    dx = X[None, :, 0] - eval_pts[:, None, 0]  # (P, N)
    dy = X[None, :, 1] - eval_pts[:, None, 1]  # (P, N)
    K = 1.0 / (1.0 + dx * dx + dy * dy)
    K2 = 2.0 * K * K
    J = np.stack([K, K2 * dx, K2 * dy], axis=2)  # (P, N, 3)
    JTJ = np.einsum("pni,pnj->pij", J, J)
    JTJ[:, 0, 0] += lam
    JTJ[:, 1, 1] += lam
    JTJ[:, 2, 2] += lam
    sign, ld = np.linalg.slogdet(JTJ)
    ld = np.where(sign > 0, ld, -1e9)
    return float(np.mean(ld)), float(np.min(ld))


def _unpack_params(z: np.ndarray, n_sensors: int) -> tuple[np.ndarray, np.ndarray]:
    X = z[: 2 * n_sensors].reshape(n_sensors, 2)
    w = z[2 * n_sensors :]
    w_shift = w - np.max(w)
    e = np.exp(w_shift)
    probs = e / np.sum(e)
    T = T_MIN_FLOOR + (float(n_sensors) - n_sensors * T_MIN_FLOOR) * probs
    return X, T


def _rationalize_design(
    X_f: np.ndarray,
    T_f: np.ndarray,
    n_sensors: int,
    coord_den: int = 1000,
    thr_den: int = 100,
) -> tuple[list[tuple[Fraction, Fraction]], list[Fraction]]:
    budget = Fraction(n_sensors)
    coords_q = [
        (
            min(max(Fraction(float(x)).limit_denominator(coord_den), Fraction(-1)), ONE),
            min(max(Fraction(float(y)).limit_denominator(coord_den), Fraction(-1)), ONE),
        )
        for x, y in X_f
    ]
    # Scale T_f to exact float sum n_sensors before rounding to denominator thr_den
    T_scaled = T_f * (float(n_sensors) / float(np.sum(T_f)))
    ints = [max(1, int(round(float(t) * thr_den))) for t in T_scaled]
    diff_int = n_sensors * thr_den - sum(ints)
    idx_max = max(range(n_sensors), key=lambda i: ints[i])
    ints[idx_max] += diff_int
    assert all(v >= 1 for v in ints) and sum(ints) == n_sensors * thr_den
    thr_q = [Fraction(v, thr_den) for v in ints]
    assert len(thr_q) == n_sensors and all(t > ZERO for t in thr_q) and sum(thr_q, ZERO) == budget
    return coords_q, thr_q


def _build_b1_dopt_n(n_sensors: int, ug_coords_f: np.ndarray, core_pts: np.ndarray, seed: int) -> dict[str, Any]:
    """Linear no-saturation Fisher D-optimal baseline B1-Dopt-N on [-1, 1]^2."""
    box = [(-1.0, 1.0), (-1.0, 1.0)] * n_sensors

    def neg_obj(v: np.ndarray) -> float:
        m_ld, _ = _fisher_logdet_vec(v.reshape(n_sensors, 2), core_pts)
        return -m_ld

    rng = np.random.default_rng(seed)
    starts = [ug_coords_f.ravel(), rng.uniform(-0.85, 0.85, size=(n_sensors, 2)).ravel()]
    best = None
    for s in starts:
        res = minimize(neg_obj, s, method="L-BFGS-B", bounds=box, options={"maxiter": 200})
        if best is None or res.fun < best.fun:
            best = res

    X_opt = best.x.reshape(n_sensors, 2)
    coords_q = [
        (
            min(max(Fraction(float(x)).limit_denominator(1000), Fraction(-1)), ONE),
            min(max(Fraction(float(y)).limit_denominator(1000), Fraction(-1)), ONE),
        )
        for x, y in X_opt
    ]
    return {
        "name": f"B1-Dopt-{n_sensors}",
        "geometry": f"B1-Dopt-{n_sensors}",
        "threshold_mode": "U",
        "n_sensors": n_sensors,
        "coords": coords_q,
        "thresholds": [ONE] * n_sensors,
        "budget": Fraction(n_sensors),
        "provisional": False,
    }


def _run_scalable_cgr(
    n_sensors: int,
    ug_coords_f: np.ndarray,
    core_pts: np.ndarray,
    uniq_pts_q: list[tuple[Fraction, Fraction]],
    pts_np: np.ndarray,
    sep_pairs: list[tuple[int, int]],
    tpd_c1: np.ndarray,
    tpd_c2: np.ndarray,
    tpd_c0: np.ndarray,
    seed: int,
) -> dict[str, Any]:
    """Zero-prior scalable CGR-TopoDesign initialized strictly from uniform grid + T=1."""
    ia_arr = np.array([i for i, _ in sep_pairs], dtype=np.int64)
    ib_arr = np.array([j for _, j in sep_pairs], dtype=np.int64)

    rng = np.random.default_rng(seed)
    # Zero bionic prior: start from pure uniform grid + T=1 (tiny zero-mean logit jitter to break exact saddle)
    w0 = rng.normal(0.0, 0.02, size=n_sensors)
    z = np.concatenate([ug_coords_f.ravel(), w0])
    bounds = [(-1.0, 1.0)] * (2 * n_sensors) + [(-4.5, 4.5)] * n_sensors

    F_oracle_list = [Fraction(1), Fraction(5, 2), Fraction(4), Fraction(5)]
    target_margin = 0.14
    cuts: list[tuple[Fraction, int, int]] = []
    cut_keys: set[tuple[Fraction, int, int]] = set()
    history: list[dict[str, Any]] = []

    for it in range(1, 9):
        X_cur, T_cur = _unpack_params(z, n_sensors)
        f_mean, _ = _fisher_logdet_vec(X_cur, core_pts)

        # Vectorized inner adversarial oracle
        r2_grid = np.sum((X_cur[:, None, :] - pts_np[None, :, :]) ** 2, axis=2)  # (N, P)
        worst_linf = 1e9
        n_col_total = 0
        cand_cuts: list[tuple[float, Fraction, int, int]] = []
        for F_q in F_oracle_list:
            Y = np.minimum(1.0, float(F_q) / ((1.0 + r2_grid) * T_cur[:, None]))
            linfs = np.max(np.abs(Y[:, ia_arr] - Y[:, ib_arr]), axis=0)
            n_col_total += int(np.sum(linfs <= 0.04 + 1e-12))
            min_l = float(np.min(linfs))
            if min_l < worst_linf:
                worst_linf = min_l
            bad_idx = np.where(linfs < target_margin)[0]
            if len(bad_idx) > 0:
                order = bad_idx[np.argsort(linfs[bad_idx])[:12]]
                for k_idx in order:
                    cand_cuts.append((float(linfs[k_idx]), F_q, int(ia_arr[k_idx]), int(ib_arr[k_idx])))

        cand_cuts.sort(key=lambda t: t[0])
        added = 0
        for _, F_q, ia, ib in cand_cuts:
            key = (F_q, ia, ib)
            if key not in cut_keys:
                cut_keys.add(key)
                cuts.append(key)
                added += 1
                if added >= 8:
                    break

        history.append(
            {
                "iter": it,
                "active_cuts": len(cuts),
                "added_cuts": added,
                "oracle_collisions": n_col_total,
                "oracle_total_checks": len(sep_pairs) * len(F_oracle_list),
                "worst_linf_float": round(worst_linf, 6),
                "fisher_mean_logdet": round(f_mean, 6),
                "t_min": round(float(np.min(T_cur)), 4),
                "t_max": round(float(np.max(T_cur)), 4),
            }
        )
        print(
            f"  [CGR-{n_sensors} iter {it}] cuts={len(cuts):>2} (+{added}) | "
            f"col={n_col_total:>4}/{len(sep_pairs)*len(F_oracle_list)} | "
            f"worst_linf={worst_linf:.4f} | Fisher={f_mean:+.3f} | "
            f"T=[{np.min(T_cur):.2f}, {np.max(T_cur):.2f}]"
        )

        if n_col_total == 0 and worst_linf >= 0.12:
            break

        # Pre-pack active cut arrays for fully vectorized outer objective
        cut_F_arr = np.array([float(f) for f, _, _ in cuts], dtype=np.float64)
        cut_pA = np.array([pts_np[ia] for _, ia, _ in cuts], dtype=np.float64)
        cut_pB = np.array([pts_np[ib] for _, _, ib in cuts], dtype=np.float64)

        def outer_obj(z_vec: np.ndarray) -> float:
            X, T = _unpack_params(z_vec, n_sensors)
            # 1. Core Fisher D-optimality (normalized per log-scale)
            f_m, _ = _fisher_logdet_vec(X, core_pts)

            # 2. Vectorized TPD resolution objective (F0=0.5): hinge penalty for pairs below margin 0.065
            K1 = 1.0 / (1.0 + np.sum((X[:, None, :] - tpd_c1[None, :, :]) ** 2, axis=2))
            K2 = 1.0 / (1.0 + np.sum((X[:, None, :] - tpd_c2[None, :, :]) ** 2, axis=2))
            K0 = 1.0 / (1.0 + np.sum((X[:, None, :] - tpd_c0[None, :, :]) ** 2, axis=2))
            y_tp = np.minimum(1.0, (0.5 * K1 + 0.5 * K2) / T[:, None])
            y_sp = np.minimum(1.0, K0 / T[:, None])
            d_tpd = np.abs(y_tp - y_sp)
            m_tpd = np.max(d_tpd, axis=0)
            s_tpd = m_tpd + np.log(np.mean(np.exp(35.0 * (d_tpd - m_tpd[None, :])), axis=0)) / 35.0
            tpd_shortfall = np.maximum(0.0, 0.085 - s_tpd)
            tpd_pen = float(np.sum(tpd_shortfall * tpd_shortfall))

            # 3. Vectorized cutting-plane hinge penalty + desaturation gradient escape
            r2A = np.sum((X[:, None, :] - cut_pA[None, :, :]) ** 2, axis=2)
            r2B = np.sum((X[:, None, :] - cut_pB[None, :, :]) ** 2, axis=2)
            uA = cut_F_arr[None, :] / ((1.0 + r2A) * T[:, None])
            uB = cut_F_arr[None, :] / ((1.0 + r2B) * T[:, None])
            YA = np.minimum(1.0, uA)
            YB = np.minimum(1.0, uB)
            diff = np.abs(YA - YB)
            m_d = np.max(diff, axis=0)
            gap = m_d + np.log(np.mean(np.exp(35.0 * (diff - m_d[None, :])), axis=0)) / 35.0
            shortfall = np.maximum(0.0, target_margin - gap)
            cut_pen = float(np.sum(shortfall * shortfall))

            # Smooth desaturation escape: active only when all channels are saturated on a cut
            u_min_pair = np.minimum(uA, uB)  # (N, C)
            u_low = np.min(u_min_pair, axis=0)
            s_ulow = u_low - np.log(np.mean(np.exp(-20.0 * (u_min_pair - u_low[None, :])), axis=0)) / 20.0
            desat_excess = np.maximum(0.0, s_ulow - 0.98)
            desat_pen = float(np.sum(desat_excess * desat_excess))

            return -0.6 * f_m + 900.0 * tpd_pen + 500.0 * cut_pen + 25.0 * desat_pen

        res = minimize(
            outer_obj,
            z,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": 160 if n_sensors == 16 else 180},
        )
        z = res.x

    X_fin, T_fin = _unpack_params(z, n_sensors)
    coords_q, thr_q = _rationalize_design(X_fin, T_fin, n_sensors=n_sensors, coord_den=1000, thr_den=100)

    cuts_rational = [
        {
            "F": to_rational_str(F_q),
            "c_A": [to_rational_str(uniq_pts_q[ia][0]), to_rational_str(uniq_pts_q[ia][1])],
            "c_B": [to_rational_str(uniq_pts_q[ib][0]), to_rational_str(uniq_pts_q[ib][1])],
            "d2": to_rational_str(_d2_q(uniq_pts_q[ia], uniq_pts_q[ib])),
        }
        for F_q, ia, ib in cuts
    ]

    return {
        "config": {
            "name": f"CGR-{n_sensors}",
            "geometry": f"CGR-{n_sensors}",
            "threshold_mode": "H-CGR-ZeroPrior",
            "n_sensors": n_sensors,
            "coords": coords_q,
            "thresholds": thr_q,
            "budget": Fraction(n_sensors),
            "provisional": False,
        },
        "history": history,
        "cuts_rational": cuts_rational,
    }


def _compute_emergence_metrics(cfg: dict[str, Any]) -> dict[str, Any]:
    """Quantify emergent biological tactile architecture features."""
    pts = cfg["coords"]
    thr = cfg["thresholds"]
    n = len(pts)

    # 1. Spatial density gradient: core ||x||_2 <= 1/2 (r^2 <= 1/4) vs periphery
    n_core = sum(1 for x, y in pts if x * x + y * y <= Fraction(1, 4))
    n_periph = n - n_core
    area_core = math.pi * 0.25
    area_periph = 4.0 - area_core
    rho_core = n_core / area_core
    rho_periph = n_periph / area_periph
    density_ratio = (rho_core / rho_periph) if rho_periph > 0 else float("inf")

    # 2. Threshold differentiation: SA1-like (T > 6/5 = 1.2) vs RA1-like (T < 4/5 = 0.8)
    n_high = sum(1 for t in thr if t > Fraction(6, 5))
    n_low = sum(1 for t in thr if t < Fraction(4, 5))
    n_mid = n - n_high - n_low
    t_min = min(thr)
    t_max = max(thr)
    dyn_range = t_max / t_min
    t_floats = np.array([float(t) for t in thr], dtype=np.float64)

    return {
        "n_core_r_le_half": n_core,
        "n_periph_r_gt_half": n_periph,
        "rho_core": round(rho_core, 6),
        "rho_periph": round(rho_periph, 6),
        "density_ratio_core_over_periph": round(density_ratio, 6),
        "n_high_T_gt_1p2_SA1": n_high,
        "n_low_T_lt_0p8_RA1": n_low,
        "n_mid_0p8_to_1p2": n_mid,
        "high_fraction_SA1": round(n_high / n, 6),
        "low_fraction_RA1": round(n_low / n, 6),
        "differentiated_fraction": round((n_high + n_low) / n, 6),
        "t_min": to_rational_str(t_min),
        "t_max": to_rational_str(t_max),
        "dynamic_range_max_over_min": to_rational_str(dyn_range),
        "dynamic_range_float": round(float(dyn_range), 6),
        "threshold_std": round(float(np.std(t_floats)), 6),
    }


def _evaluate_config_metrics(
    cfg: dict[str, Any],
    core_pts: np.ndarray,
    pts_np: np.ndarray,
    ia_arr: np.ndarray,
    ib_arr: np.ndarray,
    tpd_c1: np.ndarray,
    tpd_c2: np.ndarray,
    tpd_c0: np.ndarray,
) -> dict[str, Any]:
    X_f = coords_to_float(cfg["coords"])
    T_f = np.array([float(t) for t in cfg["thresholds"]], dtype=np.float64)
    n = len(T_f)
    f_mean, f_min = _fisher_logdet_vec(X_f, core_pts)

    # Hard-saturation spatial collision & k=1 fault audit (F in {1, 2.5, 5})
    r2_grid = np.sum((X_f[:, None, :] - pts_np[None, :, :]) ** 2, axis=2)
    diffs_list = []
    for F_val in (1.0, 2.5, 5.0):
        Y = np.minimum(1.0, F_val / ((1.0 + r2_grid) * T_f[:, None]))
        diffs_list.append(np.abs(Y[:, ia_arr] - Y[:, ib_arr]))
    D_all = np.hstack(diffs_list)
    n_tot = D_all.shape[1]
    nom_col = int(np.sum(np.max(D_all, axis=0) <= 0.04 + 1e-12))

    # Worst single-channel fault collision rate
    per_ch_col = []
    for j in range(n):
        mask = np.arange(n) != j
        per_ch_col.append(int(np.sum(np.max(D_all[mask, :], axis=0) <= 0.04 + 1e-12)) / n_tot)
    worst_k1_col = float(max(per_ch_col))

    # TPD resolution & k=1 TPD retention (F0 = 0.5)
    K1 = 1.0 / (1.0 + np.sum((X_f[:, None, :] - tpd_c1[None, :, :]) ** 2, axis=2))
    K2 = 1.0 / (1.0 + np.sum((X_f[:, None, :] - tpd_c2[None, :, :]) ** 2, axis=2))
    K0 = 1.0 / (1.0 + np.sum((X_f[:, None, :] - tpd_c0[None, :, :]) ** 2, axis=2))
    D_tpd = np.abs(np.minimum(1.0, (0.5 * K1 + 0.5 * K2) / T_f[:, None]) - np.minimum(1.0, K0 / T_f[:, None]))
    n_tpd_tot = D_tpd.shape[1]
    nom_tpd = int(np.sum(np.max(D_tpd, axis=0) > 0.04))
    per_ch_tpd = []
    for j in range(n):
        mask = np.arange(n) != j
        per_ch_tpd.append(int(np.sum(np.max(D_tpd[mask, :], axis=0) > 0.04)) / n_tpd_tot)
    worst_k1_tpd = float(min(per_ch_tpd))

    return {
        "fisher_mean_logdet": round(f_mean, 6),
        "fisher_min_logdet": round(f_min, 6),
        "spatial_collision_rate": round(nom_col / n_tot, 6),
        "spatial_collisions": f"{nom_col}/{n_tot}",
        "worst_k1_collision_rate": round(worst_k1_col, 6),
        "tpd_resolution_rate": round(nom_tpd / n_tpd_tot, 6),
        "tpd_resolved": f"{nom_tpd}/{n_tpd_tot}",
        "worst_k1_tpd_rate": round(worst_k1_tpd, 6),
        "k1_tpd_retention": round(worst_k1_tpd / max(nom_tpd / n_tpd_tot, 1e-12), 6),
        "emergence": _compute_emergence_metrics(cfg),
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 78)
    print("P59 v2.0 (Run08) — Large-Scale (N=16, 36) Prior-Free Bionic Emergence")
    print("=" * 78)

    # Shared evaluation domains (identical across N=16 and N=36)
    g_core = np.linspace(-0.25, 0.25, 7)
    core_pts = np.array([[x, y] for x in g_core for y in g_core if x * x + y * y <= 0.25**2 + 1e-12], dtype=np.float64)

    g5_q = [Fraction(k, 5) for k in (-4, -2, 0, 2, 4)]
    grid_pts_q = [(x, y) for x in g5_q for y in g5_q] + [
        (Fraction(-3, 5), Fraction(0)),
        (Fraction(3, 5), Fraction(0)),
        (Fraction(0), Fraction(-3, 5)),
        (Fraction(0), Fraction(3, 5)),
    ]
    seen_p = set()
    uniq_pts_q: list[tuple[Fraction, Fraction]] = []
    for p in grid_pts_q:
        if p not in seen_p:
            seen_p.add(p)
            uniq_pts_q.append(p)
    pts_np = np.array([[float(x), float(y)] for x, y in uniq_pts_q], dtype=np.float64)
    sep_pairs = [
        (i, j)
        for i in range(len(uniq_pts_q))
        for j in range(i + 1, len(uniq_pts_q))
        if _d2_q(uniq_pts_q[i], uniq_pts_q[j]) > ONE
    ]
    ia_arr = np.array([i for i, _ in sep_pairs], dtype=np.int64)
    ib_arr = np.array([j for _, j in sep_pairs], dtype=np.int64)

    tpd_list = []
    # Core-focused + multi-sector TPD tactile resolution tasks (F0=0.5)
    tpd_centers = (
        (0.0, 0.0),
        (0.2, 0.0),
        (-0.2, 0.0),
        (0.0, 0.2),
        (0.0, -0.2),
        (0.4, 0.0),
        (0.0, 0.4),
        (-0.4, -0.4),
    )
    for cx, cy in tpd_centers:
        for dx, dy in ((1.0, 0.0), (0.0, 1.0)):
            for h in (0.25, 0.4, 0.6):
                c1 = np.array([cx - h * dx, cy - h * dy])
                c2 = np.array([cx + h * dx, cy + h * dy])
                c0 = np.array([cx, cy])
                if max(np.max(np.abs(c1)), np.max(np.abs(c2))) <= 1.0 + 1e-12:
                    tpd_list.append((c1, c2, c0))
    tpd_c1 = np.array([a for a, _, _ in tpd_list], dtype=np.float64)
    tpd_c2 = np.array([b for _, b, _ in tpd_list], dtype=np.float64)
    tpd_c0 = np.array([c for _, _, c in tpd_list], dtype=np.float64)

    cA_w = (Fraction(-3, 5), Fraction(0))
    cB_w = (Fraction(3, 5), Fraction(0))
    F5 = Fraction(5)

    scales_out: dict[str, Any] = {}
    for side, seed in ((4, 1601), (6, 3601)):
        n_s = side * side
        print(f"\n--- Scale N={n_s} ({side}x{side} initial uniform grid, zero bionic prior) ---")
        ug_coords_q = _uniform_square_grid_q(side)
        ug_cfg = {
            "name": f"UG-{n_s}",
            "geometry": f"UG-{n_s}",
            "threshold_mode": "U",
            "n_sensors": n_s,
            "coords": ug_coords_q,
            "thresholds": [ONE] * n_s,
            "budget": Fraction(n_s),
            "provisional": False,
        }
        ug_coords_f = coords_to_float(ug_coords_q)
        b1_cfg = _build_b1_dopt_n(n_s, ug_coords_f, core_pts, seed=seed)
        cgr_res = _run_scalable_cgr(
            n_s, ug_coords_f, core_pts, uniq_pts_q, pts_np, sep_pairs, tpd_c1, tpd_c2, tpd_c0, seed=seed + 7
        )
        cgr_cfg = cgr_res["config"]

        cfgs = {f"UG-{n_s}": ug_cfg, f"B1-Dopt-{n_s}": b1_cfg, f"CGR-{n_s}": cgr_cfg}
        metrics = {}
        witness_f5 = {}
        for cname, cobj in cfgs.items():
            metrics[cname] = _evaluate_config_metrics(cobj, core_pts, pts_np, ia_arr, ib_arr, tpd_c1, tpd_c2, tpd_c0)
            yA = _obs_lorentz_q(cobj["coords"], cobj["thresholds"], F5, cA_w)
            yB = _obs_lorentz_q(cobj["coords"], cobj["thresholds"], F5, cB_w)
            linf = _linf_q(yA, yB)
            witness_f5[cname] = {
                "linf": to_rational_str(linf),
                "linf_float": round(float(linf), 6),
                "status": "COLLISION" if linf <= TWO_DELTA else "SEPARATED",
            }
            em = metrics[cname]["emergence"]
            print(
                f"  {cname:<10} | col={metrics[cname]['spatial_collision_rate']*100:5.1f}% "
                f"(k1={metrics[cname]['worst_k1_collision_rate']*100:5.1f}%) | "
                f"TPD={metrics[cname]['tpd_resolution_rate']*100:5.1f}% "
                f"(k1={metrics[cname]['worst_k1_tpd_rate']*100:5.1f}%) | "
                f"F=5:{witness_f5[cname]['linf_float']:.3f}({witness_f5[cname]['status'][:3]}) | "
                f"rho_c/p={em['density_ratio_core_over_periph']:.2f} | "
                f"SA1={em['n_high_T_gt_1p2_SA1']}, RA1={em['n_low_T_lt_0p8_RA1']}, "
                f"Tmax/Tmin={em['dynamic_range_float']:.2f}"
            )

        scales_out[f"N={n_s}"] = {
            "n_sensors": n_s,
            "configs": {k: config_to_rational_dict(v) for k, v in cfgs.items()},
            "metrics": metrics,
            "exact_witness_F5": {
                "F": "5",
                "c_A": ["-3/5", "0"],
                "c_B": ["3/5", "0"],
                "d2": "36/25",
                "readouts": witness_f5,
            },
            "cgr_history": cgr_res["history"],
            "cgr_cuts_rational": cgr_res["cuts_rational"],
        }

    payload = {
        "contract": "P59_v2.0_Run08_ScaleBioEmergence",
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "scales": scales_out,
        "exact_verified": False,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Run08 results to: {OUT_JSON} (elapsed={payload['elapsed_s']}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
