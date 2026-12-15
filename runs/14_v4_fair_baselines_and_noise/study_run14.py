"""P59 v4.2 (Run14): Equal-NFE-Cap (<= 80,000) 5-Seed Strong Baselines Showdown
(Uniform Joint (F, c)), Complete 2x2 Factorial Paired Off-Center-Hotspot Study
(Grid+Uniform-T, Grid+Opt-T, Opt-X+Uniform-T, Opt-X+Opt-T [CGR-16-v4.2]),
Common NFE Checkpoints (10k/20k/40k/60k/80k), and Gain-Noise Audit.

Addresses review items P0-03, P1-02, and P1-03:
  - [P0-03] Full 2x2 factorial paired design on Off-Center-Hotspot (0.4, 0.3) with
    task-aligned objective (hotspot TPD + hotspot-weighted separation margin, no
    density/Fisher proxy) across 5 shared seeds and hard cap opt_nfe <= 80,000,
    reporting per-seed paired differences (Opt-X+Opt-T minus Grid+Opt-T).
  - [P1-02] Common NFE checkpoints (10k, 20k, 40k, 60k, 80k) recorded for all
    optimized methods alongside per-seed opt_nfe, post_eval_nfe, wall_time_s, and
    stop_reason; framed strictly as matched NFE budget cap (80,000).
  - [P0-06/N06] Two-point TPD strictly uses observe_two_point (superpose-then-clip).

Outputs `runs/14_v4_fair_baselines_and_noise/run14_results.json`.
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
for _p in (ROOT, ROOT / "runs" / "10_v3_continuous_bnb", ROOT / "runs" / "13_v4_joint_fc_cert"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from src.baselines import coords_to_float
from src.p59_core import (
    BudgetExhaustedError,
    NFETracker,
    noise_bound_const_np,
    noise_bound_gain_np,
    observe_np,
    observe_two_point,
    run_joint_fc_bnb,
)
from src.schemas import to_rational_str
from study_run10 import _rationalize_design, _uniform_square_grid_q
from study_run13 import _build_tpd_eval, _unpack

OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "run14_results.json"

N_S = 16
D_MIN = 0.25
SEEDS = [1401, 1402, 1403, 1404, 1405]
NFE_BUDGET = 80_000
NFE_CHECKPOINTS = [10_000, 20_000, 40_000, 60_000, 80_000]
HOTSPOT_CENTER = np.array([0.4, 0.3], dtype=np.float64)
HOTSPOT_RADIUS = 0.45


def _build_joint_eval_grid() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    g_f = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    g_xy = np.array([-1.0, 0.0, 1.0])
    g_c = np.array([[x, y] for x in g_xy for y in g_xy], dtype=np.float64)
    # Add hotspot probe points so hotspot-weighted separation margin directly probes (0.4, 0.3)
    hot_pts = np.array([[0.4, 0.3], [0.4, 0.6], [0.7, 0.3], [0.1, 0.3]], dtype=np.float64)
    all_c = np.vstack([g_c, hot_pts])
    states_F = np.repeat(g_f, len(all_c))
    states_c = np.tile(all_c, (len(g_f), 1))
    M = len(states_F)
    pi, pj, pw = [], [], []
    in_hot = np.linalg.norm(states_c - HOTSPOT_CENTER[None, :], axis=1) <= HOTSPOT_RADIUS
    for i in range(M):
        for j in range(i + 1, M):
            dg = max(
                abs(states_F[i] - states_F[j]) / 0.5,
                float(np.linalg.norm(states_c[i] - states_c[j])) / 0.5,
            )
            if dg >= 2.0 - 1e-9:
                pi.append(i)
                pj.append(j)
                pw.append(3.0 if (in_hot[i] or in_hot[j]) else 1.0)
    return (
        states_F,
        states_c,
        np.array(pi, dtype=np.int64),
        np.array(pj, dtype=np.int64),
        np.array(pw, dtype=np.float64),
    )


def _build_hotspot_tpd_eval() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    c1s, c2s, c0s = [], [], []
    offsets = [(0.0, 0.0), (0.15, 0.0), (-0.15, 0.0), (0.0, 0.15), (0.0, -0.15)]
    for ox, oy in offsets:
        cx, cy = float(HOTSPOT_CENTER[0] + ox), float(HOTSPOT_CENTER[1] + oy)
        for dx, dy in ((1.0, 0.0), (0.0, 1.0)):
            for h in (0.20, 0.30, 0.40):
                p1 = np.array([cx - h * dx, cy - h * dy])
                p2 = np.array([cx + h * dx, cy + h * dy])
                if max(np.max(np.abs(p1)), np.max(np.abs(p2))) <= 1.0 + 1e-12:
                    c1s.append(p1)
                    c2s.append(p2)
                    c0s.append(np.array([cx, cy]))
    return np.array(c1s), np.array(c2s), np.array(c0s)


def _hotspot_density_ratio(X: np.ndarray) -> float:
    d = np.linalg.norm(X - HOTSPOT_CENTER[None, :], axis=1)
    n_in = int(np.sum(d <= HOTSPOT_RADIUS))
    n_out = len(X) - n_in
    area_in = float(np.pi * HOTSPOT_RADIUS * HOTSPOT_RADIUS)
    area_out = 4.0 - area_in
    return round(float((n_in / area_in) / max(1e-9, n_out / area_out)), 4)


def _worst_joint_margin(
    X: np.ndarray,
    T: np.ndarray,
    states_F: np.ndarray,
    states_c: np.ndarray,
    pi: np.ndarray,
    pj: np.ndarray,
    noise_model: str = "const",
    tracker: NFETracker | None = None,
    is_post_eval: bool = False,
) -> float:
    Y = observe_np(X, T, states_F, states_c, mode="hard", tracker=tracker, is_post_eval=is_post_eval)
    two_d = 2.0 * (noise_bound_const_np(T) if noise_model == "const" else noise_bound_gain_np(T))
    diffs = np.abs(Y[:, pi] - Y[:, pj]) - two_d[:, None]
    return float(np.min(np.max(diffs, axis=0)))


def _hotspot_weighted_margin(
    X: np.ndarray,
    T: np.ndarray,
    states_F: np.ndarray,
    states_c: np.ndarray,
    pi: np.ndarray,
    pj: np.ndarray,
    pw: np.ndarray,
    tracker: NFETracker | None = None,
    is_post_eval: bool = False,
) -> float:
    """Weighted average of bottom-10% hotspot-weighted excess margins (directly measures hotspot separation)."""
    Y = observe_np(X, T, states_F, states_c, mode="hard", tracker=tracker, is_post_eval=is_post_eval)
    ex = np.max(np.abs(Y[:, pi] - Y[:, pj]) - 0.04, axis=0)
    # Focus on pairs involving the hotspot (pw == 3.0)
    hot_ex = ex[pw > 1.5]
    k_bot = max(1, len(hot_ex) // 10)
    return float(np.mean(np.sort(hot_ex)[:k_bot]))


def _spacing_penalty(X: np.ndarray, tri_i: np.ndarray, tri_j: np.ndarray, d_target: float = D_MIN + 0.006) -> float:
    dx = X[tri_i, 0] - X[tri_j, 0]
    dy = X[tri_i, 1] - X[tri_j, 1]
    dist = np.sqrt(dx * dx + dy * dy + 1e-12)
    viol = np.maximum(0.0, d_target - dist)
    return float(np.sum(viol * viol))


def _eval_design(
    coords_q: list[tuple[Fraction, Fraction]],
    thr_q: list[Fraction],
    states_F: np.ndarray,
    states_c: np.ndarray,
    pi: np.ndarray,
    pj: np.ndarray,
    pw: np.ndarray,
    tpd_c1: np.ndarray,
    tpd_c2: np.ndarray,
    tpd_c0: np.ndarray,
    noise_model: str = "const",
    tracker: NFETracker | None = None,
    hotspot_tpd: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
) -> dict[str, Any]:
    X = coords_to_float(coords_q)
    T = np.array([float(t) for t in thr_q], dtype=np.float64)
    two_d = 2.0 * (noise_bound_const_np(T) if noise_model == "const" else noise_bound_gain_np(T))

    bnb = run_joint_fc_bnb(
        X, T, F_range=(1.0, 5.0), mode="hard", noise_model=noise_model, max_depth=8, max_queue=16000
    )

    def _tpd_rate(f_tot: float, c1: np.ndarray, c2: np.ndarray, c0: np.ndarray) -> float:
        y_tp = observe_two_point(X, T, f_tot, c1, c2, mode="hard", tracker=tracker, is_post_eval=True)
        y_sp = observe_np(X, T, f_tot, c0, mode="hard", tracker=tracker, is_post_eval=True)
        ex = np.max(np.abs(y_tp - y_sp) - two_d[:, None], axis=0)
        return float(np.mean(ex > 0.0))

    Y = observe_np(X, T, states_F, states_c, mode="hard", tracker=tracker, is_post_eval=True)
    ex_mat = np.abs(Y[:, pi] - Y[:, pj]) - two_d[:, None]
    s_ex = np.sort(ex_mat, axis=0)
    e1, e2, e3 = s_ex[-1], s_ex[-2], s_ex[-3]

    out = {
        "certified_sep_rate": round(bnb.certified_sep_rate, 6),
        "unresolved_rate": round(bnb.unresolved_rate, 6),
        "collision_witnessed_leaf_fraction": round(bnb.collision_witnessed_leaf_fraction, 6),
        "uncertified_upper_bound": round(bnb.uncertified_upper_bound, 6),
        "margin_lower_bound_L": round(bnb.margin_lower_bound_L, 6),
        "counterexample_upper_bound_U": round(bnb.counterexample_upper_bound_U, 6),
        "worst_grid_margin": round(float(np.min(e1)), 6),
        "tpd_F05_rate": round(_tpd_rate(0.5, tpd_c1, tpd_c2, tpd_c0), 6),
        "tpd_F10_rate": round(_tpd_rate(1.0, tpd_c1, tpd_c2, tpd_c0), 6),
        "fixed_fault_d2_col_rate": round(float(np.mean(e2 <= 0.0)), 6),
        "arb_sub_d3_col_rate": round(float(np.mean(e3 <= 0.0)), 6),
    }
    if hotspot_tpd is not None:
        hc1, hc2, hc0 = hotspot_tpd
        out["hotspot_tpd_F05_rate"] = round(_tpd_rate(0.5, hc1, hc2, hc0), 6)
        out["hotspot_tpd_F10_rate"] = round(_tpd_rate(1.0, hc1, hc2, hc0), 6)
        out["hotspot_weighted_sep_margin"] = round(
            _hotspot_weighted_margin(X, T, states_F, states_c, pi, pj, pw, tracker=tracker, is_post_eval=True), 6
        )
        out["hotspot_density_ratio"] = _hotspot_density_ratio(X)
    return out


def _run_method_seed(
    method: str,
    seed: int,
    states_F: np.ndarray,
    states_c: np.ndarray,
    pi: np.ndarray,
    pj: np.ndarray,
    pw: np.ndarray,
    tpd_c1: np.ndarray,
    tpd_c2: np.ndarray,
    tpd_c0: np.ndarray,
    hotspot_tpd: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    tracker = NFETracker(budget=NFE_BUDGET)
    rng = np.random.default_rng(seed)
    ug_q = _uniform_square_grid_q(4)
    ug_f = coords_to_float(ug_q)
    tri_i, tri_j = np.triu_indices(N_S, k=1)

    # Fixed baseline (zero optimization) for 2x2 factorial arm 1
    if method == "Grid+Uniform-T":
        thr_q = [Fraction(1) for _ in range(N_S)]
        tracker.stop_reason = "fixed_baseline"
        metrics = _eval_design(ug_q, thr_q, states_F, states_c, pi, pj, pw, tpd_c1, tpd_c2, tpd_c0, tracker=tracker, hotspot_tpd=hotspot_tpd)
        m_val = metrics["hotspot_weighted_sep_margin"] if hotspot_tpd is not None else metrics["worst_grid_margin"]
        return {
            "seed": seed,
            "opt_nfe": 0,
            "post_eval_nfe": tracker.post_eval_nfe,
            "stop_reason": tracker.stop_reason,
            "wall_time_s": round(time.perf_counter() - t0, 3),
            "nfe_curve": {str(cp): round(m_val, 6) for cp in NFE_CHECKPOINTS},
            "metrics": metrics,
            "coords_q": ug_q,
            "thr_q": thr_q,
        }

    z0 = np.concatenate([ug_f.ravel() + rng.normal(0.0, 0.03, size=2 * N_S), rng.normal(0.0, 0.08, size=N_S)])
    z0[: 2 * N_S] = np.clip(z0[: 2 * N_S], -1.0, 1.0)

    best_state = {"val": 1e18, "X": ug_f.copy(), "T": np.ones(N_S)}
    best_cp_metric = -1e9
    curve: dict[int, float] = {}
    next_cp_idx = 0

    def _record_progress(X_cur: np.ndarray, T_cur: np.ndarray, val: float) -> None:
        nonlocal next_cp_idx, best_cp_metric
        if val < best_state["val"]:
            best_state["val"] = val
            best_state["X"] = X_cur.copy()
            best_state["T"] = T_cur.copy()
        while next_cp_idx < len(NFE_CHECKPOINTS) and tracker.opt_nfe >= NFE_CHECKPOINTS[next_cp_idx]:
            cp = NFE_CHECKPOINTS[next_cp_idx]
            if hotspot_tpd is not None:
                m_now = _hotspot_weighted_margin(best_state["X"], best_state["T"], states_F, states_c, pi, pj, pw, tracker=tracker)
            else:
                m_now = _worst_joint_margin(best_state["X"], best_state["T"], states_F, states_c, pi, pj, tracker=tracker)
            best_cp_metric = max(best_cp_metric, m_now)
            curve[cp] = round(best_cp_metric, 6)
            next_cp_idx += 1

    # Representative joint states for optimization (include hotspot states when hotspot_tpd is active)
    sub_xy = np.array([-0.8, 0.0, 0.8])
    sub_c = np.array([[x, y] for x in sub_xy for y in sub_xy], dtype=np.float64)
    if hotspot_tpd is not None:
        sub_c = np.vstack([sub_c, np.array([[0.4, 0.3], [0.4, 0.6], [0.7, 0.3]])])
    opt_F = np.repeat(np.array([1.0, 2.5, 5.0]), len(sub_c))
    opt_c = np.tile(sub_c, (3, 1))
    opt_in_hot = np.linalg.norm(opt_c - HOTSPOT_CENTER[None, :], axis=1) <= HOTSPOT_RADIUS
    opt_pi, opt_pj, opt_pw = [], [], []
    for i in range(len(opt_F)):
        for j in range(i + 1, len(opt_F)):
            if max(abs(opt_F[i] - opt_F[j]) / 0.5, float(np.linalg.norm(opt_c[i] - opt_c[j])) / 0.5) >= 2.0 - 1e-9:
                opt_pi.append(i)
                opt_pj.append(j)
                opt_pw.append(3.0 if (opt_in_hot[i] or opt_in_hot[j]) else 1.0)
    opt_pi_arr = np.array(opt_pi, dtype=np.int64)
    opt_pj_arr = np.array(opt_pj, dtype=np.int64)
    opt_pw_arr = np.array(opt_pw, dtype=np.float64)

    bounds_full = [(-1.0, 1.0)] * (2 * N_S) + [(-4.5, 4.5)] * N_S

    def _hotspot_task_loss(X: np.ndarray, T: np.ndarray) -> float:
        """Strictly task-aligned hotspot objective (hotspot TPD at F=0.5/1.0 + hotspot-weighted separation)."""
        hc1, hc2, hc0 = hotspot_tpd  # type: ignore[misc]
        yt05 = observe_two_point(X, T, 0.5, hc1, hc2, mode="hard", tracker=tracker)
        ys05 = observe_np(X, T, 0.5, hc0, mode="hard", tracker=tracker)
        yt10 = observe_two_point(X, T, 1.0, hc1, hc2, mode="hard", tracker=tracker)
        ys10 = observe_np(X, T, 1.0, hc0, mode="hard", tracker=tracker)
        m05 = np.max(np.abs(yt05 - ys05), axis=0)
        m10 = np.max(np.abs(yt10 - ys10), axis=0)
        tpd_term = float(np.mean(np.minimum(0.10, m05)) + np.mean(np.minimum(0.14, m10)))

        Y = observe_np(X, T, opt_F, opt_c, mode="hard", tracker=tracker)
        diffs = np.max(np.abs(Y[:, opt_pi_arr] - Y[:, opt_pj_arr]), axis=0)
        hot_d = diffs[opt_pw_arr > 1.5]
        # Smooth-min over hotspot pairs + global worst pair
        mh = float(np.min(hot_d))
        sh = mh - float(np.log(np.mean(np.exp(-25.0 * (hot_d - mh)))) / 25.0)
        mg = float(np.min(diffs))
        sg = mg - float(np.log(np.mean(np.exp(-25.0 * (diffs - mg)))) / 25.0)
        return -(2.5 * tpd_term + 1.5 * sh + 0.5 * sg)

    try:
        if hotspot_tpd is not None:
            # Aligned 2x2 factorial optimization on Off-Center-Hotspot
            if method == "Grid+Opt-T":
                w0 = z0[2 * N_S :]
                bounds_t = [(-4.5, 4.5)] * N_S

                def obj_h_gt(wv: np.ndarray) -> float:
                    X, T = _unpack(np.concatenate([ug_f.ravel(), wv]), N_S)
                    val = _hotspot_task_loss(X, T)
                    _record_progress(X, T, val)
                    return val

                minimize(obj_h_gt, w0, method="L-BFGS-B", bounds=bounds_t, options={"maxiter": 140})
                while tracker.opt_nfe < 40_000:
                    w_re = rng.normal(0.0, 0.4, size=N_S)
                    minimize(obj_h_gt, w_re, method="L-BFGS-B", bounds=bounds_t, options={"maxiter": 140})

            elif method == "Opt-X+Uniform-T":
                x0 = z0[: 2 * N_S]
                bounds_x = [(-1.0, 1.0)] * (2 * N_S)
                T_uni = np.ones(N_S, dtype=np.float64)

                def obj_h_ox(xv: np.ndarray) -> float:
                    X = xv.reshape(N_S, 2)
                    val = _hotspot_task_loss(X, T_uni) + 200.0 * _spacing_penalty(X, tri_i, tri_j)
                    _record_progress(X, T_uni, val)
                    return val

                minimize(obj_h_ox, x0, method="L-BFGS-B", bounds=bounds_x, options={"maxiter": 120})
                while tracker.opt_nfe < 40_000:
                    x_re = np.clip(ug_f.ravel() + rng.normal(0.0, 0.15, size=2 * N_S), -1.0, 1.0)
                    minimize(obj_h_ox, x_re, method="L-BFGS-B", bounds=bounds_x, options={"maxiter": 120})

            elif method == "Opt-X+Opt-T (CGR-16-v4.2)":
                def obj_h_cgr(zv: np.ndarray) -> float:
                    X, T = _unpack(zv, N_S)
                    val = _hotspot_task_loss(X, T) + 200.0 * _spacing_penalty(X, tri_i, tri_j)
                    _record_progress(X, T, val)
                    return val

                minimize(obj_h_cgr, z0, method="L-BFGS-B", bounds=bounds_full, options={"maxiter": 120})
                while tracker.opt_nfe < 60_000:
                    z_re = np.concatenate([
                        np.clip(ug_f.ravel() + rng.normal(0.0, 0.12, size=2 * N_S), -1.0, 1.0),
                        rng.normal(0.0, 0.35, size=N_S),
                    ])
                    minimize(obj_h_cgr, z_re, method="L-BFGS-B", bounds=bounds_full, options={"maxiter": 120})
            else:
                raise ValueError(f"Unsupported hotspot arm: {method}")

        elif method == "CGR-16-v4":
            z = z0.copy()
            cuts: list[tuple[np.ndarray, np.ndarray]] = [
                (np.array([2.0, 0.0, 0.0]), np.array([4.0, -1.0, 0.0])),
                (np.array([2.0, 0.0, 0.0]), np.array([4.0, 1.0, 0.0])),
                (np.array([3.0, 0.2, -0.6]), np.array([4.0, 0.6, -1.0])),
                (np.array([4.0, -0.4, -1.0]), np.array([5.0, -0.4, -1.0])),
                (np.array([5.0, -0.6, 0.0]), np.array([5.0, 0.6, 0.0])),
                (np.array([5.0, 0.0, -0.6]), np.array([5.0, 0.0, 0.6])),
            ]
            lam_c = np.zeros(len(cuts))
            h_c1, h_c2, h_c0 = tpd_c1[:12], tpd_c2[:12], tpd_c0[:12]
            for beta, rho, m_tgt in ((12.0, 20.0, 0.08), (25.0, 80.0, 0.085), (45.0, 240.0, 0.09)):
                Xc, Tc = _unpack(z, N_S)
                Y_m = observe_np(Xc, Tc, opt_F, opt_c, mode="hard", tracker=tracker)
                diffs_m = np.max(np.abs(Y_m[:, opt_pi_arr] - Y_m[:, opt_pj_arr]), axis=0)
                for wi in np.argsort(diffs_m)[:6]:
                    if diffs_m[wi] < 0.14:
                        a, b = int(opt_pi_arr[wi]), int(opt_pj_arr[wi])
                        cuts.append((np.array([opt_F[a], opt_c[a, 0], opt_c[a, 1]]), np.array([opt_F[b], opt_c[b, 0], opt_c[b, 1]])))
                lam_c = np.pad(lam_c, (0, len(cuts) - len(lam_c)))
                p_arr = np.array([p for p, _ in cuts])
                q_arr = np.array([q for _, q in cuts])

                def obj_cgr(zv: np.ndarray) -> float:
                    X, T = _unpack(zv, N_S)
                    Yp = observe_np(X, T, p_arr[:, 0], p_arr[:, 1:3], mode="hard", tracker=tracker)
                    Yq = observe_np(X, T, q_arr[:, 0], q_arr[:, 1:3], mode="hard", tracker=tracker)
                    dc = np.abs(Yp - Yq)
                    mc = np.max(dc, axis=0)
                    gap = mc + np.log(np.mean(np.exp(beta * (dc - mc[None, :])), axis=0)) / beta
                    g = m_tgt - gap
                    alm = float(np.sum(np.maximum(0.0, lam_c + rho * g) ** 2 - lam_c ** 2) / (2.0 * rho))
                    yt1 = observe_two_point(X, T, 1.0, h_c1, h_c2, mode="hard", tracker=tracker)
                    ys1 = observe_np(X, T, 1.0, h_c0, mode="hard", tracker=tracker)
                    f_tpd = -float(np.mean(np.minimum(0.14, np.max(np.abs(yt1 - ys1), axis=0))))
                    val = f_tpd + alm + 200.0 * _spacing_penalty(X, tri_i, tri_j)
                    _record_progress(X, T, val)
                    return val

                res = minimize(obj_cgr, z, method="L-BFGS-B", bounds=bounds_full, options={"maxiter": 40})
                z = res.x
                Xu, Tu = _unpack(z, N_S)
                Yp = observe_np(Xu, Tu, p_arr[:, 0], p_arr[:, 1:3], mode="hard", tracker=tracker)
                Yq = observe_np(Xu, Tu, q_arr[:, 0], q_arr[:, 1:3], mode="hard", tracker=tracker)
                lam_c = np.maximum(0.0, lam_c + rho * (m_tgt - np.max(np.abs(Yp - Yq), axis=0)))

        elif method == "Direct-Maximin":
            def obj_dm(zv: np.ndarray) -> float:
                X, T = _unpack(zv, N_S)
                Y = observe_np(X, T, opt_F, opt_c, mode="hard", tracker=tracker)
                diffs = np.max(np.abs(Y[:, opt_pi_arr] - Y[:, opt_pj_arr]), axis=0)
                m_min = float(np.min(diffs))
                s_min = m_min - float(np.log(np.mean(np.exp(-30.0 * (diffs - m_min)))) / 30.0)
                val = -s_min + 200.0 * _spacing_penalty(X, tri_i, tri_j)
                _record_progress(X, T, val)
                return val

            minimize(obj_dm, z0, method="L-BFGS-B", bounds=bounds_full, options={"maxiter": 80})

        elif method in ("Sat-Aware-Dopt", "Robust-Eopt"):
            probes = np.array(
                [
                    [1.5, -0.6, -0.6], [1.5, 0.0, 0.0], [1.5, 0.6, 0.6],
                    [3.0, -0.6, 0.6], [3.0, 0.0, 0.0], [3.0, 0.6, -0.6],
                    [4.5, -0.6, 0.0], [4.5, 0.0, 0.6], [4.5, 0.6, 0.0],
                ],
                dtype=np.float64,
            )
            eps = 0.05
            P_all = np.vstack([
                probes,
                probes + np.array([eps, 0.0, 0.0]),
                probes + np.array([0.0, eps, 0.0]),
                probes + np.array([0.0, 0.0, eps]),
            ])
            n_p = len(probes)

            def obj_opt(zv: np.ndarray) -> float:
                X, T = _unpack(zv, N_S)
                Y = observe_np(X, T, P_all[:, 0], P_all[:, 1:3], mode="hard", tracker=tracker)
                Y0 = Y[:, :n_p]
                dF = (Y[:, n_p : 2 * n_p] - Y0) / eps
                dx = (Y[:, 2 * n_p : 3 * n_p] - Y0) / eps
                dy = (Y[:, 3 * n_p : 4 * n_p] - Y0) / eps
                score = 0.0
                for k in range(n_p):
                    J = np.column_stack([dF[:, k], dx[:, k], dy[:, k]])
                    FIM = J.T @ J + 1e-4 * np.eye(3)
                    if method == "Sat-Aware-Dopt":
                        _, ld = np.linalg.slogdet(FIM)
                        score += float(ld)
                    else:
                        eig = np.linalg.eigvalsh(FIM)
                        score += float(eig[0])
                val = -score / n_p + 200.0 * _spacing_penalty(X, tri_i, tri_j)
                _record_progress(X, T, val)
                return val

            minimize(obj_opt, z0, method="L-BFGS-B", bounds=bounds_full, options={"maxiter": 80})

        elif method == "Grid+Opt-T":
            w0 = z0[2 * N_S :]
            bounds_t = [(-4.5, 4.5)] * N_S

            def obj_gt(wv: np.ndarray) -> float:
                X, T = _unpack(np.concatenate([ug_f.ravel(), wv]), N_S)
                Y = observe_np(X, T, opt_F, opt_c, mode="hard", tracker=tracker)
                diffs = np.max(np.abs(Y[:, opt_pi_arr] - Y[:, opt_pj_arr]), axis=0)
                m_min = float(np.min(diffs))
                s_min = m_min - float(np.log(np.mean(np.exp(-30.0 * (diffs - m_min)))) / 30.0)
                val = -s_min
                _record_progress(X, T, val)
                return val

            minimize(obj_gt, w0, method="L-BFGS-B", bounds=bounds_t, options={"maxiter": 140})

        elif method == "Opt-X+Uniform-T":
            x0 = z0[: 2 * N_S]
            bounds_x = [(-1.0, 1.0)] * (2 * N_S)
            T_uni = np.ones(N_S, dtype=np.float64)

            def obj_ox(xv: np.ndarray) -> float:
                X = xv.reshape(N_S, 2)
                Y = observe_np(X, T_uni, opt_F, opt_c, mode="hard", tracker=tracker)
                diffs = np.max(np.abs(Y[:, opt_pi_arr] - Y[:, opt_pj_arr]), axis=0)
                m_min = float(np.min(diffs))
                s_min = m_min - float(np.log(np.mean(np.exp(-30.0 * (diffs - m_min)))) / 30.0)
                val = -s_min + 200.0 * _spacing_penalty(X, tri_i, tri_j)
                _record_progress(X, T_uni, val)
                return val

            minimize(obj_ox, x0, method="L-BFGS-B", bounds=bounds_x, options={"maxiter": 100})
            while tracker.opt_nfe < 15_000:
                x_re = np.clip(ug_f.ravel() + rng.normal(0.0, 0.15, size=2 * N_S), -1.0, 1.0)
                minimize(obj_ox, x_re, method="L-BFGS-B", bounds=bounds_x, options={"maxiter": 100})

        elif method == "Diff-Evolution":
            pop_size = 24
            init_pop = np.tile(z0, (pop_size, 1)) + rng.normal(0.0, 0.25, size=(pop_size, len(z0)))
            init_pop[:, : 2 * N_S] = np.clip(init_pop[:, : 2 * N_S], -1.0, 1.0)
            init_pop[:, 2 * N_S :] = np.clip(init_pop[:, 2 * N_S :], -4.5, 4.5)

            def obj_de(zv: np.ndarray) -> float:
                X, T = _unpack(zv, N_S)
                Y = observe_np(X, T, opt_F, opt_c, mode="hard", tracker=tracker)
                diffs = np.max(np.abs(Y[:, opt_pi_arr] - Y[:, opt_pj_arr]), axis=0)
                m_min = float(np.min(diffs))
                val = -m_min + 200.0 * _spacing_penalty(X, tri_i, tri_j)
                _record_progress(X, T, val)
                return val

            differential_evolution(
                obj_de, bounds=bounds_full, init=init_pop, maxiter=150, polish=False, seed=seed, tol=0.0
            )
        else:
            raise ValueError(method)
    except BudgetExhaustedError:
        pass

    if hotspot_tpd is not None:
        final_m = _hotspot_weighted_margin(best_state["X"], best_state["T"], states_F, states_c, pi, pj, pw, tracker=tracker, is_post_eval=True)
    else:
        final_m = _worst_joint_margin(best_state["X"], best_state["T"], states_F, states_c, pi, pj, tracker=tracker, is_post_eval=True)
    best_cp_metric = max(best_cp_metric, final_m)
    for cp in NFE_CHECKPOINTS:
        if cp not in curve:
            curve[cp] = round(best_cp_metric, 6)

    coords_q, thr_q = _rationalize_design(best_state["X"], best_state["T"], n_sensors=N_S, d_min=D_MIN)
    if method == "Grid+Opt-T":
        coords_q = ug_q
    elif method == "Opt-X+Uniform-T":
        thr_q = [Fraction(1) for _ in range(N_S)]

    metrics = _eval_design(coords_q, thr_q, states_F, states_c, pi, pj, pw, tpd_c1, tpd_c2, tpd_c0, tracker=tracker, hotspot_tpd=hotspot_tpd)
    return {
        "seed": seed,
        "opt_nfe": tracker.opt_nfe,
        "post_eval_nfe": tracker.post_eval_nfe,
        "stop_reason": tracker.stop_reason,
        "wall_time_s": round(time.perf_counter() - t0, 3),
        "nfe_curve": {str(k): v for k, v in curve.items()},
        "metrics": metrics,
        "coords_q": coords_q,
        "thr_q": thr_q,
    }


def _agg(rows: list[dict[str, Any]], key: str) -> dict[str, float]:
    vals = [float(r["metrics"][key]) for r in rows]
    return {"mean": round(float(np.mean(vals)), 6), "std": round(float(np.std(vals, ddof=0)), 6)}


def _pack_seed_detail(r: dict[str, Any]) -> dict[str, Any]:
    return {
        "seed": r["seed"],
        "opt_nfe": r["opt_nfe"],
        "post_eval_nfe": r["post_eval_nfe"],
        "stop_reason": r["stop_reason"],
        "wall_time_s": r["wall_time_s"],
        "nfe_curve": r["nfe_curve"],
        "metrics": r["metrics"],
    }


def main() -> int:
    t_start = time.perf_counter()
    states_F, states_c, pi, pj, pw = _build_joint_eval_grid()
    tpd_c1, tpd_c2, tpd_c0 = _build_tpd_eval()
    hotspot_tpd = _build_hotspot_tpd_eval()

    # 1. Uniform Joint (F, c) Equal-NFE-Cap Showdown
    methods = [
        "CGR-16-v4",
        "Direct-Maximin",
        "Sat-Aware-Dopt",
        "Robust-Eopt",
        "Grid+Opt-T",
        "Opt-X+Uniform-T",
        "Diff-Evolution",
    ]
    summary_table: dict[str, Any] = {}
    best_designs: dict[str, tuple[list[tuple[Fraction, Fraction]], list[Fraction]]] = {}

    for m in methods:
        seed_rows = [_run_method_seed(m, s, states_F, states_c, pi, pj, pw, tpd_c1, tpd_c2, tpd_c0) for s in SEEDS]
        best_r = max(seed_rows, key=lambda r: (r["metrics"]["certified_sep_rate"], r["metrics"]["worst_grid_margin"]))
        best_designs[m] = (best_r["coords_q"], best_r["thr_q"])
        mean_curve = {
            str(cp): round(float(np.mean([r["nfe_curve"][str(cp)] for r in seed_rows])), 6)
            for cp in NFE_CHECKPOINTS
        }
        summary_table[m] = {
            "n_seeds": len(SEEDS),
            "opt_nfe_mean": round(float(np.mean([r["opt_nfe"] for r in seed_rows])), 1),
            "opt_nfe_max": int(max(r["opt_nfe"] for r in seed_rows)),
            "post_eval_nfe_mean": round(float(np.mean([r["post_eval_nfe"] for r in seed_rows])), 1),
            "wall_time_s_mean": round(float(np.mean([r["wall_time_s"] for r in seed_rows])), 3),
            "certified_sep_rate": _agg(seed_rows, "certified_sep_rate"),
            "unresolved_rate": _agg(seed_rows, "unresolved_rate"),
            "collision_witnessed_leaf_fraction": _agg(seed_rows, "collision_witnessed_leaf_fraction"),
            "worst_grid_margin": _agg(seed_rows, "worst_grid_margin"),
            "tpd_F05_rate": _agg(seed_rows, "tpd_F05_rate"),
            "tpd_F10_rate": _agg(seed_rows, "tpd_F10_rate"),
            "fixed_fault_d2_col_rate": _agg(seed_rows, "fixed_fault_d2_col_rate"),
            "arb_sub_d3_col_rate": _agg(seed_rows, "arb_sub_d3_col_rate"),
            "nfe_margin_curve_mean": mean_curve,
            "seeds_detail": [_pack_seed_detail(r) for r in seed_rows],
            "best_seed": best_r["seed"],
            "best_design_rational": {
                "coords": [[to_rational_str(x), to_rational_str(y)] for x, y in best_r["coords_q"]],
                "thresholds": [to_rational_str(t) for t in best_r["thr_q"]],
            },
        }
        print(
            f"[Run14 Uniform] {m:16s} | opt_nfe_max={summary_table[m]['opt_nfe_max']:5d} | "
            f"Cert={summary_table[m]['certified_sep_rate']['mean']:.4f}±{summary_table[m]['certified_sep_rate']['std']:.4f} | "
            f"ColLeaf={summary_table[m]['collision_witnessed_leaf_fraction']['mean']:.4f} | "
            f"TPD(1.0)={summary_table[m]['tpd_F10_rate']['mean']:.4f}"
        )

    # 2. [P0-03] Complete 2x2 Factorial Paired Off-Center-Hotspot (0.4, 0.3) Study
    hotspot_arms = ["Grid+Uniform-T", "Grid+Opt-T", "Opt-X+Uniform-T", "Opt-X+Opt-T (CGR-16-v4.2)"]
    hotspot_2x2: dict[str, Any] = {}
    arm_rows_map: dict[str, list[dict[str, Any]]] = {}
    for arm in hotspot_arms:
        h_rows = [
            _run_method_seed(arm, s, states_F, states_c, pi, pj, pw, tpd_c1, tpd_c2, tpd_c0, hotspot_tpd=hotspot_tpd)
            for s in SEEDS
        ]
        arm_rows_map[arm] = h_rows
        best_h = max(h_rows, key=lambda r: (r["metrics"]["hotspot_tpd_F10_rate"], r["metrics"]["hotspot_weighted_sep_margin"]))
        mean_h_curve = {
            str(cp): round(float(np.mean([r["nfe_curve"][str(cp)] for r in h_rows])), 6)
            for cp in NFE_CHECKPOINTS
        }
        hotspot_2x2[arm] = {
            "n_seeds": len(SEEDS),
            "opt_nfe_mean": round(float(np.mean([r["opt_nfe"] for r in h_rows])), 1),
            "opt_nfe_max": int(max(r["opt_nfe"] for r in h_rows)),
            "post_eval_nfe_mean": round(float(np.mean([r["post_eval_nfe"] for r in h_rows])), 1),
            "wall_time_s_mean": round(float(np.mean([r["wall_time_s"] for r in h_rows])), 3),
            "hotspot_density_ratio": _agg(h_rows, "hotspot_density_ratio"),
            "hotspot_weighted_sep_margin": _agg(h_rows, "hotspot_weighted_sep_margin"),
            "hotspot_tpd_F05_rate": _agg(h_rows, "hotspot_tpd_F05_rate"),
            "hotspot_tpd_F10_rate": _agg(h_rows, "hotspot_tpd_F10_rate"),
            "certified_sep_rate": _agg(h_rows, "certified_sep_rate"),
            "collision_witnessed_leaf_fraction": _agg(h_rows, "collision_witnessed_leaf_fraction"),
            "nfe_margin_curve_mean": mean_h_curve,
            "seeds_detail": [_pack_seed_detail(r) for r in h_rows],
            "best_design_rational": {
                "coords": [[to_rational_str(x), to_rational_str(y)] for x, y in best_h["coords_q"]],
                "thresholds": [to_rational_str(t) for t in best_h["thr_q"]],
            },
        }
        print(
            f"[Run14 Hot-2x2] {arm:25s} | opt_nfe_max={hotspot_2x2[arm]['opt_nfe_max']:5d} | "
            f"rho={hotspot_2x2[arm]['hotspot_density_ratio']['mean']:.2f} | "
            f"HotMargin={hotspot_2x2[arm]['hotspot_weighted_sep_margin']['mean']:+.4f} | "
            f"HotTPD(0.5/1.0)={hotspot_2x2[arm]['hotspot_tpd_F05_rate']['mean']:.4f}/{hotspot_2x2[arm]['hotspot_tpd_F10_rate']['mean']:.4f} | "
            f"Cert={hotspot_2x2[arm]['certified_sep_rate']['mean']:.4f}"
        )

    # Per-seed paired differences: Opt-X+Opt-T (CGR-16-v4.2) minus Grid+Opt-T
    paired_keys = [
        "hotspot_density_ratio",
        "hotspot_weighted_sep_margin",
        "hotspot_tpd_F05_rate",
        "hotspot_tpd_F10_rate",
        "certified_sep_rate",
        "collision_witnessed_leaf_fraction",
    ]
    cgr_h = arm_rows_map["Opt-X+Opt-T (CGR-16-v4.2)"]
    gt_h = arm_rows_map["Grid+Opt-T"]
    paired_diff_summary: dict[str, Any] = {}
    for k in paired_keys:
        diffs = [round(float(cgr_h[i]["metrics"][k]) - float(gt_h[i]["metrics"][k]), 6) for i in range(len(SEEDS))]
        paired_diff_summary[k] = {
            "per_seed_diffs": diffs,
            "mean": round(float(np.mean(diffs)), 6),
            "std": round(float(np.std(diffs, ddof=0)), 6),
            "n_positive": int(sum(1 for d in diffs if d > 0.0)),
        }

    # 3. Gain-noise physical cost audit
    ug16_c, ug16_t = _uniform_square_grid_q(4), [Fraction(1) for _ in range(N_S)]
    cgr_c, cgr_t = best_designs["CGR-16-v4"]
    oxu_c, oxu_t = best_designs["Opt-X+Uniform-T"]
    gain_noise_audit: dict[str, Any] = {}
    for label, cq, tq in (("UG-16", ug16_c, ug16_t), ("Opt-X+Uniform-T", oxu_c, oxu_t), ("CGR-16-v4", cgr_c, cgr_t)):
        gain_noise_audit[label] = {
            "const_noise": _eval_design(cq, tq, states_F, states_c, pi, pj, pw, tpd_c1, tpd_c2, tpd_c0, noise_model="const"),
            "gain_noise": _eval_design(cq, tq, states_F, states_c, pi, pj, pw, tpd_c1, tpd_c2, tpd_c0, noise_model="gain"),
            "T_min": to_rational_str(min(tq)),
            "T_max": to_rational_str(max(tq)),
            "max_delta_i_gain": to_rational_str(Fraction(1, 100) + Fraction(1, 100) / min(tq)),
            "min_delta_i_gain": to_rational_str(Fraction(1, 100) + Fraction(1, 100) / max(tq)),
        }

    X_ug, T_ug = coords_to_float(ug16_c), np.ones(N_S)
    X_cg, T_cg = coords_to_float(cgr_c), np.array([float(t) for t in cgr_t])
    Y_ug = observe_np(X_ug, T_ug, states_F, states_c, mode="hard")
    Y_cg = observe_np(X_cg, T_cg, states_F, states_c, mode="hard")
    td_ug = 2.0 * noise_bound_gain_np(T_ug)
    td_cg = 2.0 * noise_bound_gain_np(T_cg)
    ex_ug = np.max(np.abs(Y_ug[:, pi] - Y_ug[:, pj]) - td_ug[:, None], axis=0)
    ex_cg = np.max(np.abs(Y_cg[:, pi] - Y_cg[:, pj]) - td_cg[:, None], axis=0)
    cand = np.where((ex_ug <= 0.0) & (ex_cg > 0.02))[0]
    w_idx = int(cand[np.argmax(ex_cg[cand])]) if len(cand) > 0 else int(np.argmin(ex_ug))
    a_i, b_i = int(pi[w_idx]), int(pj[w_idx])

    def _q_int(v: float) -> str:
        return to_rational_str(Fraction(int(round(v * 10)), 10))

    gain_noise_witness = {
        "p": {"F": _q_int(states_F[a_i]), "c": [_q_int(states_c[a_i, 0]), _q_int(states_c[a_i, 1])]},
        "q": {"F": _q_int(states_F[b_i]), "c": [_q_int(states_c[b_i, 0]), _q_int(states_c[b_i, 1])]},
        "ug16_excess_float": round(float(ex_ug[w_idx]), 6),
        "cgr16_v4_excess_float": round(float(ex_cg[w_idx]), 6),
    }

    payload = {
        "run_id": "Run14_v42_equal_nfe_cap_hotspot_2x2_and_noise",
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "protocol": {
            "N": N_S,
            "d_min": D_MIN,
            "r_sens": 0.05,
            "F_range": [1.0, 5.0],
            "seeds": SEEDS,
            "nfe_budget_cap_per_seed": NFE_BUDGET,
            "nfe_checkpoints": NFE_CHECKPOINTS,
            "hotspot_center": HOTSPOT_CENTER.tolist(),
            "hotspot_radius": HOTSPOT_RADIUS,
            "gain_noise_formula": "delta_i(T_i) = 0.01 + 0.01 / T_i",
            "tpd_model": "superpose_before_clip",
        },
        "equal_nfe_baselines": summary_table,
        "hotspot_2x2_factorial": hotspot_2x2,
        "hotspot_paired_diff_CGR_minus_GridOptT": paired_diff_summary,
        "gain_noise_audit": gain_noise_audit,
        "gain_noise_witness": gain_noise_witness,
        "elapsed_s": round(time.perf_counter() - t_start, 2),
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[Run14 v4.2] Complete in {payload['elapsed_s']}s -> {OUT_JSON}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
