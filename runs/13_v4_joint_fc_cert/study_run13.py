"""P59 v4.0 (Run13): Joint (F, c) Continuous Robust Co-Design via Homotopy
Smoothing Continuation + Augmented Lagrangian Method (ALM) & 6D Interval BnB.

Upgrades the contact state space from fixed-load 2D spatial domains to the full
joint force-position continuum:
    p = (F, c) in [1.0, 5.0] x [-1, 1]^2,
    d_g(p, q) = max(|F_p - F_q| / 0.5, ||c_p - c_q||_2 / 0.5) >= 2.

Enforces hard manufacturable constraints:
    sum_{i=1}^N T_i == N,   x_i in [-1, 1]^2,   ||x_i - x_j||_2 >= d_min = 0.25,
    r_sens = 0.05 (9-pt finite-area disk quadrature).

Reports strict three-state BnB metrics (`certified_sep_rate`, `unresolved_rate`,
`verified_collision_rate`), worst-case lower bound L, counterexample upper bound U,
dual-load TPD (F_total = 0.5 and 1.0), and dual-mode fault metrics (d_(2) fixed-channel
vs d_(3) arbitrary-substitution).

Outputs `runs/13_v4_joint_fc_cert/run13_results.json`.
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

from src.baselines import config_to_rational_dict, coords_to_float
from src.p59_core import (
    R_SENS_Q,
    SENS_QUAD_Q,
    arbitrary_substitution_sep_np,
    fixed_channel_fault_sep_np,
    noise_bound_const_np,
    nominal_sep_np,
    observe_np,
    observe_two_point,
    run_joint_fc_bnb,
    verify_split_tree_exact,
)
from src.schemas import to_rational_str
from study_run10 import _min_pair_dist_q, _rationalize_design, _uniform_square_grid_q

OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "run13_results.json"
RUN10_JSON = ROOT / "runs" / "10_v3_continuous_bnb" / "run10_results.json"

D_MIN = 0.25
TWO_DELTA = 0.04
T_MIN_FLOOR = 0.45


def _unpack(z: np.ndarray, n_s: int) -> tuple[np.ndarray, np.ndarray]:
    X = z[: 2 * n_s].reshape(n_s, 2)
    w = z[2 * n_s :]
    w_s = w - np.max(w)
    e = np.exp(w_s)
    T = T_MIN_FLOOR + (float(n_s) - n_s * T_MIN_FLOOR) * (e / np.sum(e))
    return X, T


def _build_tpd_eval() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    tpd_list = []
    for cx, cy in ((0.0, 0.0), (0.4, 0.0), (0.0, 0.4), (-0.4, -0.4), (-0.4, 0.4), (0.4, -0.4)):
        for dx, dy in ((1.0, 0.0), (0.0, 1.0)):
            for h in (0.25, 0.4, 0.6):
                c1, c2, c0 = np.array([cx - h * dx, cy - h * dy]), np.array([cx + h * dx, cy + h * dy]), np.array([cx, cy])
                if max(np.max(np.abs(c1)), np.max(np.abs(c2))) <= 1.0 + 1e-12:
                    tpd_list.append((c1, c2, c0))
    return (
        np.array([a for a, _, _ in tpd_list], dtype=np.float64),
        np.array([b for _, b, _ in tpd_list], dtype=np.float64),
        np.array([c for _, _, c in tpd_list], dtype=np.float64),
    )


def _mine_joint_cuts(
    X: np.ndarray,
    T: np.ndarray,
    grid_F: np.ndarray,
    grid_c: np.ndarray,
    max_new: int = 12,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Fast adversarial oracle over joint (F, c) grid mining worst-case d_g >= 2 pairs."""
    n_c = len(grid_c)
    states_F = np.repeat(grid_F, n_c)
    states_c = np.tile(grid_c, (len(grid_F), 1))
    Y_list = [observe_np(X, T, float(f), grid_c, mode="hard") for f in grid_F]
    Y = np.hstack(Y_list)  # (N, M)

    cands: list[tuple[float, np.ndarray, np.ndarray]] = []
    M = len(states_F)
    for i in range(M):
        dF = np.abs(states_F[i + 1 :] - states_F[i])
        dc = np.linalg.norm(states_c[i + 1 :] - states_c[i], axis=1)
        dg = np.maximum(dF / 0.5, dc / 0.5)
        valid = dg >= 2.0 - 1e-9
        if not np.any(valid):
            continue
        v_idx = np.where(valid)[0]
        diffs = np.max(np.abs(Y[:, i + 1 + v_idx] - Y[:, i : i + 1]), axis=0)
        k_loc = int(np.argmin(diffs))
        val = float(diffs[k_loc])
        if val < 0.14:
            j = i + 1 + int(v_idx[k_loc])
            p = np.array([states_F[i], states_c[i, 0], states_c[i, 1]], dtype=np.float64)
            q = np.array([states_F[j], states_c[j, 0], states_c[j, 1]], dtype=np.float64)
            cands.append((val, p, q))
    cands.sort(key=lambda t: t[0])
    return [(p, q) for _, p, q in cands[:max_new]]


def _train_cgr_v4_alm(
    n_s: int,
    seed: int,
    tpd_c1: np.ndarray,
    tpd_c2: np.ndarray,
    tpd_c0: np.ndarray,
) -> tuple[list[tuple[Fraction, Fraction]], list[Fraction], list[dict[str, Any]]]:
    """Homotopy smoothing continuation + Augmented Lagrangian constrained co-design."""
    side = int(round(math.sqrt(n_s)))
    ug_f = coords_to_float(_uniform_square_grid_q(side))
    rng = np.random.default_rng(seed)
    z = np.concatenate([ug_f.ravel(), rng.normal(0.0, 0.05, size=n_s)])
    bounds = [(-1.0, 1.0)] * (2 * n_s) + [(-4.5, 4.5)] * n_s
    tri_i, tri_j = np.triu_indices(n_s, k=1)

    g_f = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    g_xy = np.linspace(-1.0, 1.0, 5)
    g_c = np.array([[x, y] for x in g_xy for y in g_xy], dtype=np.float64)

    # Seed with canonical joint (F, c) failure modes (J16-like & pure force)
    cuts: list[tuple[np.ndarray, np.ndarray]] = [
        (np.array([2.0, 0.0, 0.0]), np.array([4.0, -1.0, 0.0])),
        (np.array([2.0, 0.0, 0.0]), np.array([4.0, 1.0, 0.0])),
        (np.array([3.0, 0.2, -0.6]), np.array([4.0, 0.6, -1.0])),
        (np.array([4.0, -0.4, -1.0]), np.array([5.0, -0.4, -1.0])),
        (np.array([5.0, -0.6, 0.0]), np.array([5.0, 0.6, 0.0])),
        (np.array([5.0, 0.0, -0.6]), np.array([5.0, 0.0, 0.6])),
    ]

    # Homotopy schedule: smooth-max sharpness beta, ALM penalty rho, safety margin target 2*delta + gamma
    schedule = [
        (12.0, 20.0, 0.08),
        (25.0, 80.0, 0.085),
        (45.0, 240.0, 0.09),
    ]
    lam_cuts = np.zeros(len(cuts), dtype=np.float64)
    lam_sp = np.zeros(len(tri_i), dtype=np.float64)
    alm_log: list[dict[str, Any]] = []

    for stage_idx, (beta, rho, m_target) in enumerate(schedule, start=1):
        X_cur, T_cur = _unpack(z, n_s)
        new_cuts = _mine_joint_cuts(X_cur, T_cur, g_f, g_c, max_new=10)
        if new_cuts:
            cuts.extend(new_cuts)
            lam_cuts = np.concatenate([lam_cuts, np.zeros(len(new_cuts), dtype=np.float64)])

        p_arr = np.array([p for p, _ in cuts], dtype=np.float64)
        q_arr = np.array([q for _, q in cuts], dtype=np.float64)
        d_target = D_MIN + 0.006

        def alm_obj(z_vec: np.ndarray) -> float:
            X, T = _unpack(z_vec, n_s)
            # Primary objective: maximize dual-load TPD margin (F_total = 0.5 and 1.0, superpose-then-clip)
            y_tp05 = observe_two_point(X, T, 0.5, tpd_c1, tpd_c2, mode="hard")
            y_sp05 = observe_np(X, T, 0.5, tpd_c0, mode="hard")
            y_tp10 = observe_two_point(X, T, 1.0, tpd_c1, tpd_c2, mode="hard")
            y_sp10 = observe_np(X, T, 1.0, tpd_c0, mode="hard")
            d05 = np.abs(y_tp05 - y_sp05)
            d10 = np.abs(y_tp10 - y_sp10)
            m05 = np.max(d05, axis=0)
            m10 = np.max(d10, axis=0)
            s05 = m05 + np.log(np.mean(np.exp(beta * (d05 - m05[None, :])), axis=0)) / beta
            s10 = m10 + np.log(np.mean(np.exp(beta * (d10 - m10[None, :])), axis=0)) / beta
            f_tpd = -float(np.mean(np.minimum(0.12, s05)) + np.mean(np.minimum(0.14, s10)))

            # Inequality constraint 1: joint (F, c) safety margin g_c = m_target - gap_c <= 0
            Yp = observe_np(X, T, p_arr[:, 0], p_arr[:, 1:3], mode="hard")
            Yq = observe_np(X, T, q_arr[:, 0], q_arr[:, 1:3], mode="hard")
            diff_c = np.abs(Yp - Yq)
            mc = np.max(diff_c, axis=0)
            gap_c = mc + np.log(np.mean(np.exp(beta * (diff_c - mc[None, :])), axis=0)) / beta
            g_c = m_target - gap_c
            alm_c = float(np.sum(np.maximum(0.0, lam_cuts + rho * g_c) ** 2 - lam_cuts ** 2) / (2.0 * rho))

            # Inequality constraint 2: minimum spacing g_sp = d_target - dist_ij <= 0
            dx = X[tri_i, 0] - X[tri_j, 0]
            dy = X[tri_i, 1] - X[tri_j, 1]
            dist = np.sqrt(dx * dx + dy * dy + 1e-12)
            g_sp = d_target - dist
            alm_sp = float(np.sum(np.maximum(0.0, lam_sp + (10.0 * rho) * g_sp) ** 2 - lam_sp ** 2) / (20.0 * rho))

            return f_tpd + alm_c + alm_sp

        res = minimize(alm_obj, z, method="L-BFGS-B", bounds=bounds, options={"maxiter": 90})
        z = res.x

        # ALM dual multiplier update
        X_u, T_u = _unpack(z, n_s)
        Yp = observe_np(X_u, T_u, p_arr[:, 0], p_arr[:, 1:3], mode="hard")
        Yq = observe_np(X_u, T_u, q_arr[:, 0], q_arr[:, 1:3], mode="hard")
        g_c_now = m_target - np.max(np.abs(Yp - Yq), axis=0)
        lam_cuts = np.maximum(0.0, lam_cuts + rho * g_c_now)
        dx = X_u[tri_i, 0] - X_u[tri_j, 0]
        dy = X_u[tri_i, 1] - X_u[tri_j, 1]
        g_sp_now = d_target - np.sqrt(dx * dx + dy * dy + 1e-12)
        lam_sp = np.maximum(0.0, lam_sp + (10.0 * rho) * g_sp_now)

        alm_log.append(
            {
                "stage": stage_idx,
                "beta": beta,
                "rho": rho,
                "n_cuts": len(cuts),
                "max_cut_violation": round(float(np.max(np.maximum(0.0, g_c_now))), 6),
                "max_spacing_violation": round(float(np.max(np.maximum(0.0, g_sp_now))), 6),
            }
        )

    X_fin, T_fin = _unpack(z, n_s)
    coords_q, thr_q = _rationalize_design(X_fin, T_fin, n_sensors=n_s, d_min=D_MIN)
    return coords_q, thr_q, alm_log


def _evaluate_joint_model(
    name: str,
    coords_q: list[tuple[Fraction, Fraction]],
    thr_q: list[Fraction],
    tpd_c1: np.ndarray,
    tpd_c2: np.ndarray,
    tpd_c0: np.ndarray,
    record_leaves: bool = False,
) -> dict[str, Any]:
    X = coords_to_float(coords_q)
    T = np.array([float(t) for t in thr_q], dtype=np.float64)

    # 1. Joint (F, c) 6D interval BnB (hard & soft saturation) with ordered symmetric vol 256 & full tree
    bnb_h = run_joint_fc_bnb(X, T, F_range=(1.0, 5.0), mode="hard", noise_model="const", max_depth=8, max_queue=16000, record_tree=record_leaves)
    bnb_s = run_joint_fc_bnb(X, T, F_range=(1.0, 5.0), mode="soft", noise_model="const", max_depth=7, max_queue=12000, record_tree=False)
    if record_leaves:
        verify_split_tree_exact(bnb_h.root_pairs, bnb_h.split_tree, bnb_h.all_leaves)

    # 2. Dual-load TPD (F_total = 0.5 and 1.0) — STRICT mechanical superposition BEFORE clipping
    tpd_05 = float(
        np.mean(
            np.max(
                np.abs(observe_two_point(X, T, 0.5, tpd_c1, tpd_c2, mode="hard") - observe_np(X, T, 0.5, tpd_c0, mode="hard")),
                axis=0,
            ) > TWO_DELTA
        )
    )
    tpd_10 = float(
        np.mean(
            np.max(
                np.abs(observe_two_point(X, T, 1.0, tpd_c1, tpd_c2, mode="hard") - observe_np(X, T, 1.0, tpd_c0, mode="hard")),
                axis=0,
            ) > TWO_DELTA
        )
    )

    # 3. Dual-mode fault metrics on joint (F, c) dense grid: d_(1), d_(2), d_(3)
    g_f = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    g_xy = np.linspace(-1.0, 1.0, 5)
    g_c = np.array([[x, y] for x in g_xy for y in g_xy], dtype=np.float64)
    st_F = np.repeat(g_f, len(g_c))
    st_c = np.tile(g_c, (len(g_f), 1))
    Y_all = np.hstack([observe_np(X, T, float(f), g_c, mode="hard") for f in g_f])
    n_tot = 0
    col_d1 = col_d2 = col_d3 = 0
    for i in range(len(st_F)):
        dg = np.maximum(np.abs(st_F[i + 1 :] - st_F[i]) / 0.5, np.linalg.norm(st_c[i + 1 :] - st_c[i], axis=1) / 0.5)
        v_idx = np.where(dg >= 2.0 - 1e-9)[0]
        if len(v_idx) == 0:
            continue
        diffs = np.abs(Y_all[:, i + 1 + v_idx] - Y_all[:, i : i + 1])
        n_tot += len(v_idx)
        col_d1 += int(np.sum(nominal_sep_np(diffs) <= TWO_DELTA + 1e-12))
        col_d2 += int(np.sum(fixed_channel_fault_sep_np(diffs, k=1) <= TWO_DELTA + 1e-12))
        col_d3 += int(np.sum(arbitrary_substitution_sep_np(diffs, k=1) <= TWO_DELTA + 1e-12))

    return {
        "name": name,
        "actual_min_spacing": round(_min_pair_dist_q(coords_q), 6),
        "tpd_Ftotal_0p5": round(tpd_05, 6),
        "tpd_Ftotal_1p0": round(tpd_10, 6),
        "joint_grid_fault_col_rates": {
            "total_pairs_dg_ge_2": n_tot,
            "nominal_d1_col_rate": round(col_d1 / n_tot, 6),
            "fixed_fault_d2_col_rate": round(col_d2 / n_tot, 6),
            "arbitrary_sub_d3_col_rate": round(col_d3 / n_tot, 6),
        },
        "bnb_joint_hard": {k: v for k, v in bnb_h.__dict__.items() if k not in ("root_pairs", "split_tree", "all_leaves")},
        "bnb_joint_soft": {k: v for k, v in bnb_s.__dict__.items() if k not in ("root_pairs", "split_tree", "all_leaves")},
        "bnb_hard_root_pairs": bnb_h.root_pairs if record_leaves else [],
        "bnb_hard_split_tree": bnb_h.split_tree if record_leaves else [],
        "bnb_hard_all_leaves": bnb_h.all_leaves if record_leaves else [],
        "config": config_to_rational_dict(
            {"name": name, "n_sensors": len(coords_q), "coords": coords_q, "thresholds": thr_q, "budget": Fraction(len(coords_q))}
        ),
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 84)
    print("P59 v4.0 (Run13) — Joint (F, c) ALM Co-Design & Three-State 6D Interval BnB")
    print("=" * 84)

    tpd_c1, tpd_c2, tpd_c0 = _build_tpd_eval()
    r10 = json.loads(RUN10_JSON.read_text(encoding="utf-8"))

    # Train CGR-16-v4 & CGR-36-v4 via Homotopy + ALM
    print("[1/3] Training CGR-16-v4 & CGR-36-v4 (Homotopy Smoothing + Augmented Lagrangian)...")
    c16_q, t16_q, log16 = _train_cgr_v4_alm(16, seed=1316, tpd_c1=tpd_c1, tpd_c2=tpd_c2, tpd_c0=tpd_c0)
    c36_q, t36_q, log36 = _train_cgr_v4_alm(36, seed=1336, tpd_c1=tpd_c1, tpd_c2=tpd_c2, tpd_c0=tpd_c0)

    # Load v3.0 fixed-load models for direct before/after comparison
    v3_16_raw = r10["certified_models"]["CGR-16-v3"]["config"]
    v3_36_raw = r10["certified_models"]["CGR-36-v3"]["config"]
    v3_16_c = [(Fraction(x), Fraction(y)) for x, y in v3_16_raw["coords"]]
    v3_16_t = [Fraction(t) for t in v3_16_raw["thresholds"]]
    v3_36_c = [(Fraction(x), Fraction(y)) for x, y in v3_36_raw["coords"]]
    v3_36_t = [Fraction(t) for t in v3_36_raw["thresholds"]]

    print("[2/3] Running 6D Joint (F, c) Interval BnB & Dual-Mode Fault Audits...")
    models_out = {}
    for m_name, cq, tq, rec in (
        ("CGR-16-v3", v3_16_c, v3_16_t, False),
        ("CGR-16-v4", c16_q, t16_q, True),
        ("CGR-36-v3", v3_36_c, v3_36_t, False),
        ("CGR-36-v4", c36_q, t36_q, True),
    ):
        ev = _evaluate_joint_model(m_name, cq, tq, tpd_c1, tpd_c2, tpd_c0, record_leaves=rec)
        models_out[m_name] = ev
        bh = ev["bnb_joint_hard"]
        fl = ev["joint_grid_fault_col_rates"]
        print(
            f"  {m_name:<10} | BnB Hard [Cert={bh['certified_sep_rate']*100:5.1f}%, Unres={bh['unresolved_rate']*100:5.1f}%, ColLeaf={bh['collision_witnessed_leaf_fraction']*100:4.1f}%] | "
            f"L={bh['margin_lower_bound_L']:+.4f} U={bh['counterexample_upper_bound_U']:+.4f} | "
            f"Fault(d1/d2/d3)={fl['nominal_d1_col_rate']*100:4.1f}%/{fl['fixed_fault_d2_col_rate']*100:4.1f}%/{fl['arbitrary_sub_d3_col_rate']*100:4.1f}% | "
            f"TPD(0.5/1.0)={ev['tpd_Ftotal_0p5']*100:4.1f}%/{ev['tpd_Ftotal_1p0']*100:4.1f}%"
        )

    payload = {
        "contract": "P59_v4.0_Run13_JointFCCert",
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "joint_domain": {"F_range": [1.0, 5.0], "c_domain": [-1.0, 1.0], "task_distance": "d_g = max(|dF|/0.5, ||dc||/0.5) >= 2"},
        "d_min": "1/4",
        "r_sens": to_rational_str(R_SENS_Q),
        "sens_quadrature": [[to_rational_str(qx), to_rational_str(qy), to_rational_str(w)] for qx, qy, w in SENS_QUAD_Q],
        "alm_logs": {"CGR-16-v4": log16, "CGR-36-v4": log36},
        "models": models_out,
        "exact_verified": False,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n[3/3] Saved Run13 results to: {OUT_JSON} (elapsed={payload['elapsed_s']}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
