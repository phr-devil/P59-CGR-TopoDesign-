"""P59 v3.0 (Run10): Manufacturable Minimum Sensor Spacing (d_min), Finite Sensing
Element Area Integration (r_sens = 0.05), and Exact Continuous-Domain Interval
Branch-and-Bound (BnB) Adversarial Co-Design & Certification.

Fixes addressed:
  - P1-03: Hard minimum sensor center spacing ||x_i - x_j||_2 >= d_min
    (ablation over d_min in {0.15, 0.25, 0.35}, full certified CGR-16-v3 &
    CGR-36-v3 at d_min = 0.25) + finite sensing element radius r_sens = 0.05
    modeled by exact 9-point symmetric rational disk quadrature.
  - P0-03: Exact 2D axis-aligned box interval Branch-and-Bound (quadtree down
    to h_min = 2^-7 = 1/128) over the continuous separated contact domain
    D_sep = {(c_A, c_B) in [-1, 1]^2 x [-1, 1]^2 : ||c_A - c_B||_2 >= 1.0}:
      * Used online as an adversarial counterexample oracle during CGR-16-v3
        and CGR-36-v3 co-design;
      * Run offline for complete continuous-domain zero-collision certification
        under hard saturation (F in {1, 5/2, 5}) and smooth soft saturation
        psi(u)=u/(1+u) (F in {5, 10, 20, 30}), cross-validated against a 0.05-step
        ultra-dense grid (41x41 = 1,681 points, >1.41M unordered pairs).

Outputs `runs/10_v3_continuous_bnb/run10_results.json`.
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
OUT_JSON = OUT_DIR / "run10_results.json"

ZERO = Fraction(0)
ONE = Fraction(1)
TWO_DELTA = 0.04
TWO_DELTA_Q = Fraction(1, 25)
T_MIN_FLOOR = 0.55
R_SENS_Q = Fraction(1, 20)
R_SENS_F = 0.05
H_MIN = 1.0 / 128.0  # 2^-7

# Exact 9-point symmetric rational disk quadrature for finite sensing element (r_sens = 1/20)
SENS_QUAD_Q: list[tuple[Fraction, Fraction, Fraction]] = [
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
SENS_OFF_NP = np.array([[float(qx) * R_SENS_F, float(qy) * R_SENS_F] for qx, qy, _ in SENS_QUAD_Q], dtype=np.float64)
SENS_W_NP = np.array([float(w) for _, _, w in SENS_QUAD_Q], dtype=np.float64)


def _uniform_square_grid_q(side: int) -> list[tuple[Fraction, Fraction]]:
    vals = [Fraction(-1) + Fraction(2 * k, side - 1) for k in range(side)]
    return [(x, y) for y in vals for x in vals]


def _area_kernel_np(X: np.ndarray, pts: np.ndarray) -> np.ndarray:
    """Finite-area 9-pt disk-integrated Lorentzian kernel K(X, pts) of shape (N, P)."""
    # X_q: (N, 9, 2)
    X_q = X[:, None, :] + SENS_OFF_NP[None, :, :]
    dx = X_q[:, :, None, 0] - pts[None, None, :, 0]  # (N, 9, P)
    dy = X_q[:, :, None, 1] - pts[None, None, :, 1]
    K_q = 1.0 / (1.0 + dx * dx + dy * dy)
    return np.einsum("q,nqp->np", SENS_W_NP, K_q)


def _fisher_logdet_vec(X: np.ndarray, eval_pts: np.ndarray, lam: float = 1e-6) -> float:
    dx = X[None, :, 0] - eval_pts[:, None, 0]
    dy = X[None, :, 1] - eval_pts[:, None, 1]
    K = 1.0 / (1.0 + dx * dx + dy * dy)
    K2 = 2.0 * K * K
    J = np.stack([K, K2 * dx, K2 * dy], axis=2)
    JTJ = np.einsum("pni,pnj->pij", J, J)
    JTJ[:, 0, 0] += lam
    JTJ[:, 1, 1] += lam
    JTJ[:, 2, 2] += lam
    sign, ld = np.linalg.slogdet(JTJ)
    return float(np.mean(np.where(sign > 0, ld, -1e9)))


def _unpack_params(z: np.ndarray, n_sensors: int) -> tuple[np.ndarray, np.ndarray]:
    X = z[: 2 * n_sensors].reshape(n_sensors, 2)
    w = z[2 * n_sensors :]
    w_shift = w - np.max(w)
    e = np.exp(w_shift)
    probs = e / np.sum(e)
    T = T_MIN_FLOOR + (float(n_sensors) - n_sensors * T_MIN_FLOOR) * probs
    return X, T


def _project_min_spacing(X: np.ndarray, d_min: float, n_iters: int = 80) -> np.ndarray:
    """Deterministic repulsion projection ensuring ||x_i - x_j||_2 >= d_min inside [-1, 1]^2."""
    X_p = X.copy()
    n = X_p.shape[0]
    target = d_min + 0.004  # tiny margin so rationalization to 1/1000 stays strictly >= d_min
    for _ in range(n_iters):
        moved = False
        for i in range(n):
            for j in range(i + 1, n):
                diff = X_p[i] - X_p[j]
                dist = float(np.linalg.norm(diff))
                if dist < target:
                    if dist < 1e-12:
                        direction = np.array([1.0, 0.0])
                    else:
                        direction = diff / dist
                    push = 0.52 * (target - dist) * direction
                    X_p[i] = np.clip(X_p[i] + push, -1.0, 1.0)
                    X_p[j] = np.clip(X_p[j] - push, -1.0, 1.0)
                    moved = True
        if not moved:
            break
    return X_p


def _min_pair_dist_q(coords_q: Sequence[tuple[Fraction, Fraction]]) -> float:
    best = 1e9
    n = len(coords_q)
    for i in range(n):
        for j in range(i + 1, n):
            d2 = (coords_q[i][0] - coords_q[j][0]) ** 2 + (coords_q[i][1] - coords_q[j][1]) ** 2
            if float(d2) < best:
                best = float(d2)
    return math.sqrt(best)


def _rationalize_design(
    X_f: np.ndarray,
    T_f: np.ndarray,
    n_sensors: int,
    d_min: float,
    coord_den: int = 1000,
    thr_den: int = 100,
) -> tuple[list[tuple[Fraction, Fraction]], list[Fraction]]:
    X_proj = _project_min_spacing(X_f, d_min=d_min)
    coords_q = [
        (
            min(max(Fraction(float(x)).limit_denominator(coord_den), Fraction(-1)), ONE),
            min(max(Fraction(float(y)).limit_denominator(coord_den), Fraction(-1)), ONE),
        )
        for x, y in X_proj
    ]
    d_min_q = Fraction(int(round(d_min * 100)), 100)
    assert _min_pair_dist_q(coords_q) >= float(d_min_q) - 1e-12, "Min spacing violated after rationalization"

    T_scaled = T_f * (float(n_sensors) / float(np.sum(T_f)))
    ints = [max(1, int(round(float(t) * thr_den))) for t in T_scaled]
    diff_int = n_sensors * thr_den - sum(ints)
    idx_max = max(range(n_sensors), key=lambda i: ints[i])
    ints[idx_max] += diff_int
    thr_q = [Fraction(v, thr_den) for v in ints]
    assert sum(thr_q, ZERO) == Fraction(n_sensors) and all(t > ZERO for t in thr_q)
    return coords_q, thr_q


# =============================================================================
# Vectorized Continuous Interval Branch-and-Bound (Quadtree) Engine
# =============================================================================

def _box_interval_obs(
    X_q: np.ndarray,
    T: np.ndarray,
    F: float,
    boxes: np.ndarray,
    mode: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact lower/upper output bounds (N, M) for M boxes [x0, y0, x1, y1].

    X_q has shape (N, 9, 2) for finite sensing element quadrature.
    """
    x0, y0, x1, y1 = boxes[:, 0], boxes[:, 1], boxes[:, 2], boxes[:, 3]
    px = X_q[:, :, None, 0]  # (N, 9, 1)
    py = X_q[:, :, None, 1]

    dx_min = np.maximum(0.0, np.maximum(x0[None, None, :] - px, px - x1[None, None, :]))
    dy_min = np.maximum(0.0, np.maximum(y0[None, None, :] - py, py - y1[None, None, :]))
    r2_min = dx_min * dx_min + dy_min * dy_min

    dx_max = np.maximum(np.abs(px - x0[None, None, :]), np.abs(px - x1[None, None, :]))
    dy_max = np.maximum(np.abs(py - y0[None, None, :]), np.abs(py - y1[None, None, :]))
    r2_max = dx_max * dx_max + dy_max * dy_max

    K_lo = np.einsum("q,nqm->nm", SENS_W_NP, 1.0 / (1.0 + r2_max))
    K_hi = np.einsum("q,nqm->nm", SENS_W_NP, 1.0 / (1.0 + r2_min))

    u_lo = (F * K_lo) / T[:, None]
    u_hi = (F * K_hi) / T[:, None]
    if mode == "hard":
        return np.clip(u_lo, 0.0, 1.0), np.clip(u_hi, 0.0, 1.0)
    if mode == "soft":
        return u_lo / (1.0 + u_lo), u_hi / (1.0 + u_hi)
    raise ValueError(f"Unsupported mode: {mode}")


def _max_box_pair_d2(boxes_A: np.ndarray, boxes_B: np.ndarray) -> np.ndarray:
    """Maximum possible squared Euclidean distance between any c_A in B_A and c_B in B_B."""
    dx = np.maximum(np.abs(boxes_A[:, 2] - boxes_B[:, 0]), np.abs(boxes_B[:, 2] - boxes_A[:, 0]))
    dy = np.maximum(np.abs(boxes_A[:, 3] - boxes_B[:, 1]), np.abs(boxes_B[:, 3] - boxes_A[:, 1]))
    return dx * dx + dy * dy


def _subdivide_box(box: np.ndarray) -> np.ndarray:
    """Split each box [x0, y0, x1, y1] in (M, 4) into 4 equal quadrants -> (4*M, 4)."""
    x0, y0, x1, y1 = box[:, 0], box[:, 1], box[:, 2], box[:, 3]
    xm = 0.5 * (x0 + x1)
    ym = 0.5 * (y0 + y1)
    q0 = np.column_stack([x0, y0, xm, ym])
    q1 = np.column_stack([xm, y0, x1, ym])
    q2 = np.column_stack([x0, ym, xm, y1])
    q3 = np.column_stack([xm, ym, x1, y1])
    return np.vstack([q0, q1, q2, q3])


def run_continuous_bnb(
    X: np.ndarray,
    T: np.ndarray,
    F: float,
    mode: str = "soft",
    h_min: float = H_MIN,
    collect_witnesses_only: bool = False,
    max_witnesses: int = 8,
    record_leaves: bool = False,
) -> dict[str, Any]:
    """Exact interval quadtree BnB over D_sep = {(c_A, c_B) in [-1,1]^4 : ||c_A - c_B|| >= 1}.

    Returns certified status, leaf counts, unresolved count, and optional
    counterexample center pairs or exact dyadic leaf cover for verify_run10.py.
    """
    X_q = X[:, None, :] + SENS_OFF_NP[None, :, :]  # (N, 9, 2)

    # Initial 4x4 grid of boxes on [-1, 1]^2 (half-width h = 1/4 = 0.25)
    edges = np.linspace(-1.0, 1.0, 5)
    base_boxes = np.array(
        [[edges[ix], edges[iy], edges[ix + 1], edges[iy + 1]] for ix in range(4) for iy in range(4)],
        dtype=np.float64,
    )
    # Unordered pairs (i <= j) to exploit symmetry of (c_A, c_B)
    pair_A = []
    pair_B = []
    for i in range(len(base_boxes)):
        for j in range(i, len(base_boxes)):
            pair_A.append(base_boxes[i])
            pair_B.append(base_boxes[j])
    cur_A = np.array(pair_A, dtype=np.float64)
    cur_B = np.array(pair_B, dtype=np.float64)

    n_pruned_domain = 0
    n_certified_sep = 0
    n_unresolved = 0
    max_depth_used = 0
    min_cert_gap = 1e9
    witnesses: list[tuple[float, np.ndarray, np.ndarray]] = []
    leaves_log: list[list[Any]] = []

    # Process level by level (max 10 splits: each box goes 1/4 -> 1/8 -> ... -> 1/128)
    for depth in range(12):
        if len(cur_A) == 0:
            break
        max_depth_used = depth

        # 1. Domain pruning: d_max^2(B_A, B_B) < 1.0 => strictly outside D_sep
        d2_max = _max_box_pair_d2(cur_A, cur_B)
        in_dom = d2_max >= 1.0 - 1e-12
        n_pruned_domain += int(np.sum(~in_dom))
        if record_leaves and np.any(~in_dom):
            for idx in np.where(~in_dom)[0]:
                leaves_log.append(["OUT", cur_A[idx].tolist(), cur_B[idx].tolist(), -1])
        cur_A = cur_A[in_dom]
        cur_B = cur_B[in_dom]
        if len(cur_A) == 0:
            break

        # 2. Interval separation check (process in chunks to keep RAM tiny)
        chunk_sz = 4096
        keep_mask = np.ones(len(cur_A), dtype=bool)
        for s_idx in range(0, len(cur_A), chunk_sz):
            e_idx = min(len(cur_A), s_idx + chunk_sz)
            bA = cur_A[s_idx:e_idx]
            bB = cur_B[s_idx:e_idx]
            yA_lo, yA_hi = _box_interval_obs(X_q, T, F, bA, mode=mode)
            yB_lo, yB_hi = _box_interval_obs(X_q, T, F, bB, mode=mode)
            # Channel-wise guaranteed gap
            ch_gap = np.maximum(yA_lo - yB_hi, yB_lo - yA_hi)  # (N, M)
            best_ch = np.argmax(ch_gap, axis=0)
            best_gap = ch_gap[best_ch, np.arange(len(bA))]
            cert = best_gap > TWO_DELTA + 1e-12
            if np.any(cert):
                min_cert_gap = min(min_cert_gap, float(np.min(best_gap[cert])))
                n_certified_sep += int(np.sum(cert))
                keep_mask[s_idx:e_idx] = ~cert
                if record_leaves:
                    for k_loc in np.where(cert)[0]:
                        leaves_log.append(
                            ["SEP", bA[k_loc].tolist(), bB[k_loc].tolist(), int(best_ch[k_loc])]
                        )

        cur_A = cur_A[keep_mask]
        cur_B = cur_B[keep_mask]
        if len(cur_A) == 0:
            break

        # 3. Adversarial witness check at box centers (for online CGR oracle)
        if collect_witnesses_only:
            cA = 0.5 * (cur_A[:, 0:2] + cur_A[:, 2:4])
            cB = 0.5 * (cur_B[:, 0:2] + cur_B[:, 2:4])
            d2_c = np.sum((cA - cB) ** 2, axis=1)
            valid_c = d2_c >= 1.0 - 1e-12
            if np.any(valid_c):
                cA_v, cB_v = cA[valid_c], cB[valid_c]
                KA = _area_kernel_np(X, cA_v)
                KB = _area_kernel_np(X, cB_v)
                uA = (F * KA) / T[:, None]
                uB = (F * KB) / T[:, None]
                YA = np.clip(uA, 0.0, 1.0) if mode == "hard" else uA / (1.0 + uA)
                YB = np.clip(uB, 0.0, 1.0) if mode == "hard" else uB / (1.0 + uB)
                linf_c = np.max(np.abs(YA - YB), axis=0)
                bad = np.where(linf_c <= 0.12)[0]
                if len(bad) > 0:
                    order = bad[np.argsort(linf_c[bad])[:max_witnesses]]
                    for k_o in order:
                        witnesses.append((float(linf_c[k_o]), cA_v[k_o].copy(), cB_v[k_o].copy()))
                    if len(witnesses) >= max_witnesses and depth >= 2:
                        break

        # 4. Stop if both boxes already reached h_min (half-width <= h_min => width <= 2*h_min)
        hA = 0.5 * (cur_A[:, 2] - cur_A[:, 0])
        hB = 0.5 * (cur_B[:, 2] - cur_B[:, 0])
        can_split = (hA > h_min + 1e-12) | (hB > h_min + 1e-12)
        if not np.any(can_split):
            n_unresolved += len(cur_A)
            break
        n_unresolved += int(np.sum(~can_split))
        cur_A = cur_A[can_split]
        cur_B = cur_B[can_split]
        hA = hA[can_split]
        hB = hB[can_split]

        # Split whichever box (A or B) is wider; cap queue in oracle mode
        if collect_witnesses_only and len(cur_A) > 400:
            cur_A = cur_A[:400]
            cur_B = cur_B[:400]
            hA = hA[:400]
            hB = hB[:400]

        split_A = hA >= hB
        next_A_list = []
        next_B_list = []
        if np.any(split_A):
            a_sub = _subdivide_box(cur_A[split_A])
            b_rep = np.tile(cur_B[split_A], (4, 1))
            next_A_list.append(a_sub)
            next_B_list.append(b_rep)
        if np.any(~split_A):
            a_rep = np.tile(cur_A[~split_A], (4, 1))
            b_sub = _subdivide_box(cur_B[~split_A])
            next_A_list.append(a_rep)
            next_B_list.append(b_sub)
        cur_A = np.vstack(next_A_list)
        cur_B = np.vstack(next_B_list)

    return {
        "F": F,
        "mode": mode,
        "h_min": h_min,
        "certified_zero_collision": (n_unresolved == 0) and (not collect_witnesses_only),
        "n_certified_sep_leaves": n_certified_sep,
        "n_pruned_domain_leaves": n_pruned_domain,
        "n_unresolved_leaves": n_unresolved,
        "max_depth_used": max_depth_used,
        "min_certified_gap": None if min_cert_gap > 1e8 else round(min_cert_gap, 6),
        "witnesses": witnesses,
        "leaves_log": leaves_log,
    }


def run_ultradense_grid_check(
    X: np.ndarray,
    T: np.ndarray,
    loads: Sequence[float],
    mode: str,
    step: float = 0.05,
) -> dict[str, Any]:
    """Cross-validate on 0.05-step ultra-dense grid (41x41 = 1,681 points, >1.41M pairs)."""
    g = np.round(np.arange(-1.0, 1.0 + 1e-9, step), 6)
    pts = np.array([[x, y] for x in g for y in g], dtype=np.float64)
    n_pts = len(pts)
    K = _area_kernel_np(X, pts)  # (N, 1681)

    # Precompute pair distance check in blocks over i
    per_load = {}
    total_sep_pairs = 0
    for idx_F, F_val in enumerate(loads):
        u = (F_val * K) / T[:, None]
        Y = np.clip(u, 0.0, 1.0) if mode == "hard" else u / (1.0 + u)
        n_col = 0
        min_linf = 1e9
        n_sep = 0
        for i in range(n_pts - 1):
            d2 = np.sum((pts[i + 1 :] - pts[i]) ** 2, axis=1)
            mask = d2 >= 1.0 - 1e-12
            if not np.any(mask):
                continue
            js = np.where(mask)[0] + (i + 1)
            n_sep += len(js)
            diffs = np.max(np.abs(Y[:, js] - Y[:, i : i + 1]), axis=0)
            m_l = float(np.min(diffs))
            if m_l < min_linf:
                min_linf = m_l
            n_col += int(np.sum(diffs <= TWO_DELTA + 1e-12))
        if idx_F == 0:
            total_sep_pairs = n_sep
        per_load[f"F={int(F_val) if F_val == int(F_val) else F_val}"] = {
            "collisions": n_col,
            "separated_pairs_checked": n_sep,
            "min_linf": round(min_linf, 6),
        }
    return {
        "grid_step": step,
        "n_grid_points": n_pts,
        "total_unordered_pairs": n_pts * (n_pts - 1) // 2,
        "separated_pairs_d_ge_1": total_sep_pairs,
        "per_load": per_load,
    }


def _train_cgr_v3(
    n_sensors: int,
    d_min: float,
    seed: int,
    core_pts: np.ndarray,
    tpd_c1: np.ndarray,
    tpd_c2: np.ndarray,
    tpd_c0: np.ndarray,
) -> dict[str, Any]:
    """Train manufacturable CGR-N-v3 with d_min spacing, r_sens=0.05, and continuous BnB oracle."""
    side = int(round(math.sqrt(n_sensors)))
    ug_coords_f = coords_to_float(_uniform_square_grid_q(side))
    rng = np.random.default_rng(seed)
    w0 = rng.normal(0.0, 0.02, size=n_sensors)
    z = np.concatenate([ug_coords_f.ravel(), w0])
    bounds = [(-1.0, 1.0)] * (2 * n_sensors) + [(-4.5, 4.5)] * n_sensors

    # Seed initial cut pool with 6 canonical separated pairs at F=5 (hard) and F=30 (soft)
    cuts_hard: list[tuple[float, np.ndarray, np.ndarray]] = [
        (5.0, np.array([-0.6, 0.0]), np.array([0.6, 0.0])),
        (5.0, np.array([0.0, -0.6]), np.array([0.0, 0.6])),
        (5.0, np.array([-0.5, -0.5]), np.array([0.5, 0.5])),
        (5.0, np.array([-0.5, 0.5]), np.array([0.5, -0.5])),
    ]
    cuts_soft: list[tuple[float, np.ndarray, np.ndarray]] = [
        (30.0, np.array([-0.6, 0.0]), np.array([0.6, 0.0])),
        (30.0, np.array([0.0, -0.6]), np.array([0.0, 0.6])),
    ]

    tri_i, tri_j = np.triu_indices(n_sensors, k=1)
    d_target = d_min + 0.006

    for it in range(1, 5):
        X_cur, T_cur = _unpack_params(z, n_sensors)
        # Query continuous BnB oracle for hard (F=5) and soft (F=30) counterexamples
        bnb_h = run_continuous_bnb(X_cur, T_cur, F=5.0, mode="hard", h_min=1.0 / 32.0, collect_witnesses_only=True, max_witnesses=6)
        bnb_s = run_continuous_bnb(X_cur, T_cur, F=30.0, mode="soft", h_min=1.0 / 32.0, collect_witnesses_only=True, max_witnesses=6)
        for _, cA, cB in bnb_h["witnesses"]:
            cuts_hard.append((5.0, cA, cB))
        for _, cA, cB in bnb_s["witnesses"]:
            cuts_soft.append((30.0, cA, cB))

        h_F = np.array([f for f, _, _ in cuts_hard], dtype=np.float64)
        h_A = np.array([a for _, a, _ in cuts_hard], dtype=np.float64)
        h_B = np.array([b for _, _, b in cuts_hard], dtype=np.float64)
        s_F = np.array([f for f, _, _ in cuts_soft], dtype=np.float64)
        s_A = np.array([a for _, a, _ in cuts_soft], dtype=np.float64)
        s_B = np.array([b for _, _, b in cuts_soft], dtype=np.float64)

        def outer_obj(z_vec: np.ndarray) -> float:
            X, T = _unpack_params(z_vec, n_sensors)
            f_m = _fisher_logdet_vec(X, core_pts)

            # 1. Hard minimum spacing barrier ||x_i - x_j|| >= d_min
            dx_p = X[tri_i, 0] - X[tri_j, 0]
            dy_p = X[tri_i, 1] - X[tri_j, 1]
            dist_p = np.sqrt(dx_p * dx_p + dy_p * dy_p + 1e-12)
            sp_short = np.maximum(0.0, d_target - dist_p)
            space_pen = float(np.sum(sp_short * sp_short))

            # 2. TPD hinge (F0=0.5, finite area kernel)
            K1 = _area_kernel_np(X, tpd_c1)
            K2 = _area_kernel_np(X, tpd_c2)
            K0 = _area_kernel_np(X, tpd_c0)
            d_tpd = np.abs(np.clip((0.5 * K1 + 0.5 * K2) / T[:, None], 0, 1) - np.clip(K0 / T[:, None], 0, 1))
            m_t = np.max(d_tpd, axis=0)
            s_t = m_t + np.log(np.mean(np.exp(35.0 * (d_tpd - m_t[None, :])), axis=0)) / 35.0
            tpd_pen = float(np.sum(np.maximum(0.0, 0.085 - s_t) ** 2))

            # 3. Hard-saturation continuous BnB cuts (F=5) + desaturation escape
            KA_h = _area_kernel_np(X, h_A)
            KB_h = _area_kernel_np(X, h_B)
            uA_h = (h_F[None, :] * KA_h) / T[:, None]
            uB_h = (h_F[None, :] * KB_h) / T[:, None]
            diff_h = np.abs(np.clip(uA_h, 0, 1) - np.clip(uB_h, 0, 1))
            m_h = np.max(diff_h, axis=0)
            gap_h = m_h + np.log(np.mean(np.exp(35.0 * (diff_h - m_h[None, :])), axis=0)) / 35.0
            cut_h_pen = float(np.sum(np.maximum(0.0, 0.16 - gap_h) ** 2))
            u_min_h = np.minimum(uA_h, uB_h)
            u_lo = np.min(u_min_h, axis=0)
            s_ulo = u_lo - np.log(np.mean(np.exp(-20.0 * (u_min_h - u_lo[None, :])), axis=0)) / 20.0
            desat_pen = float(np.sum(np.maximum(0.0, s_ulo - 0.96) ** 2))

            # 4. Soft-saturation continuous BnB cuts (F=30)
            KA_s = _area_kernel_np(X, s_A)
            KB_s = _area_kernel_np(X, s_B)
            uA_s = (s_F[None, :] * KA_s) / T[:, None]
            uB_s = (s_F[None, :] * KB_s) / T[:, None]
            diff_s = np.abs(uA_s / (1.0 + uA_s) - uB_s / (1.0 + uB_s))
            m_s = np.max(diff_s, axis=0)
            gap_s = m_s + np.log(np.mean(np.exp(35.0 * (diff_s - m_s[None, :])), axis=0)) / 35.0
            cut_s_pen = float(np.sum(np.maximum(0.0, 0.12 - gap_s) ** 2))

            return -0.5 * f_m + 3500.0 * space_pen + 700.0 * tpd_pen + 600.0 * cut_h_pen + 30.0 * desat_pen + 600.0 * cut_s_pen

        res = minimize(outer_obj, z, method="L-BFGS-B", bounds=bounds, options={"maxiter": 110})
        z = res.x
        if len(bnb_h["witnesses"]) == 0 and len(bnb_s["witnesses"]) == 0 and it >= 2:
            break

    X_fin, T_fin = _unpack_params(z, n_sensors)
    coords_q, thr_q = _rationalize_design(X_fin, T_fin, n_sensors=n_sensors, d_min=d_min)
    X_rat = coords_to_float(coords_q)
    T_rat = np.array([float(t) for t in thr_q], dtype=np.float64)

    # Emergence & TPD metrics
    n_core = sum(1 for x, y in coords_q if x * x + y * y <= Fraction(1, 4))
    area_core = math.pi * 0.25
    rho_ratio = (n_core / area_core) / ((n_sensors - n_core) / (4.0 - area_core))
    n_sa1 = sum(1 for t in thr_q if t > Fraction(6, 5))
    n_ra1 = sum(1 for t in thr_q if t < Fraction(4, 5))
    dyn_q = max(thr_q) / min(thr_q)

    K1 = _area_kernel_np(X_rat, tpd_c1)
    K2 = _area_kernel_np(X_rat, tpd_c2)
    K0 = _area_kernel_np(X_rat, tpd_c0)
    D_tpd = np.abs(np.clip((0.5 * K1 + 0.5 * K2) / T_rat[:, None], 0, 1) - np.clip(K0 / T_rat[:, None], 0, 1))
    tpd_rate = float(np.mean(np.max(D_tpd, axis=0) > TWO_DELTA))

    return {
        "config": {
            "name": f"CGR-{n_sensors}-v3",
            "n_sensors": n_sensors,
            "d_min": to_rational_str(Fraction(int(round(d_min * 100)), 100)),
            "r_sens": to_rational_str(R_SENS_Q),
            "coords": coords_q,
            "thresholds": thr_q,
            "budget": Fraction(n_sensors),
        },
        "actual_min_spacing": round(_min_pair_dist_q(coords_q), 6),
        "tpd_resolution_rate": round(tpd_rate, 6),
        "emergence": {
            "n_core": n_core,
            "rho_core_over_periph": round(rho_ratio, 6),
            "n_SA1": n_sa1,
            "n_RA1": n_ra1,
            "dynamic_range": to_rational_str(dyn_q),
            "dynamic_range_float": round(float(dyn_q), 6),
        },
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 80)
    print("P59 v3.0 (Run10) — Min-Spacing d_min, Finite r_sens=0.05 & Continuous BnB")
    print("=" * 80)

    g_core = np.linspace(-0.25, 0.25, 7)
    core_pts = np.array([[x, y] for x in g_core for y in g_core if x * x + y * y <= 0.25**2 + 1e-12], dtype=np.float64)

    tpd_list = []
    for cx, cy in ((0.0, 0.0), (0.2, 0.0), (-0.2, 0.0), (0.0, 0.2), (0.0, -0.2), (0.4, 0.0), (0.0, 0.4), (-0.4, -0.4)):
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

    # 1. d_min ablation for N=16 across {0.15, 0.25, 0.35}
    print("[1/3] Running d_min manufacturability ablation on N=16 (d_min in {0.15, 0.25, 0.35})...")
    dmin_ablation = {}
    cgr16_main = None
    for d_val in (0.15, 0.25, 0.35):
        res_d = _train_cgr_v3(16, d_min=d_val, seed=1016, core_pts=core_pts, tpd_c1=tpd_c1, tpd_c2=tpd_c2, tpd_c0=tpd_c0)
        if d_val == 0.25:
            cgr16_main = res_d
        X_r = coords_to_float(res_d["config"]["coords"])
        T_r = np.array([float(t) for t in res_d["config"]["thresholds"]], dtype=np.float64)
        bnb_s30 = run_continuous_bnb(X_r, T_r, F=30.0, mode="soft", h_min=H_MIN)
        bnb_h5 = run_continuous_bnb(X_r, T_r, F=5.0, mode="hard", h_min=H_MIN)
        dmin_ablation[f"d_min={d_val}"] = {
            "actual_min_spacing": res_d["actual_min_spacing"],
            "tpd_resolution_rate": res_d["tpd_resolution_rate"],
            "emergence": res_d["emergence"],
            "bnb_hard_F5_certified": bnb_h5["certified_zero_collision"],
            "bnb_soft_F30_certified": bnb_s30["certified_zero_collision"],
            "bnb_soft_F30_leaves": bnb_s30["n_certified_sep_leaves"],
        }
        print(
            f"  N=16 d_min={d_val:.2f} | actual_d={res_d['actual_min_spacing']:.4f} | "
            f"TPD={res_d['tpd_resolution_rate']*100:5.1f}% | rho={res_d['emergence']['rho_core_over_periph']:.2f} | "
            f"SA1={res_d['emergence']['n_SA1']} RA1={res_d['emergence']['n_RA1']} | "
            f"BnB(hard F=5)={bnb_h5['certified_zero_collision']} BnB(soft F=30)={bnb_s30['certified_zero_collision']}"
        )

    # 2. Train CGR-36-v3 at d_min = 0.25
    print("\n[2/3] Training manufacturable CGR-36-v3 (d_min = 0.25, r_sens = 0.05)...")
    cgr36_main = _train_cgr_v3(36, d_min=0.25, seed=1036, core_pts=core_pts, tpd_c1=tpd_c1, tpd_c2=tpd_c2, tpd_c0=tpd_c0)
    print(
        f"  N=36 d_min=0.25 | actual_d={cgr36_main['actual_min_spacing']:.4f} | "
        f"TPD={cgr36_main['tpd_resolution_rate']*100:5.1f}% | rho={cgr36_main['emergence']['rho_core_over_periph']:.2f} | "
        f"SA1={cgr36_main['emergence']['n_SA1']} RA1={cgr36_main['emergence']['n_RA1']} | "
        f"dyn={cgr36_main['emergence']['dynamic_range_float']:.2f}"
    )

    # 3. Full Continuous Quadtree BnB Certification (h_min = 1/128) + Ultra-Dense 0.05 Grid Check
    print("\n[3/3] Full Continuous Quadtree BnB (h_min=1/128) & Ultra-Dense 0.05-Grid (1,681 pts, >1.41M pairs)...")
    certified_models: dict[str, Any] = {}
    assert cgr16_main is not None
    for m_key, m_obj in (("CGR-16-v3", cgr16_main), ("CGR-36-v3", cgr36_main)):
        X_r = coords_to_float(m_obj["config"]["coords"])
        T_r = np.array([float(t) for t in m_obj["config"]["thresholds"]], dtype=np.float64)

        bnb_soft_res = {}
        cert_tree_soft_f30 = None
        for F_val in (5.0, 10.0, 20.0, 30.0):
            rec_leaves = (F_val == 30.0)
            b = run_continuous_bnb(X_r, T_r, F=F_val, mode="soft", h_min=H_MIN, record_leaves=rec_leaves)
            if rec_leaves:
                cert_tree_soft_f30 = b["leaves_log"]
            bnb_soft_res[f"F={int(F_val)}"] = {k: v for k, v in b.items() if k not in ("witnesses", "leaves_log")}

        bnb_hard_res = {}
        cert_tree_hard_f5 = None
        for F_val in (1.0, 2.5, 5.0):
            rec_leaves = (F_val == 5.0)
            b = run_continuous_bnb(X_r, T_r, F=F_val, mode="hard", h_min=H_MIN, record_leaves=rec_leaves)
            if rec_leaves:
                cert_tree_hard_f5 = b["leaves_log"]
            bnb_hard_res[f"F={int(F_val) if F_val == int(F_val) else F_val}"] = {
                k: v for k, v in b.items() if k not in ("witnesses", "leaves_log")
            }

        dense_soft = run_ultradense_grid_check(X_r, T_r, loads=(5.0, 10.0, 20.0, 30.0), mode="soft", step=0.05)
        dense_hard = run_ultradense_grid_check(X_r, T_r, loads=(1.0, 2.5, 5.0), mode="hard", step=0.05)

        certified_models[m_key] = {
            "config": config_to_rational_dict(m_obj["config"]),
            "actual_min_spacing": m_obj["actual_min_spacing"],
            "tpd_resolution_rate": m_obj["tpd_resolution_rate"],
            "emergence": m_obj["emergence"],
            "bnb_soft_F_5_10_20_30": bnb_soft_res,
            "bnb_hard_F_1_2p5_5": bnb_hard_res,
            "ultradense_grid_soft": dense_soft,
            "ultradense_grid_hard": dense_hard,
            "bnb_replay_tree_soft_F30_count": len(cert_tree_soft_f30 or []),
            "bnb_replay_tree_hard_F5_count": len(cert_tree_hard_f5 or []),
            "bnb_replay_tree_soft_F30": cert_tree_soft_f30,
            "bnb_replay_tree_hard_F5": cert_tree_hard_f5,
        }
        s_all = all(v["certified_zero_collision"] for v in bnb_soft_res.values())
        h_all = all(v["certified_zero_collision"] for v in bnb_hard_res.values())
        d_s_col = sum(v["collisions"] for v in dense_soft["per_load"].values())
        d_h_col = sum(v["collisions"] for v in dense_hard["per_load"].values())
        print(
            f"  {m_key:<10} | BnB Soft(5,10,20,30)={s_all} (F30 leaves={len(cert_tree_soft_f30 or [])}) | "
            f"BnB Hard(1,2.5,5)={h_all} (F5 leaves={len(cert_tree_hard_f5 or [])}) | "
            f"Dense 0.05-grid ({dense_soft['total_unordered_pairs']:,} pairs): soft_col={d_s_col}, hard_col={d_h_col}"
        )

    payload = {
        "contract": "P59_v3.0_Run10_MinSpacingAndContinuousBnB",
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "r_sens": to_rational_str(R_SENS_Q),
        "h_min": "1/128",
        "sens_quadrature": [[to_rational_str(qx), to_rational_str(qy), to_rational_str(w)] for qx, qy, w in SENS_QUAD_Q],
        "d_min_ablation_N16": dmin_ablation,
        "certified_models": certified_models,
        "exact_verified": False,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Run10 results to: {OUT_JSON} (elapsed={payload['elapsed_s']}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
