"""Exact interval-arithmetic Branch-and-Bound (BnB) certifier for Joint (F, c)
Continuous Space (P59 v4.1) with:
  - [N01] Honest three-state leaf semantics (`certified_sep_rate`,
          `unresolved_rate`, `collision_witnessed_leaf_fraction`),
  - [N02] Ordered symmetric state-pair weighting (8 same-box pairs weight 1,
          28 cross-box pairs weight 2 => exact ordered total volume = 256;
          unordered covered volume = 144 retained for reference;
          denominator explicitly named `covered_task_intersecting_leaf_volume`),
  - [N03] Full split-tree recording + O(N) exact rational `verify_split_tree_exact`
          (zero leaf truncation) and full `replay_all_leaves_exact` over all
          SEP/OUT/COL leaves and COL witnesses.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from typing import Any, Optional, Sequence

import numpy as np

from src.p59_core.forward_model import (
    ONE,
    R_SENS_F,
    R_SENS_Q,
    SENS_OFF_UNIT_NP,
    SENS_QUAD_Q,
    SENS_W_NP,
    ZERO,
    noise_bound_const_np,
    noise_bound_const_q,
    noise_bound_gain_np,
    noise_bound_gain_q,
    observe_np,
    observe_q,
)


@dataclass
class JointBnBResult:
    mode: str
    noise_model: str
    certified_sep_rate: float
    unresolved_rate: float
    collision_witnessed_leaf_fraction: float
    uncertified_upper_bound: float
    margin_lower_bound_L: float
    counterexample_upper_bound_U: float
    n_out_leaves: int
    n_sep_leaves: int
    n_col_leaves: int
    n_unresolved_leaves: int
    ordered_total_cover_vol6: float
    expected_ordered_vol6: float
    unordered_covered_volume: float
    covered_task_intersecting_leaf_volume: float
    best_counterexample: Optional[dict[str, Any]] = None
    root_pairs: list[dict[str, Any]] = field(default_factory=list)
    split_tree: list[dict[str, Any]] = field(default_factory=list)
    all_leaves: list[dict[str, Any]] = field(default_factory=list)


def _box_vol3(b: Sequence[float]) -> float:
    return (b[3] - b[0]) * (b[4] - b[1]) * (b[5] - b[2])


def _q_dyadic(v: float, denom: int = 1024) -> Fraction:
    return Fraction(int(round(v * denom)), denom)


def _box_vol3_q(b: Sequence[float], denom: int = 1024) -> Fraction:
    return (
        (_q_dyadic(b[3], denom) - _q_dyadic(b[0], denom))
        * (_q_dyadic(b[4], denom) - _q_dyadic(b[1], denom))
        * (_q_dyadic(b[5], denom) - _q_dyadic(b[2], denom))
    )


def _boxes_overlap_3d_q(a: Sequence[Fraction], b: Sequence[Fraction]) -> bool:
    return (
        a[0] < b[3]
        and b[0] < a[3]
        and a[1] < b[4]
        and b[1] < a[4]
        and a[2] < b[5]
        and b[2] < a[5]
    )


def verify_split_tree_exact(
    root_pairs: Sequence[dict[str, Any]],
    split_tree: Sequence[dict[str, Any]],
    all_leaves: Sequence[dict[str, Any]],
    expected_ordered_vol6: Fraction = Fraction(256),
    expected_unordered_vol6: Fraction = Fraction(144),
    denom: int = 1024,
) -> dict[str, Any]:
    """O(N) exact rational verification of full BnB split tree & leaf partition.

    Verifies with ZERO truncation:
      1. Root pairs are pairwise interior-disjoint and sum to exact ordered vol 256 (unordered 144).
      2. Every internal split in `split_tree` partitions its parent box into two exact
         complementary interior-disjoint halves along `split_axis` at `split_mid` with identical weight.
      3. The terminal frontier of `split_tree` matches `all_leaves` bijectively, proving
         global pairwise interior disjointness and exact total ordered volume == 256 in O(N) time.
    """
    # 1. Verify root pairs pairwise disjointness (only 36 roots -> 630 checks)
    active: dict[int, tuple[list[Fraction], list[Fraction], int]] = {}
    root_ord = ZERO
    root_unord = ZERO
    root_list_q = []
    for rp in root_pairs:
        nid = int(rp["node_id"])
        bA = [_q_dyadic(x, denom) for x in rp["bA"]]
        bB = [_q_dyadic(x, denom) for x in rp["bB"]]
        w = int(rp["weight"])
        if w not in (1, 2):
            raise AssertionError(f"Invalid symmetry weight {w} at root {nid}")
        v6 = (
            (bA[3] - bA[0]) * (bA[4] - bA[1]) * (bA[5] - bA[2])
            * (bB[3] - bB[0]) * (bB[4] - bB[1]) * (bB[5] - bB[2])
        )
        root_ord += v6 * w
        root_unord += v6
        active[nid] = (bA, bB, w)
        root_list_q.append((nid, bA, bB))

    for i in range(len(root_list_q)):
        _, aA, aB = root_list_q[i]
        for j in range(i + 1, len(root_list_q)):
            _, bA, bB = root_list_q[j]
            if _boxes_overlap_3d_q(aA, bA) and _boxes_overlap_3d_q(aB, bB):
                raise AssertionError(f"Overlapping root box pairs ({i}, {j})")

    if root_ord != expected_ordered_vol6:
        raise AssertionError(f"Root ordered volume mismatch: {root_ord} != {expected_ordered_vol6}")
    if root_unord != expected_unordered_vol6:
        raise AssertionError(f"Root unordered volume mismatch: {root_unord} != {expected_unordered_vol6}")

    # 2. O(N) walk of every internal split: exact complementary half-box partition
    for sp in split_tree:
        pid = int(sp["parent_id"])
        if pid not in active:
            raise AssertionError(f"Split parent_id {pid} not in active frontier")
        pA, pB, pw = active.pop(pid)
        side = sp["side"]
        ax = int(sp["split_axis"])
        mid = _q_dyadic(sp["split_mid"], denom)
        lid = int(sp["left_id"])
        rid = int(sp["right_id"])

        target = pA if side == "A" else pB
        if not (target[ax] < mid < target[ax + 3]):
            raise AssertionError(f"Invalid split_mid {mid} for parent {pid} axis {ax}")
        exp_L = list(target)
        exp_R = list(target)
        exp_L[ax + 3] = mid
        exp_R[ax] = mid

        if side == "A":
            active[lid] = (exp_L, pB, pw)
            active[rid] = (exp_R, pB, pw)
        elif side == "B":
            active[lid] = (pA, exp_L, pw)
            active[rid] = (pA, exp_R, pw)
        else:
            raise AssertionError(f"Invalid split side {side}")

    # 3. Exact bijection between remaining frontier and all_leaves
    if len(active) != len(all_leaves):
        raise AssertionError(f"Leaf count mismatch: frontier={len(active)} != all_leaves={len(all_leaves)}")

    leaf_ord = ZERO
    leaf_unord = ZERO
    for lf in all_leaves:
        nid = int(lf["node_id"])
        if nid not in active:
            raise AssertionError(f"Leaf node_id {nid} missing from verified split frontier")
        exp_A, exp_B, exp_w = active.pop(nid)
        got_A = [_q_dyadic(x, denom) for x in lf["bA"]]
        got_B = [_q_dyadic(x, denom) for x in lf["bB"]]
        got_w = int(lf["weight"])
        if got_A != exp_A or got_B != exp_B or got_w != exp_w:
            raise AssertionError(f"Leaf geometry/weight mismatch at node_id={nid}")
        v6 = (
            (got_A[3] - got_A[0]) * (got_A[4] - got_A[1]) * (got_A[5] - got_A[2])
            * (got_B[3] - got_B[0]) * (got_B[4] - got_B[1]) * (got_B[5] - got_B[2])
        )
        leaf_ord += v6 * got_w
        leaf_unord += v6

    if active:
        raise AssertionError(f"Unaccounted frontier nodes remaining: {len(active)}")
    if leaf_ord != expected_ordered_vol6:
        raise AssertionError(f"Leaf ordered volume mismatch: {leaf_ord} != {expected_ordered_vol6}")
    if leaf_unord != expected_unordered_vol6:
        raise AssertionError(f"Leaf unordered volume mismatch: {leaf_unord} != {expected_unordered_vol6}")

    return {
        "n_roots": len(root_pairs),
        "n_splits": len(split_tree),
        "n_leaves": len(all_leaves),
        "ordered_vol6": leaf_ord,
        "unordered_vol6": leaf_unord,
        "all_disjoint_by_tree_induction": True,
    }


def _box_channel_bounds_q(
    xi: tuple[Fraction, Fraction],
    ti: Fraction,
    box: Sequence[Fraction],
    mode: str,
    r_sens: Fraction = R_SENS_Q,
) -> tuple[Fraction, Fraction]:
    """Exact rational [y_lo, y_hi] for channel i over 3D box [F0, x0, y0, F1, x1, y1]."""
    F0, x0, y0, F1, x1, y1 = box
    k_lo = ZERO
    k_hi = ZERO
    for qx, qy, wq in SENS_QUAD_Q:
        px = xi[0] + r_sens * qx
        py = xi[1] + r_sens * qy
        dx_min = max(ZERO, x0 - px, px - x1)
        dy_min = max(ZERO, y0 - py, py - y1)
        r2_min = dx_min * dx_min + dy_min * dy_min
        dx_max = max(abs(px - x0), abs(px - x1))
        dy_max = max(abs(py - y0), abs(py - y1))
        r2_max = dx_max * dx_max + dy_max * dy_max
        k_lo += wq / (ONE + r2_max)
        k_hi += wq / (ONE + r2_min)
    u_lo = (F0 * k_lo) / ti
    u_hi = (F1 * k_hi) / ti
    if mode == "hard":
        return min(ONE, max(ZERO, u_lo)), min(ONE, max(ZERO, u_hi))
    if mode == "soft":
        return u_lo / (ONE + u_lo), u_hi / (ONE + u_hi)
    raise ValueError(mode)


def replay_all_leaves_exact(
    coords_q: Sequence[tuple[Fraction, Fraction]],
    thr_q: Sequence[Fraction],
    all_leaves: Sequence[dict[str, Any]],
    mode: str = "hard",
    noise_model: str = "const",
    denom: int = 1024,
) -> dict[str, int]:
    """Exact rational replay of EVERY OUT, SEP, and COL leaf (including COL witnesses)."""
    deltas = noise_bound_const_q(thr_q) if noise_model == "const" else noise_bound_gain_q(thr_q)
    counts = {"OUT": 0, "SEP": 0, "COL": 0, "UNRESOLVED": 0}
    for lf in all_leaves:
        st = lf["status"]
        bA = [_q_dyadic(x, denom) for x in lf["bA"]]
        bB = [_q_dyadic(x, denom) for x in lf["bB"]]
        if st == "OUT":
            dF = max(abs(bA[3] - bB[0]), abs(bB[3] - bA[0]))
            dx = max(abs(bA[4] - bB[1]), abs(bB[4] - bA[1]))
            dy = max(abs(bA[5] - bB[2]), abs(bB[5] - bA[2]))
            # d_g < 2 <=> dF < 1 AND dx^2 + dy^2 < 1
            if not (dF < ONE and (dx * dx + dy * dy) < ONE):
                raise AssertionError(f"OUT leaf {lf['node_id']} intersects task domain!")
            counts["OUT"] += 1
        elif st == "SEP":
            ch = int(lf["sep_channel"])
            yAlo, yAhi = _box_channel_bounds_q(coords_q[ch], thr_q[ch], bA, mode=mode)
            yBlo, yBhi = _box_channel_bounds_q(coords_q[ch], thr_q[ch], bB, mode=mode)
            ex = max(yAlo - yBhi, yBlo - yAhi) - Fraction(2) * deltas[ch]
            if ex <= ZERO:
                raise AssertionError(f"SEP leaf {lf['node_id']} failed exact separation replay (ex={float(ex)})")
            counts["SEP"] += 1
        elif st == "COL":
            wit = lf.get("witness")
            if wit is None:
                raise AssertionError(f"COL leaf {lf['node_id']} missing witness!")
            pA = [_q_dyadic(x, denom) for x in wit["p"]]
            pB = [_q_dyadic(x, denom) for x in wit["q"]]
            # Verify witness lies inside (bA, bB) and satisfies d_g >= 2
            for k in range(3):
                if not (bA[k] <= pA[k] <= bA[k + 3] and bB[k] <= pB[k] <= bB[k + 3]):
                    raise AssertionError(f"COL witness outside leaf box at {lf['node_id']}")
            dF = abs(pA[0] - pB[0])
            dc2 = (pA[1] - pB[1]) ** 2 + (pA[2] - pB[2]) ** 2
            if not (dF >= ONE or dc2 >= ONE):
                raise AssertionError(f"COL witness violates d_g >= 2 at {lf['node_id']}")
            yA = observe_q(coords_q, thr_q, pA[0], (pA[1], pA[2]), mode=mode)
            yB = observe_q(coords_q, thr_q, pB[0], (pB[1], pB[2]), mode=mode)
            max_ex = max(abs(a - b) - Fraction(2) * d for a, b, d in zip(yA, yB, deltas))
            if max_ex > ZERO:
                raise AssertionError(f"COL witness at {lf['node_id']} is NOT a collision (max_ex={float(max_ex)})")
            counts["COL"] += 1
        elif st == "UNRESOLVED":
            counts["UNRESOLVED"] += 1
        else:
            raise AssertionError(f"Unknown leaf status: {st}")
    return counts


def _box_interval_obs_fc(
    X_q: np.ndarray,
    T: np.ndarray,
    boxes: np.ndarray,
    mode: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact interval output bounds (N, M) for 3D boxes [F0, x0, y0, F1, x1, y1]."""
    F0, x0, y0, F1, x1, y1 = (
        boxes[:, 0], boxes[:, 1], boxes[:, 2],
        boxes[:, 3], boxes[:, 4], boxes[:, 5],
    )
    px = X_q[:, :, None, 0]
    py = X_q[:, :, None, 1]

    dx_min = np.maximum(0.0, np.maximum(x0[None, None, :] - px, px - x1[None, None, :]))
    dy_min = np.maximum(0.0, np.maximum(y0[None, None, :] - py, py - y1[None, None, :]))
    r2_min = dx_min * dx_min + dy_min * dy_min

    dx_max = np.maximum(np.abs(px - x0[None, None, :]), np.abs(px - x1[None, None, :]))
    dy_max = np.maximum(np.abs(py - y0[None, None, :]), np.abs(py - y1[None, None, :]))
    r2_max = dx_max * dx_max + dy_max * dy_max

    K_lo = np.einsum("q,nqm->nm", SENS_W_NP, 1.0 / (1.0 + r2_max))
    K_hi = np.einsum("q,nqm->nm", SENS_W_NP, 1.0 / (1.0 + r2_min))

    u_lo = (F0[None, :] * K_lo) / T[:, None]
    u_hi = (F1[None, :] * K_hi) / T[:, None]
    if mode == "hard":
        return np.clip(u_lo, 0.0, 1.0), np.clip(u_hi, 0.0, 1.0)
    if mode == "soft":
        return u_lo / (1.0 + u_lo), u_hi / (1.0 + u_hi)
    raise ValueError(mode)


def _max_dg_box_pair(bA: np.ndarray, bB: np.ndarray) -> np.ndarray:
    dF = np.maximum(np.abs(bA[:, 3] - bB[:, 0]), np.abs(bB[:, 3] - bA[:, 0]))
    dx = np.maximum(np.abs(bA[:, 4] - bB[:, 1]), np.abs(bB[:, 4] - bA[:, 1]))
    dy = np.maximum(np.abs(bA[:, 5] - bB[:, 2]), np.abs(bB[:, 5] - bA[:, 2]))
    dc = np.sqrt(dx * dx + dy * dy)
    return np.maximum(dF / 0.5, dc / 0.5)


def run_joint_fc_bnb(
    X: np.ndarray,
    T: np.ndarray,
    F_range: tuple[float, float] = (1.0, 5.0),
    mode: str = "hard",
    noise_model: str = "const",
    r_sens: float = R_SENS_F,
    max_depth: int = 10,
    max_queue: int = 24000,
    record_tree: bool = False,
) -> JointBnBResult:
    """Run joint (F, c) 6D interval BnB with ordered symmetric volume (256),
    honest witness-leaf semantics, and optional full split-tree + leaf recording.
    """
    X_q = X[:, None, :] + (r_sens * SENS_OFF_UNIT_NP)[None, :, :]
    two_delta = 2.0 * (noise_bound_const_np(T) if noise_model == "const" else noise_bound_gain_np(T))

    f_edges = np.linspace(F_range[0], F_range[1], 3)
    xy_edges = np.linspace(-1.0, 1.0, 3)
    base = np.array(
        [
            [f_edges[iF], xy_edges[ix], xy_edges[iy], f_edges[iF + 1], xy_edges[ix + 1], xy_edges[iy + 1]]
            for iF in range(2)
            for ix in range(2)
            for iy in range(2)
        ],
        dtype=np.float64,
    )
    pair_A, pair_B, pair_W, pair_ID = [], [], [], []
    root_pairs: list[dict[str, Any]] = []
    next_id = 0
    for i in range(len(base)):
        for j in range(i, len(base)):
            w = 1 if i == j else 2
            pair_A.append(base[i])
            pair_B.append(base[j])
            pair_W.append(w)
            pair_ID.append(next_id)
            if record_tree:
                root_pairs.append({"node_id": next_id, "bA": base[i].tolist(), "bB": base[j].tolist(), "weight": w})
            next_id += 1

    cur_A = np.array(pair_A, dtype=np.float64)
    cur_B = np.array(pair_B, dtype=np.float64)
    cur_W = np.array(pair_W, dtype=np.int64)
    cur_ID = np.array(pair_ID, dtype=np.int64)

    expected_ord_vol6 = float(sum(_box_vol3(a) * _box_vol3(b) * w for a, b, w in zip(cur_A, cur_B, cur_W)))
    expected_unord_vol6 = float(sum(_box_vol3(a) * _box_vol3(b) for a, b in zip(cur_A, cur_B)))

    vol_out = vol_sep = vol_col = vol_unres = 0.0
    n_out = n_sep = n_col = n_unres = 0
    min_cert_margin = 1e9
    best_U = 1e9
    best_ce: Optional[dict[str, Any]] = None
    split_tree: list[dict[str, Any]] = []
    all_leaves: list[dict[str, Any]] = []

    for depth in range(max_depth + 1):
        if len(cur_A) == 0:
            break

        # 1. Domain pruning (strictly outside d_g >= 2)
        dg_max = _max_dg_box_pair(cur_A, cur_B)
        in_dom = dg_max >= 2.0 - 1e-12
        if np.any(~in_dom):
            out_idx = np.where(~in_dom)[0]
            n_out += len(out_idx)
            for k in out_idx:
                vol_out += _box_vol3(cur_A[k]) * _box_vol3(cur_B[k]) * int(cur_W[k])
                if record_tree:
                    all_leaves.append({
                        "node_id": int(cur_ID[k]), "status": "OUT",
                        "bA": cur_A[k].tolist(), "bB": cur_B[k].tolist(),
                        "weight": int(cur_W[k]), "sep_channel": -1, "witness": None,
                    })
        cur_A, cur_B, cur_W, cur_ID = cur_A[in_dom], cur_B[in_dom], cur_W[in_dom], cur_ID[in_dom]
        if len(cur_A) == 0:
            break

        # 2. Interval separation check (strict margin > 1e-9 so exact rational replay never fails on float noise)
        keep = np.ones(len(cur_A), dtype=bool)
        for s_i in range(0, len(cur_A), 2048):
            e_i = min(len(cur_A), s_i + 2048)
            bA, bB, bW, bID = cur_A[s_i:e_i], cur_B[s_i:e_i], cur_W[s_i:e_i], cur_ID[s_i:e_i]
            yAlo, yAhi = _box_interval_obs_fc(X_q, T, bA, mode=mode)
            yBlo, yBhi = _box_interval_obs_fc(X_q, T, bB, mode=mode)
            excess = np.maximum(yAlo - yBhi, yBlo - yAhi) - two_delta[:, None]
            best_ch = np.argmax(excess, axis=0)
            best_ex = excess[best_ch, np.arange(len(bA))]
            cert = best_ex > 1e-9
            if np.any(cert):
                min_cert_margin = min(min_cert_margin, float(np.min(best_ex[cert])))
                c_idx = np.where(cert)[0]
                n_sep += len(c_idx)
                for loc in c_idx:
                    vol_sep += _box_vol3(bA[loc]) * _box_vol3(bB[loc]) * int(bW[loc])
                    if record_tree:
                        all_leaves.append({
                            "node_id": int(bID[loc]), "status": "SEP",
                            "bA": bA[loc].tolist(), "bB": bB[loc].tolist(),
                            "weight": int(bW[loc]), "sep_channel": int(best_ch[loc]), "witness": None,
                        })
                keep[s_i:e_i] = ~cert

        cur_A, cur_B, cur_W, cur_ID = cur_A[keep], cur_B[keep], cur_W[keep], cur_ID[keep]
        if len(cur_A) == 0:
            break

        # 3. Terminal probing on remaining boxes
        if depth == max_depth or len(cur_A) * 2 > max_queue:
            cA_mid = 0.5 * (cur_A[:, 0:3] + cur_A[:, 3:6])
            cB_mid = 0.5 * (cur_B[:, 0:3] + cur_B[:, 3:6])
            probe_pairs = [
                (cA_mid, cB_mid),
                (cur_A[:, 0:3], cur_B[:, 3:6]),
                (cur_A[:, 3:6], cur_B[:, 0:3]),
            ]
            leaf_witness: list[Optional[dict[str, Any]]] = [None] * len(cur_A)
            for pA, pB in probe_pairs:
                dg_p = np.maximum(
                    np.abs(pA[:, 0] - pB[:, 0]) / 0.5,
                    np.linalg.norm(pA[:, 1:3] - pB[:, 1:3], axis=1) / 0.5,
                )
                valid = dg_p >= 2.0 - 1e-9
                if not np.any(valid):
                    continue
                v_idx = np.where(valid)[0]
                YA = observe_np(X, T, pA[v_idx, 0], pA[v_idx, 1:3], mode=mode, r_sens=r_sens)
                YB = observe_np(X, T, pB[v_idx, 0], pB[v_idx, 1:3], mode=mode, r_sens=r_sens)
                ex_p = np.max(np.abs(YA - YB) - two_delta[:, None], axis=0)
                min_loc = int(np.argmin(ex_p))
                if float(ex_p[min_loc]) < best_U:
                    best_U = float(ex_p[min_loc])
                    gi = v_idx[min_loc]
                    best_ce = {
                        "p": [float(v) for v in pA[gi]],
                        "q": [float(v) for v in pB[gi]],
                        "d_g": round(float(dg_p[gi]), 6),
                        "excess_margin": round(float(ex_p[min_loc]), 6),
                        "linf_diff": round(float(np.max(np.abs(YA[:, min_loc] - YB[:, min_loc]))), 6),
                    }
                # Strict margin <= -1e-9 ensures witness survives exact rational replay cleanly
                col_locs = np.where(ex_p <= -1e-9)[0]
                for cl in col_locs:
                    gi = int(v_idx[cl])
                    if leaf_witness[gi] is None:
                        leaf_witness[gi] = {
                            "p": [float(v) for v in pA[gi]],
                            "q": [float(v) for v in pB[gi]],
                        }

            for k in range(len(cur_A)):
                v6 = _box_vol3(cur_A[k]) * _box_vol3(cur_B[k]) * int(cur_W[k])
                if leaf_witness[k] is not None:
                    n_col += 1
                    vol_col += v6
                    if record_tree:
                        all_leaves.append({
                            "node_id": int(cur_ID[k]), "status": "COL",
                            "bA": cur_A[k].tolist(), "bB": cur_B[k].tolist(),
                            "weight": int(cur_W[k]), "sep_channel": -1, "witness": leaf_witness[k],
                        })
                else:
                    n_unres += 1
                    vol_unres += v6
                    if record_tree:
                        all_leaves.append({
                            "node_id": int(cur_ID[k]), "status": "UNRESOLVED",
                            "bA": cur_A[k].tolist(), "bB": cur_B[k].tolist(),
                            "weight": int(cur_W[k]), "sep_channel": -1, "witness": None,
                        })
            break

        # 4. Bisect larger 3D box along its normalized widest axis
        vA = (cur_A[:, 3] - cur_A[:, 0]) * (cur_A[:, 4] - cur_A[:, 1]) * (cur_A[:, 5] - cur_A[:, 2])
        vB = (cur_B[:, 3] - cur_B[:, 0]) * (cur_B[:, 4] - cur_B[:, 1]) * (cur_B[:, 5] - cur_B[:, 2])
        split_A = vA >= vB

        next_A = np.empty((2 * len(cur_A), 6), dtype=np.float64)
        next_B = np.empty((2 * len(cur_A), 6), dtype=np.float64)
        next_W = np.empty(2 * len(cur_A), dtype=np.int64)
        next_ID = np.empty(2 * len(cur_A), dtype=np.int64)

        for idx in range(len(cur_A)):
            pid = int(cur_ID[idx])
            w = int(cur_W[idx])
            lid = next_id
            rid = next_id + 1
            next_id += 2
            if split_A[idx]:
                b = cur_A[idx]
                ax = int(np.argmax([(b[3] - b[0]) / 2.0, b[4] - b[1], b[5] - b[2]]))
                mid = 0.5 * (b[ax] + b[ax + 3])
                bL, bR = b.copy(), b.copy()
                bL[ax + 3] = mid
                bR[ax] = mid
                next_A[2 * idx], next_B[2 * idx] = bL, cur_B[idx]
                next_A[2 * idx + 1], next_B[2 * idx + 1] = bR, cur_B[idx]
                if record_tree:
                    split_tree.append({
                        "parent_id": pid, "side": "A", "split_axis": ax, "split_mid": float(mid),
                        "left_id": lid, "right_id": rid, "weight": w,
                    })
            else:
                b = cur_B[idx]
                ax = int(np.argmax([(b[3] - b[0]) / 2.0, b[4] - b[1], b[5] - b[2]]))
                mid = 0.5 * (b[ax] + b[ax + 3])
                bL, bR = b.copy(), b.copy()
                bL[ax + 3] = mid
                bR[ax] = mid
                next_A[2 * idx], next_B[2 * idx] = cur_A[idx], bL
                next_A[2 * idx + 1], next_B[2 * idx + 1] = cur_A[idx], bR
                if record_tree:
                    split_tree.append({
                        "parent_id": pid, "side": "B", "split_axis": ax, "split_mid": float(mid),
                        "left_id": lid, "right_id": rid, "weight": w,
                    })
            next_W[2 * idx] = next_W[2 * idx + 1] = w
            next_ID[2 * idx] = lid
            next_ID[2 * idx + 1] = rid

        cur_A, cur_B, cur_W, cur_ID = next_A, next_B, next_W, next_ID

    covered_task_vol = max(1e-15, vol_sep + vol_col + vol_unres)
    if best_U > 1e8 and min_cert_margin < 1e8:
        best_U = min_cert_margin
    L_val = min_cert_margin if (n_col == 0 and n_unres == 0 and min_cert_margin < 1e8) else min(0.0, best_U)

    cert_rate = vol_sep / covered_task_vol
    unres_rate = vol_unres / covered_task_vol
    col_leaf_frac = vol_col / covered_task_vol

    return JointBnBResult(
        mode=mode,
        noise_model=noise_model,
        certified_sep_rate=round(cert_rate, 6),
        unresolved_rate=round(unres_rate, 6),
        collision_witnessed_leaf_fraction=round(col_leaf_frac, 6),
        uncertified_upper_bound=round(1.0 - cert_rate, 6),
        margin_lower_bound_L=round(L_val, 6),
        counterexample_upper_bound_U=round(best_U, 6),
        n_out_leaves=n_out,
        n_sep_leaves=n_sep,
        n_col_leaves=n_col,
        n_unresolved_leaves=n_unres,
        ordered_total_cover_vol6=round(vol_out + vol_sep + vol_col + vol_unres, 6),
        expected_ordered_vol6=round(expected_ord_vol6, 6),
        unordered_covered_volume=round(expected_unord_vol6, 6),
        covered_task_intersecting_leaf_volume=round(covered_task_vol, 6),
        best_counterexample=best_ce,
        root_pairs=root_pairs,
        split_tree=split_tree,
        all_leaves=all_leaves,
    )
