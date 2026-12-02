"""P59 v2.0 (Run07): Finite Contact Area (Hertzian Indentation) & Single-Channel
Fault Tolerance (k=1 Dropout / Stuck-at-Saturation).

Part 1 — Finite Contact Area (Hertzian Quadrature):
  - Exact 9-point rational Hertz disk quadrature matching total force == 1,
    CoP == c, and exact 2D Hertz second radial moment E[r^2] = (2/5) a^2:
      * Center (0, 0): weight 11/60
      * 4 axial points (+-a/2, 0), (0, +-a/2): weight 1/10 each
      * 4 diagonal points (+-3a/5, +-3a/5): weight 5/48 each
    Contact radii a in {0, 1/5, 2/5, 3/5}.
  - Cross-scale ghost-collision audit ("large-area light press vs small-area
    heavy press") on UG-U, BIO-H, B1-Dopt, CGR-TopoDesign with exact Fraction
    witnesses + 3D scikit-fem (H/pitch = 1/2) finite-area patch-load validation.

Part 2 — Single-Channel Fault Tolerance (k=1 Dropout y_j=0 / Stuck-at-1 y_j=1):
  - Audits worst-case spatial collision rate and TPD retention rate across all
    single-channel faults j in {0..5}, plus exact Fraction verification of the
    k=1 redundancy gap (e.g., BIO-H's single high-threshold channel vulnerability
    vs CGR-TopoDesign's dual high-threshold redundancy).

Outputs `runs/07_hertz_and_fault/run07_results.json`.
"""

from __future__ import annotations

import datetime
import json
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Sequence

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.baselines import config_to_rational_dict, coords_to_float
from src.elastic_kernel import (
    _assemble_fem_3d_system,
    _consistent_point_forces_z,
    check_fem_force_balance,
)
from src.schemas import KernelSpec, to_rational_str

OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "run07_results.json"
RUN05_JSON = ROOT / "runs" / "05_cgr_topodesign" / "run05_cgr_results.json"

ZERO = Fraction(0)
ONE = Fraction(1)
TWO_DELTA = Fraction(1, 25)
PITCH_M = 0.01

# Exact 9-point rational Hertz quadrature: (xi_x, xi_y, weight)
HERTZ_QUAD_Q: list[tuple[Fraction, Fraction, Fraction]] = [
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

RADII_Q: list[Fraction] = [Fraction(0), Fraction(1, 5), Fraction(2, 5), Fraction(3, 5)]


def _d2_q(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> Fraction:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def _hertz_obs_q(
    nodes: Sequence[tuple[Fraction, Fraction]],
    thr: Sequence[Fraction],
    F: Fraction,
    c: tuple[Fraction, Fraction],
    a: Fraction,
) -> list[Fraction]:
    if a == ZERO:
        return [min(ONE, F / ((ONE + _d2_q(xi, c)) * ti)) for xi, ti in zip(nodes, thr)]
    out = []
    for xi, ti in zip(nodes, thr):
        s_acc = ZERO
        for qx, qy, wq in HERTZ_QUAD_Q:
            pt = (c[0] + a * qx, c[1] + a * qy)
            s_acc += wq * (ONE / (ONE + _d2_q(xi, pt)))
        out.append(min(ONE, (F * s_acc) / ti))
    return out


def _hertz_obs_np(X: np.ndarray, T: np.ndarray, F: float, pts: np.ndarray, a: float) -> np.ndarray:
    """Return Y of shape (m, n_pts) under 9-point Hertzian disk load of radius a."""
    if a == 0.0:
        r2 = np.sum((X[:, None, :] - pts[None, :, :]) ** 2, axis=2)
        return np.minimum(1.0, F / ((1.0 + r2) * T[:, None]))
    K_acc = np.zeros((X.shape[0], pts.shape[0]), dtype=np.float64)
    for qx, qy, wq in HERTZ_QUAD_Q:
        off = np.array([a * float(qx), a * float(qy)], dtype=np.float64)
        shifted = pts + off[None, :]
        r2 = np.sum((X[:, None, :] - shifted[None, :, :]) ** 2, axis=2)
        K_acc += float(wq) / (1.0 + r2)
    return np.minimum(1.0, (F * K_acc) / T[:, None])


def _linf_q(u: Sequence[Fraction], v: Sequence[Fraction]) -> Fraction:
    return max(abs(a - b) for a, b in zip(u, v))


def _norm_to_phys(xy_norm: np.ndarray) -> np.ndarray:
    return (xy_norm + 2.0) * PITCH_M


def _fem_hertz_benchmark(
    configs: dict[str, dict[str, Any]],
    grid25: np.ndarray,
    sep_grid25: list[tuple[int, int]],
    cross_witness: dict[str, Any],
) -> dict[str, Any]:
    """3D scikit-fem (H/pitch=1/2) finite-area Hertzian patch-load cross-validation."""
    spec = KernelSpec(
        kernel_type="fem_3d",
        domain_size=(4.0 * PITCH_M, 4.0 * PITCH_M),
        thickness=0.5 * PITCH_M,
        youngs_modulus=1.0e5,
        poissons_ratio=0.45,
        load_points=[(2.0 * PITCH_M, 2.0 * PITCH_M)],
        mesh_nx=12,
        mesh_ny=12,
        mesh_nz=2,
        observable="uz",
    )
    bal = check_fem_force_balance(spec, load_xy=None, fz=-1.0, tol=1e-10)
    assert bal["passed"]

    sys_data = _assemble_fem_3d_system(spec)
    basis = sys_data["basis"]
    I = sys_data["I"]
    lu = sys_data["lu"]
    H = float(spec.thickness)

    # Peak normalization at origin point load (a=0)
    f_origin = _consistent_point_forces_z(basis, _norm_to_phys(np.array([[0.0, 0.0]])), z_top=H, fz_value=-1.0)
    u_origin = np.zeros_like(f_origin)
    u_origin[I, :] = lu.solve(f_origin[I, :])
    P_orig = basis.probes(np.array([[2.0 * PITCH_M], [2.0 * PITCH_M], [H]])).tocsr()
    k_peak = float(-(P_orig[2:3, :] @ u_origin)[0, 0])

    def _solve_hertz_patch_field(centers_norm: np.ndarray, a_val: float) -> np.ndarray:
        """Assemble work-equivalent Hertzian patch load columns and solve 3D FEM."""
        n_c = centers_norm.shape[0]
        if a_val == 0.0:
            F_mat = _consistent_point_forces_z(basis, _norm_to_phys(centers_norm), z_top=H, fz_value=-1.0)
        else:
            F_mat = np.zeros((basis.N, n_c), dtype=np.float64)
            for qx, qy, wq in HERTZ_QUAD_Q:
                pts_q = centers_norm + np.array([a_val * float(qx), a_val * float(qy)], dtype=np.float64)[None, :]
                F_mat += float(wq) * _consistent_point_forces_z(basis, _norm_to_phys(pts_q), z_top=H, fz_value=-1.0)
        U_mat = np.zeros_like(F_mat)
        U_mat[I, :] = lu.solve(F_mat[I, :])
        return U_mat

    # Pre-probe sensor matrices for each config
    P_sensors: dict[str, Any] = {}
    for name, cfg in configs.items():
        X_p = _norm_to_phys(coords_to_float(cfg["coords"]))
        pts3 = np.vstack([X_p[:, 0], X_p[:, 1], np.full(len(X_p), H)])
        P_all = basis.probes(pts3).tocsr()
        P_sensors[name] = P_all[2 * len(X_p) : 3 * len(X_p), :]

    # 1. Sweep radii a in {0, 1/5, 2/5, 3/5} on grid25
    per_radius: dict[str, Any] = {}
    for a_q in RADII_Q:
        a_f = float(a_q)
        U_grid = _solve_hertz_patch_field(grid25, a_f)
        layouts_res = {}
        for name, cfg in configs.items():
            T_f = np.array([float(t) for t in cfg["thresholds"]], dtype=np.float64)
            K_m = -(P_sensors[name] @ U_grid) / k_peak
            n_col = 0
            n_tot = len(sep_grid25) * 3
            for F_val in (1.0, 3.0, 5.0):
                Yg = np.minimum(1.0, (F_val * K_m) / T_f[:, None])
                for i, j in sep_grid25:
                    if float(np.max(np.abs(Yg[:, i] - Yg[:, j]))) <= 0.04 + 1e-15:
                        n_col += 1
            layouts_res[name] = {
                "spatial_collision_rate": round(n_col / n_tot, 6),
                "spatial_collisions": f"{n_col}/{n_tot}",
            }
        per_radius[f"a={to_rational_str(a_q)}"] = layouts_res

    # 2. Cross-scale Hertzian patch-load witness check in 3D FEM
    cA_f = np.array([[float(Fraction(cross_witness["load_A"]["c"][0])), float(Fraction(cross_witness["load_A"]["c"][1]))]])
    cB_f = np.array([[float(Fraction(cross_witness["load_B"]["c"][0])), float(Fraction(cross_witness["load_B"]["c"][1]))]])
    F_A = float(Fraction(cross_witness["load_A"]["F"]))
    F_B = float(Fraction(cross_witness["load_B"]["F"]))
    a_A = float(Fraction(cross_witness["load_A"]["a"]))
    a_B = float(Fraction(cross_witness["load_B"]["a"]))

    U_A = _solve_hertz_patch_field(cA_f, a_A)
    U_B = _solve_hertz_patch_field(cB_f, a_B)
    fem_cross = {}
    for name, cfg in configs.items():
        T_f = np.array([float(t) for t in cfg["thresholds"]], dtype=np.float64)
        kA = (-(P_sensors[name] @ U_A)[:, 0]) / k_peak
        kB = (-(P_sensors[name] @ U_B)[:, 0]) / k_peak
        yA = np.minimum(1.0, (F_A * kA) / T_f)
        yB = np.minimum(1.0, (F_B * kB) / T_f)
        linf = float(np.max(np.abs(yA - yB)))
        fem_cross[name] = {
            "linf": round(linf, 6),
            "status": "COLLISION" if linf <= 0.04 + 1e-12 else "SEPARATED",
        }

    return {
        "H_over_pitch": "1/2",
        "force_balance": {
            "passed": bal["passed"],
            "rel_err_z": bal["relative_balance_error_z"],
            "rel_err_l2": bal["relative_balance_error_l2"],
        },
        "per_radius_collision_rates": per_radius,
        "cross_scale_witness_fem": fem_cross,
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 78)
    print("P59 v2.0 (Run07) — Hertzian Finite Contact Area & k=1 Fault Tolerance")
    print("=" * 78)

    # Verify quadrature moments exactly
    assert sum(w for _, _, w in HERTZ_QUAD_Q) == ONE
    assert sum(w * (qx * qx + qy * qy) for qx, qy, w in HERTZ_QUAD_Q) == Fraction(2, 5)

    r05 = json.loads(RUN05_JSON.read_text(encoding="utf-8"))
    configs: dict[str, dict[str, Any]] = {}
    for name in ("UG-U", "BIO-H", "B1-Dopt", "CGR-TopoDesign"):
        raw = r05["configs"][name]
        configs[name] = {
            "name": name,
            "geometry": raw["geometry"],
            "threshold_mode": raw["threshold_mode"],
            "n_sensors": int(raw["n_sensors"]),
            "coords": [(Fraction(x), Fraction(y)) for x, y in raw["coords"]],
            "thresholds": [Fraction(t) for t in raw["thresholds"]],
            "budget": Fraction(raw["budget"]),
            "provisional": False,
        }

    # Analytical grid (identical to Run05)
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

    # TPD ensemble (identical to Run05)
    tpd_pairs_q: list[tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction], tuple[Fraction, Fraction]]] = []
    for cx, cy in ((Fraction(0), Fraction(0)), (Fraction(2, 5), Fraction(0)), (Fraction(0), Fraction(2, 5)), (Fraction(-2, 5), Fraction(-2, 5))):
        for dx, dy in ((ONE, ZERO), (ZERO, ONE)):
            for h in (Fraction(1, 5), Fraction(2, 5), Fraction(3, 5)):
                c1 = (cx - h * dx, cy - h * dy)
                c2 = (cx + h * dx, cy + h * dy)
                c0 = (cx, cy)
                if max(abs(c1[0]), abs(c1[1]), abs(c2[0]), abs(c2[1])) <= ONE:
                    tpd_pairs_q.append((c1, c2, c0))

    # =========================================================================
    # PART 1: Finite Contact Area (Hertzian) Analytical Sweep & Cross-Scale Witnesses
    # =========================================================================
    print("[1/3] Analytical Hertzian finite-area sweep (a in {0, 1/5, 2/5, 3/5})...")
    hertz_ana_sweep: dict[str, Any] = {}
    for a_q in RADII_Q:
        a_f = float(a_q)
        per_cfg = {}
        for name, cfg in configs.items():
            X_f = coords_to_float(cfg["coords"])
            T_f = np.array([float(t) for t in cfg["thresholds"]], dtype=np.float64)
            n_col = 0
            n_tot = len(sep_pairs) * 3
            for F_val in (1.0, 2.5, 5.0):
                Y = _hertz_obs_np(X_f, T_f, F_val, pts_np, a_f)
                linf = np.max(np.abs(Y[:, ia_arr] - Y[:, ib_arr]), axis=0)
                n_col += int(np.sum(linf <= 0.04 + 1e-12))
            per_cfg[name] = {
                "spatial_collision_rate": round(n_col / n_tot, 6),
                "spatial_collisions": f"{n_col}/{n_tot}",
            }
        hertz_ana_sweep[f"a={to_rational_str(a_q)}"] = per_cfg
        print(
            f"  a={to_rational_str(a_q):<3} | "
            + " | ".join(f"{n}={per_cfg[n]['spatial_collision_rate']*100:5.1f}%" for n in ("UG-U", "B1-Dopt", "BIO-H", "CGR-TopoDesign"))
        )

    # Cross-scale ghost-collision witnesses:
    # W1 (Cross-scale spatial + force): Large-area lighter press (F_A=5, c_A=(-3/5,0), a_A=3/5)
    #     vs Small-area heavy press (F_B=7, c_B=(3/5,0), a_B=1/5) -> d^2=36/25>1, |F_A-F_B|=2
    # W2 (Same-center cross-scale force): Large-area light/mod press (F_A=3, c=(0,0), a_A=3/5)
    #     vs Small-area heavy press (F_B=5, c=(0,0), a_B=0) -> |F_A-F_B|=2
    cross_specs = [
        (
            "W1_cross_scale_spatial_force",
            {"F": Fraction(5), "c": (Fraction(-3, 5), Fraction(0)), "a": Fraction(3, 5)},
            {"F": Fraction(7), "c": (Fraction(3, 5), Fraction(0)), "a": Fraction(1, 5)},
        ),
        (
            "W2_same_center_large_vs_small",
            {"F": Fraction(3), "c": (Fraction(0), Fraction(0)), "a": Fraction(3, 5)},
            {"F": Fraction(5), "c": (Fraction(0), Fraction(0)), "a": Fraction(0)},
        ),
    ]
    cross_witnesses: dict[str, Any] = {}
    for wname, lA, lB in cross_specs:
        readouts = {}
        for name, cfg in configs.items():
            yA = _hertz_obs_q(cfg["coords"], cfg["thresholds"], lA["F"], lA["c"], lA["a"])
            yB = _hertz_obs_q(cfg["coords"], cfg["thresholds"], lB["F"], lB["c"], lB["a"])
            linf = _linf_q(yA, yB)
            readouts[name] = {
                "y_A": [to_rational_str(v) for v in yA],
                "y_B": [to_rational_str(v) for v in yB],
                "linf": to_rational_str(linf),
                "linf_float": round(float(linf), 6),
                "status": "COLLISION" if linf <= TWO_DELTA else "SEPARATED",
            }
        cross_witnesses[wname] = {
            "load_A": {"F": to_rational_str(lA["F"]), "c": [to_rational_str(lA["c"][0]), to_rational_str(lA["c"][1])], "a": to_rational_str(lA["a"])},
            "load_B": {"F": to_rational_str(lB["F"]), "c": [to_rational_str(lB["c"][0]), to_rational_str(lB["c"][1])], "a": to_rational_str(lB["a"])},
            "d2": to_rational_str(_d2_q(lA["c"], lB["c"])),
            "force_diff": to_rational_str(abs(lA["F"] - lB["F"])),
            "readouts": readouts,
        }
        print(
            f"  {wname:<30} | "
            + " | ".join(f"{n}={readouts[n]['linf_float']:.4f}({readouts[n]['status'][:3]})" for n in ("UG-U", "B1-Dopt", "BIO-H", "CGR-TopoDesign"))
        )

    # =========================================================================
    # PART 2: 3D FEM (H/pitch = 1/2) Hertzian Patch-Load Cross-Validation
    # =========================================================================
    print("\n[2/3] Running 3D scikit-fem (H/pitch=1/2) Hertzian patch-load cross-validation...")
    g5_f = np.linspace(-0.8, 0.8, 5)
    grid25 = np.array([[x, y] for x in g5_f for y in g5_f], dtype=np.float64)
    sep_grid25 = [
        (i, j)
        for i in range(len(grid25))
        for j in range(i + 1, len(grid25))
        if float(np.sum((grid25[i] - grid25[j]) ** 2)) > 1.0 + 1e-12
    ]
    fem_hertz = _fem_hertz_benchmark(
        configs, grid25, sep_grid25, cross_witnesses["W1_cross_scale_spatial_force"]
    )
    print(f"  3D FEM force balance: rel_err_z={fem_hertz['force_balance']['rel_err_z']:.2e} (PASS)")
    for a_key, lres in fem_hertz["per_radius_collision_rates"].items():
        print(
            f"  FEM {a_key:<5} | "
            + " | ".join(f"{n}={lres[n]['spatial_collision_rate']*100:5.1f}%" for n in ("UG-U", "B1-Dopt", "BIO-H", "CGR-TopoDesign"))
        )
    print(
        "  FEM W1 cross-scale | "
        + " | ".join(
            f"{n}={fem_hertz['cross_scale_witness_fem'][n]['linf']:.4f}({fem_hertz['cross_scale_witness_fem'][n]['status'][:3]})"
            for n in ("UG-U", "B1-Dopt", "BIO-H", "CGR-TopoDesign")
        )
    )

    # =========================================================================
    # PART 3: Single-Channel Fault Tolerance (k=1 Dropout / Stuck-at-1)
    # =========================================================================
    print("\n[3/3] Auditing k=1 single-channel fault tolerance (dropout y_j=0 & stuck y_j=1)...")
    fault_audit: dict[str, Any] = {}
    tpd_c1 = np.array([[float(c1[0]), float(c1[1])] for c1, _, _ in tpd_pairs_q])
    tpd_c2 = np.array([[float(c2[0]), float(c2[1])] for _, c2, _ in tpd_pairs_q])
    tpd_c0 = np.array([[float(c0[0]), float(c0[1])] for _, _, c0 in tpd_pairs_q])

    for name, cfg in configs.items():
        X_f = coords_to_float(cfg["coords"])
        T_f = np.array([float(t) for t in cfg["thresholds"]], dtype=np.float64)
        m = len(T_f)

        # Precompute nominal channel diffs for all sep_pairs x F in {1, 2.5, 5}
        diffs_list = []
        for F_val in (1.0, 2.5, 5.0):
            Y = _hertz_obs_np(X_f, T_f, F_val, pts_np, 0.0)
            diffs_list.append(np.abs(Y[:, ia_arr] - Y[:, ib_arr]))  # (m, n_pairs)
        D_all = np.hstack(diffs_list)  # (m, 3*n_pairs)
        n_tot = D_all.shape[1]

        # Precompute nominal TPD channel diffs (F0=0.5)
        K1 = 1.0 / (1.0 + np.sum((X_f[:, None, :] - tpd_c1[None, :, :]) ** 2, axis=2))
        K2 = 1.0 / (1.0 + np.sum((X_f[:, None, :] - tpd_c2[None, :, :]) ** 2, axis=2))
        K0 = 1.0 / (1.0 + np.sum((X_f[:, None, :] - tpd_c0[None, :, :]) ** 2, axis=2))
        y_tp = np.minimum(1.0, (0.5 * K1 + 0.5 * K2) / T_f[:, None])
        y_sp = np.minimum(1.0, (1.0 * K0) / T_f[:, None])
        D_tpd = np.abs(y_tp - y_sp)  # (m, n_tpd)
        n_tpd_tot = D_tpd.shape[1]

        nom_col = int(np.sum(np.max(D_all, axis=0) <= 0.04 + 1e-12))
        nom_tpd = int(np.sum(np.max(D_tpd, axis=0) > 0.04))

        per_ch_col = []
        per_ch_tpd = []
        for j in range(m):
            mask = [i for i in range(m) if i != j]
            c_j = int(np.sum(np.max(D_all[mask, :], axis=0) <= 0.04 + 1e-12))
            t_j = int(np.sum(np.max(D_tpd[mask, :], axis=0) > 0.04))
            per_ch_col.append(round(c_j / n_tot, 6))
            per_ch_tpd.append(round(t_j / n_tpd_tot, 6))

        # Adversarial per-pair k=1 (second-largest channel diff <= 0.04)
        D_sorted = np.sort(D_all, axis=0)
        adv_k1_col = int(np.sum(D_sorted[-2, :] <= 0.04 + 1e-12))
        D_tpd_sorted = np.sort(D_tpd, axis=0)
        adv_k1_tpd = int(np.sum(D_tpd_sorted[-2, :] > 0.04))

        worst_j_col = int(np.argmax(per_ch_col))
        worst_j_tpd = int(np.argmin(per_ch_tpd))

        fault_audit[name] = {
            "nominal_collision_rate": round(nom_col / n_tot, 6),
            "worst_single_channel_collision_rate": per_ch_col[worst_j_col],
            "worst_channel_idx_collision": worst_j_col,
            "adversarial_k1_pair_collision_rate": round(adv_k1_col / n_tot, 6),
            "per_channel_collision_rates": per_ch_col,
            "nominal_tpd_rate": round(nom_tpd / n_tpd_tot, 6),
            "worst_single_channel_tpd_rate": per_ch_tpd[worst_j_tpd],
            "worst_channel_idx_tpd": worst_j_tpd,
            "tpd_retention_ratio": round(per_ch_tpd[worst_j_tpd] / max(nom_tpd / n_tpd_tot, 1e-12), 6),
            "adversarial_k1_tpd_rate": round(adv_k1_tpd / n_tpd_tot, 6),
            "per_channel_tpd_rates": per_ch_tpd,
        }
        print(
            f"  {name:<15} | Nom col={nom_col/n_tot*100:5.1f}% -> Worst k=1 col={per_ch_col[worst_j_col]*100:5.1f}% (ch {worst_j_col}) | "
            f"Nom TPD={nom_tpd/n_tpd_tot*100:5.1f}% -> Worst k=1 TPD={per_ch_tpd[worst_j_tpd]*100:5.1f}% (ret={fault_audit[name]['tpd_retention_ratio']*100:5.1f}%)"
        )

    # Exact Fraction k=1 fault witness at F=5, c_A=(-3/5,0), c_B=(3/5,0)
    # Shows BIO-H collapses to 0 when its sole high-threshold channel (j=1, T=2) fails,
    # whereas CGR-TopoDesign retains strict SEPARATED under EVERY single-channel dropout (y_j=0) or stuck-at-1 (y_j=1)!
    cA_f5 = (Fraction(-3, 5), Fraction(0))
    cB_f5 = (Fraction(3, 5), Fraction(0))
    F5 = Fraction(5)
    k1_witness_readouts: dict[str, Any] = {}
    for name, cfg in configs.items():
        yA = _hertz_obs_q(cfg["coords"], cfg["thresholds"], F5, cA_f5, ZERO)
        yB = _hertz_obs_q(cfg["coords"], cfg["thresholds"], F5, cB_f5, ZERO)
        per_j_drop = []
        per_j_stuck = []
        for j in range(len(yA)):
            yA_d = [ZERO if i == j else yA[i] for i in range(len(yA))]
            yB_d = [ZERO if i == j else yB[i] for i in range(len(yB))]
            yA_s = [ONE if i == j else yA[i] for i in range(len(yA))]
            yB_s = [ONE if i == j else yB[i] for i in range(len(yB))]
            per_j_drop.append(_linf_q(yA_d, yB_d))
            per_j_stuck.append(_linf_q(yA_s, yB_s))
        assert per_j_drop == per_j_stuck
        worst_val = min(per_j_drop)
        worst_idx = per_j_drop.index(worst_val)
        k1_witness_readouts[name] = {
            "nominal_linf": to_rational_str(_linf_q(yA, yB)),
            "worst_k1_linf": to_rational_str(worst_val),
            "worst_k1_linf_float": round(float(worst_val), 6),
            "worst_fault_channel": worst_idx,
            "worst_k1_status": "COLLISION" if worst_val <= TWO_DELTA else "SEPARATED",
            "per_channel_fault_linf": [to_rational_str(v) for v in per_j_drop],
            "dropout_equals_stuck1": True,
        }
    print(
        "\n  Exact k=1 Fault Witness (F=5, d^2=36/25): "
        + " | ".join(
            f"{n}={k1_witness_readouts[n]['worst_k1_linf_float']:.4f}({k1_witness_readouts[n]['worst_k1_status'][:3]}, ch={k1_witness_readouts[n]['worst_fault_channel']})"
            for n in ("UG-U", "B1-Dopt", "BIO-H", "CGR-TopoDesign")
        )
    )

    payload = {
        "contract": "P59_v2.0_Run07_HertzAndFault",
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "hertz_quadrature": {
            "n_points": len(HERTZ_QUAD_Q),
            "nodes_and_weights": [
                [to_rational_str(qx), to_rational_str(qy), to_rational_str(w)]
                for qx, qy, w in HERTZ_QUAD_Q
            ],
            "exact_weight_sum": "1",
            "exact_radial_second_moment": "2/5",
        },
        "configs": {k: config_to_rational_dict(v) for k, v in configs.items()},
        "hertz_analytical_sweep": hertz_ana_sweep,
        "hertz_cross_scale_witnesses": cross_witnesses,
        "fem_hertz_benchmark": fem_hertz,
        "fault_tolerance_k1": fault_audit,
        "exact_k1_fault_witness": {
            "F": "5",
            "c_A": ["-3/5", "0"],
            "c_B": ["3/5", "0"],
            "d2": "36/25",
            "readouts": k1_witness_readouts,
        },
        "exact_verified": False,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Run07 results to: {OUT_JSON}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
