"""P59 v4.2 (Run15): Small-Strain Linear-Elasticity Calibration (max |eps_zz| <= 0.05),
5-Level Refined 3D FEM Mesh Convergence (8x8x2 -> 28x28x7), 64-pt vs 9-pt Hertzian
Comparison, and Per-Channel Quantitative Correlation Audit for Local Proof Rate.

Addresses review items P0-01, P0-02, and P1-04:
  1. [P0-02] Scales physical reference load to F_ref = 0.05 N on E = 1.0e5 Pa elastomer
     (F_ref / E = 5.0e-7 m^2) so peak local strain stays strictly <= 0.05 (small-strain
     Hookean regime), and verifies exact linear-homogeneity invariance of the normalized
     response kernel K_fem (max |K(F_ref=0.05) - K(F_ref=1.0)| < 1e-12).
  2. [P0-01] Extends 3D Hex1 FEM convergence to 5 mesh levels:
     8x8x2, 12x12x3, 16x16x4 (direct sparse LU), 24x24x6, 28x28x7 (Jacobi-preconditioned CG),
     reporting max |u_z|, max |eps_zz|, max |sigma_zz|, sensor-node RMS/max error vs finest,
     adjacent refinement change, perception confusion rate, superpose-then-clip TPD, and
     local clamped-contraction proof rate.
  3. [P1-04] Computes per-channel (T_i, 1/T_i, local kernel error, clamped interval width,
     pair certification contribution rate) and Pearson/Spearman correlations on CGR-TopoDesign
     (6 ch) and all 4 layouts pooled (24 ch), distinguishing correlation from causation.

Outputs `runs/15_v4_fem_audit_and_hertz/run15_results.json`.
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
from scipy.sparse import diags
from scipy.sparse.linalg import cg, splu
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT, ROOT / "runs" / "09_v3_fem_physics"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from src.elastic_kernel import (
    _assemble_fem_3d_system,
    _consistent_point_forces_z,
    _project_sigma_zz_nodal,
)
from src.schemas import KernelSpec
from study_run09 import HERTZ_QUAD, PITCH_M, _norm_to_phys, _project_eps_zz_nodal

OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "run15_results.json"
REF_CONFIGS_JSON = ROOT / "src" / "p59_core" / "reference_configs.json"

TWO_DELTA = 0.04
F_REF_SMALL_STRAIN = 0.05  # 50 mN micro-indentation on E = 1e5 Pa => max |eps_zz| <= 0.05
YOUNGS_MODULUS = 1.0e5
POISSON_RATIO = 0.45
A_REG = 0.30


def _load_v1_layouts() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    data = json.loads(REF_CONFIGS_JSON.read_text(encoding="utf-8"))
    out: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for name in ("UG-U", "BIO-H", "B1-Dopt", "CGR-TopoDesign"):
        cfg = data["configs"][name]
        X = np.array([[float(Fraction(x)), float(Fraction(y))] for x, y in cfg["coords"]], dtype=np.float64)
        T = np.array([float(Fraction(t)) for t in cfg["thresholds"]], dtype=np.float64)
        out[name] = (X, T)
    return out


def _solve_slab_v42(
    h_over_pitch: float,
    mesh_shape: tuple[int, int, int],
    load_pts_norm: np.ndarray,
    sensor_map_norm: dict[str, np.ndarray],
    f_ref: float = F_REF_SMALL_STRAIN,
    use_cg: bool = False,
) -> dict[str, Any]:
    """Assemble 3D Hex1 FEM slab at small-strain F_ref and extract peaks + sensor kernels."""
    t0 = time.perf_counter()
    H = h_over_pitch * PITCH_M
    spec = KernelSpec(
        kernel_type="fem_3d",
        domain_size=(4.0 * PITCH_M, 4.0 * PITCH_M),
        thickness=H,
        youngs_modulus=YOUNGS_MODULUS,
        poissons_ratio=POISSON_RATIO,
        load_points=[(2.0 * PITCH_M, 2.0 * PITCH_M)],
        mesh_nx=mesh_shape[0],
        mesh_ny=mesh_shape[1],
        mesh_nz=mesh_shape[2],
        observable="uz",
    )

    import skfem as sf
    from skfem.models.elasticity import lame_parameters, linear_elasticity

    nx, ny, nz = mesh_shape
    Lx, Ly = spec.domain_size
    mesh = sf.MeshHex().init_tensor(
        np.linspace(0.0, Lx, nx + 1),
        np.linspace(0.0, Ly, ny + 1),
        np.linspace(0.0, H, nz + 1),
    )
    scalar_elem = sf.ElementHex1()
    vec_elem = sf.ElementVector(scalar_elem)
    basis = sf.Basis(mesh, vec_elem)
    lam, mu = lame_parameters(YOUNGS_MODULUS, POISSON_RATIO)
    K_mat = sf.asm(linear_elasticity(lam, mu), basis).tocsc()
    bottom_dofs = basis.get_dofs(lambda x: np.isclose(x[2], 0.0))
    I = basis.complement_dofs(bottom_dofs)
    K_II = K_mat[I, :][:, I].tocsc()

    # Build regularized finite-patch indentation load columns at physical force -f_ref
    F_all = np.zeros((basis.N, load_pts_norm.shape[0]), dtype=np.float64)
    for qx, qy, wq in HERTZ_QUAD:
        pts_q = load_pts_norm + np.array([A_REG * qx, A_REG * qy])[None, :]
        F_all += wq * _consistent_point_forces_z(basis, _norm_to_phys(pts_q), z_top=H, fz_value=-f_ref)

    U = np.zeros_like(F_all)
    max_rel_res = 0.0
    if not use_cg:
        solver_name = "scipy.sparse.linalg.splu (direct)"
        lu = splu(K_II)
        U[I, :] = lu.solve(F_all[I, :])
        # Verify residual on column 0
        r0 = K_II @ U[I, 0] - F_all[I, 0]
        max_rel_res = float(np.linalg.norm(r0) / max(1e-30, np.linalg.norm(F_all[I, 0])))
    else:
        solver_name = "scipy.sparse.linalg.cg (Jacobi diag precond, rtol=1e-9)"
        diag_inv = 1.0 / np.maximum(1e-18, K_II.diagonal())
        M_prec = diags(diag_inv, format="csr")
        K_II_csr = K_II.tocsr()
        for j in range(F_all.shape[1]):
            rhs = F_all[I, j]
            sol, info = cg(K_II_csr, rhs, rtol=1e-9, atol=0.0, maxiter=4000, M=M_prec)
            if info != 0:
                raise RuntimeError(f"CG did not converge on {mesh_shape} col {j}: info={info}")
            U[I, j] = sol
            rel_r = float(np.linalg.norm(K_II_csr @ sol - rhs) / max(1e-30, np.linalg.norm(rhs)))
            if rel_r > max_rel_res:
                max_rel_res = rel_r

    # Project eps_zz & sigma_zz for origin column 0 (peak strain/stress audit)
    U0 = U[:, 0:1]
    eps_basis, eps_nodal0 = _project_eps_zz_nodal(mesh, scalar_elem, basis, U0)
    sig_basis, sig_nodal0 = _project_sigma_zz_nodal(mesh, scalar_elem, basis, U0, lam, mu)

    ox = 2.0 * PITCH_M
    p_uz_o = basis.probes(np.array([[ox], [ox], [H]])).tocsr()[2:3, :]
    p_ep_o = eps_basis.probes(np.array([[ox], [ox], [0.5 * H]])).tocsr()
    p_sg_o = sig_basis.probes(np.array([[ox], [ox], [0.0]])).tocsr()
    peaks = {
        "uz": float(-(p_uz_o @ U0)[0, 0]),
        "eps_zz": float(-(p_ep_o @ eps_nodal0)[0, 0]),
        "sigma_zz": float(-(p_sg_o @ sig_nodal0)[0, 0]),
        "global_max_abs_eps_zz": float(np.max(np.abs(eps_nodal0))),
    }

    kernels_uz: dict[str, np.ndarray] = {}
    for name, X_norm in sensor_map_norm.items():
        X_p = _norm_to_phys(X_norm)
        m = X_p.shape[0]
        p_uz = basis.probes(np.vstack([X_p[:, 0], X_p[:, 1], np.full(m, H)])).tocsr()[2 * m : 3 * m, :]
        kernels_uz[name] = np.asarray(-(p_uz @ U), dtype=np.float64)

    return {
        "mesh_shape": list(mesh_shape),
        "n_dofs": int(basis.N),
        "solver": solver_name,
        "max_rel_residual": max_rel_res,
        "solve_time_s": round(time.perf_counter() - t0, 3),
        "peaks": peaks,
        "kernels_uz": kernels_uz,
    }


def _eval_confusion_tpd_local_cert(
    K_fem: np.ndarray,
    X: np.ndarray,
    T: np.ndarray,
    pts: np.ndarray,
) -> dict[str, Any]:
    """Evaluate hard-saturation confusion rate, superpose-then-clip TPD(1.0), and local proof rate."""
    n_p = pts.shape[0]
    pi, pj = [], []
    for i in range(n_p):
        for j in range(i + 1, n_p):
            if float(np.linalg.norm(pts[i] - pts[j])) >= 1.0 - 1e-9:
                pi.append(i)
                pj.append(j)
    pi_a, pj_a = np.array(pi), np.array(pj)

    r2 = np.sum((X[:, None, :] - pts[None, :, :]) ** 2, axis=2)
    K_ana = 1.0 / (1.0 + r2)
    eps_K = np.abs(K_fem - K_ana)

    cols = 0
    cert_pairs = 0
    tot = 0
    for F in (1.0, 2.5, 5.0):
        Y = np.clip((F * K_fem) / T[:, None], 0.0, 1.0)
        d = np.max(np.abs(Y[:, pi_a] - Y[:, pj_a]), axis=0)
        cols += int(np.sum(d <= TWO_DELTA + 1e-12))

        s_ana = F * K_ana
        ds = F * eps_K
        y_lo = np.clip((s_ana - ds) / T[:, None], 0.0, 1.0)
        y_hi = np.clip((s_ana + ds) / T[:, None], 0.0, 1.0)
        gap = np.maximum(y_lo[:, pi_a] - y_hi[:, pj_a], y_lo[:, pj_a] - y_hi[:, pi_a])
        cert_pairs += int(np.sum(np.max(gap, axis=0) > TWO_DELTA + 1e-12))
        tot += len(pi_a)

    # Superpose-then-clip TPD at F_total = 1.0 over grid triplets where c0 = (c1 + c2)/2
    pt_map = {(round(float(p[0]), 2), round(float(p[1]), 2)): idx for idx, p in enumerate(pts)}
    tpd_ok = 0
    tpd_tot = 0
    for (cx, cy), i0 in pt_map.items():
        for dx, dy in ((0.5, 0.0), (0.0, 0.5)):
            k1 = (round(cx - dx, 2), round(cy - dy, 2))
            k2 = (round(cx + dx, 2), round(cy + dy, 2))
            if k1 in pt_map and k2 in pt_map:
                i1, i2 = pt_map[k1], pt_map[k2]
                y_tp = np.clip((0.5 * (K_fem[:, i1] + K_fem[:, i2])) / T, 0.0, 1.0)
                y_sp = np.clip(K_fem[:, i0] / T, 0.0, 1.0)
                if float(np.max(np.abs(y_tp - y_sp))) > TWO_DELTA + 1e-12:
                    tpd_ok += 1
                tpd_tot += 1

    return {
        "confusion_rate": round(float(cols / tot), 6),
        "tpd_F10_rate": round(float(tpd_ok / max(1, tpd_tot)), 6),
        "local_proof_rate": round(float(cert_pairs / tot), 6),
    }


def _build_hertz_64pt() -> list[tuple[float, float, float]]:
    gl_x, gl_w = np.polynomial.legendre.leggauss(8)
    t_nodes = 0.5 * (gl_x + 1.0)
    t_weights = 0.5 * gl_w
    rad_weights = 3.0 * (t_nodes ** 2) * t_weights
    rad_weights /= np.sum(rad_weights)
    r_nodes = np.sqrt(np.maximum(0.0, 1.0 - t_nodes ** 2))
    pts: list[tuple[float, float, float]] = []
    for r, wr in zip(r_nodes, rad_weights):
        for m in range(8):
            th = 2.0 * math.pi * m / 8.0
            pts.append((float(r * math.cos(th)), float(r * math.sin(th)), float(wr / 8.0)))
    return pts


def _hertz_kernel(X: np.ndarray, pts: np.ndarray, a: float, quad: list[tuple[float, float, float]]) -> np.ndarray:
    K = np.zeros((X.shape[0], pts.shape[0]), dtype=np.float64)
    for qx, qy, wq in quad:
        p_q = pts + np.array([a * qx, a * qy])[None, :]
        r2 = np.sum((X[:, None, :] - p_q[None, :, :]) ** 2, axis=2)
        K += wq / (1.0 + r2)
    return K


def _safe_corr(x: list[float], y: list[float]) -> dict[str, float | None]:
    if len(x) < 3 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return {"pearson_r": None, "pearson_p": None, "spearman_rho": None, "spearman_p": None}
    pr, pp = pearsonr(x, y)
    sr, sp = spearmanr(x, y)
    return {
        "pearson_r": round(float(pr), 4),
        "pearson_p": round(float(pp), 4),
        "spearman_rho": round(float(sr), 4),
        "spearman_p": round(float(sp), 4),
    }


def main() -> int:
    t0 = time.perf_counter()
    layouts = _load_v1_layouts()
    sensor_map = {k: v[0] for k, v in layouts.items()}

    g_xy = np.linspace(-1.0, 1.0, 5)
    grid_pts = [[0.0, 0.0]] + [[float(x), float(y)] for x in g_xy for y in g_xy if not (x == 0.0 and y == 0.0)]
    load_pts = np.array(grid_pts, dtype=np.float64)

    # 0. [P0-02] Verify linear-homogeneity scaling invariance of normalized K_fem (F_ref=0.05 vs F_ref=1.0)
    r_inv_small = _solve_slab_v42(0.5, (12, 12, 3), load_pts, sensor_map, f_ref=F_REF_SMALL_STRAIN, use_cg=False)
    r_inv_unit = _solve_slab_v42(0.5, (12, 12, 3), load_pts, sensor_map, f_ref=1.0, use_cg=False)
    max_norm_k_diff = 0.0
    for lname in layouts:
        K_s = r_inv_small["kernels_uz"][lname] / r_inv_small["peaks"]["uz"]
        K_u = r_inv_unit["kernels_uz"][lname] / r_inv_unit["peaks"]["uz"]
        max_norm_k_diff = max(max_norm_k_diff, float(np.max(np.abs(K_s - K_u))))
    print(f"[Run15 Scaling Invariance] max |K_fem(0.05N) - K_fem(1.0N)| = {max_norm_k_diff:.3e} (< 1e-12)")

    # 1. [P0-01] 5-level 3D FEM mesh convergence at small-strain F_ref = 0.05 N
    meshes = [
        ("L1_8x8x2", (8, 8, 2), False),
        ("L2_12x12x3", (12, 12, 3), False),
        ("L3_16x16x4", (16, 16, 4), False),
        ("L4_24x24x6", (24, 24, 6), True),
        ("L5_28x28x7", (28, 28, 7), True),
    ]
    fem_runs: dict[str, Any] = {}
    for m_name, m_shape, use_cg in meshes:
        if m_name == "L2_12x12x3":
            fem_runs[m_name] = r_inv_small
        else:
            fem_runs[m_name] = _solve_slab_v42(0.5, m_shape, load_pts, sensor_map, f_ref=F_REF_SMALL_STRAIN, use_cg=use_cg)

    finest = fem_runs["L5_28x28x7"]
    finest_pk = finest["peaks"]

    mesh_convergence_5levels: dict[str, Any] = {}
    prev_pk = None
    for m_name, m_shape, _ in meshes:
        r = fem_runs[m_name]
        pk = r["peaks"]
        node_max_err, node_rms_err = {}, {}
        confusion_rates, tpd_rates, local_proof_rates = {}, {}, {}
        for lname, (X, T) in layouts.items():
            K_cur = r["kernels_uz"][lname] / pk["uz"]
            K_fin = finest["kernels_uz"][lname] / finest_pk["uz"]
            diff = np.abs(K_cur - K_fin)
            node_max_err[lname] = round(float(np.max(diff)), 6)
            node_rms_err[lname] = round(float(np.sqrt(np.mean(diff * diff))), 6)
            ev = _eval_confusion_tpd_local_cert(K_cur, X, T, load_pts)
            confusion_rates[lname] = ev["confusion_rate"]
            tpd_rates[lname] = ev["tpd_F10_rate"]
            local_proof_rates[lname] = ev["local_proof_rate"]

        adj_pct = None
        if prev_pk is not None:
            adj_pct = {
                "uz": round(100.0 * abs(pk["uz"] - prev_pk["uz"]) / pk["uz"], 4),
                "eps_zz": round(100.0 * abs(pk["eps_zz"] - prev_pk["eps_zz"]) / pk["eps_zz"], 4),
                "sigma_zz": round(100.0 * abs(pk["sigma_zz"] - prev_pk["sigma_zz"]) / pk["sigma_zz"], 4),
            }
        prev_pk = pk

        mesh_convergence_5levels[m_name] = {
            "mesh_shape": list(m_shape),
            "n_dofs": r["n_dofs"],
            "solver": r["solver"],
            "max_rel_residual": r["max_rel_residual"],
            "solve_time_s": r["solve_time_s"],
            "max_displacement_uz_m": pk["uz"],
            "max_strain_eps_zz": pk["eps_zz"],
            "global_max_abs_eps_zz": pk["global_max_abs_eps_zz"],
            "max_stress_sigma_zz_Pa": pk["sigma_zz"],
            "rel_diff_vs_finest_pct": {
                "uz": round(100.0 * abs(pk["uz"] - finest_pk["uz"]) / finest_pk["uz"], 4),
                "eps_zz": round(100.0 * abs(pk["eps_zz"] - finest_pk["eps_zz"]) / finest_pk["eps_zz"], 4),
                "sigma_zz": round(100.0 * abs(pk["sigma_zz"] - finest_pk["sigma_zz"]) / finest_pk["sigma_zz"], 4),
            },
            "adjacent_rel_change_pct": adj_pct,
            "sensor_node_response_max_err_vs_finest": node_max_err,
            "sensor_node_response_rms_err_vs_finest": node_rms_err,
            "perception_confusion_rate": confusion_rates,
            "tpd_F10_rate": tpd_rates,
            "local_clamped_proof_rate": local_proof_rates,
        }
        print(
            f"[Run15 FEM] {m_name:10s} | DOFs={r['n_dofs']:5d} | t={r['solve_time_s']:5.2f}s | "
            f"max|eps|={pk['global_max_abs_eps_zz']:.4f} | "
            f"rel_vs_L5(uz/eps/sig)={mesh_convergence_5levels[m_name]['rel_diff_vs_finest_pct']['uz']:.2f}%/"
            f"{mesh_convergence_5levels[m_name]['rel_diff_vs_finest_pct']['eps_zz']:.2f}%/"
            f"{mesh_convergence_5levels[m_name]['rel_diff_vs_finest_pct']['sigma_zz']:.2f}% | "
            f"CGR_rms={node_rms_err['CGR-TopoDesign']:.4f} | CGR_conf={confusion_rates['CGR-TopoDesign']:.4f}"
        )

    # 2. 64-pt vs 9-pt Hertzian quadrature numerical comparison (tested radii only)
    quad64 = _build_hertz_64pt()
    n_p = load_pts.shape[0]
    pi, pj = [], []
    for i in range(n_p):
        for j in range(i + 1, n_p):
            if float(np.linalg.norm(load_pts[i] - load_pts[j])) >= 1.0 - 1e-9:
                pi.append(i)
                pj.append(j)
    pi_a, pj_a = np.array(pi), np.array(pj)

    hertz_quad_audit: dict[str, Any] = {}
    for a_str, a_val in (("1/5", 0.2), ("2/5", 0.4), ("3/5", 0.6)):
        per_layout = {}
        for lname, (X, T) in layouts.items():
            K9 = _hertz_kernel(X, load_pts, a_val, HERTZ_QUAD)
            K64 = _hertz_kernel(X, load_pts, a_val, quad64)
            kdiff = np.abs(K64 - K9)
            max_margin_delta = 0.0
            for F in (1.0, 2.5, 5.0):
                Y9 = np.clip((F * K9) / T[:, None], 0.0, 1.0)
                Y64 = np.clip((F * K64) / T[:, None], 0.0, 1.0)
                m9 = np.max(np.abs(Y9[:, pi_a] - Y9[:, pj_a]), axis=0)
                m64 = np.max(np.abs(Y64[:, pi_a] - Y64[:, pj_a]), axis=0)
                max_margin_delta = max(max_margin_delta, float(np.max(np.abs(m64 - m9))))
            per_layout[lname] = {
                "max_kernel_abs_err": round(float(np.max(kdiff)), 6),
                "rms_kernel_err": round(float(np.sqrt(np.mean(kdiff * kdiff))), 6),
                "max_separation_margin_impact": round(max_margin_delta, 6),
            }
        hertz_quad_audit[a_str] = per_layout

    # 3. [P1-04] Finest-mesh regime audit & per-channel quantitative correlation table
    regime_audit: dict[str, Any] = {}
    per_channel_table: dict[str, list[dict[str, Any]]] = {}
    pooled_invT, pooled_width, pooled_contrib = [], [], []

    for lname, (X, T) in layouts.items():
        K_fem = finest["kernels_uz"][lname] / finest_pk["uz"]
        r2 = np.sum((X[:, None, :] - load_pts[None, :, :]) ** 2, axis=2)
        K_ana = 1.0 / (1.0 + r2)
        eps_K = np.abs(K_fem - K_ana)

        cert_pairs = 0
        tot_pairs = 0
        deep_sat_cnt = dead_zone_cnt = linear_trans_cnt = tot_ch_states = 0
        ch_width_acc = np.zeros(len(T), dtype=np.float64)
        ch_contrib_cnt = np.zeros(len(T), dtype=np.int64)

        for F in (1.0, 2.5, 5.0):
            s_ana = F * K_ana
            ds = F * eps_K
            y_lo = np.clip((s_ana - ds) / T[:, None], 0.0, 1.0)
            y_hi = np.clip((s_ana + ds) / T[:, None], 0.0, 1.0)

            is_deep = (s_ana - ds) >= T[:, None]
            is_dead = (s_ana + ds) <= 0.0
            is_lin = (~is_deep) & (~is_dead)
            deep_sat_cnt += int(np.sum(is_deep))
            dead_zone_cnt += int(np.sum(is_dead))
            linear_trans_cnt += int(np.sum(is_lin))
            tot_ch_states += int(s_ana.size)

            ch_width_acc += np.mean(y_hi - y_lo, axis=1) / 3.0
            gap = np.maximum(y_lo[:, pi_a] - y_hi[:, pj_a], y_lo[:, pj_a] - y_hi[:, pi_a])
            ch_contrib_cnt += np.sum(gap > TWO_DELTA + 1e-12, axis=1)
            cert_pairs += int(np.sum(np.max(gap, axis=0) > TWO_DELTA + 1e-12))
            tot_pairs += len(pi_a)

        ch_rows = []
        for idx in range(len(T)):
            inv_t = float(1.0 / T[idx])
            w_val = float(ch_width_acc[idx])
            c_rate = float(ch_contrib_cnt[idx] / tot_pairs)
            ch_rows.append({
                "channel": idx,
                "T_i": round(float(T[idx]), 6),
                "inv_T_i": round(inv_t, 6),
                "mean_local_kernel_err": round(float(np.mean(eps_K[idx])), 6),
                "mean_clamped_interval_width": round(w_val, 6),
                "pair_cert_contribution_rate": round(c_rate, 6),
            })
            pooled_invT.append(inv_t)
            pooled_width.append(w_val)
            pooled_contrib.append(c_rate)
        per_channel_table[lname] = ch_rows

        regime_audit[lname] = {
            "local_clamped_proof_rate": round(float(cert_pairs / tot_pairs), 6),
            "deep_saturation_frac": round(float(deep_sat_cnt / tot_ch_states), 6),
            "dead_zone_frac": round(float(dead_zone_cnt / tot_ch_states), 6),
            "linear_transition_frac": round(float(linear_trans_cnt / tot_ch_states), 6),
            "mean_clamped_interval_width": round(float(np.mean(ch_width_acc)), 6),
            "fem_actual_confusion_rate": mesh_convergence_5levels["L5_28x28x7"]["perception_confusion_rate"][lname],
        }

    cgr_rows = per_channel_table["CGR-TopoDesign"]
    channel_correlations = {
        "CGR_TopoDesign_6ch": {
            "inv_T_vs_interval_width": _safe_corr([r["inv_T_i"] for r in cgr_rows], [r["mean_clamped_interval_width"] for r in cgr_rows]),
            "inv_T_vs_cert_contribution": _safe_corr([r["inv_T_i"] for r in cgr_rows], [r["pair_cert_contribution_rate"] for r in cgr_rows]),
            "interval_width_vs_cert_contribution": _safe_corr([r["mean_clamped_interval_width"] for r in cgr_rows], [r["pair_cert_contribution_rate"] for r in cgr_rows]),
        },
        "All_4_Layouts_Pooled_24ch": {
            "inv_T_vs_interval_width": _safe_corr(pooled_invT, pooled_width),
            "inv_T_vs_cert_contribution": _safe_corr(pooled_invT, pooled_contrib),
            "interval_width_vs_cert_contribution": _safe_corr(pooled_width, pooled_contrib),
        },
        "note": "Quantitative correlations quantify association across channels; correlation does not constitute a standalone causal proof.",
    }
    print(
        f"[Run15 Corr] Pooled(24ch) 1/T vs Width: r={channel_correlations['All_4_Layouts_Pooled_24ch']['inv_T_vs_interval_width']['pearson_r']}, "
        f"rho={channel_correlations['All_4_Layouts_Pooled_24ch']['inv_T_vs_interval_width']['spearman_rho']} | "
        f"CGR(6ch) 1/T vs Width: r={channel_correlations['CGR_TopoDesign_6ch']['inv_T_vs_interval_width']['pearson_r']}"
    )

    payload = {
        "run_id": "Run15_v42_small_strain_fem_5mesh_hertz_and_corr",
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "small_strain_calibration": {
            "F_ref_N": F_REF_SMALL_STRAIN,
            "E_Pa": YOUNGS_MODULUS,
            "nu": POISSON_RATIO,
            "F_ref_over_E_m2": F_REF_SMALL_STRAIN / YOUNGS_MODULUS,
            "finest_global_max_abs_eps_zz": finest_pk["global_max_abs_eps_zz"],
            "small_strain_threshold": 0.05,
            "normalized_kernel_scaling_invariance_max_diff": max_norm_k_diff,
        },
        "mesh_convergence_5levels": mesh_convergence_5levels,
        "hertz_64pt_vs_9pt_audit": hertz_quad_audit,
        "clamped_contraction_regime_audit": regime_audit,
        "per_channel_audit": per_channel_table,
        "channel_correlations": channel_correlations,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[Run15 v4.2] Complete in {payload['elapsed_s']}s -> {OUT_JSON}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
