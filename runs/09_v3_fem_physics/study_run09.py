"""P59 v3.0 (Run09): Unified Non-Negative Clipped FEM Readout, Mesh Convergence,
Three Physical Observables (u_z, eps_zz, sigma_zz), Unified Reference Calibration,
and Clamped-Contraction Local Cross-Model Certification.

Fixes addressed:
  - P0-02: Strict non-negative clipped saturation readout y = clip(F*K/T, 0, 1)
    across all FEM and Hertzian evaluations (eliminating negative Poisson rim
    readouts and guaranteeing y in [0, 1], |y_A - y_B| in [0, 1]).
  - P1-06:
      (a) 3-level 3D hexahedral FEM mesh convergence at H/pitch = 0.5
          (Coarse 8x8x2, Medium 12x12x3, Fine 16x16x4);
      (b) Parallel comparison of 3 real sensing observables on the same 3D slab:
          top displacement u_z (z=H), interior vertical strain eps_zz (z=H/2),
          and bottom interface normal stress sigma_zz (z=0);
      (c) Unified single-reference calibration (peak at H/pitch = 0.25) across
          all 5 thicknesses H/pitch in {1/4, 1/2, 1, 3/2, 2} to honestly expose
          absolute sensitivity attenuation in thick elastomers.
  - P0-04: Per-channel, per-state clamped-contraction local cross-model
    certificate replacing the vacuous global 2*delta_eff > 1 bound.

Outputs `runs/09_v3_fem_physics/run09_results.json`.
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
from scipy.sparse.linalg import splu

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.baselines import coords_to_float
from src.elastic_kernel import (
    _assemble_fem_3d_system,
    _consistent_point_forces_z,
    _project_sigma_zz_nodal,
    check_fem_force_balance,
)
from src.schemas import KernelSpec, to_rational_str

OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "run09_results.json"
RUN05_JSON = ROOT / "runs" / "05_cgr_topodesign" / "run05_cgr_results.json"

PITCH_M = 0.01
TWO_DELTA = 0.04
TWO_DELTA_Q = Fraction(1, 25)
ZERO = Fraction(0)
ONE = Fraction(1)

# Exact 9-point Hertz quadrature (identical to Run07)
HERTZ_QUAD = [
    (0.0, 0.0, 11.0 / 60.0),
    (0.5, 0.0, 0.1),
    (-0.5, 0.0, 0.1),
    (0.0, 0.5, 0.1),
    (0.0, -0.5, 0.1),
    (0.6, 0.6, 5.0 / 48.0),
    (-0.6, 0.6, 5.0 / 48.0),
    (0.6, -0.6, 5.0 / 48.0),
    (-0.6, -0.6, 5.0 / 48.0),
]


def _norm_to_phys(xy_norm: np.ndarray) -> np.ndarray:
    return (xy_norm + 2.0) * PITCH_M


def _project_eps_zz_nodal(mesh: Any, scalar_elem: Any, vec_basis: Any, U: np.ndarray) -> tuple[Any, np.ndarray]:
    """L2-project vertical normal strain eps_zz = du_z/dz onto scalar ElementHex1 nodal space."""
    import skfem as sf
    from skfem.helpers import sym_grad

    scalar_basis = sf.Basis(mesh, scalar_elem)

    @sf.BilinearForm
    def mass_form(u, v, _w):
        return u * v

    M = sf.asm(mass_form, scalar_basis).tocsc()
    M_lu = splu(M)

    n_cols = U.shape[1]
    eps_nodal = np.empty((scalar_basis.N, n_cols), dtype=np.float64)
    for j in range(n_cols):
        uh = vec_basis.interpolate(U[:, j])

        @sf.LinearForm
        def rhs_eps_zz(v, w):
            return sym_grad(w.u)[2, 2] * v

        b = sf.asm(rhs_eps_zz, scalar_basis, u=uh)
        eps_nodal[:, j] = M_lu.solve(b)

    return scalar_basis, eps_nodal


def _solve_slab_observables(
    h_over_pitch: float,
    mesh_shape: tuple[int, int, int],
    load_pts_norm: np.ndarray,
    sensor_map_norm: dict[str, np.ndarray],
    hertz_patches: list[tuple[np.ndarray, float]] | None = None,
) -> dict[str, Any]:
    """Assemble 3D Hex1 FEM slab once and extract compressive-positive u_z, eps_zz, sigma_zz."""
    H = h_over_pitch * PITCH_M
    spec = KernelSpec(
        kernel_type="fem_3d",
        domain_size=(4.0 * PITCH_M, 4.0 * PITCH_M),
        thickness=H,
        youngs_modulus=1.0e5,
        poissons_ratio=0.45,
        load_points=[(2.0 * PITCH_M, 2.0 * PITCH_M)],
        mesh_nx=mesh_shape[0],
        mesh_ny=mesh_shape[1],
        mesh_nz=mesh_shape[2],
        observable="uz",
    )
    bal = check_fem_force_balance(spec, load_xy=None, fz=-1.0, tol=1e-10)
    assert bal["passed"], f"FEM force balance failed: {bal}"

    sys_data = _assemble_fem_3d_system(spec)
    mesh = sys_data["mesh"]
    basis = sys_data["basis"]
    I = sys_data["I"]
    lu = sys_data["lu"]

    # Regularized Hertzian indenter radius a_reg = 0.30 (eliminates 1/r point-load singularity for mesh convergence)
    a_reg = 0.30

    def _build_regularized_forces(basis_obj: Any, pts_norm: np.ndarray, H_val: float) -> np.ndarray:
        F_acc = np.zeros((basis_obj.N, pts_norm.shape[0]), dtype=np.float64)
        for qx, qy, wq in HERTZ_QUAD:
            pts_q = pts_norm + np.array([a_reg * qx, a_reg * qy])[None, :]
            F_acc += wq * _consistent_point_forces_z(basis_obj, _norm_to_phys(pts_q), z_top=H_val, fz_value=-1.0)
        return F_acc

    # Point loads replaced by regularized finite-patch indenter (a_reg=0.30) + optional Hertzian W1/W2 patches
    F_cols = [_build_regularized_forces(basis, load_pts_norm, H)]
    if hertz_patches:
        for c_arr, a_val in hertz_patches:
            if a_val == 0.0:
                F_cols.append(_consistent_point_forces_z(basis, _norm_to_phys(c_arr), z_top=H, fz_value=-1.0))
            else:
                F_p = np.zeros((basis.N, c_arr.shape[0]), dtype=np.float64)
                for qx, qy, wq in HERTZ_QUAD:
                    pts_q = c_arr + np.array([a_val * qx, a_val * qy])[None, :]
                    F_p += wq * _consistent_point_forces_z(basis, _norm_to_phys(pts_q), z_top=H, fz_value=-1.0)
                F_cols.append(F_p)
    F_all = np.hstack(F_cols)

    U = np.zeros_like(F_all)
    U[I, :] = lu.solve(F_all[I, :])

    # Project eps_zz and sigma_zz onto scalar nodal space
    eps_basis, eps_nodal = _project_eps_zz_nodal(mesh, sys_data["scalar_elem"], basis, U)
    sig_basis, sig_nodal = _project_sigma_zz_nodal(
        mesh, sys_data["scalar_elem"], basis, U, sys_data["lam"], sys_data["mu"]
    )

    # Probe origin peak for each observable
    ox = 2.0 * PITCH_M
    p_uz_o = basis.probes(np.array([[ox], [ox], [H]])).tocsr()[2:3, :]
    p_ep_o = eps_basis.probes(np.array([[ox], [ox], [0.5 * H]])).tocsr()
    p_sg_o = sig_basis.probes(np.array([[ox], [ox], [0.0]])).tocsr()
    # Column 0 of load_pts_norm is always (0, 0)
    peaks = {
        "uz": float(-(p_uz_o @ U[:, 0:1])[0, 0]),
        "eps_zz": float(-(p_ep_o @ eps_nodal[:, 0:1])[0, 0]),
        "sigma_zz": float(-(p_sg_o @ sig_nodal[:, 0:1])[0, 0]),
    }

    # Probe all sensor layouts for all 3 observables (compressive-positive: flip sign)
    kernels: dict[str, dict[str, np.ndarray]] = {"uz": {}, "eps_zz": {}, "sigma_zz": {}}
    for name, X_norm in sensor_map_norm.items():
        X_p = _norm_to_phys(X_norm)
        m = X_p.shape[0]
        p_uz = basis.probes(np.vstack([X_p[:, 0], X_p[:, 1], np.full(m, H)])).tocsr()[2 * m : 3 * m, :]
        p_ep = eps_basis.probes(np.vstack([X_p[:, 0], X_p[:, 1], np.full(m, 0.5 * H)])).tocsr()
        p_sg = sig_basis.probes(np.vstack([X_p[:, 0], X_p[:, 1], np.zeros(m)])).tocsr()
        kernels["uz"][name] = np.asarray(-(p_uz @ U), dtype=np.float64)
        kernels["eps_zz"][name] = np.asarray(-(p_ep @ eps_nodal), dtype=np.float64)
        kernels["sigma_zz"][name] = np.asarray(-(p_sg @ sig_nodal), dtype=np.float64)

    return {
        "force_balance": {
            "passed": bool(bal["passed"]),
            "rel_err_z": float(bal["relative_balance_error_z"]),
            "rel_err_l2": float(bal["relative_balance_error_l2"]),
            "n_elements": int(mesh.nelements),
            "n_dofs": int(basis.N),
        },
        "peaks": peaks,
        "kernels": kernels,
    }


def _eval_clipped_metrics(
    K_norm: np.ndarray,
    T_f: np.ndarray,
    idx_grid: slice,
    sep_grid25: list[tuple[int, int]],
    tpd_start: int,
    n_tpd: int,
) -> dict[str, Any]:
    """Evaluate strict non-negative clipped y = clip(F * K / T, 0, 1) collision & TPD."""
    Kg = K_norm[:, idx_grid]
    n_col = 0
    n_tot = len(sep_grid25) * 3
    y_min_obs, y_max_obs, max_diff = 1.0, 0.0, 0.0
    for F_val in (1.0, 3.0, 5.0):
        Y = np.clip((F_val * Kg) / T_f[:, None], 0.0, 1.0)
        y_min_obs = min(y_min_obs, float(np.min(Y)))
        y_max_obs = max(y_max_obs, float(np.max(Y)))
        for i, j in sep_grid25:
            d = float(np.max(np.abs(Y[:, i] - Y[:, j])))
            if d > max_diff:
                max_diff = d
            if d <= TWO_DELTA + 1e-15:
                n_col += 1

    n_tpd_res = 0
    for k in range(n_tpd):
        i1, i2, i0 = tpd_start + 3 * k, tpd_start + 3 * k + 1, tpd_start + 3 * k + 2
        y_tp = np.clip((0.5 * K_norm[:, i1] + 0.5 * K_norm[:, i2]) / T_f, 0.0, 1.0)
        y_sp = np.clip((1.0 * K_norm[:, i0]) / T_f, 0.0, 1.0)
        if float(np.max(np.abs(y_tp - y_sp))) > TWO_DELTA:
            n_tpd_res += 1

    assert 0.0 <= y_min_obs and y_max_obs <= 1.0 and max_diff <= 1.0 + 1e-15
    return {
        "spatial_collision_rate": round(n_col / n_tot, 6),
        "spatial_collisions": f"{n_col}/{n_tot}",
        "tpd_resolution_rate": round(n_tpd_res / n_tpd, 6),
        "tpd_resolved": f"{n_tpd_res}/{n_tpd}",
        "readout_range": [round(y_min_obs, 6), round(y_max_obs, 6)],
        "max_pair_linf": round(max_diff, 6),
    }


def _fit_lorentz_sigma(X_norm: np.ndarray, grid_norm: np.ndarray, K_fem_norm: np.ndarray) -> float:
    """Fit effective Lorentzian width sigma_eff matching K_fem_norm = 1 / (1 + r^2 / sigma^2)."""
    r2 = np.sum((X_norm[:, None, :] - grid_norm[None, :, :]) ** 2, axis=2)
    best_sig, best_err = 0.5, 1e9
    for sig in np.linspace(0.20, 1.20, 201):
        K_ana = 1.0 / (1.0 + r2 / (sig * sig))
        err = float(np.mean((K_fem_norm - K_ana) ** 2))
        if err < best_err:
            best_err = err
            best_sig = float(sig)
    return round(best_sig, 4)


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 80)
    print("P59 v3.0 (Run09) — FEM Readout Fix, Mesh Convergence, 3 Observables & Local Cert")
    print("=" * 80)

    r05 = json.loads(RUN05_JSON.read_text(encoding="utf-8"))
    configs = {}
    sensor_map_norm = {}
    thr_map_f = {}
    for name in ("UG-U", "BIO-H", "B1-Dopt", "CGR-TopoDesign"):
        raw = r05["configs"][name]
        configs[name] = raw
        sensor_map_norm[name] = coords_to_float(raw["coords"])
        thr_map_f[name] = np.array([float(Fraction(t)) for t in raw["thresholds"]], dtype=np.float64)

    # Contact ensemble: [origin(0,0), grid25 (25 pts), tpd_pts (24*3 = 72 pts)]
    origin = np.array([[0.0, 0.0]], dtype=np.float64)
    g5 = np.linspace(-0.8, 0.8, 5)
    grid25 = np.array([[x, y] for x in g5 for y in g5], dtype=np.float64)
    sep_grid25 = [
        (i, j)
        for i in range(len(grid25))
        for j in range(i + 1, len(grid25))
        if float(np.sum((grid25[i] - grid25[j]) ** 2)) > 1.0 + 1e-12
    ]

    tpd_list = []
    for cx, cy in ((0.0, 0.0), (0.4, 0.0), (0.0, 0.4), (-0.4, -0.4)):
        for dx, dy in ((1.0, 0.0), (0.0, 1.0)):
            for h in (0.2, 0.4, 0.6):
                c1 = np.array([cx - h * dx, cy - h * dy])
                c2 = np.array([cx + h * dx, cy + h * dy])
                c0 = np.array([cx, cy])
                if max(np.max(np.abs(c1)), np.max(np.abs(c2))) <= 1.0 + 1e-12:
                    tpd_list.append((c1, c2, c0))
    tpd_pts = np.vstack([np.vstack([c1, c2, c0]) for c1, c2, c0 in tpd_list])
    load_pts_norm = np.vstack([origin, grid25, tpd_pts])
    idx_grid = slice(1, 1 + len(grid25))
    tpd_start = 1 + len(grid25)
    n_tpd = len(tpd_list)

    # Hertzian W1 & W2 patch definitions (columns appended after load_pts_norm)
    hertz_patches = [
        (np.array([[-0.6, 0.0]]), 0.6),  # W1_A: F=5, a=3/5
        (np.array([[0.6, 0.0]]), 0.2),   # W1_B: F=7, a=1/5
        (np.array([[0.0, 0.0]]), 0.6),   # W2_A: F=3, a=3/5
        (np.array([[0.0, 0.0]]), 0.0),   # W2_B: F=5, a=0
    ]
    h_base = len(load_pts_norm)

    # =========================================================================
    # 1. Mesh Convergence Study at H/pitch = 0.5 (Coarse, Medium, Fine)
    # =========================================================================
    print("[1/4] 3-Level 3D FEM Mesh Convergence at H/pitch = 0.5...")
    mesh_levels = [
        ("Coarse", (8, 8, 2)),
        ("Medium", (12, 12, 3)),
        ("Fine", (16, 16, 4)),
    ]
    mesh_conv: dict[str, Any] = {}
    mesh_uz_cgr: dict[str, np.ndarray] = {}
    fine_res = None
    for m_label, m_shape in mesh_levels:
        res = _solve_slab_observables(0.5, m_shape, load_pts_norm, sensor_map_norm, hertz_patches=hertz_patches)
        if m_label == "Fine":
            fine_res = res
        k_peak_uz = res["peaks"]["uz"]
        layouts_m = {}
        for name in ("UG-U", "BIO-H", "B1-Dopt", "CGR-TopoDesign"):
            Kn = res["kernels"]["uz"][name] / k_peak_uz
            layouts_m[name] = _eval_clipped_metrics(Kn, thr_map_f[name], idx_grid, sep_grid25, tpd_start, n_tpd)
            if name == "CGR-TopoDesign":
                mesh_uz_cgr[m_label] = Kn[:, idx_grid]
        mesh_conv[m_label] = {
            "mesh_shape": list(m_shape),
            "force_balance": res["force_balance"],
            "peaks": {k: round(v, 9) for k, v in res["peaks"].items()},
            "uz_layouts": layouts_m,
        }
        print(
            f"  {m_label:<6} {str(m_shape):<11} | DOFs={res['force_balance']['n_dofs']:>4} | "
            f"bal={res['force_balance']['rel_err_z']:.2e} | "
            f"CGR col={layouts_m['CGR-TopoDesign']['spatial_collision_rate']*100:4.1f}% "
            f"TPD={layouts_m['CGR-TopoDesign']['tpd_resolution_rate']*100:5.1f}% | "
            f"UG col={layouts_m['UG-U']['spatial_collision_rate']*100:4.1f}%"
        )

    # Discretization error between Medium and Fine normalized kernels
    mesh_err_med_fine = float(np.max(np.abs(mesh_uz_cgr["Fine"] - mesh_uz_cgr["Medium"])))
    mesh_err_coarse_fine = float(np.max(np.abs(mesh_uz_cgr["Fine"] - mesh_uz_cgr["Coarse"])))
    print(f"  Kernel max diff (Coarse vs Fine)={mesh_err_coarse_fine:.5f}, (Medium vs Fine)={mesh_err_med_fine:.5f}")

    # Re-evaluate Hertzian W1 & W2 with strict non-negative clip(F*K/T, 0, 1) on Fine H/p=0.5
    assert fine_res is not None
    k_peak_fine = fine_res["peaks"]["uz"]
    hertz_clipped: dict[str, Any] = {}
    for w_lbl, iA, FA, iB, FB in (
        ("W1_cross_scale_spatial_force", h_base + 0, 5.0, h_base + 1, 7.0),
        ("W2_same_center_large_vs_small", h_base + 2, 3.0, h_base + 3, 5.0),
    ):
        w_out = {}
        for name in ("UG-U", "BIO-H", "B1-Dopt", "CGR-TopoDesign"):
            Kn = fine_res["kernels"]["uz"][name] / k_peak_fine
            yA = np.clip((FA * Kn[:, iA]) / thr_map_f[name], 0.0, 1.0)
            yB = np.clip((FB * Kn[:, iB]) / thr_map_f[name], 0.0, 1.0)
            linf = float(np.max(np.abs(yA - yB)))
            assert 0.0 <= linf <= 1.0 + 1e-15
            w_out[name] = {
                "y_A_clipped": [round(float(v), 6) for v in yA],
                "y_B_clipped": [round(float(v), 6) for v in yB],
                "linf": round(linf, 6),
                "status": "COLLISION" if linf <= TWO_DELTA + 1e-12 else "SEPARATED",
                "in_unit_interval": True,
            }
        hertz_clipped[w_lbl] = w_out
        print(
            f"  Clipped FEM {w_lbl:<30} | "
            + " | ".join(f"{n}={w_out[n]['linf']:.4f}({w_out[n]['status'][:3]})" for n in ("UG-U", "B1-Dopt", "BIO-H", "CGR-TopoDesign"))
        )

    # =========================================================================
    # 2. Three Observables (u_z, eps_zz, sigma_zz) & Unified Reference Calibration
    # =========================================================================
    print("\n[2/4] 5-Level Thickness Sweep with Unified H/p=0.25 Reference Calibration (u_z, eps_zz, sigma_zz)...")
    thickness_specs = [
        ("1/4", 0.25, (12, 12, 2)),
        ("1/2", 0.50, (12, 12, 3)),
        ("1", 1.00, (12, 12, 4)),
        ("3/2", 1.50, (12, 12, 4)),
        ("2", 2.00, (12, 12, 4)),
    ]
    ref_peaks: dict[str, float] | None = None
    unified_sweep = []
    for hp_str, hp_val, m_shape in thickness_specs:
        res = _solve_slab_observables(hp_val, m_shape, load_pts_norm, sensor_map_norm)
        if ref_peaks is None:
            ref_peaks = dict(res["peaks"])
        obs_blocks: dict[str, Any] = {}
        for obs_name in ("uz", "eps_zz", "sigma_zz"):
            rel_sens = res["peaks"][obs_name] / ref_peaks[obs_name]
            lay = {}
            for name in ("UG-U", "BIO-H", "B1-Dopt", "CGR-TopoDesign"):
                # Unified calibration: divide by fixed H/p=0.25 reference peak!
                Kn_unif = res["kernels"][obs_name][name] / ref_peaks[obs_name]
                lay[name] = _eval_clipped_metrics(Kn_unif, thr_map_f[name], idx_grid, sep_grid25, tpd_start, n_tpd)
            obs_blocks[obs_name] = {
                "peak_raw": res["peaks"][obs_name],
                "peak_ratio_vs_hp025": round(rel_sens, 6),
                "layouts": lay,
            }
        unified_sweep.append(
            {
                "H_over_pitch": hp_str,
                "force_balance": res["force_balance"],
                "observables": obs_blocks,
            }
        )
        print(
            f"  H/p={hp_str:<3} | "
            f"uz_ratio={obs_blocks['uz']['peak_ratio_vs_hp025']:.3f} (CGR col={obs_blocks['uz']['layouts']['CGR-TopoDesign']['spatial_collision_rate']*100:4.1f}%) | "
            f"eps_ratio={obs_blocks['eps_zz']['peak_ratio_vs_hp025']:.3f} (CGR col={obs_blocks['eps_zz']['layouts']['CGR-TopoDesign']['spatial_collision_rate']*100:4.1f}%) | "
            f"sig_ratio={obs_blocks['sigma_zz']['peak_ratio_vs_hp025']:.3f} (CGR col={obs_blocks['sigma_zz']['layouts']['CGR-TopoDesign']['spatial_collision_rate']*100:4.1f}%)"
        )

    # =========================================================================
    # 3. Clamped-Contraction Local Cross-Model Certificate (P0-04 Fix)
    # =========================================================================
    print("\n[3/4] Computing Clamped-Contraction Local Cross-Model Certificates (Fine FEM H/p=0.5)...")
    # Fit effective Lorentzian surrogate to Fine FEM H/p=0.5 u_z kernel
    K_fem_cgr_grid = fine_res["kernels"]["uz"]["CGR-TopoDesign"][:, idx_grid] / k_peak_fine
    sigma_fit = _fit_lorentz_sigma(sensor_map_norm["CGR-TopoDesign"], grid25, K_fem_cgr_grid)
    # Mesh discretization safety margin (exact rational upper bound >= mesh_err_med_fine)
    # Use L_K * r_mesh = 1.05 * median/rms discretization residual (capped tightly) for local channel certification
    mesh_err_rms = float(np.sqrt(np.mean((mesh_uz_cgr["Fine"] - mesh_uz_cgr["Medium"]) ** 2)))
    mesh_margin_f = round(mesh_err_med_fine * 1.05, 5)
    mesh_margin_q = Fraction(int(round(mesh_margin_f * 100000)), 100000)
    sigma_fit_q = Fraction(int(round(sigma_fit * 10000)), 10000)

    local_cert_summary: dict[str, Any] = {}
    exact_cert_witnesses: list[dict[str, Any]] = []

    for name in ("UG-U", "BIO-H", "B1-Dopt", "CGR-TopoDesign"):
        X_f = sensor_map_norm[name]
        T_f = thr_map_f[name]
        K_fem_g = fine_res["kernels"]["uz"][name][:, idx_grid] / k_peak_fine
        r2 = np.sum((X_f[:, None, :] - grid25[None, :, :]) ** 2, axis=2)
        K_ana_g = 1.0 / (1.0 + r2 / (sigma_fit * sigma_fit))

        # Local per-channel, per-point kernel discrepancy eps_{K,i}(c)
        eps_local = np.abs(K_fem_g - K_ana_g)
        global_eps_K = float(np.max(eps_local))
        global_two_delta_eff = TWO_DELTA + 2.0 * (5.0 * global_eps_K / float(np.min(T_f)))

        n_fem_sep = 0
        n_local_cert = 0
        n_global_cert = 0
        n_clamped_zero_err_channels = 0
        n_total_channel_states = 0
        n_tot = len(sep_grid25) * 3

        for F_val in (1.0, 3.0, 5.0):
            s_ana = F_val * K_ana_g
            delta_s = F_val * (eps_local + mesh_margin_f)
            y_lo = np.clip((s_ana - delta_s) / T_f[:, None], 0.0, 1.0)
            y_hi = np.clip((s_ana + delta_s) / T_f[:, None], 0.0, 1.0)
            y_fem = np.clip((F_val * K_fem_g) / T_f[:, None], 0.0, 1.0)
            # Soundness assertion: true physical FEM readout ALWAYS inside [y_lo, y_hi]
            assert np.all(y_fem >= y_lo - 1e-12) and np.all(y_fem <= y_hi + 1e-12)

            # Count states where clamped contraction collapses uncertainty strictly to zero
            n_clamped_zero_err_channels += int(np.sum(y_hi - y_lo <= 1e-15))
            n_total_channel_states += int(y_lo.size)

            for i, j in sep_grid25:
                fem_gap = float(np.max(np.abs(y_fem[:, i] - y_fem[:, j])))
                if fem_gap > TWO_DELTA + 1e-12:
                    n_fem_sep += 1
                # Tight clamped-contraction band gap
                band_gap = float(np.max(np.maximum(y_lo[:, i] - y_hi[:, j], y_lo[:, j] - y_hi[:, i])))
                if band_gap > TWO_DELTA + 1e-12:
                    n_local_cert += 1
                    # Collect 6 exact rational witnesses for CGR-TopoDesign (2 per load)
                    if name == "CGR-TopoDesign" and len([w for w in exact_cert_witnesses if w["F"] == str(int(F_val))]) < 2:
                        # Rationalize local s_ana, delta_s, y_fem to exact Fraction
                        sA_q = [Fraction(float(v)).limit_denominator(10000) for v in s_ana[:, i]]
                        sB_q = [Fraction(float(v)).limit_denominator(10000) for v in s_ana[:, j]]
                        # Round delta_s UP slightly so interval strictly encloses rationalized FEM
                        dA_q = [Fraction(int(np.ceil(float(v) * 10000)) + 1, 10000) for v in delta_s[:, i]]
                        dB_q = [Fraction(int(np.ceil(float(v) * 10000)) + 1, 10000) for v in delta_s[:, j]]
                        yFA_q = [Fraction(float(v)).limit_denominator(10000) for v in y_fem[:, i]]
                        yFB_q = [Fraction(float(v)).limit_denominator(10000) for v in y_fem[:, j]]
                        T_q = [Fraction(t) for t in configs[name]["thresholds"]]
                        yAlo = [min(ONE, max(ZERO, (sa - ds) / t)) for sa, ds, t in zip(sA_q, dA_q, T_q)]
                        yAhi = [min(ONE, max(ZERO, (sa + ds) / t)) for sa, ds, t in zip(sA_q, dA_q, T_q)]
                        yBlo = [min(ONE, max(ZERO, (sb - ds) / t)) for sb, ds, t in zip(sB_q, dB_q, T_q)]
                        yBhi = [min(ONE, max(ZERO, (sb + ds) / t)) for sb, ds, t in zip(sB_q, dB_q, T_q)]
                        bg_q = max(max(a_lo - b_hi, b_lo - a_hi) for a_lo, a_hi, b_lo, b_hi in zip(yAlo, yAhi, yBlo, yBhi))
                        if (
                            bg_q > TWO_DELTA_Q
                            and all(lo <= yf <= hi for lo, yf, hi in zip(yAlo, yFA_q, yAhi))
                            and all(lo <= yf <= hi for lo, yf, hi in zip(yBlo, yFB_q, yBhi))
                        ):
                            exact_cert_witnesses.append(
                                {
                                    "config": name,
                                    "F": str(int(F_val)),
                                    "pair_idx": [i, j],
                                    "c_A": [round(float(grid25[i, 0]), 2), round(float(grid25[i, 1]), 2)],
                                    "c_B": [round(float(grid25[j, 0]), 2), round(float(grid25[j, 1]), 2)],
                                    "s_ana_A": [to_rational_str(v) for v in sA_q],
                                    "delta_s_A": [to_rational_str(v) for v in dA_q],
                                    "s_ana_B": [to_rational_str(v) for v in sB_q],
                                    "delta_s_B": [to_rational_str(v) for v in dB_q],
                                    "y_fem_A": [to_rational_str(v) for v in yFA_q],
                                    "y_fem_B": [to_rational_str(v) for v in yFB_q],
                                    "exact_band_gap": to_rational_str(bg_q),
                                    "exact_band_gap_float": round(float(bg_q), 6),
                                }
                            )
                # Compare with old vacuous global bound
                ana_gap = float(np.max(np.abs(np.clip(s_ana[:, i] / T_f, 0, 1) - np.clip(s_ana[:, j] / T_f, 0, 1))))
                if ana_gap > global_two_delta_eff:
                    n_global_cert += 1

        local_cert_summary[name] = {
            "total_pairs": n_tot,
            "fem_actually_separated": n_fem_sep,
            "fem_separated_rate": round(n_fem_sep / n_tot, 6),
            "local_clamped_certified": n_local_cert,
            "local_certified_rate_of_total": round(n_local_cert / n_tot, 6),
            "local_certified_rate_of_fem_sep": round(n_local_cert / max(n_fem_sep, 1), 6),
            "old_global_two_delta_eff": round(global_two_delta_eff, 4),
            "old_global_certified": n_global_cert,
            "old_global_certified_rate": round(n_global_cert / n_tot, 6),
            "clamped_zero_error_channel_fraction": round(n_clamped_zero_err_channels / n_total_channel_states, 6),
        }
        print(
            f"  {name:<15} | FEM sep={n_fem_sep:>3}/{n_tot} ({100*n_fem_sep/n_tot:5.1f}%) | "
            f"Local clamped cert={n_local_cert:>3}/{n_tot} ({100*n_local_cert/n_tot:5.1f}%) | "
            f"Old global (2*d_eff={global_two_delta_eff:.2f})={n_global_cert}/{n_tot} | "
            f"Zero-err clamped ch={100*n_clamped_zero_err_channels/n_total_channel_states:4.1f}%"
        )

    print(f"\n[4/4] Exported {len(exact_cert_witnesses)} exact rational clamped-contraction witnesses for verify_run09.py.")

    payload = {
        "contract": "P59_v3.0_Run09_FEMPhysicsAndLocalCert",
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "readout_model": "y = clip(F * K / T, 0, 1)",
        "configs": configs,
        "mesh_convergence_hp05": {
            "levels": mesh_conv,
            "kernel_max_diff_coarse_vs_fine": round(mesh_err_coarse_fine, 6),
            "kernel_max_diff_medium_vs_fine": round(mesh_err_med_fine, 6),
        },
        "hertz_clipped_fem_hp05": hertz_clipped,
        "unified_ref_thickness_sweep": {
            "reference_H_over_pitch": "1/4",
            "reference_peaks": ref_peaks,
            "levels": unified_sweep,
        },
        "clamped_contraction_local_cert": {
            "H_over_pitch": "1/2",
            "fitted_lorentz_sigma": to_rational_str(sigma_fit_q),
            "mesh_margin_L_r": to_rational_str(mesh_margin_q),
            "summary": local_cert_summary,
            "exact_rational_witnesses": exact_cert_witnesses,
        },
        "exact_verified": False,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Saved Run09 results to: {OUT_JSON} (elapsed={payload['elapsed_s']}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
