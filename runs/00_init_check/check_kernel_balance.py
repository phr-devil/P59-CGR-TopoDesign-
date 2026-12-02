"""Run00 Task 3.3: Kernel prototype sanity check and 3D FEM force-balance verification."""

from __future__ import annotations

import datetime
import sys
from pathlib import Path

import numpy as np

# Ensure project root is importable when executed directly
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.elastic_kernel import build_kernel_with_metadata, check_fem_force_balance
from src.schemas import KernelSpec


def main() -> None:
    now = datetime.datetime.now().isoformat(timespec="seconds")
    lines: list[str] = [
        "=" * 72,
        "P59 Run00 Elastic Kernel & 3D FEM Force-Balance Conservation Report",
        f"Timestamp: {now}",
        "=" * 72,
    ]

    # 1. Analytical kernels smoke check
    bouss_spec = KernelSpec(
        kernel_type="boussinesq",
        domain_size=(0.04, 0.04),
        thickness=0.005,
        youngs_modulus=1.0e5,
        poissons_ratio=0.45,
        reg_eps=1.0e-3,
        load_grid=(5, 5),
        sensor_grid=(4, 4),
        observable="uz",
    )
    K_bouss, meta_bouss = build_kernel_with_metadata(bouss_spec)

    gauss_spec = KernelSpec(
        kernel_type="gaussian",
        domain_size=(0.04, 0.04),
        thickness=0.005,
        sigma=5.0e-3,
        amplitude=1.0,
        load_grid=(5, 5),
        sensor_grid=(4, 4),
    )
    K_gauss, meta_gauss = build_kernel_with_metadata(gauss_spec)

    # 2. 3D FEM kernels (both uz and sigma_zz)
    fem_uz_spec = KernelSpec(
        kernel_type="fem_3d",
        domain_size=(0.04, 0.04),
        thickness=0.005,
        youngs_modulus=1.0e5,
        poissons_ratio=0.45,
        load_grid=(5, 5),
        sensor_grid=(4, 4),
        mesh_nx=8,
        mesh_ny=8,
        mesh_nz=4,
        observable="uz",
    )
    K_fem_uz, meta_fem_uz = build_kernel_with_metadata(fem_uz_spec)

    fem_szz_spec = KernelSpec(
        kernel_type="fem_3d",
        domain_size=(0.04, 0.04),
        thickness=0.005,
        youngs_modulus=1.0e5,
        poissons_ratio=0.45,
        load_grid=(5, 5),
        sensor_grid=(4, 4),
        mesh_nx=8,
        mesh_ny=8,
        mesh_nz=4,
        observable="sigma_zz",
    )
    K_fem_szz, meta_fem_szz = build_kernel_with_metadata(fem_szz_spec)

    lines.append("\n[1] Kernel Matrix Prototypes Summary")
    for label, K, meta in [
        ("boussinesq (uz)", K_bouss, meta_bouss),
        ("gaussian", K_gauss, meta_gauss),
        ("fem_3d (uz, z=H)", K_fem_uz, meta_fem_uz),
        ("fem_3d (sigma_zz, z=0)", K_fem_szz, meta_fem_szz),
    ]:
        lines.append(
            f"  {label:<24}: shape={K.shape}, min={K.min():.6e}, max={K.max():.6e}, "
            f"fro_norm={np.linalg.norm(K):.6e}, finite={bool(np.all(np.isfinite(K)))}"
        )

    # 3. 3D FEM Force-Balance Conservation Check (top center, F_z = -1.0 N)
    bal = check_fem_force_balance(fem_uz_spec, load_xy=None, fz=-1.0, tol=1e-10)
    lines.append("\n[2] 3D FEM Force-Balance Conservation Check (F_z = -1.0 N at Top Center)")
    lines.append(f"  Domain (Lx, Ly, H)     : {fem_uz_spec.domain_size} m, H={fem_uz_spec.thickness} m")
    lines.append(
        f"  Material (E, nu)       : E={fem_uz_spec.youngs_modulus:.3e} Pa, "
        f"nu={fem_uz_spec.poissons_ratio}"
    )
    lines.append(
        f"  Mesh (nx, ny, nz)      : ({fem_uz_spec.mesh_nx}, {fem_uz_spec.mesh_ny}, {fem_uz_spec.mesh_nz}) "
        f"-> {bal['mesh_elements']} Hex1 elements, {bal['mesh_nodes']} nodes, {bal['n_dofs']} DOFs"
    )
    lines.append(f"  Load Point (x, y, z)   : {bal['load_point_m']} m")
    lines.append(f"  Applied Force (N)      : {bal['applied_force_N']}")
    lines.append(f"  Bottom Reaction (N)    : {bal['bottom_reaction_N']}")
    lines.append(f"  Net Force Residual (N) : {bal['net_force_residual_N']}")
    lines.append(f"  Rel Force Error (z)    : {bal['relative_balance_error_z']:.3e}")
    lines.append(f"  Rel Force Error (L2)   : {bal['relative_balance_error_l2']:.3e}")
    lines.append(f"  Free-DOF Residual (L2) : {bal['free_dof_residual_rel']:.3e}")
    lines.append(f"  Moment Rel Error (L2)  : {bal['moment_relative_error']:.3e}")
    lines.append(f"  Max |u_z| (m)          : {bal['max_abs_uz_m']:.6e}")
    lines.append(f"  Threshold              : < {bal['tolerance']:.1e}")
    lines.append(f"  STATUS                 : {'PASS' if bal['passed'] else 'FAIL'}")
    lines.append("\n" + "=" * 72)

    report = "\n".join(lines) + "\n"
    out_path = Path(__file__).resolve().parent / "kernel_balance_check.txt"
    out_path.write_text(report, encoding="utf-8")
    print(report)
    print(f"Saved report to: {out_path}")

    if not bal["passed"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
