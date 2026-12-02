"""Elastic mechanical forward kernel generators for Project P59.

Implements two independent physical kernel families:
1. Analytical kernels:
   - `boussinesq`: Regularized elastic half-space Green's function (displacement `uz` or normal stress `sigma_zz`).
   - `gaussian`: Smooth Gaussian spatial decay kernel for fast analytical benchmarking with 59-T.
2. 3D linear elasticity FEM kernel (`fem_3d`, built on `scikit-fem`):
   - Finite-thickness H hexahedral mesh on [0, Lx] x [0, Ly] x [0, H],
   - Bottom face (z = 0) fully clamped (u_x = u_y = u_z = 0),
   - Unit downward normal contact force F_z = -1.0 N applied on the top face (z = H),
   - Exact work-equivalent consistent nodal loads via FE basis probing,
   - Direct sparse LU factorization for machine-precision equilibrium and reaction conservation.

Sign convention (when `spec.compressive_positive=True`, the default):
- Downward compressive normal contact load F_z = -p_j (p_j >= 0) produces positive
  kernel entries K_{ij} corresponding to inward deflection (-u_z) or compressive
  normal stress (-sigma_zz).
"""

from __future__ import annotations

from typing import Any, Optional

import numpy as np
from scipy.sparse.linalg import splu

from src.schemas import KernelSpec


def _make_interior_grid_2d(
    domain_size: tuple[float, float],
    grid_shape: tuple[int, int],
) -> np.ndarray:
    """Create a cell-centered 2D grid strictly inside [0, Lx] x [0, Ly]."""
    lx, ly = domain_size
    nx, ny = grid_shape
    if nx < 1 or ny < 1:
        raise ValueError(f"Grid dimensions must be >= 1, got {grid_shape}")
    dx = lx / nx
    dy = ly / ny
    xs = np.linspace(0.5 * dx, lx - 0.5 * dx, nx, dtype=np.float64)
    ys = np.linspace(0.5 * dy, ly - 0.5 * dy, ny, dtype=np.float64)
    xx, yy = np.meshgrid(xs, ys, indexing="ij")
    return np.column_stack([xx.ravel(), yy.ravel()])


def resolve_load_points(spec: KernelSpec) -> np.ndarray:
    """Return top-surface contact load coordinates as an (n, 2) float64 array."""
    if spec.load_points is not None:
        pts = np.asarray(spec.load_points, dtype=np.float64)
        if pts.ndim != 2 or pts.shape[1] != 2:
            raise ValueError(f"load_points must have shape (n, 2), got {pts.shape}")
        return pts
    return _make_interior_grid_2d(spec.domain_size, spec.load_grid)


def resolve_sensor_points(spec: KernelSpec) -> np.ndarray:
    """Return 3D sensor coordinates as an (m, 3) float64 array."""
    if spec.sensor_points is not None:
        pts = np.asarray(spec.sensor_points, dtype=np.float64)
        if pts.ndim != 2 or pts.shape[1] not in (2, 3):
            raise ValueError(
                f"sensor_points must have shape (m, 2) or (m, 3), got {pts.shape}"
            )
        if pts.shape[1] == 2:
            z_val = _default_sensor_z(spec)
            zs = np.full((pts.shape[0], 1), z_val, dtype=np.float64)
            return np.hstack([pts, zs])
        return pts

    xy = _make_interior_grid_2d(spec.domain_size, spec.sensor_grid)
    z_val = _default_sensor_z(spec)
    zs = np.full((xy.shape[0], 1), z_val, dtype=np.float64)
    return np.hstack([xy, zs])


def _default_sensor_z(spec: KernelSpec) -> float:
    if spec.sensor_z is not None:
        return float(spec.sensor_z)
    if spec.observable == "uz":
        # Bottom z=0 is clamped (uz == 0), so default displacement sensors sit at top surface z=H.
        return float(spec.thickness)
    # Normal stress sensors sit at the rigid substrate z=0 by default.
    return 0.0


def _build_boussinesq_kernel(
    spec: KernelSpec,
    load_pts: np.ndarray,
    sensor_pts: np.ndarray,
) -> tuple[np.ndarray, dict[str, Any]]:
    dx = sensor_pts[:, 0:1] - load_pts[None, :, 0]
    dy = sensor_pts[:, 1:2] - load_pts[None, :, 1]
    r2 = dx * dx + dy * dy
    # Depth below the loaded top surface z = H
    z_depth = np.maximum(0.0, float(spec.thickness) - sensor_pts[:, 2:3])

    eps2 = float(spec.reg_eps) ** 2
    E = float(spec.youngs_modulus)
    nu = float(spec.poissons_ratio)

    if spec.observable == "uz":
        R = np.sqrt(r2 + z_depth * z_depth + eps2)
        pref = (1.0 + nu) / (2.0 * np.pi * E)
        K = pref * (2.0 * (1.0 - nu) / R + (z_depth * z_depth) / (R ** 3))
    elif spec.observable == "sigma_zz":
        z_eff = np.sqrt(z_depth * z_depth + eps2)
        R = np.sqrt(r2 + z_eff * z_eff)
        K = (3.0 / (2.0 * np.pi)) * (z_eff ** 3) / (R ** 5)
    else:
        raise ValueError(f"Unsupported observable: {spec.observable}")

    if not spec.compressive_positive:
        K = -K

    meta = {
        "kernel_type": "boussinesq",
        "observable": spec.observable,
        "compressive_positive": spec.compressive_positive,
        "load_points": load_pts,
        "sensor_points": sensor_pts,
        "shape": K.shape,
    }
    return K, meta


def _build_gaussian_kernel(
    spec: KernelSpec,
    load_pts: np.ndarray,
    sensor_pts: np.ndarray,
) -> tuple[np.ndarray, dict[str, Any]]:
    dx = sensor_pts[:, 0:1] - load_pts[None, :, 0]
    dy = sensor_pts[:, 1:2] - load_pts[None, :, 1]
    r2 = dx * dx + dy * dy
    sigma2 = float(spec.sigma) ** 2
    K = float(spec.amplitude) * np.exp(-0.5 * r2 / sigma2)
    if not spec.compressive_positive:
        K = -K

    meta = {
        "kernel_type": "gaussian",
        "observable": spec.observable,
        "compressive_positive": spec.compressive_positive,
        "load_points": load_pts,
        "sensor_points": sensor_pts,
        "shape": K.shape,
    }
    return K, meta


def _assemble_fem_3d_system(spec: KernelSpec) -> dict[str, Any]:
    """Assemble the 3D hexahedral linear elasticity stiffness matrix and LU solver."""
    import skfem as sf
    from skfem.models.elasticity import lame_parameters, linear_elasticity

    lx, ly = spec.domain_size
    H = float(spec.thickness)

    xs = np.linspace(0.0, lx, spec.mesh_nx + 1, dtype=np.float64)
    ys = np.linspace(0.0, ly, spec.mesh_ny + 1, dtype=np.float64)
    zs = np.linspace(0.0, H, spec.mesh_nz + 1, dtype=np.float64)

    mesh = sf.MeshHex.init_tensor(xs, ys, zs)
    scalar_elem = sf.ElementHex1()
    vec_elem = sf.ElementVector(scalar_elem)
    basis = sf.Basis(mesh, vec_elem)

    lam, mu = lame_parameters(float(spec.youngs_modulus), float(spec.poissons_ratio))
    A = sf.asm(linear_elasticity(lam, mu), basis).tocsc()

    tol = 1e-12 * max(1.0, H)
    bottom_dofs_obj = basis.get_dofs(lambda x: np.isclose(x[2], 0.0, atol=tol))
    D = bottom_dofs_obj.all()
    I = basis.complement_dofs(D)

    A_II = A[I][:, I].tocsc()
    lu = splu(A_II)

    return {
        "mesh": mesh,
        "scalar_elem": scalar_elem,
        "basis": basis,
        "A": A,
        "D": D,
        "I": I,
        "lu": lu,
        "lam": float(lam),
        "mu": float(mu),
    }


def _consistent_point_forces_z(
    basis: Any,
    load_pts_xy: np.ndarray,
    z_top: float,
    fz_value: float = -1.0,
) -> np.ndarray:
    """Build exact work-equivalent consistent nodal force vectors for normal loads on z=z_top.

    Returns an array F of shape (basis.N, n_loads) where column j represents a point
    force (0, 0, fz_value) at (load_pts_xy[j, 0], load_pts_xy[j, 1], z_top).
    """
    n_loads = load_pts_xy.shape[0]
    pts_3d = np.vstack(
        [
            load_pts_xy[:, 0],
            load_pts_xy[:, 1],
            np.full(n_loads, float(z_top), dtype=np.float64),
        ]
    )
    # ElementVector probes stacks rows as [u_x (0:n), u_y (n:2n), u_z (2n:3n)]
    P_load = basis.probes(pts_3d).tocsr()
    P_z = P_load[2 * n_loads : 3 * n_loads, :]  # shape (n_loads, basis.N)
    F = (float(fz_value) * P_z.T).toarray()
    return F


def _project_sigma_zz_nodal(
    mesh: Any,
    scalar_elem: Any,
    vec_basis: Any,
    U: np.ndarray,
    lam: float,
    mu: float,
) -> tuple[Any, np.ndarray]:
    """L2-project sigma_zz(u) onto the scalar ElementHex1 nodal space for all load columns."""
    import skfem as sf
    from skfem.helpers import sym_grad, trace

    scalar_basis = sf.Basis(mesh, scalar_elem)

    @sf.BilinearForm
    def mass_form(u, v, _w):
        return u * v

    M = sf.asm(mass_form, scalar_basis).tocsc()
    M_lu = splu(M)

    n_cols = U.shape[1]
    sigma_nodal = np.empty((scalar_basis.N, n_cols), dtype=np.float64)

    for j in range(n_cols):
        uh = vec_basis.interpolate(U[:, j])

        @sf.LinearForm
        def rhs_sigma_zz(v, w):
            eps = sym_grad(w.u)
            s_zz = lam * trace(eps) + 2.0 * mu * eps[2, 2]
            return s_zz * v

        b = sf.asm(rhs_sigma_zz, scalar_basis, u=uh)
        sigma_nodal[:, j] = M_lu.solve(b)

    return scalar_basis, sigma_nodal


def _build_fem_3d_kernel(
    spec: KernelSpec,
    load_pts: np.ndarray,
    sensor_pts: np.ndarray,
) -> tuple[np.ndarray, dict[str, Any]]:
    sys_data = _assemble_fem_3d_system(spec)
    mesh = sys_data["mesh"]
    basis = sys_data["basis"]
    I = sys_data["I"]
    lu = sys_data["lu"]

    H = float(spec.thickness)
    F = _consistent_point_forces_z(basis, load_pts, z_top=H, fz_value=-1.0)

    U = np.zeros_like(F)
    U[I, :] = lu.solve(F[I, :])

    m = sensor_pts.shape[0]
    if spec.observable == "uz":
        P_sensor = basis.probes(sensor_pts.T).tocsr()
        P_z = P_sensor[2 * m : 3 * m, :]
        K = P_z @ U
    elif spec.observable == "sigma_zz":
        scalar_basis, sigma_nodal = _project_sigma_zz_nodal(
            mesh=mesh,
            scalar_elem=sys_data["scalar_elem"],
            vec_basis=basis,
            U=U,
            lam=sys_data["lam"],
            mu=sys_data["mu"],
        )
        P_s = scalar_basis.probes(sensor_pts.T).tocsr()
        K = P_s @ sigma_nodal
    else:
        raise ValueError(f"Unsupported observable: {spec.observable}")

    K = np.asarray(K, dtype=np.float64)
    if spec.compressive_positive:
        # Downward F_z = -1 N produces negative u_z and negative sigma_zz; flip sign so K >= 0.
        K = -K

    meta = {
        "kernel_type": "fem_3d",
        "observable": spec.observable,
        "compressive_positive": spec.compressive_positive,
        "load_points": load_pts,
        "sensor_points": sensor_pts,
        "shape": K.shape,
        "n_elements": int(mesh.nelements),
        "n_nodes": int(mesh.p.shape[1]),
        "n_dofs": int(basis.N),
        "n_clamped_dofs": int(len(sys_data["D"])),
        "lame_lambda": sys_data["lam"],
        "lame_mu": sys_data["mu"],
    }
    return K, meta


def build_kernel_with_metadata(spec: KernelSpec) -> tuple[np.ndarray, dict[str, Any]]:
    """Build forward kernel matrix K (shape: m x n) along with physical metadata."""
    spec.validate()
    load_pts = resolve_load_points(spec)
    sensor_pts = resolve_sensor_points(spec)

    if spec.kernel_type == "boussinesq":
        return _build_boussinesq_kernel(spec, load_pts, sensor_pts)
    if spec.kernel_type == "gaussian":
        return _build_gaussian_kernel(spec, load_pts, sensor_pts)
    if spec.kernel_type == "fem_3d":
        return _build_fem_3d_kernel(spec, load_pts, sensor_pts)
    raise ValueError(f"Unsupported kernel_type: {spec.kernel_type}")


def build_kernel_matrix(spec: KernelSpec) -> np.ndarray:
    """Build the elastic mechanical response matrix K of shape (m_sensors, n_loads)."""
    K, _ = build_kernel_with_metadata(spec)
    return K


def make_sensor_response_fn(spec: KernelSpec):
    """Return f(X) -> K(X) for arbitrary sensor coordinates X with fixed load sites.

    X has shape (m, 2) (z defaults per `spec.observable`) or (m, 3).
    For `fem_3d` the FE system is assembled, factorized and solved for all load
    columns ONCE; each call only evaluates the FE field at the new sensor points
    (sparse probe), so layout optimization does not re-solve the PDE.
    """
    spec.validate()
    load_pts = resolve_load_points(spec)
    z_default = _default_sensor_z(spec)

    def _as3d(X: np.ndarray) -> np.ndarray:
        X = np.asarray(X, dtype=np.float64)
        if X.ndim != 2 or X.shape[1] not in (2, 3):
            raise ValueError(f"X must have shape (m, 2) or (m, 3), got {X.shape}")
        if X.shape[1] == 2:
            X = np.hstack([X, np.full((X.shape[0], 1), z_default)])
        return X

    if spec.kernel_type in ("boussinesq", "gaussian"):
        builder = _build_boussinesq_kernel if spec.kernel_type == "boussinesq" else _build_gaussian_kernel

        def f_analytic(X: np.ndarray) -> np.ndarray:
            return builder(spec, load_pts, _as3d(X))[0]

        return f_analytic

    if spec.kernel_type != "fem_3d":
        raise ValueError(f"Unsupported kernel_type: {spec.kernel_type}")

    sys_data = _assemble_fem_3d_system(spec)
    basis = sys_data["basis"]
    I = sys_data["I"]
    F = _consistent_point_forces_z(basis, load_pts, z_top=float(spec.thickness), fz_value=-1.0)
    U = np.zeros_like(F)
    U[I, :] = sys_data["lu"].solve(F[I, :])
    sign = -1.0 if spec.compressive_positive else 1.0
    lx, ly = spec.domain_size

    if spec.observable == "uz":
        field_basis, field = basis, U
    else:
        field_basis, field = _project_sigma_zz_nodal(
            mesh=sys_data["mesh"], scalar_elem=sys_data["scalar_elem"], vec_basis=basis,
            U=U, lam=sys_data["lam"], mu=sys_data["mu"],
        )

    def f_fem(X: np.ndarray) -> np.ndarray:
        X3 = _as3d(X).copy()
        # Keep probes inside the closed mesh domain (probing outside is undefined).
        X3[:, 0] = np.clip(X3[:, 0], 0.0, lx)
        X3[:, 1] = np.clip(X3[:, 1], 0.0, ly)
        m = X3.shape[0]
        P = field_basis.probes(X3.T).tocsr()
        if spec.observable == "uz":
            P = P[2 * m : 3 * m, :]
        return sign * np.asarray(P @ field, dtype=np.float64)

    return f_fem


def check_fem_force_balance(
    spec: KernelSpec,
    load_xy: Optional[tuple[float, float]] = None,
    fz: float = -1.0,
    tol: float = 1e-10,
) -> dict[str, Any]:
    """Verify exact global force (and moment) equilibrium for the 3D FEM elastic model.

    Applies a unit normal force `fz` (default -1.0 N) at the top surface center
    `(Lx/2, Ly/2, H)` (or `load_xy`), solves the clamped-bottom 3D linear elasticity
    problem, and compares the summed bottom support reaction force against the
    applied external load.
    """
    if spec.kernel_type != "fem_3d":
        raise ValueError("check_fem_force_balance requires spec.kernel_type == 'fem_3d'")
    spec.validate()

    lx, ly = spec.domain_size
    H = float(spec.thickness)
    if load_xy is None:
        load_xy = (0.5 * lx, 0.5 * ly)

    sys_data = _assemble_fem_3d_system(spec)
    mesh = sys_data["mesh"]
    basis = sys_data["basis"]
    A = sys_data["A"]
    D = sys_data["D"]
    I = sys_data["I"]
    lu = sys_data["lu"]

    load_arr = np.array([[float(load_xy[0]), float(load_xy[1])]], dtype=np.float64)
    f_ext = _consistent_point_forces_z(basis, load_arr, z_top=H, fz_value=fz)[:, 0]

    u = np.zeros(basis.N, dtype=np.float64)
    u[I] = lu.solve(f_ext[I])

    # Global nodal balance: A u = f_ext + r_reaction  =>  r_reaction = A u - f_ext
    residual_all = A @ u - f_ext
    free_res_rel = float(np.linalg.norm(residual_all[I]) / np.linalg.norm(f_ext))

    # Extract per-component bottom clamped support reactions
    nodal_dofs = basis.nodal_dofs  # shape (3, n_nodes)
    bottom_nodes = np.where(np.isclose(mesh.p[2], 0.0, atol=1e-12 * max(1.0, H)))[0]

    rx_bottom = float(np.sum(residual_all[nodal_dofs[0, bottom_nodes]]))
    ry_bottom = float(np.sum(residual_all[nodal_dofs[1, bottom_nodes]]))
    rz_bottom = float(np.sum(residual_all[nodal_dofs[2, bottom_nodes]]))
    reaction_vec = np.array([rx_bottom, ry_bottom, rz_bottom], dtype=np.float64)

    fx_applied = float(np.sum(f_ext[nodal_dofs[0]]))
    fy_applied = float(np.sum(f_ext[nodal_dofs[1]]))
    fz_applied = float(np.sum(f_ext[nodal_dofs[2]]))
    applied_vec = np.array([fx_applied, fy_applied, fz_applied], dtype=np.float64)

    # Moment equilibrium about origin: sum(x_a x r_a) + sum(x_a x f_ext_a) == 0
    coords = mesh.p.T  # shape (n_nodes, 3)
    r_nodal = np.column_stack(
        [
            residual_all[nodal_dofs[0]],
            residual_all[nodal_dofs[1]],
            residual_all[nodal_dofs[2]],
        ]
    )
    f_nodal = np.column_stack(
        [
            f_ext[nodal_dofs[0]],
            f_ext[nodal_dofs[1]],
            f_ext[nodal_dofs[2]],
        ]
    )
    moment_reaction = np.sum(np.cross(coords[bottom_nodes], r_nodal[bottom_nodes]), axis=0)
    moment_applied = np.sum(np.cross(coords, f_nodal), axis=0)
    moment_net = moment_reaction + moment_applied
    moment_scale = max(float(np.linalg.norm(moment_applied)), 1e-15)
    moment_rel_err = float(np.linalg.norm(moment_net) / moment_scale)

    net_force = reaction_vec + applied_vec
    rel_err_z = float(abs(rz_bottom + fz_applied) / abs(fz_applied))
    rel_err_l2 = float(np.linalg.norm(net_force) / np.linalg.norm(applied_vec))
    max_abs_uz = float(np.max(np.abs(u[nodal_dofs[2]])))

    passed = bool(rel_err_z < tol and rel_err_l2 < tol)

    return {
        "passed": passed,
        "tolerance": float(tol),
        "load_point_m": (float(load_xy[0]), float(load_xy[1]), H),
        "mesh_elements": int(mesh.nelements),
        "mesh_nodes": int(mesh.p.shape[1]),
        "n_dofs": int(basis.N),
        "n_bottom_nodes": int(len(bottom_nodes)),
        "applied_force_N": applied_vec.tolist(),
        "bottom_reaction_N": reaction_vec.tolist(),
        "net_force_residual_N": net_force.tolist(),
        "relative_balance_error_z": rel_err_z,
        "relative_balance_error_l2": rel_err_l2,
        "free_dof_residual_rel": free_res_rel,
        "moment_applied_Nm": moment_applied.tolist(),
        "moment_reaction_Nm": moment_reaction.tolist(),
        "moment_relative_error": moment_rel_err,
        "max_abs_uz_m": max_abs_uz,
    }
