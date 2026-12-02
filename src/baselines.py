"""Run04 scaffolding: 2x2 factorial ablation arrays and strong baseline B1 (D-optimal).

Factors:
    geometry   : UG (uniform rectangular grid) vs HEX (hexagonal arrangement)
    thresholds : U (uniform, every T_i = T_bar) vs H (heterogeneous, sum T_i = N * T_bar)
Configurations: UG-U, UG-H, HEX-U, HEX-H. All four share the same sensor count N and
the exact same total threshold budget (checked with `fractions.Fraction` equality).

PROVENANCE WARNING
------------------
The theory handoffs (T02) that define the canonical UG-6 / HEX-6 coordinates and the
HEX-6 heterogeneous thresholds are NOT on disk. Everything generated here from
defaults is tagged `provisional=True`:
  * UG layout = most-square r x c factorization of N at spacing `pitch`.
  * HEX layout (N == 6, default) = regular hexagon ring of circumradius `pitch`;
    otherwise the N hexagonal-lattice sites nearest to the center.
  * H thresholds = caller-supplied positive weights, rescaled exactly to the budget;
    if none are supplied a PROVISIONAL linear spread is used.
Pass `coords_override` / `h_weights` from T02 once available; provisional tags are
cleared only when both geometry and thresholds come from explicit inputs.

Strong baseline B1 (no-saturation linear assumption):
    maximize  log det( K(X)^T K(X) + lam * I )  over sensor coordinates X,
using a kernel response closure f(X) -> K (see `elastic_kernel.make_sensor_response_fn`).
Output coordinates are rationalized (`Fraction.limit_denominator`) so that the audited
configuration is an exact rational object; the objective is re-evaluated AT the
rational coordinates.
"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Any, Callable, Optional, Sequence

import numpy as np
from scipy.optimize import minimize

from src.schemas import to_rational_str

SQRT3_DEN = 10**6  # rational approximation denominator bound for sqrt(3) in HEX geometry
COORD_DEN = 10**6  # default rationalization denominator for output coordinates
PROVISIONAL_H_SPREAD = Fraction(1, 2)  # weights span [1 - s, 1 + s] when no T02 profile given


# -----------------------------------------------------------------------------
# Geometry
# -----------------------------------------------------------------------------

def _most_square_factor(n: int) -> tuple[int, int]:
    r = int(math.isqrt(n))
    while r > 1 and n % r:
        r -= 1
    return r, n // r


def ug_layout(n: int, pitch: Fraction, center: tuple[Fraction, Fraction]) -> list[tuple[Fraction, Fraction]]:
    rows, cols = _most_square_factor(n)
    cx, cy = center
    pts = []
    for i in range(rows):
        for j in range(cols):
            x = cx + (Fraction(2 * j - (cols - 1), 2)) * pitch
            y = cy + (Fraction(2 * i - (rows - 1), 2)) * pitch
            pts.append((x, y))
    return pts


def hex_layout(n: int, pitch: Fraction, center: tuple[Fraction, Fraction]) -> list[tuple[Fraction, Fraction]]:
    """Hexagonal arrangement with rational coordinates (sqrt(3) rationalized)."""
    s3 = Fraction(math.sqrt(3)).limit_denominator(SQRT3_DEN)
    cx, cy = center
    if n == 6:
        # Regular hexagon ring, circumradius = pitch (edge length = pitch).
        unit = [(Fraction(1), Fraction(0)), (Fraction(1, 2), s3 / 2), (Fraction(-1, 2), s3 / 2),
                (Fraction(-1), Fraction(0)), (Fraction(-1, 2), -s3 / 2), (Fraction(1, 2), -s3 / 2)]
        return [(cx + ux * pitch, cy + uy * pitch) for ux, uy in unit]
    # Generic: N lattice sites nearest to center (basis a1=(1,0), a2=(1/2, sqrt3/2)).
    k = int(math.ceil(math.sqrt(n))) + 2
    cand = []
    for i in range(-k, k + 1):
        for j in range(-k, k + 1):
            ux = Fraction(i) + Fraction(j, 2)
            uy = Fraction(j) * s3 / 2
            cand.append((ux * ux + uy * uy, math.atan2(float(uy), float(ux)), ux, uy))
    cand.sort(key=lambda t: (t[0], t[1]))
    return [(cx + ux * pitch, cy + uy * pitch) for _, _, ux, uy in cand[:n]]


# -----------------------------------------------------------------------------
# Thresholds
# -----------------------------------------------------------------------------

def uniform_thresholds(n: int, t_bar: Fraction) -> list[Fraction]:
    return [t_bar] * n


def heterogeneous_thresholds(
    n: int, t_bar: Fraction, weights: Optional[Sequence[Any]] = None
) -> tuple[list[Fraction], bool]:
    """Rescale positive weights exactly so that sum(T) == n * t_bar. Returns (T, provisional)."""
    provisional = weights is None
    if weights is None:
        s = PROVISIONAL_H_SPREAD
        weights = [1 - s + 2 * s * Fraction(i, n - 1) for i in range(n)] if n > 1 else [Fraction(1)]
    w = [Fraction(v) if not isinstance(v, float) else None for v in weights]
    if any(v is None for v in w):
        raise TypeError("Threshold weights must be exact (int/str/Fraction), not float")
    if len(w) != n or any(v <= 0 for v in w):
        raise ValueError("Need n strictly positive weights")
    total = sum(w, Fraction(0))
    T = [n * t_bar * v / total for v in w]
    return T, provisional


# -----------------------------------------------------------------------------
# 2x2 factorial
# -----------------------------------------------------------------------------

def make_2x2_factorial(
    n: int,
    pitch: Any,
    t_bar: Any,
    center: tuple[Any, Any],
    h_weights: Optional[Sequence[Any]] = None,
    coords_override: Optional[dict[str, Sequence[Sequence[Any]]]] = None,
) -> dict[str, dict[str, Any]]:
    """Build UG-U, UG-H, HEX-U, HEX-H with identical N and exactly equal threshold budgets."""
    pitch_f, t_bar_f = Fraction(pitch), Fraction(t_bar)
    c = (Fraction(center[0]), Fraction(center[1]))
    geoms: dict[str, list[tuple[Fraction, Fraction]]] = {}
    geom_prov: dict[str, bool] = {}
    for g, fn in (("UG", ug_layout), ("HEX", hex_layout)):
        if coords_override and g in coords_override:
            geoms[g] = [(Fraction(x), Fraction(y)) for x, y in coords_override[g]]
            geom_prov[g] = False
        else:
            geoms[g] = fn(n, pitch_f, c)
            geom_prov[g] = True
        if len(geoms[g]) != n:
            raise ValueError(f"{g} layout has {len(geoms[g])} sensors, expected {n}")

    T_U = uniform_thresholds(n, t_bar_f)
    T_H, h_prov = heterogeneous_thresholds(n, t_bar_f, h_weights)
    budget = n * t_bar_f

    configs: dict[str, dict[str, Any]] = {}
    for g in ("UG", "HEX"):
        for tname, T, tprov in (("U", T_U, False), ("H", T_H, h_prov)):
            name = f"{g}-{tname}"
            configs[name] = {
                "name": name,
                "geometry": g,
                "threshold_mode": tname,
                "n_sensors": n,
                "coords": [(x, y) for x, y in geoms[g]],
                "thresholds": list(T),
                "budget": sum(T, Fraction(0)),
                "provisional": geom_prov[g] or tprov,
                "provisional_geometry": geom_prov[g],
                "provisional_thresholds": tprov,
            }

    # Exact invariants of the factorial design.
    assert len({cfg["n_sensors"] for cfg in configs.values()}) == 1
    assert all(cfg["budget"] == budget for cfg in configs.values()), "Threshold budgets differ"
    return configs


def config_to_rational_dict(cfg: dict[str, Any]) -> dict[str, Any]:
    out = dict(cfg)
    out["coords"] = [[to_rational_str(x), to_rational_str(y)] for x, y in cfg["coords"]]
    out["thresholds"] = [to_rational_str(t) for t in cfg["thresholds"]]
    out["budget"] = to_rational_str(cfg["budget"])
    return out


def coords_to_float(coords: Sequence[Sequence[Any]]) -> np.ndarray:
    return np.array([[float(Fraction(x)), float(Fraction(y))] for x, y in coords], dtype=np.float64)


# -----------------------------------------------------------------------------
# Strong baseline B1: D-optimal (Fisher information) layout, no saturation
# -----------------------------------------------------------------------------

def logdet_information(K: np.ndarray, lam: float) -> float:
    n = K.shape[1]
    sign, val = np.linalg.slogdet(K.T @ K + lam * np.eye(n))
    return float(val) if sign > 0 else -np.inf


def d_optimal_layout(
    response_fn: Callable[[np.ndarray], np.ndarray],
    X0: np.ndarray,
    bounds_xy: tuple[tuple[float, float], tuple[float, float]],
    lam_rel: float = 1e-3,
    n_restarts: int = 4,
    seed: int = 0,
    coord_den: int = COORD_DEN,
    maxiter: int = 300,
) -> dict[str, Any]:
    """Maximize log det(K^T K + lam I) over sensor coordinates (L-BFGS-B, multistart).

    lam = lam_rel * trace(K0^T K0) / n is fixed from the initial layout X0 so the
    objective is one fixed function during optimization.
    """
    X0 = np.asarray(X0, dtype=np.float64)
    m = X0.shape[0]
    K0 = response_fn(X0)
    n = K0.shape[1]
    lam = float(lam_rel * np.trace(K0.T @ K0) / n)
    (xlo, xhi), (ylo, yhi) = bounds_xy
    box = [(xlo, xhi), (ylo, yhi)] * m

    def obj(v: np.ndarray) -> float:
        val = logdet_information(response_fn(v.reshape(m, 2)), lam)
        return -val if np.isfinite(val) else 1e300

    rng = np.random.default_rng(seed)
    starts = [X0.ravel()]
    for _ in range(max(0, n_restarts - 1)):
        starts.append(np.column_stack([rng.uniform(xlo, xhi, m), rng.uniform(ylo, yhi, m)]).ravel())

    best = None
    runs = []
    for k, s in enumerate(starts):
        res = minimize(obj, s, method="L-BFGS-B", bounds=box, options={"maxiter": maxiter})
        runs.append({"start": k, "logdet": float(-res.fun), "nit": int(res.nit), "success": bool(res.success)})
        if best is None or res.fun < best.fun:
            best = res

    X_float = best.x.reshape(m, 2)
    coords_rat = [(Fraction(float(x)).limit_denominator(coord_den), Fraction(float(y)).limit_denominator(coord_den))
                  for x, y in X_float]
    # Clamp rationalized coordinates back into the box exactly.
    lo = (Fraction(xlo).limit_denominator(coord_den), Fraction(ylo).limit_denominator(coord_den))
    hi = (Fraction(xhi).limit_denominator(coord_den), Fraction(yhi).limit_denominator(coord_den))
    coords_rat = [(min(max(x, lo[0]), hi[0]), min(max(y, lo[1]), hi[1])) for x, y in coords_rat]
    X_rat = coords_to_float(coords_rat)
    logdet_rat = logdet_information(response_fn(X_rat), lam)
    logdet_x0 = logdet_information(K0, lam)
    return {
        "name": "B1-Dopt",
        "assumption": "linear, no saturation",
        "n_sensors": m,
        "coords": coords_rat,
        "lam": lam,
        "lam_rel": lam_rel,
        "logdet_initial": logdet_x0,
        "logdet_optimized_float": float(-best.fun),
        "logdet_at_rational_coords": logdet_rat,
        "coord_denominator_bound": coord_den,
        "restarts": runs,
    }


# =============================================================================
# Batch 2 (Run04): Frozen THEORY_FREEZE_v1.0 2x2 configs & Fisher D-optimal B1
# =============================================================================

FROZEN_UG6_COORDS: list[tuple[Fraction, Fraction]] = [
    (Fraction(-1), Fraction(-1)),
    (Fraction(0), Fraction(-1)),
    (Fraction(1), Fraction(-1)),
    (Fraction(-1), Fraction(1)),
    (Fraction(0), Fraction(1)),
    (Fraction(1), Fraction(1)),
]

FROZEN_BIO6_COORDS: list[tuple[Fraction, Fraction]] = [
    (Fraction(0), Fraction(0)),
    (Fraction(4, 5), Fraction(0)),
    (Fraction(2, 5), Fraction(4, 5)),
    (Fraction(-2, 5), Fraction(4, 5)),
    (Fraction(-4, 5), Fraction(0)),
    (Fraction(0), Fraction(-4, 5)),
]

FROZEN_U_THRESHOLDS: list[Fraction] = [Fraction(1)] * 6
FROZEN_H_THRESHOLDS: list[Fraction] = [
    Fraction(4, 5),
    Fraction(2),
    Fraction(4, 5),
    Fraction(4, 5),
    Fraction(4, 5),
    Fraction(4, 5),
]
FROZEN_H_ORIG_THRESHOLDS: list[Fraction] = [
    Fraction(3, 2),
    Fraction(9, 10),
    Fraction(9, 10),
    Fraction(9, 10),
    Fraction(9, 10),
    Fraction(9, 10),
]


def make_frozen_2x2_configs() -> dict[str, dict[str, Any]]:
    """Return the frozen THEORY_FREEZE_v1.0 2x2 factorial configs on [-1, 1]^2.

    All four configs (UG-U, UG-H, BIO-U, BIO-H) satisfy:
      - N = 6 sensors strictly inside [-1, 1]^2,
      - exact total threshold budget sum(T_i) == Fraction(6).
    """
    specs = [
        ("UG-U", "UG-6", "U", FROZEN_UG6_COORDS, FROZEN_U_THRESHOLDS),
        ("UG-H", "UG-6", "H", FROZEN_UG6_COORDS, FROZEN_H_THRESHOLDS),
        ("BIO-U", "BIO-6", "U", FROZEN_BIO6_COORDS, FROZEN_U_THRESHOLDS),
        ("BIO-H", "BIO-6", "H", FROZEN_BIO6_COORDS, FROZEN_H_THRESHOLDS),
    ]
    out: dict[str, dict[str, Any]] = {}
    for name, geom, tmode, coords, thr in specs:
        assert len(coords) == 6 and len(thr) == 6
        assert sum(thr, Fraction(0)) == Fraction(6)
        assert all(Fraction(-1) <= x <= Fraction(1) and Fraction(-1) <= y <= Fraction(1) for x, y in coords)
        out[name] = {
            "name": name,
            "geometry": geom,
            "threshold_mode": tmode,
            "n_sensors": 6,
            "coords": list(coords),
            "thresholds": list(thr),
            "budget": Fraction(6),
            "provisional": False,
        }
    return out


def lorentzian_fisher_logdet(
    X: np.ndarray,
    eval_points: np.ndarray,
    sigma: float = 1.0,
    F_ref: float = 1.0,
    lam: float = 1e-6,
) -> tuple[float, float]:
    """Mean and min log det(J(c)^T J(c) + lam I_3) for (F, c_x, c_y) under linear Lorentzian kernel.

    No-saturation assumption: s_i(F, c) = F / (1 + ||x_i - c||^2 / sigma^2).
    """
    s2 = sigma * sigma
    I3 = lam * np.eye(3, dtype=np.float64)
    vals = []
    for c in eval_points:
        dx = X[:, 0] - c[0]
        dy = X[:, 1] - c[1]
        r2 = dx * dx + dy * dy
        K = 1.0 / (1.0 + r2 / s2)
        dK_dcx = (2.0 / s2) * (K * K) * dx
        dK_dcy = (2.0 / s2) * (K * K) * dy
        J = np.column_stack([K, F_ref * dK_dcx, F_ref * dK_dcy])  # (m, 3)
        sign, ld = np.linalg.slogdet(J.T @ J + I3)
        vals.append(float(ld) if sign > 0 else -1e9)
    return float(np.mean(vals)), float(np.min(vals))


def fisher_d_optimal_layout(
    n_sensors: int = 6,
    sigma: float = 1.0,
    core_radius: float = 0.25,
    coord_den: int = 1000,
    n_restarts: int = 8,
    seed: int = 42,
    lam: float = 1e-6,
) -> dict[str, Any]:
    """Strong baseline B1-Dopt: linear no-saturation Fisher D-optimal layout on [-1, 1]^2.

    Maximizes mean log det(FIM(c) + lam I_3) across the core disk ||c||_2 <= core_radius
    for 3D contact estimation (F, c_x, c_y), paired with uniform budget-matched thresholds T = [1]^N.
    Output coordinates are rationalized (denominator <= coord_den) strictly inside [-1, 1]^2.
    """
    # Deterministic core disk quadrature points
    g = np.linspace(-core_radius, core_radius, 7)
    eval_pts = np.array(
        [[x, y] for x in g for y in g if x * x + y * y <= core_radius * core_radius + 1e-12],
        dtype=np.float64,
    )
    box = [(-1.0, 1.0), (-1.0, 1.0)] * n_sensors

    def neg_obj(v: np.ndarray) -> float:
        mean_ld, _ = lorentzian_fisher_logdet(v.reshape(n_sensors, 2), eval_pts, sigma=sigma, lam=lam)
        return -mean_ld

    rng = np.random.default_rng(seed)
    starts = [
        coords_to_float(FROZEN_UG6_COORDS).ravel(),
        coords_to_float(FROZEN_BIO6_COORDS).ravel(),
    ]
    for _ in range(max(0, n_restarts - len(starts))):
        starts.append(rng.uniform(-0.95, 0.95, size=(n_sensors, 2)).ravel())

    best = None
    for s in starts:
        res = minimize(neg_obj, s, method="L-BFGS-B", bounds=box, options={"maxiter": 300})
        if best is None or res.fun < best.fun:
            best = res

    X_opt = best.x.reshape(n_sensors, 2)
    coords_rat = [
        (
            min(max(Fraction(float(x)).limit_denominator(coord_den), Fraction(-1)), Fraction(1)),
            min(max(Fraction(float(y)).limit_denominator(coord_den), Fraction(-1)), Fraction(1)),
        )
        for x, y in X_opt
    ]
    X_rat = coords_to_float(coords_rat)
    mean_ld_rat, min_ld_rat = lorentzian_fisher_logdet(X_rat, eval_pts, sigma=sigma, lam=lam)

    return {
        "name": "B1-Dopt",
        "geometry": "B1-Dopt",
        "threshold_mode": "U",
        "assumption": "linear no-saturation Fisher/CRLB D-optimal on core disk",
        "n_sensors": n_sensors,
        "coords": coords_rat,
        "thresholds": [Fraction(1)] * n_sensors,
        "budget": Fraction(n_sensors),
        "provisional": False,
        "core_eval_points": int(len(eval_pts)),
        "fisher_mean_logdet": mean_ld_rat,
        "fisher_min_logdet": min_ld_rat,
        "coord_denominator_bound": coord_den,
    }
