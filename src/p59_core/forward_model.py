"""Unified forward observation & dual-noise models for P59 v4.1.

Provides exact rational (`fractions.Fraction`) and vectorized NumPy implementations of:
  - Finite sensing element 9-pt disk quadrature (r_sens = 1/20 = 0.05),
  - Single-point rectified hard saturation: clip(F * K_i / T_i, 0, 1),
  - Two-point TPD observation with STRICT mechanical superposition BEFORE clipping:
        clip(0.5 * F_total * (K_i(c1) + K_i(c2)) / T_i, 0, 1),
  - Smooth soft saturation: psi(u) = u / (1 + u) for u = max(0, s_i / T_i),
  - Dual noise models:
      1. Constant output noise: delta_i = 0.02 (2*delta_i = 0.04 = 1/25),
      2. Input-equivalent gain noise: delta_i(T_i) = 0.01 + 0.01 / T_i.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Optional, Sequence

import numpy as np

from src.p59_core.nfe_tracker import NFETracker

ZERO = Fraction(0)
ONE = Fraction(1)
HALF = Fraction(1, 2)
R_SENS_Q = Fraction(1, 20)
R_SENS_F = 0.05

# Exact 9-point symmetric rational disk quadrature (sum w = 1, E[r^2] = 2/5 * r_sens^2)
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
SENS_OFF_UNIT_NP = np.array([[float(qx), float(qy)] for qx, qy, _ in SENS_QUAD_Q], dtype=np.float64)
SENS_W_NP = np.array([float(w) for _, _, w in SENS_QUAD_Q], dtype=np.float64)


def area_kernel_np(
    X: np.ndarray,
    pts: np.ndarray,
    r_sens: float = R_SENS_F,
    tracker: Optional[NFETracker] = None,
    is_post_eval: bool = False,
) -> np.ndarray:
    """Finite-area 9-pt disk-integrated Lorentzian kernel K(X, pts) of shape (N, P)."""
    if tracker is not None:
        tracker.record(int(pts.shape[0]), is_post_eval=is_post_eval)
    if r_sens <= 0.0:
        r2 = np.sum((X[:, None, :] - pts[None, :, :]) ** 2, axis=2)
        return 1.0 / (1.0 + r2)
    X_q = X[:, None, :] + (r_sens * SENS_OFF_UNIT_NP)[None, :, :]  # (N, 9, 2)
    dx = X_q[:, :, None, 0] - pts[None, None, :, 0]
    dy = X_q[:, :, None, 1] - pts[None, None, :, 1]
    return np.einsum("q,nqp->np", SENS_W_NP, 1.0 / (1.0 + dx * dx + dy * dy))


def _apply_saturation_np(u: np.ndarray, mode: str) -> np.ndarray:
    if mode == "hard":
        return np.clip(u, 0.0, 1.0)
    if mode == "soft":
        u_pos = np.maximum(0.0, u)
        return u_pos / (1.0 + u_pos)
    raise ValueError(f"Unsupported saturation mode: {mode}")


def observe_np(
    X: np.ndarray,
    T: np.ndarray,
    F: float | np.ndarray,
    pts: np.ndarray,
    mode: str = "hard",
    r_sens: float = R_SENS_F,
    tracker: Optional[NFETracker] = None,
    is_post_eval: bool = False,
) -> np.ndarray:
    """Compute single-point sensor readouts Y of shape (N, P) strictly in [0, 1]."""
    K = area_kernel_np(X, pts, r_sens=r_sens, tracker=tracker, is_post_eval=is_post_eval)
    F_arr = np.asarray(F, dtype=np.float64)
    if F_arr.ndim == 0:
        s = float(F_arr) * K
    else:
        s = F_arr[None, :] * K
    return _apply_saturation_np(s / T[:, None], mode=mode)


def observe_two_point(
    X: np.ndarray,
    T: np.ndarray,
    F_total: float | np.ndarray,
    c1: np.ndarray,
    c2: np.ndarray,
    mode: str = "hard",
    r_sens: float = R_SENS_F,
    tracker: Optional[NFETracker] = None,
    is_post_eval: bool = False,
) -> np.ndarray:
    """Compute two-point TPD sensor readouts with mechanical superposition BEFORE clipping:
        s_i = 0.5 * F_total * (K_i(c1) + K_i(c2)),
        y_i = clip(s_i / T_i, 0, 1)  [or psi(max(0, s_i / T_i))].
    """
    if tracker is not None:
        # Charge both contact evaluations atomically before computing
        tracker.record(2 * int(c1.shape[0]), is_post_eval=is_post_eval)
    K1 = area_kernel_np(X, c1, r_sens=r_sens, tracker=None)
    K2 = area_kernel_np(X, c2, r_sens=r_sens, tracker=None)
    F_arr = np.asarray(F_total, dtype=np.float64)
    if F_arr.ndim == 0:
        s = 0.5 * float(F_arr) * (K1 + K2)
    else:
        s = 0.5 * F_arr[None, :] * (K1 + K2)
    return _apply_saturation_np(s / T[:, None], mode=mode)


def area_kernel_q(
    coords_q: Sequence[tuple[Fraction, Fraction]],
    c_q: tuple[Fraction, Fraction],
    r_sens: Fraction = R_SENS_Q,
) -> list[Fraction]:
    """Exact rational 9-pt finite-area Lorentzian kernel for one contact point c_q."""
    out: list[Fraction] = []
    for xi in coords_q:
        if r_sens == ZERO:
            d2 = (xi[0] - c_q[0]) ** 2 + (xi[1] - c_q[1]) ** 2
            out.append(ONE / (ONE + d2))
        else:
            acc = ZERO
            for qx, qy, wq in SENS_QUAD_Q:
                px = xi[0] + r_sens * qx
                py = xi[1] + r_sens * qy
                d2 = (px - c_q[0]) ** 2 + (py - c_q[1]) ** 2
                acc += wq / (ONE + d2)
            out.append(acc)
    return out


def _apply_saturation_q(u: Fraction, mode: str) -> Fraction:
    if mode == "hard":
        return min(ONE, max(ZERO, u))
    if mode == "soft":
        u_pos = max(ZERO, u)
        return u_pos / (ONE + u_pos)
    raise ValueError(f"Unsupported saturation mode: {mode}")


def observe_q(
    coords_q: Sequence[tuple[Fraction, Fraction]],
    thr_q: Sequence[Fraction],
    F_q: Fraction,
    c_q: tuple[Fraction, Fraction],
    mode: str = "hard",
    r_sens: Fraction = R_SENS_Q,
) -> list[Fraction]:
    """Exact rational single-point sensor readouts strictly in [0, 1]."""
    ks = area_kernel_q(coords_q, c_q, r_sens=r_sens)
    return [_apply_saturation_q((F_q * k_val) / ti, mode=mode) for k_val, ti in zip(ks, thr_q)]


def observe_two_point_exact(
    coords_q: Sequence[tuple[Fraction, Fraction]],
    thr_q: Sequence[Fraction],
    F_total_q: Fraction,
    c1_q: tuple[Fraction, Fraction],
    c2_q: tuple[Fraction, Fraction],
    mode: str = "hard",
    r_sens: Fraction = R_SENS_Q,
) -> list[Fraction]:
    """Exact rational two-point TPD readouts: linear mechanical superposition BEFORE clipping."""
    k1 = area_kernel_q(coords_q, c1_q, r_sens=r_sens)
    k2 = area_kernel_q(coords_q, c2_q, r_sens=r_sens)
    out: list[Fraction] = []
    for a, b, ti in zip(k1, k2, thr_q):
        s_i = HALF * F_total_q * (a + b)
        out.append(_apply_saturation_q(s_i / ti, mode=mode))
    return out


def noise_bound_const_np(T: np.ndarray, delta: float = 0.02) -> np.ndarray:
    """Constant per-channel output noise bound delta_i = 0.02."""
    return np.full(T.shape, float(delta), dtype=np.float64)


def noise_bound_gain_np(T: np.ndarray, d0: float = 0.01, d1: float = 0.01) -> np.ndarray:
    """Input-equivalent gain noise bound delta_i(T_i) = 0.01 + 0.01 / T_i."""
    return float(d0) + float(d1) / np.asarray(T, dtype=np.float64)


def noise_bound_const_q(thr_q: Sequence[Fraction], delta: Fraction = Fraction(1, 50)) -> list[Fraction]:
    return [delta for _ in thr_q]


def noise_bound_gain_q(
    thr_q: Sequence[Fraction],
    d0: Fraction = Fraction(1, 100),
    d1: Fraction = Fraction(1, 100),
) -> list[Fraction]:
    return [d0 + d1 / ti for ti in thr_q]
