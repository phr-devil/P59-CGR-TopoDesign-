"""Floating-point collision candidate solver using SciPy HiGHS (Stage 0 skeleton).

Strict engineering separation:
- This module ONLY produces candidate certificates (`exact_verified=False` ALWAYS).
- Only `src/verify_cert.py` (pure Python `fractions.Fraction`) may certify
  `exact_verified=True`.
- Infeasible or numerically ambiguous branches MUST return `CertStatus.UNRESOLVED`
  (never `CertStatus.SEPARATED` without an independently verified dual certificate).
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any, Optional, Sequence

import numpy as np
from scipy.optimize import linprog

from src.schemas import (
    CertStatus,
    CertificationResult,
    TaskRiskSpec,
    to_fraction,
    to_rational_str,
    vector_to_rational_strings,
)


def _rationalize_nonneg_load(
    vec: np.ndarray,
    p_min: Fraction,
    p_max: Fraction,
    max_denominator: Optional[int] = None,
) -> list[Fraction]:
    """Convert a floating-point load vector to an exact non-negative Fraction vector.

    This is purely a candidate-generation post-processing step (never used by the
    independent verifier). It clips tiny negative solver dust and, when the sum
    sits outside [p_min, p_max] due to floating-point rounding, rescales in exact
    rational arithmetic to land cleanly inside [p_min, p_max].
    """
    fracs: list[Fraction] = []
    for raw in vec:
        val = float(raw)
        if val <= 0.0:
            fracs.append(Fraction(0))
        else:
            f = Fraction(val)
            if max_denominator is not None:
                f = f.limit_denominator(max_denominator)
            fracs.append(f)

    total = sum(fracs, Fraction(0))
    if total > 0:
        if p_min == p_max and total != p_max:
            scale = p_max / total
            fracs = [f * scale for f in fracs]
        elif total > p_max:
            scale = p_max / total
            fracs = [f * scale for f in fracs]
        elif total < p_min:
            scale = p_min / total
            fracs = [f * scale for f in fracs]
    return fracs


def _build_collision_constraints(
    K: np.ndarray,
    epsilon: float,
    risk_spec: TaskRiskSpec,
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Build linear inequality system A_ub @ [p1; p2] <= b_ub for collision search."""
    m, n = K.shape
    c = np.array([float(Fraction(w)) for w in risk_spec.risk_weights], dtype=np.float64)
    p_min = float(Fraction(risk_spec.total_load_min))
    p_max = float(Fraction(risk_spec.total_load_max))
    two_eps = 2.0 * float(epsilon)

    rows: list[np.ndarray] = []
    rhs: list[float] = []
    row_tags: list[str] = []

    # 1. Observation indistinguishability:
    #    K p1 - K p2 <= 2*eps  and  -K p1 + K p2 <= 2*eps
    rows.append(np.hstack([K, -K]))
    rhs.extend([two_eps] * m)
    row_tags.extend([f"obs_pos_{i}" for i in range(m)])

    rows.append(np.hstack([-K, K]))
    rhs.extend([two_eps] * m)
    row_tags.extend([f"obs_neg_{i}" for i in range(m)])

    # 2. Total load bounds: p_min <= 1^T p1 <= p_max, p_min <= 1^T p2 <= p_max
    ones_n = np.ones((1, n), dtype=np.float64)
    zeros_n = np.zeros((1, n), dtype=np.float64)

    rows.append(np.hstack([ones_n, zeros_n]))
    rhs.append(p_max)
    row_tags.append("load_p1_max")

    rows.append(np.hstack([-ones_n, zeros_n]))
    rhs.append(-p_min)
    row_tags.append("load_p1_min")

    rows.append(np.hstack([zeros_n, ones_n]))
    rhs.append(p_max)
    row_tags.append("load_p2_max")

    rows.append(np.hstack([zeros_n, -ones_n]))
    rhs.append(-p_min)
    row_tags.append("load_p2_min")

    # 3. Task risk violation constraints
    c_row = c.reshape(1, n)
    if risk_spec.mode == "linear_gap":
        margin = float(Fraction(risk_spec.risk_margin))  # type: ignore[arg-type]
        # c^T (p1 - p2) >= margin  <=>  -c^T p1 + c^T p2 <= -margin
        rows.append(np.hstack([-c_row, c_row]))
        rhs.append(-margin)
        row_tags.append("risk_linear_gap")
    elif risk_spec.mode == "safe_vs_danger":
        safe_u = float(Fraction(risk_spec.safe_upper))  # type: ignore[arg-type]
        danger_l = float(Fraction(risk_spec.danger_lower))  # type: ignore[arg-type]
        # c^T p1 <= safe_upper
        rows.append(np.hstack([c_row, zeros_n]))
        rhs.append(safe_u)
        row_tags.append("risk_p1_safe_upper")
        # c^T p2 >= danger_lower  <=>  -c^T p2 <= -danger_lower
        rows.append(np.hstack([zeros_n, -c_row]))
        rhs.append(-danger_l)
        row_tags.append("risk_p2_danger_lower")
    else:
        raise ValueError(f"Unsupported TaskRiskSpec mode: {risk_spec.mode}")

    A_ub = np.vstack(rows)
    b_ub = np.asarray(rhs, dtype=np.float64)
    return A_ub, b_ub, row_tags


def extract_farkas_dual_hook(
    A_ub: np.ndarray,
    b_ub: np.ndarray,
    row_tags: list[str],
) -> tuple[Optional[dict[str, list[str]]], dict[str, Any]]:
    """Reserved dual-multiplier extraction hook for T01 separation certificates.

    Solves the always-feasible Phase-I LP:
        min  s
        s.t. A_ub x - s * 1 <= b_ub,  x >= 0,  s >= 0.
    When the primal system is infeasible, s* > 0 and the HiGHS dual marginals
    y = -ineqlin.marginals >= 0 provide a candidate Farkas ray satisfying
    y^T A_ub >= 0 and y^T b_ub = -s* < 0.

    Note: In Stage 0 (before T01 dual verification is implemented), these dual
    multipliers are recorded strictly as unverified candidate metadata; the
    resulting status MUST remain `CertStatus.UNRESOLVED`.
    """
    n_rows, n_vars = A_ub.shape
    c_obj = np.zeros(n_vars + 1, dtype=np.float64)
    c_obj[-1] = 1.0  # minimize slack s

    A_phase1 = np.hstack([A_ub, -np.ones((n_rows, 1), dtype=np.float64)])
    bounds = [(0.0, None)] * (n_vars + 1)

    res = linprog(c=c_obj, A_ub=A_phase1, b_ub=b_ub, bounds=bounds, method="highs")
    info: dict[str, Any] = {
        "phase1_success": bool(res.success),
        "phase1_status": int(res.status),
        "phase1_message": str(res.message),
        "phase1_min_slack": None if res.fun is None else float(res.fun),
        "row_tags": row_tags,
    }
    if not res.success or res.ineqlin is None or res.ineqlin.marginals is None:
        return None, info

    # SciPy HiGHS convention: for min c^T x s.t. A_ub x <= b_ub, dual marginals <= 0
    y_dual = np.maximum(0.0, -np.asarray(res.ineqlin.marginals, dtype=np.float64))
    dual_payload = {
        "ineq_farkas_y": vector_to_rational_strings(y_dual),
    }
    return dual_payload, info


def find_collision_candidate(
    K: np.ndarray,
    kappa: Sequence[float] | np.ndarray,
    epsilon: float,
    risk_spec: TaskRiskSpec,
    *,
    rational_max_denominator: Optional[int] = 10**9,
    extract_dual_on_infeasible: bool = True,
) -> CertificationResult:
    """Search for a ghost-collision witness pair (p1, p2) via SciPy HiGHS.

    Solves a normalized Chebyshev interior-margin LP:
        max  eta in [0, 1]
        s.t. |K (p1 - p2)|_inf + (2 * epsilon) * eta <= 2 * epsilon,
             p1 >= 0, p2 >= 0,
             p_min <= 1^T p1 <= p_max,
             p_min <= 1^T p2 <= p_max,
             task risk violation(p1, p2) with interior margin risk_scale * eta.

    Maximizing `eta` drives the candidate into the strict interior of both the
    observation and task-risk constraints simultaneously whenever possible,
    preventing boundary floating-point dust from failing zero-tolerance exact
    `Fraction` verification. `exact_verified` is ALWAYS `False` on output.
    """
    K_arr = np.asarray(K, dtype=np.float64)
    if K_arr.ndim != 2:
        raise ValueError(f"Kernel matrix K must be 2D, got shape {K_arr.shape}")
    m, n = K_arr.shape

    kappa_arr = np.asarray(kappa, dtype=np.float64).reshape(-1)
    if kappa_arr.shape[0] != m:
        raise ValueError(
            f"kappa length ({kappa_arr.shape[0]}) must match K rows ({m})"
        )
    if np.any(kappa_arr < 0.0):
        raise ValueError("Heterogeneous thresholds kappa must be non-negative")

    eps_val = float(epsilon)
    if eps_val < 0.0:
        raise ValueError(f"epsilon must be non-negative, got {epsilon}")

    risk_spec.validate(n_loads=n)

    # Build base inequality system A_ub @ [p1; p2] <= b_ub
    A_base, b_base, row_tags = _build_collision_constraints(K_arr, eps_val, risk_spec)

    # Normalized Chebyshev interior-margin LP:
    # Maximize eta in [0, 1] such that observation AND task-risk inequalities all gain
    # simultaneous strictly positive interior slack whenever a strictly interior witness exists.
    # This prevents floating-point rounding dust (~1e-16) on active boundaries from breaking
    # zero-tolerance exact `Fraction` verification.
    n_rows = A_base.shape[0]
    margin_col = np.zeros((n_rows, 1), dtype=np.float64)

    # Scale observation margin by 2*eps (0 when eps == 0 so exact nullspace stays exact)
    obs_scale = 2.0 * eps_val
    margin_col[: 2 * m, 0] = obs_scale

    # Scale task-risk margin by characteristic risk scale
    if risk_spec.mode == "linear_gap":
        risk_scale = max(abs(float(Fraction(risk_spec.risk_margin))), 1.0)  # type: ignore[arg-type]
    else:
        safe_u = float(Fraction(risk_spec.safe_upper))  # type: ignore[arg-type]
        danger_l = float(Fraction(risk_spec.danger_lower))  # type: ignore[arg-type]
        risk_scale = max(abs(danger_l - safe_u), 1.0)

    for idx, tag in enumerate(row_tags):
        if tag.startswith("risk_"):
            margin_col[idx, 0] = risk_scale

    A_aug = np.hstack([A_base, margin_col])
    b_aug = b_base.copy()

    c_obj = np.zeros(2 * n + 1, dtype=np.float64)
    c_obj[-1] = -1.0  # maximize interior margin eta

    bounds = [(0.0, None)] * (2 * n) + [(0.0, 1.0)]

    res = linprog(c=c_obj, A_ub=A_aug, b_ub=b_aug, bounds=bounds, method="highs")

    solver_info: dict[str, Any] = {
        "solver": "scipy.optimize.linprog(method='highs')",
        "highs_status": int(res.status),
        "highs_success": bool(res.success),
        "highs_message": str(res.message),
        "kernel_shape": [int(m), int(n)],
        "max_interior_margin_eta": None if res.fun is None else float(-res.fun),
    }

    eps_str = to_rational_str(to_fraction(eps_val))
    kappa_strs = vector_to_rational_strings(kappa_arr)

    if res.success and res.x is not None:
        p1_raw = res.x[:n]
        p2_raw = res.x[n : 2 * n]
        p_min_f = Fraction(risk_spec.total_load_min)
        p_max_f = Fraction(risk_spec.total_load_max)

        p1_frac = _rationalize_nonneg_load(
            p1_raw, p_min_f, p_max_f, max_denominator=rational_max_denominator
        )
        p2_frac = _rationalize_nonneg_load(
            p2_raw, p_min_f, p_max_f, max_denominator=rational_max_denominator
        )

        return CertificationResult(
            status=CertStatus.UNRESOLVED,  # Unverified until verify_cert.py certifies it
            exact_verified=False,
            candidate_status=CertStatus.COLLISION,
            p1_rational=vector_to_rational_strings(p1_frac),
            p2_rational=vector_to_rational_strings(p2_frac),
            dual_multipliers_rational=None,
            epsilon_rational=eps_str,
            kappa_rational=kappa_strs,
            solver_info=solver_info,
            verification_log={"note": "Candidate only; pending exact Fraction verification."},
        )

    # Infeasible or numerically unresolved branch: NEVER return SEPARATED in Stage 0!
    dual_payload: Optional[dict[str, list[str]]] = None
    if extract_dual_on_infeasible and res.status == 2:
        dual_payload, phase1_info = extract_farkas_dual_hook(A_base, b_base, row_tags)
        solver_info["farkas_dual_hook"] = phase1_info

    return CertificationResult(
        status=CertStatus.UNRESOLVED,
        exact_verified=False,
        candidate_status=CertStatus.UNRESOLVED,
        p1_rational=None,
        p2_rational=None,
        dual_multipliers_rational=dual_payload,
        epsilon_rational=eps_str,
        kappa_rational=kappa_strs,
        solver_info=solver_info,
        verification_log={
            "note": (
                "Primal candidate search did not find a collision (infeasible or unresolved). "
                "Marked UNRESOLVED per Stage 0 safety rule; dual hook reserved for T01."
            )
        },
    )
