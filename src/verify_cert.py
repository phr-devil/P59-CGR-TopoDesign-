"""Zero-dependency exact rational certificate verifier (`fractions.Fraction` only).

Engineering redlines enforced unconditionally:
1. Uses ONLY the Python standard library (`fractions.Fraction`, etc.) — zero
   third-party libraries and zero external optimizers.
2. Zero numerical tolerance: every constraint is verified with exact rational
   arithmetic (`<=`, `>=`, `abs(...)`).
3. If any check fails or the candidate is missing/unresolved, returns
   `CertStatus.UNRESOLVED` with `exact_verified=False`. NEVER upgrades
   `UNRESOLVED` to `SEPARATED` and NEVER relaxes bounds.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any, Sequence

if __package__ in (None, ""):
    # Allow `python src/verify_cert.py` (stdlib-only path bootstrap).
    import pathlib
    import sys

    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.schemas import (
    CertStatus,
    CertificationResult,
    TaskRiskSpec,
    rational_strings_to_fractions,
    rational_strings_to_matrix,
    to_rational_str,
)


def _exact_matvec(
    K: Sequence[Sequence[Fraction]],
    x: Sequence[Fraction],
) -> list[Fraction]:
    """Compute exact rational matrix-vector product K @ x."""
    out: list[Fraction] = []
    for row in K:
        acc = Fraction(0)
        for a, b in zip(row, x):
            acc += a * b
        out.append(acc)
    return out


def _exact_dot(a: Sequence[Fraction], b: Sequence[Fraction]) -> Fraction:
    """Compute exact rational inner product a^T b."""
    acc = Fraction(0)
    for u, v in zip(a, b):
        acc += u * v
    return acc


def verify_collision_certificate(
    K_rational: Sequence[Sequence[str]],
    kappa_rational: Sequence[str],
    epsilon_rational: str,
    risk_spec: TaskRiskSpec,
    candidate: CertificationResult,
) -> CertificationResult:
    """Independently verify a `COLLISION` witness (p1, p2) in exact `Fraction` arithmetic.

    Verified conditions (all exact, zero tolerance):
    1. Non-negativity: `p1 >= 0`, `p2 >= 0`.
    2. Total load bounds: `p_min <= sum(p1) <= p_max` and `p_min <= sum(p2) <= p_max`.
    3. Observation indistinguishability: `|K p1 - K p2|_inf <= 2 * epsilon`.
    4. Task risk violation:
       - `linear_gap`: `c^T (p1 - p2) >= risk_margin`.
       - `safe_vs_danger`: `c^T p1 <= safe_upper` and `c^T p2 >= danger_lower`.
    """
    K = rational_strings_to_matrix(K_rational)
    m = len(K)
    if m == 0:
        raise ValueError("Kernel matrix K_rational must have at least one row")
    n = len(K[0])
    if n == 0 or any(len(row) != n for row in K):
        raise ValueError("Kernel matrix K_rational must be rectangular and non-empty")

    kappa = rational_strings_to_fractions(kappa_rational)
    if len(kappa) != m:
        raise ValueError(f"kappa_rational length ({len(kappa)}) != m ({m})")
    if any(kv < 0 for kv in kappa):
        raise ValueError("All heterogeneous thresholds kappa must be >= 0")

    eps = Fraction(epsilon_rational.strip())
    if eps < 0:
        raise ValueError(f"epsilon must be >= 0, got {epsilon_rational}")

    risk_spec.validate(n_loads=n)

    base_kwargs: dict[str, Any] = {
        "candidate_status": candidate.candidate_status,
        "p1_rational": candidate.p1_rational,
        "p2_rational": candidate.p2_rational,
        "dual_multipliers_rational": candidate.dual_multipliers_rational,
        "epsilon_rational": to_rational_str(eps),
        "kappa_rational": [to_rational_str(k) for k in kappa],
        "solver_info": dict(candidate.solver_info),
    }

    # Refuse to certify if no COLLISION witness was proposed
    if (
        candidate.candidate_status != CertStatus.COLLISION
        or candidate.p1_rational is None
        or candidate.p2_rational is None
    ):
        return CertificationResult(
            status=CertStatus.UNRESOLVED,
            exact_verified=False,
            verification_log={
                "verified_by": "src.verify_cert.verify_collision_certificate (fractions.Fraction)",
                "reason": "No COLLISION witness pair (p1, p2) provided; safe abstention UNRESOLVED.",
                "all_checks_passed": False,
            },
            **base_kwargs,
        )

    p1 = rational_strings_to_fractions(candidate.p1_rational)
    p2 = rational_strings_to_fractions(candidate.p2_rational)
    if len(p1) != n or len(p2) != n:
        return CertificationResult(
            status=CertStatus.UNRESOLVED,
            exact_verified=False,
            verification_log={
                "verified_by": "src.verify_cert.verify_collision_certificate (fractions.Fraction)",
                "reason": f"Dimension mismatch: len(p1)={len(p1)}, len(p2)={len(p2)}, expected n={n}.",
                "all_checks_passed": False,
            },
            **base_kwargs,
        )

    # 1. Non-negativity
    min_p1 = min(p1)
    min_p2 = min(p2)
    check_nonneg_p1 = min_p1 >= 0
    check_nonneg_p2 = min_p2 >= 0

    # 2. Total load constraints
    sum_p1 = sum(p1, Fraction(0))
    sum_p2 = sum(p2, Fraction(0))
    p_min = Fraction(risk_spec.total_load_min)
    p_max = Fraction(risk_spec.total_load_max)
    check_load_p1 = p_min <= sum_p1 <= p_max
    check_load_p2 = p_min <= sum_p2 <= p_max

    # 3. Observation indistinguishability: |K p1 - K p2|_inf <= 2 * eps
    y1 = _exact_matvec(K, p1)
    y2 = _exact_matvec(K, p2)
    obs_diffs = [abs(a - b) for a, b in zip(y1, y2)]
    max_obs_diff = max(obs_diffs)
    two_eps = Fraction(2) * eps
    check_indistinguishable = max_obs_diff <= two_eps

    # Audit heterogeneous thresholded channel outputs max(0, y_i - kappa_i) for T01 readiness
    zero = Fraction(0)
    phi1 = [y - k if y > k else zero for y, k in zip(y1, kappa)]
    phi2 = [y - k if y > k else zero for y, k in zip(y2, kappa)]
    max_thresh_diff = max(abs(a - b) for a, b in zip(phi1, phi2))

    # 4. Task risk violation condition
    c = rational_strings_to_fractions(risk_spec.risk_weights)
    r1 = _exact_dot(c, p1)
    r2 = _exact_dot(c, p2)

    risk_details: dict[str, Any] = {
        "mode": risk_spec.mode,
        "c_dot_p1": to_rational_str(r1),
        "c_dot_p2": to_rational_str(r2),
    }
    if risk_spec.mode == "linear_gap":
        margin = Fraction(risk_spec.risk_margin)  # type: ignore[arg-type]
        gap = r1 - r2
        check_risk = gap >= margin
        risk_details["gap_c_p1_minus_p2"] = to_rational_str(gap)
        risk_details["required_margin"] = to_rational_str(margin)
    elif risk_spec.mode == "safe_vs_danger":
        safe_u = Fraction(risk_spec.safe_upper)  # type: ignore[arg-type]
        danger_l = Fraction(risk_spec.danger_lower)  # type: ignore[arg-type]
        check_risk = (r1 <= safe_u) and (r2 >= danger_l)
        risk_details["safe_upper"] = to_rational_str(safe_u)
        risk_details["danger_lower"] = to_rational_str(danger_l)
        risk_details["p1_is_safe"] = r1 <= safe_u
        risk_details["p2_is_danger"] = r2 >= danger_l
    else:
        raise ValueError(f"Unsupported TaskRiskSpec mode: {risk_spec.mode}")

    checks = {
        "p1_nonneg": check_nonneg_p1,
        "p2_nonneg": check_nonneg_p2,
        "p1_total_load": check_load_p1,
        "p2_total_load": check_load_p2,
        "obs_indistinguishable_linf_le_2eps": check_indistinguishable,
        "task_risk_violated": check_risk,
    }
    all_passed = all(checks.values())

    verification_log: dict[str, Any] = {
        "verified_by": "src.verify_cert.verify_collision_certificate (fractions.Fraction)",
        "checks": checks,
        "all_checks_passed": all_passed,
        "exact_metrics": {
            "min_p1": to_rational_str(min_p1),
            "min_p2": to_rational_str(min_p2),
            "sum_p1": to_rational_str(sum_p1),
            "sum_p2": to_rational_str(sum_p2),
            "total_load_bounds": [to_rational_str(p_min), to_rational_str(p_max)],
            "max_obs_diff_linf": to_rational_str(max_obs_diff),
            "allowed_2eps": to_rational_str(two_eps),
            "obs_slack_2eps_minus_diff": to_rational_str(two_eps - max_obs_diff),
            "max_thresholded_diff_linf": to_rational_str(max_thresh_diff),
            "risk": risk_details,
        },
    }

    if all_passed:
        return CertificationResult(
            status=CertStatus.COLLISION,
            exact_verified=True,
            verification_log=verification_log,
            **base_kwargs,
        )

    return CertificationResult(
        status=CertStatus.UNRESOLVED,
        exact_verified=False,
        verification_log=verification_log,
        **base_kwargs,
    )


# =============================================================================
# Run01: Exact Farkas dual verification, branch-tree completeness, and minimax
# sandwich proofs. Pure stdlib `fractions.Fraction`; floats are REJECTED.
# =============================================================================
#
# Linear system convention (variables x in Q^n):
#     A_ub x <= b_ub,   A_eq x == b_eq,   x_j >= 0 for j not in free_vars.
#
# Farkas infeasibility certificate (y_ub >= 0, y_eq free):
#     g = A_ub^T y_ub + A_eq^T y_eq,
#     g_j >= 0 for nonneg columns, g_j == 0 for free columns,
#     b_ub^T y_ub + b_eq^T y_eq < 0   (strict).
# Proof: any feasible x gives 0 <= g^T x = y^T A x <= y^T b < 0, contradiction.
#
# Branch spec (`spec`, dict, all numbers as exact rational strings / ints):
#     {
#       "n_vars": int,
#       "free_vars": [int, ...],
#       "base": {"A_ub": [[..]], "b_ub": [..], "A_eq": [[..]], "b_eq": [..]},
#       "branches": {
#          "<sid>": {
#             "split_row": {"a": [..], "t": "..."},      # below: a.x <= t ; above: a.x >= t
#             "below": {"A_ub":..,"b_ub":..,"A_eq":..,"b_eq":..},   # optional extras
#             "above": {...}
#          }, ...
#       },
#       "objective": [..]   # optional, for minimax: maximize c.x
#     }
# Branch tree (`tree`, dict):
#     internal: {"split": "<sid>", "children": {"below": node, "above": node}}
#     leaf    : {"leaf": "farkas" | "dual_bound", "y_ub": [..], "y_eq": [..]}
#
# The verifier REBUILDS each leaf system from `spec` + the root-to-leaf path
# (base rows, then for each split in path order: partition row, then extras).
# Certificate-supplied matrices are never trusted. Partition rows are generated
# from a single `split_row`, so `below` and `above` are exact complements and
# their union covers Q^n (closed cover). A leaf that leaves some sensors
# unassigned is a relaxation of all its completions, so its certificate covers
# all of them.

BRANCH_STATES = ("below", "above")


def _F(value: Any) -> Fraction:
    """Strict exact conversion. Floats are rejected to forbid tolerance leaks."""
    if isinstance(value, bool):
        raise TypeError("bool is not a rational value")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, str):
        return Fraction(value.strip())
    raise TypeError(
        f"Exact verifier rejects {type(value).__name__} input {value!r}; "
        "use rational strings, ints, or Fraction."
    )


def _vec(values: Sequence[Any] | None) -> list[Fraction]:
    return [] if values is None else [_F(v) for v in values]


def _mat(rows: Sequence[Sequence[Any]] | None, n_cols: int) -> list[list[Fraction]]:
    out: list[list[Fraction]] = []
    for row in rows or []:
        r = _vec(row)
        if len(r) != n_cols:
            raise ValueError(f"Row length {len(r)} != n_vars {n_cols}")
        out.append(r)
    return out


def _infer_n_cols(A_ub: Sequence[Sequence[Any]] | None, A_eq: Sequence[Sequence[Any]] | None) -> int:
    for M in (A_ub, A_eq):
        if M:
            return len(M[0])
    raise ValueError("Cannot infer variable count from empty A_ub and A_eq")


def verify_farkas_leaf(
    A_ub: Sequence[Sequence[Any]] | None,
    b_ub: Sequence[Any] | None,
    y_frac: Sequence[Any] | None,
    *,
    A_eq: Sequence[Sequence[Any]] | None = None,
    b_eq: Sequence[Any] | None = None,
    y_eq: Sequence[Any] | None = None,
    free_vars: Sequence[int] = (),
    n_vars: int | None = None,
) -> dict[str, Any]:
    """Exactly verify a Farkas infeasibility certificate for one leaf system."""
    log: dict[str, Any] = {"valid": False}
    try:
        n = n_vars if n_vars is not None else _infer_n_cols(A_ub, A_eq)
        Aub = _mat(A_ub, n)
        bub = _vec(b_ub)
        Aeq = _mat(A_eq, n)
        beq = _vec(b_eq)
        yu = _vec(y_frac)
        ye = _vec(y_eq) if y_eq is not None else [Fraction(0)] * len(Aeq)
        free = set(int(j) for j in free_vars)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        log["reason"] = f"Malformed input: {exc}"
        return log

    if len(bub) != len(Aub) or len(yu) != len(Aub):
        log["reason"] = f"Dimension mismatch: rows={len(Aub)}, b_ub={len(bub)}, y_ub={len(yu)}"
        return log
    if len(beq) != len(Aeq) or len(ye) != len(Aeq):
        log["reason"] = f"Dimension mismatch: eq rows={len(Aeq)}, b_eq={len(beq)}, y_eq={len(ye)}"
        return log
    if any(j < 0 or j >= n for j in free):
        log["reason"] = "free_vars index out of range"
        return log

    y_nonneg = all(v >= 0 for v in yu)

    g = [Fraction(0)] * n
    for row, yi in zip(Aub, yu):
        if yi:
            for j in range(n):
                g[j] += row[j] * yi
    for row, yi in zip(Aeq, ye):
        if yi:
            for j in range(n):
                g[j] += row[j] * yi

    bad_nonneg = [j for j in range(n) if j not in free and g[j] < 0]
    bad_free = [j for j in sorted(free) if g[j] != 0]
    b_dot_y = sum((bi * yi for bi, yi in zip(bub, yu)), Fraction(0)) + sum(
        (bi * yi for bi, yi in zip(beq, ye)), Fraction(0)
    )
    strict_negative = b_dot_y < 0

    log.update(
        {
            "checks": {
                "y_ub_nonneg": y_nonneg,
                "ATy_nonneg_on_nonneg_cols": not bad_nonneg,
                "ATy_zero_on_free_cols": not bad_free,
                "bTy_strictly_negative": strict_negative,
            },
            "b_dot_y": to_rational_str(b_dot_y),
            "violating_nonneg_cols": bad_nonneg,
            "violating_free_cols": bad_free,
        }
    )
    log["valid"] = bool(y_nonneg and not bad_nonneg and not bad_free and strict_negative)
    return log


def verify_dual_bound_leaf(
    A_ub: Sequence[Sequence[Any]] | None,
    b_ub: Sequence[Any] | None,
    y_frac: Sequence[Any] | None,
    c: Sequence[Any],
    bound: Any,
    *,
    A_eq: Sequence[Sequence[Any]] | None = None,
    b_eq: Sequence[Any] | None = None,
    y_eq: Sequence[Any] | None = None,
    free_vars: Sequence[int] = (),
    n_vars: int | None = None,
) -> dict[str, Any]:
    """Exactly verify weak-duality upper bound: c.x <= bound on the leaf system.

    Requires y_ub >= 0, g = A^T y with g_j >= c_j (nonneg cols), g_j == c_j
    (free cols), and b^T y <= bound. Then c.x <= g.x = y^T A x <= y^T b <= bound.
    """
    log: dict[str, Any] = {"valid": False}
    try:
        n = n_vars if n_vars is not None else _infer_n_cols(A_ub, A_eq)
        Aub = _mat(A_ub, n)
        bub = _vec(b_ub)
        Aeq = _mat(A_eq, n)
        beq = _vec(b_eq)
        yu = _vec(y_frac)
        ye = _vec(y_eq) if y_eq is not None else [Fraction(0)] * len(Aeq)
        cc = _vec(c)
        R = _F(bound)
        free = set(int(j) for j in free_vars)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        log["reason"] = f"Malformed input: {exc}"
        return log
    if len(cc) != n or len(yu) != len(Aub) or len(bub) != len(Aub) or len(ye) != len(Aeq) or len(beq) != len(Aeq):
        log["reason"] = "Dimension mismatch"
        return log

    g = [Fraction(0)] * n
    for row, yi in zip(Aub, yu):
        for j in range(n):
            g[j] += row[j] * yi
    for row, yi in zip(Aeq, ye):
        for j in range(n):
            g[j] += row[j] * yi
    b_dot_y = sum((bi * yi for bi, yi in zip(bub, yu)), Fraction(0)) + sum(
        (bi * yi for bi, yi in zip(beq, ye)), Fraction(0)
    )
    checks = {
        "y_ub_nonneg": all(v >= 0 for v in yu),
        "ATy_ge_c_on_nonneg_cols": all(g[j] >= cc[j] for j in range(n) if j not in free),
        "ATy_eq_c_on_free_cols": all(g[j] == cc[j] for j in free),
        "bTy_le_bound": b_dot_y <= R,
    }
    log.update({"checks": checks, "b_dot_y": to_rational_str(b_dot_y), "bound": to_rational_str(R)})
    log["valid"] = all(checks.values())
    return log


def _block(d: dict[str, Any] | None, n: int) -> tuple[list, list, list, list]:
    d = d or {}
    return (
        _mat(d.get("A_ub"), n),
        _vec(d.get("b_ub")),
        _mat(d.get("A_eq"), n),
        _vec(d.get("b_eq")),
    )


def build_leaf_system(spec: dict[str, Any], path: Sequence[tuple[str, str]]) -> dict[str, Any]:
    """Rebuild the exact leaf system from spec + (sid, state) path. Never trusts the cert."""
    n = int(spec["n_vars"])
    A_ub, b_ub, A_eq, b_eq = _block(spec.get("base"), n)
    A_ub, b_ub, A_eq, b_eq = list(A_ub), list(b_ub), list(A_eq), list(b_eq)
    branches = spec.get("branches", {})
    for sid, state in path:
        br = branches[sid]
        a = _vec(br["split_row"]["a"])
        t = _F(br["split_row"]["t"])
        if len(a) != n:
            raise ValueError(f"split_row for {sid} has length {len(a)} != n_vars {n}")
        if state == "below":
            A_ub.append(a)
            b_ub.append(t)
        elif state == "above":
            A_ub.append([-v for v in a])
            b_ub.append(-t)
        else:
            raise ValueError(f"Unknown branch state {state!r}")
        eA_ub, eb_ub, eA_eq, eb_eq = _block(br.get(state), n)
        A_ub.extend(eA_ub)
        b_ub.extend(eb_ub)
        A_eq.extend(eA_eq)
        b_eq.extend(eb_eq)
    return {"n_vars": n, "A_ub": A_ub, "b_ub": b_ub, "A_eq": A_eq, "b_eq": b_eq,
            "free_vars": list(spec.get("free_vars", []))}


def _walk_tree(
    spec: dict[str, Any],
    node: Any,
    path: list[tuple[str, str]],
    leaf_checker,
    report: dict[str, Any],
) -> bool:
    """Recursively validate tree structure (cover completeness) and every leaf."""
    branches = spec.get("branches", {})
    path_str = "/".join(f"{s}:{st}" for s, st in path) or "<root>"
    if not isinstance(node, dict):
        report["errors"].append(f"{path_str}: node is not a dict")
        return False
    if "split" in node:
        sid = str(node["split"])
        if sid not in branches:
            report["errors"].append(f"{path_str}: split on unknown sensor {sid!r}")
            return False
        if any(s == sid for s, _ in path):
            report["errors"].append(f"{path_str}: sensor {sid!r} split twice on one path")
            return False
        children = node.get("children")
        if not isinstance(children, dict) or set(children.keys()) != set(BRANCH_STATES):
            got = None if not isinstance(children, dict) else sorted(children.keys())
            report["errors"].append(f"{path_str}: split {sid!r} must have exactly children {list(BRANCH_STATES)}, got {got}")
            return False
        report["internal_nodes"] += 1
        ok = True
        for state in BRANCH_STATES:
            ok = _walk_tree(spec, children[state], path + [(sid, state)], leaf_checker, report) and ok
        return ok
    if "leaf" in node:
        report["leaves"] += 1
        try:
            system = build_leaf_system(spec, path)
        except (KeyError, TypeError, ValueError, ZeroDivisionError) as exc:
            report["errors"].append(f"{path_str}: cannot rebuild leaf system ({exc})")
            return False
        res = leaf_checker(node, system)
        report["leaf_logs"].append({"path": path_str, "depth": len(path), **res})
        if not res.get("valid", False):
            report["errors"].append(f"{path_str}: leaf certificate invalid ({res.get('reason', res.get('checks'))})")
            return False
        return True
    report["errors"].append(f"{path_str}: node has neither 'split' nor 'leaf'")
    return False


def _farkas_leaf_checker(node: dict[str, Any], system: dict[str, Any]) -> dict[str, Any]:
    if node.get("leaf") != "farkas":
        return {"valid": False, "reason": f"expected farkas leaf, got {node.get('leaf')!r}"}
    return verify_farkas_leaf(
        system["A_ub"], system["b_ub"], node.get("y_ub", []),
        A_eq=system["A_eq"], b_eq=system["b_eq"], y_eq=node.get("y_eq"),
        free_vars=system["free_vars"], n_vars=system["n_vars"],
    )


def verify_separated_certificate(spec: dict[str, Any], cert: Any) -> CertificationResult:
    """Verify a SEPARATED claim: complete branch cover + every leaf Farkas-infeasible.

    `cert` may be a `CertificationResult` (uses `.dual_certificate`) or a raw tree dict.
    Any failure returns UNRESOLVED with exact_verified=False.
    """
    tree = cert.dual_certificate if isinstance(cert, CertificationResult) else cert
    report: dict[str, Any] = {"internal_nodes": 0, "leaves": 0, "errors": [], "leaf_logs": []}
    ok = False
    if tree is None:
        report["errors"].append("No dual_certificate tree supplied")
    else:
        try:
            if int(spec["n_vars"]) <= 0:
                raise ValueError("n_vars must be positive")
            ok = _walk_tree(spec, tree, [], _farkas_leaf_checker, report)
        except (KeyError, TypeError, ValueError) as exc:
            report["errors"].append(f"Malformed spec: {exc}")
            ok = False
    report["all_checks_passed"] = bool(ok)
    report["verified_by"] = "src.verify_cert.verify_separated_certificate (fractions.Fraction)"
    return CertificationResult(
        status=CertStatus.SEPARATED if ok else CertStatus.UNRESOLVED,
        exact_verified=bool(ok),
        candidate_status=CertStatus.SEPARATED,
        dual_certificate=tree,
        verification_log=report,
    )


def _witness_feasible(spec: dict[str, Any], x: list[Fraction]) -> tuple[bool, dict[str, Any]]:
    """Exact primal feasibility of x: base rows, sign constraints, and per-sensor
    existence of a branch state (partition row + extras) that x satisfies."""
    n = int(spec["n_vars"])
    if len(x) != n:
        return False, {"reason": f"len(x)={len(x)} != n_vars={n}"}
    free = set(spec.get("free_vars", []))

    def dot(a, v):
        return sum((ai * vi for ai, vi in zip(a, v)), Fraction(0))

    def block_ok(A_ub, b_ub, A_eq, b_eq):
        return all(dot(r, x) <= b for r, b in zip(A_ub, b_ub)) and all(dot(r, x) == b for r, b in zip(A_eq, b_eq))

    info: dict[str, Any] = {"sign_ok": all(x[j] >= 0 for j in range(n) if j not in free)}
    info["base_ok"] = block_ok(*_block(spec.get("base"), n))
    states: dict[str, list[str]] = {}
    for sid, br in spec.get("branches", {}).items():
        a = _vec(br["split_row"]["a"])
        t = _F(br["split_row"]["t"])
        ax = dot(a, x)
        ok_states = []
        if ax <= t and block_ok(*_block(br.get("below"), n)):
            ok_states.append("below")
        if ax >= t and block_ok(*_block(br.get("above"), n)):
            ok_states.append("above")
        states[sid] = ok_states
    info["sensor_states"] = states
    feasible = info["sign_ok"] and info["base_ok"] and all(states.values())
    return bool(feasible), info


def verify_minimax_optimality(
    spec: dict[str, Any],
    R_star_frac: Any,
    witness_pair: Any,
    dual_cert: dict[str, Any],
) -> dict[str, Any]:
    """Two-sided exact sandwich proof of sup{c.x : x feasible} == R_star.

    Lower bound: witness x (or concatenated (p1, p2)) is exactly feasible with c.x == R_star.
    Upper bound: complete branch tree where every leaf carries either a Farkas
    infeasibility certificate or a weak-duality bound c.x <= R_star.
    """
    out: dict[str, Any] = {"verified": False}
    try:
        R = _F(R_star_frac)
        c = _vec(spec["objective"])
        if isinstance(witness_pair, (tuple, list)) and len(witness_pair) == 2 and isinstance(witness_pair[0], (list, tuple)):
            x = _vec(list(witness_pair[0]) + list(witness_pair[1]))
        else:
            x = _vec(witness_pair)
    except (KeyError, TypeError, ValueError, ZeroDivisionError) as exc:
        out["reason"] = f"Malformed input: {exc}"
        return out

    feasible, finfo = _witness_feasible(spec, x)
    cx = sum((ci * xi for ci, xi in zip(c, x)), Fraction(0))
    lower_ok = feasible and cx == R
    out["lower_bound"] = {"witness_feasible": feasible, "c_dot_x": to_rational_str(cx),
                          "equals_R_star": cx == R, "feasibility": finfo}

    def checker(node, system):
        kind = node.get("leaf")
        if kind == "farkas":
            return verify_farkas_leaf(system["A_ub"], system["b_ub"], node.get("y_ub", []),
                                      A_eq=system["A_eq"], b_eq=system["b_eq"], y_eq=node.get("y_eq"),
                                      free_vars=system["free_vars"], n_vars=system["n_vars"])
        if kind == "dual_bound":
            return verify_dual_bound_leaf(system["A_ub"], system["b_ub"], node.get("y_ub", []), c, R,
                                          A_eq=system["A_eq"], b_eq=system["b_eq"], y_eq=node.get("y_eq"),
                                          free_vars=system["free_vars"], n_vars=system["n_vars"])
        return {"valid": False, "reason": f"unknown leaf kind {kind!r}"}

    report: dict[str, Any] = {"internal_nodes": 0, "leaves": 0, "errors": [], "leaf_logs": []}
    try:
        upper_ok = _walk_tree(spec, dual_cert, [], checker, report)
    except (KeyError, TypeError, ValueError) as exc:
        report["errors"].append(f"Malformed spec: {exc}")
        upper_ok = False
    out["upper_bound"] = report
    out["R_star"] = to_rational_str(R)
    out["verified"] = bool(lower_ok and upper_ok)
    return out


# -----------------------------------------------------------------------------
# Self-test: `python src/verify_cert.py`
# -----------------------------------------------------------------------------

def _toy_branch_spec() -> dict[str, Any]:
    """1-variable toy (x >= 0, x <= 10) with two sensors.

    s0 split at x = 1:  below adds x >= 2 (contradiction), above adds x <= 1/2 (contradiction).
    s1 split at x = 5 (no extras).
    """
    return {
        "n_vars": 1,
        "free_vars": [],
        "base": {"A_ub": [["1"]], "b_ub": ["10"]},
        "branches": {
            "s0": {"split_row": {"a": ["1"], "t": "1"},
                   "below": {"A_ub": [["-1"]], "b_ub": ["-2"]},
                   "above": {"A_ub": [["1"]], "b_ub": ["1/2"]}},
            "s1": {"split_row": {"a": ["1"], "t": "5"}},
        },
    }


def _run_self_tests() -> int:
    results: list[tuple[str, bool, str]] = []

    # Test 1: valid Farkas leaf.  x>=0, x1+x2 <= 1, x1 >= 2.  y = [1, 1].
    A = [["1", "1"], ["-1", "0"]]
    b = ["1", "-2"]
    r = verify_farkas_leaf(A, b, ["1", "1"])
    results.append(("T1 valid Farkas leaf accepted", r["valid"] is True, f"b.y={r.get('b_dot_y')}"))

    # Test 2: rejection of weak/negative/float/non-dual certificates.
    r_zero = verify_farkas_leaf(A, b, ["0", "0"])            # b.y == 0, not strictly negative
    r_neg = verify_farkas_leaf(A, b, ["-1", "1"])            # y < 0
    r_float = verify_farkas_leaf(A, b, [1.0, 1.0])           # float input forbidden
    r_col = verify_farkas_leaf(A, b, ["1/2", "1"])           # A^T y has negative entry
    ok2 = not any(x["valid"] for x in (r_zero, r_neg, r_float, r_col))
    results.append(("T2 invalid Farkas leaves rejected (b.y=0, y<0, float, A^Ty<0)", ok2,
                    f"valid flags={[x['valid'] for x in (r_zero, r_neg, r_float, r_col)]}"))

    # Test 3: equality rows and free variables.  free x: x == 1, x <= 0.
    r_ok = verify_farkas_leaf([["1"]], ["0"], ["1"], A_eq=[["1"]], b_eq=["1"], y_eq=["-1"], free_vars=[0])
    r_bad = verify_farkas_leaf([["1"]], ["0"], ["1"], A_eq=[["1"]], b_eq=["1"], y_eq=["-2"], free_vars=[0])
    results.append(("T3 equality/free-column Farkas (accept y_eq=-1, reject y_eq=-2)",
                    r_ok["valid"] is True and r_bad["valid"] is False,
                    f"ok={r_ok['valid']}, bad={r_bad['valid']}, b.y={r_ok.get('b_dot_y')}"))

    # Test 4: complete branch tree -> SEPARATED exact_verified=True.
    # Leaf rows are rebuilt by the verifier in order: base, then per split (partition, extras).
    #   s0:below           -> [x<=10, x<=1, -x<=-2]               y=[0,1,1]   b.y=-1
    #   s0:above/s1:below  -> [x<=10, -x<=-1, x<=1/2, x<=5]       y=[0,1,1,0] b.y=-1/2
    #   s0:above/s1:above  -> [x<=10, -x<=-1, x<=1/2, -x<=-5]     y=[0,1,1,0] b.y=-1/2
    spec = _toy_branch_spec()
    tree = {"split": "s0", "children": {
        "below": {"leaf": "farkas", "y_ub": ["0", "1", "1"]},
        "above": {"split": "s1", "children": {
            "below": {"leaf": "farkas", "y_ub": ["0", "1", "1", "0"]},
            "above": {"leaf": "farkas", "y_ub": ["0", "1", "1", "0"]},
        }},
    }}
    sep = verify_separated_certificate(spec, CertificationResult(status=CertStatus.UNRESOLVED, dual_certificate=tree))
    results.append(("T4 complete branch tree -> SEPARATED, exact_verified=True",
                    sep.status == CertStatus.SEPARATED and sep.exact_verified is True,
                    f"leaves={sep.verification_log['leaves']}, internal={sep.verification_log['internal_nodes']}"))

    # Test 5: incomplete / malformed / dishonest trees -> UNRESOLVED.
    bad_trees = {
        "missing_above_child": {"split": "s0", "children": {"below": {"leaf": "farkas", "y_ub": ["0", "1", "1"]}}},
        "duplicate_split": {"split": "s0", "children": {
            "below": {"leaf": "farkas", "y_ub": ["0", "1", "1"]},
            "above": {"split": "s0", "children": {"below": {"leaf": "farkas", "y_ub": []},
                                                  "above": {"leaf": "farkas", "y_ub": []}}}}},
        "unknown_sensor": {"split": "s9", "children": {"below": {"leaf": "farkas", "y_ub": []},
                                                        "above": {"leaf": "farkas", "y_ub": []}}},
        "invalid_leaf_cert": {"split": "s0", "children": {
            "below": {"leaf": "farkas", "y_ub": ["0", "1", "1"]},
            "above": {"leaf": "farkas", "y_ub": ["0", "1", "0"]}}},       # b.y = -1 but A^T y = -1 < 0
        "root_leaf_feasible_region": {"leaf": "farkas", "y_ub": ["1"]},    # base alone is feasible
        "no_tree": None,
    }
    statuses = {}
    for name, t in bad_trees.items():
        res = verify_separated_certificate(spec, t)
        statuses[name] = (res.status.value, res.exact_verified)
    ok5 = all(s == ("UNRESOLVED", False) for s in statuses.values())
    results.append(("T5 incomplete/malformed trees -> UNRESOLVED", ok5, f"{statuses}"))

    print("=" * 72)
    print("src/verify_cert.py — exact Farkas / branch-completeness self-test")
    print("=" * 72)
    for name, ok, detail in results:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}")
        print(f"       {detail}")
    n_pass = sum(1 for _, ok, _ in results if ok)
    print(f"\nFarkas suite: {n_pass}/{len(results)} PASS")

    # Supplementary: minimax sandwich on toy (not counted in Farkas suite).
    mm_spec = {
        "n_vars": 1, "free_vars": [],
        "base": {"A_ub": [["1"]], "b_ub": ["10"]},
        "branches": {"s0": {"split_row": {"a": ["1"], "t": "1"},
                            "above": {"A_ub": [["1"]], "b_ub": ["3/2"]}}},
        "objective": ["1"],
    }
    mm_tree = {"split": "s0", "children": {
        "below": {"leaf": "dual_bound", "y_ub": ["0", "1"]},
        "above": {"leaf": "dual_bound", "y_ub": ["0", "0", "1"]}}}
    mm_ok = verify_minimax_optimality(mm_spec, "3/2", ["3/2"], mm_tree)
    mm_bad = verify_minimax_optimality(mm_spec, "1", ["1"], mm_tree)
    sup_ok = mm_ok["verified"] is True and mm_bad["verified"] is False
    print(f"[{'PASS' if sup_ok else 'FAIL'}] Supplementary minimax sandwich (R*=3/2 accepted, R*=1 rejected)")

    third_party = [m for m in ("numpy", "scipy", "torch", "skfem") if m in __import__("sys").modules]
    print(f"Third-party modules loaded: {third_party if third_party else 'none'}")
    print("=" * 72)
    return 0 if (n_pass == len(results) and sup_ok and not third_party) else 1


if __name__ == "__main__":
    raise SystemExit(_run_self_tests())
