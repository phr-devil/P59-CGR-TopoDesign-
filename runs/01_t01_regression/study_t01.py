"""Run01: T01 6-case exact minimax & Farkas dual certificate solver.

Compute/verify separation:
- Uses SciPy HiGHS on each saturation-branch leaf LP to identify optimal bases
  and infeasibility status.
- Reconstructs exact rational primal witnesses x* and dual/Farkas multipliers y*
  in pure `fractions.Fraction` via Gaussian elimination (zero floating-point dust).
- Emits `runs/01_t01_regression/t01_results.json` for independent stdlib-only
  verification by `verify_t01.py`.
"""

from __future__ import annotations

import datetime
import itertools
import json
import re
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Optional, Sequence

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.schemas import to_rational_str
from src.verify_cert import build_leaf_system, verify_dual_bound_leaf, verify_farkas_leaf

T01_PATH = ROOT / "theory" / "T01_handoff.md"
OUT_JSON = Path(__file__).resolve().parent / "t01_results.json"


def load_t01_contract() -> dict[str, Any]:
    text = T01_PATH.read_text(encoding="utf-8")
    m = re.search(r"```json\s*(\{.*?\})\s*```", text, re.DOTALL)
    if not m:
        raise RuntimeError(f"No JSON contract block found in {T01_PATH}")
    return json.loads(m.group(1))


def gauss_solve_exact(A: list[list[Fraction]], b: list[Fraction]) -> Optional[list[Fraction]]:
    """Exact Fraction Gaussian elimination for a square system A x = b."""
    n = len(b)
    if n == 0:
        return []
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        p = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= p
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def build_t01_branch_spec(
    thresholds: Sequence[Fraction],
    kernel_vals: Sequence[Fraction],
    F_min: Fraction,
    F_max: Fraction,
    delta: Fraction,
    *,
    extra_collision_tau: Optional[Fraction] = None,
) -> tuple[dict[str, Any], list[int]]:
    """Build exact verify_cert branch_spec for T01 (variables x = [F1, F2] >= 0).

    Unique saturation levels S_i = T_i / K_i = 3 * T_i are deduplicated into
    minimal sensor representatives so the branch tree stays compact while
    remaining 100% equivalent to splitting all sensors.
    """
    # Deduplicate sensors with identical (K_i, T_i)
    seen: set[tuple[Fraction, Fraction]] = set()
    active_indices: list[int] = []
    for i, (ki, ti) in enumerate(zip(kernel_vals, thresholds)):
        key = (ki, ti)
        if key not in seen:
            seen.add(key)
            active_indices.append(i)

    base_A = [
        ["-1", "0"],   # F1 >= F_min
        ["0", "1"],    # F2 <= F_max
        ["1", "-1"],   # F1 <= F2
    ]
    base_b = [
        to_rational_str(-F_min),
        to_rational_str(F_max),
        "0",
    ]
    if extra_collision_tau is not None:
        # Collision condition: (F2 - F1)/2 >= tau  <=>  F1/2 - F2/2 <= -tau
        base_A.append(["1/2", "-1/2"])
        base_b.append(to_rational_str(-extra_collision_tau))

    branches: dict[str, Any] = {}
    two_delta = Fraction(2) * delta
    for i in active_indices:
        S_i = thresholds[i] / kernel_vals[i]  # 3 * T_i
        # Exact single binary split on F2 <= S_i vs F2 >= S_i (valid for all F1 <= F2, delta >= 0):
        #   below (F1 <= F2 <= S_i): (F2 - F1)/S_i <= 2*delta
        #   above (F2 >= S_i):       1 - min(1, F1/S_i) <= 2*delta <=> F1 >= S_i*(1 - 2*delta)
        branches[f"s{i}_f2"] = {
            "split_row": {"a": ["0", "1"], "t": to_rational_str(S_i)},
            "below": {
                "A_ub": [["-1", "1"]],
                "b_ub": [to_rational_str(two_delta * S_i)],
            },
            "above": {
                "A_ub": [["-1", "0"]],
                "b_ub": [to_rational_str(-S_i * (Fraction(1) - two_delta))],
            },
        }

    spec: dict[str, Any] = {
        "n_vars": 2,
        "free_vars": [],
        "base": {"A_ub": base_A, "b_ub": base_b},
        "branches": branches,
        "objective": ["-1/2", "1/2"],
    }
    return spec, active_indices


def _reconstruct_primal_dual_2d(
    A_ub: list[list[Fraction]],
    b_ub: list[Fraction],
    c: list[Fraction],
    x_hint: np.ndarray,
) -> tuple[list[Fraction], list[Fraction]]:
    """Exact Fraction primal & dual basis reconstruction for a 2D LP max c.x s.t. A x <= b, x >= 0."""
    m = len(A_ub)
    n = 2

    # Candidate active rows sorted by slack proximity to 0 at HiGHS hint
    slacks = []
    for i in range(m):
        val = float(A_ub[i][0]) * float(x_hint[0]) + float(A_ub[i][1]) * float(x_hint[1])
        slacks.append((abs(float(b_ub[i]) - val), i))
    slacks.sort()
    cand_rows = [i for _, i in slacks]

    # Try pairs of inequality rows (plus nonnegativity bounds -x_j <= 0)
    # Augmented rows: 0..m-1 are A_ub, m is -x0 <= 0, m+1 is -x1 <= 0
    aug_A = [list(r) for r in A_ub] + [[Fraction(-1), Fraction(0)], [Fraction(0), Fraction(-1)]]
    aug_b = list(b_ub) + [Fraction(0), Fraction(0)]
    order = cand_rows + [m, m + 1]

    for r1, r2 in itertools.combinations(order, n):
        x = gauss_solve_exact([aug_A[r1], aug_A[r2]], [aug_b[r1], aug_b[r2]])
        if x is None:
            continue
        if x[0] < 0 or x[1] < 0:
            continue
        if any(A_ub[i][0] * x[0] + A_ub[i][1] * x[1] > b_ub[i] for i in range(m)):
            continue
        # Reconstruct dual y_B from [aug_A[r1]^T, aug_A[r2]^T] y_B = c
        At = [[aug_A[r1][0], aug_A[r2][0]], [aug_A[r1][1], aug_A[r2][1]]]
        y_pair = gauss_solve_exact(At, c)
        if y_pair is None or y_pair[0] < 0 or y_pair[1] < 0:
            continue
        y_full = [Fraction(0)] * m
        if r1 < m:
            y_full[r1] = y_pair[0]
        if r2 < m:
            y_full[r2] = y_pair[1]
        # Verify exact weak/strong duality
        obj = c[0] * x[0] + c[1] * x[1]
        chk = verify_dual_bound_leaf(A_ub, b_ub, y_full, c, obj, n_vars=n)
        if chk["valid"]:
            return x, y_full

    raise RuntimeError("Failed to reconstruct exact primal/dual basis for feasible leaf")


def _reconstruct_farkas_2d(
    A_ub: list[list[Fraction]],
    b_ub: list[Fraction],
) -> list[Fraction]:
    """Reconstruct exact Fraction Farkas certificate y >= 0, A^T y >= 0, b^T y < 0."""
    m = len(A_ub)
    # 1. Try 1-row Farkas (a_i >= 0, b_i < 0)
    for i in range(m):
        if A_ub[i][0] >= 0 and A_ub[i][1] >= 0 and b_ub[i] < 0:
            y = [Fraction(0)] * m
            y[i] = Fraction(1)
            if verify_farkas_leaf(A_ub, b_ub, y, n_vars=2)["valid"]:
                return y

    # 2. Try 2-row Farkas (canceling one variable or summing to >= 0)
    for i, j in itertools.combinations(range(m), 2):
        # Try eliminating col 0 or col 1
        for col in (0, 1):
            a_ic, a_jc = A_ub[i][col], A_ub[j][col]
            if a_ic * a_jc < 0:
                yi = abs(a_jc)
                yj = abs(a_ic)
                y = [Fraction(0)] * m
                y[i], y[j] = yi, yj
                if verify_farkas_leaf(A_ub, b_ub, y, n_vars=2)["valid"]:
                    return y
        # Also try equal weights [1, 1]
        y = [Fraction(0)] * m
        y[i], y[j] = Fraction(1), Fraction(1)
        if verify_farkas_leaf(A_ub, b_ub, y, n_vars=2)["valid"]:
            return y

    # 3. General fallback: solve Phase-I LP with HiGHS and reconstruct 3-row basis
    A_f = np.array([[float(v) for v in row] for row in A_ub], dtype=np.float64)
    b_f = np.array([float(v) for v in b_ub], dtype=np.float64)
    A_p1 = np.hstack([A_f, -np.ones((m, 1))])
    res = linprog(c=[0.0, 0.0, 1.0], A_ub=A_p1, b_ub=b_f, bounds=[(0, None)] * 3, method="highs")
    if res.success and res.ineqlin is not None and res.ineqlin.marginals is not None:
        y_hint = np.maximum(0.0, -np.asarray(res.ineqlin.marginals, dtype=np.float64))
        supp = [idx for idx in np.argsort(-y_hint) if y_hint[idx] > 1e-12]
        # Exact 3-row solve: A_S^T y_S = 0 (or >=0), 1^T y_S = 1
        for triple in itertools.combinations(supp[:6] if len(supp) >= 3 else range(m), 3):
            i, j, k = triple
            M = [
                [A_ub[i][0], A_ub[j][0], A_ub[k][0]],
                [A_ub[i][1], A_ub[j][1], A_ub[k][1]],
                [Fraction(1), Fraction(1), Fraction(1)],
            ]
            sol = gauss_solve_exact(M, [Fraction(0), Fraction(0), Fraction(1)])
            if sol is not None and all(v >= 0 for v in sol):
                y = [Fraction(0)] * m
                y[i], y[j], y[k] = sol[0], sol[1], sol[2]
                if verify_farkas_leaf(A_ub, b_ub, y, n_vars=2)["valid"]:
                    return y
        # Rationalize HiGHS ray directly as last resort (exact check still enforced!)
        y_rat = [Fraction(float(v)).limit_denominator(10**6) for v in y_hint]
        if verify_farkas_leaf(A_ub, b_ub, y_rat, n_vars=2)["valid"]:
            return y_rat

    raise RuntimeError("Failed to reconstruct exact Farkas certificate for infeasible leaf")


def solve_leaf_exact(
    spec: dict[str, Any],
    path: list[tuple[str, str]],
) -> dict[str, Any]:
    """Solve one leaf LP with HiGHS and reconstruct exact Fraction witness/certificate."""
    sys_leaf = build_leaf_system(spec, path)
    A_ub: list[list[Fraction]] = sys_leaf["A_ub"]
    b_ub: list[Fraction] = sys_leaf["b_ub"]
    c: list[Fraction] = [Fraction(v) for v in spec["objective"]]

    A_f = np.array([[float(v) for v in row] for row in A_ub], dtype=np.float64)
    b_f = np.array([float(v) for v in b_ub], dtype=np.float64)
    c_min = np.array([-float(v) for v in c], dtype=np.float64)

    res = linprog(c=c_min, A_ub=A_f, b_ub=b_f, bounds=[(0.0, None), (0.0, None)], method="highs")
    if res.status == 2 or not res.success:
        y_farkas = _reconstruct_farkas_2d(A_ub, b_ub)
        return {
            "feasible": False,
            "node": {"leaf": "farkas", "y_ub": [to_rational_str(v) for v in y_farkas]},
        }

    x_exact, y_dual = _reconstruct_primal_dual_2d(A_ub, b_ub, c, res.x)
    obj = c[0] * x_exact[0] + c[1] * x_exact[1]
    return {
        "feasible": True,
        "obj": obj,
        "x": x_exact,
        "node": {"leaf": "dual_bound", "y_ub": [to_rational_str(v) for v in y_dual]},
    }


def build_tree_recursive(
    spec: dict[str, Any],
    active_indices: list[int],
    idx_pos: int,
    path: list[tuple[str, str]],
    leaves_out: list[dict[str, Any]],
    *,
    farkas_only: bool = False,
) -> dict[str, Any]:
    """Recursively enumerate saturation branches with sound early pruning when infeasible."""
    # Early pruning: if current relaxed node is ALREADY infeasible, emit Farkas leaf immediately!
    if farkas_only and path:
        sys_now = build_leaf_system(spec, path)
        A_f = np.array([[float(v) for v in r] for r in sys_now["A_ub"]], dtype=np.float64)
        b_f = np.array([float(v) for v in sys_now["b_ub"]], dtype=np.float64)
        res = linprog(c=[0.0, 0.0], A_ub=A_f, b_ub=b_f, bounds=[(0.0, None)] * 2, method="highs")
        if res.status == 2:
            y_farkas = _reconstruct_farkas_2d(sys_now["A_ub"], sys_now["b_ub"])
            leaf = {"leaf": "farkas", "y_ub": [to_rational_str(v) for v in y_farkas]}
            leaves_out.append({"path": list(path), "feasible": False, "node": leaf})
            return leaf

    if idx_pos >= len(active_indices):
        solved = solve_leaf_exact(spec, path)
        if farkas_only and solved["feasible"]:
            raise RuntimeError(f"Expected infeasible leaf for SEPARATED tree at {path}")
        leaves_out.append({"path": list(path), **solved})
        return solved["node"]

    sid = active_indices[idx_pos]
    below_f2 = build_tree_recursive(
        spec, active_indices, idx_pos + 1, path + [(f"s{sid}_f2", "below")], leaves_out,
        farkas_only=farkas_only,
    )
    above_f2 = build_tree_recursive(
        spec, active_indices, idx_pos + 1, path + [(f"s{sid}_f2", "above")], leaves_out,
        farkas_only=farkas_only,
    )
    return {
        "split": f"s{sid}_f2",
        "children": {
            "below": below_f2,
            "above": above_f2,
        },
    }


def solve_case(contract: dict[str, Any], case: dict[str, Any]) -> dict[str, Any]:
    K_vals = [Fraction(v) for v in contract["kernel_at_origin"]]
    T_vals = [Fraction(v) for v in contract["profiles"][case["profile"]]]
    F_min = Fraction(case["F_min"])
    F_max = Fraction(case["F_max"])
    delta = Fraction(case["delta"])
    tau = Fraction(contract["tau_risk"])

    spec, active_indices = build_t01_branch_spec(T_vals, K_vals, F_min, F_max, delta)
    leaves: list[dict[str, Any]] = []
    minimax_tree = build_tree_recursive(spec, active_indices, 0, [], leaves, farkas_only=False)

    feasible_leaves = [lf for lf in leaves if lf["feasible"]]
    if not feasible_leaves:
        raise RuntimeError(f"No feasible leaves found for {case['id']}")

    best = max(feasible_leaves, key=lambda lf: lf["obj"])
    R_star: Fraction = best["obj"]
    witness: list[Fraction] = best["x"]
    cert_status = "COLLISION" if R_star > tau else "SEPARATED"

    sep_tree = None
    sep_leaf_count = 0
    if cert_status == "SEPARATED":
        sep_spec, sep_active = build_t01_branch_spec(
            T_vals, K_vals, F_min, F_max, delta, extra_collision_tau=tau
        )
        sep_leaves: list[dict[str, Any]] = []
        sep_tree = build_tree_recursive(sep_spec, sep_active, 0, [], sep_leaves, farkas_only=True)
        sep_leaf_count = len(sep_leaves)

    return {
        "id": case["id"],
        "profile": case["profile"],
        "F_min": case["F_min"],
        "F_max": case["F_max"],
        "delta": case["delta"],
        "tau_risk": contract["tau_risk"],
        "computed_R_star": to_rational_str(R_star),
        "computed_witness": [to_rational_str(witness[0]), to_rational_str(witness[1])],
        "computed_cert_status": cert_status,
        "minimax_tree": minimax_tree,
        "minimax_leaves_total": len(leaves),
        "minimax_leaves_feasible": len(feasible_leaves),
        "separated_farkas_tree": sep_tree,
        "separated_farkas_leaves": sep_leaf_count,
        "exact_verified": False,  # Candidate output only; verify_t01.py certifies!
    }


def main() -> int:
    contract = load_t01_contract()
    out_cases = [solve_case(contract, c) for c in contract["cases"]]
    payload = {
        "contract": contract["contract"],
        "generated_at": datetime.datetime.now().isoformat(timespec="seconds"),
        "solver": "SciPy HiGHS + pure Fraction Gaussian-elimination basis reconstruction",
        "cases": out_cases,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")

    print("=" * 72)
    print("P59 Run01 — study_t01.py exact candidate generation")
    print("=" * 72)
    for c in out_cases:
        print(
            f"{c['id']:<18} | R*={c['computed_R_star']:<7} | "
            f"witness=({c['computed_witness'][0]}, {c['computed_witness'][1]}) | "
            f"status={c['computed_cert_status']:<9} | "
            f"minimax_leaves={c['minimax_leaves_total']} | "
            f"farkas_leaves={c['separated_farkas_leaves']}"
        )
    print(f"\nSaved candidates to: {OUT_JSON}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
