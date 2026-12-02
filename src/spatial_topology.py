"""Exact rational 2D spatial topology utilities (stdlib only, `fractions.Fraction`).

Provides:
- `center_of_pressure(points, loads)`: exact CoP of a non-negative discrete load.
- `spatial_collision_check(K, points, p1, p2, epsilon, min_cop_separation)`:
  exact check that two loads are observation-indistinguishable
  (|K p1 - K p2|_inf <= 2 eps) yet spatially separated (|CoP1 - CoP2| >= d).
  It only ever certifies COLLISION or abstains (UNRESOLVED); SEPARATED claims
  must go through the Farkas branch-tree verifier in `src/verify_cert.py`.
- A registry of T02 rational anchor points as quoted in the Run01-closure
  directive, plus self-tests (`python src/spatial_topology.py`).

No floats are accepted anywhere. No forward-model parameter is assumed:
anything requiring the T02 sensor layout / kernel / thresholds is reported
as PENDING rather than computed.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any, Sequence

if __package__ in (None, ""):
    import pathlib
    import sys

    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.schemas import CertStatus, to_rational_str

Point = tuple[Fraction, Fraction]


def _F(value: Any) -> Fraction:
    if isinstance(value, bool):
        raise TypeError("bool is not a rational value")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, str):
        return Fraction(value.strip())
    raise TypeError(f"Exact spatial module rejects {type(value).__name__} input {value!r}")


def to_point(xy: Sequence[Any]) -> Point:
    if len(xy) != 2:
        raise ValueError(f"2D point expected, got {xy!r}")
    return (_F(xy[0]), _F(xy[1]))


def point_str(p: Point) -> str:
    return f"({to_rational_str(p[0])}, {to_rational_str(p[1])})"


def dist_sq(a: Point, b: Point) -> Fraction:
    dx, dy = a[0] - b[0], a[1] - b[1]
    return dx * dx + dy * dy


def exact_sqrt(q: Fraction) -> Fraction | None:
    """Return sqrt(q) if it is rational, else None (no floating point)."""
    from math import isqrt

    if q < 0:
        return None
    n, d = q.numerator, q.denominator
    rn, rd = isqrt(n), isqrt(d)
    if rn * rn == n and rd * rd == d:
        return Fraction(rn, rd)
    return None


def center_of_pressure(points: Sequence[Sequence[Any]], loads: Sequence[Any]) -> Point:
    """Exact CoP = sum_j p_j x_j / sum_j p_j for non-negative loads with positive total."""
    pts = [to_point(p) for p in points]
    w = [_F(v) for v in loads]
    if len(pts) != len(w):
        raise ValueError(f"len(points)={len(pts)} != len(loads)={len(w)}")
    if any(v < 0 for v in w):
        raise ValueError("Loads must be non-negative")
    total = sum(w, Fraction(0))
    if total <= 0:
        raise ValueError("Total load must be strictly positive for CoP")
    cx = sum((v * p[0] for v, p in zip(w, pts)), Fraction(0)) / total
    cy = sum((v * p[1] for v, p in zip(w, pts)), Fraction(0)) / total
    return (cx, cy)


def spatial_collision_check(
    K_rational: Sequence[Sequence[Any]],
    load_points: Sequence[Sequence[Any]],
    p1: Sequence[Any],
    p2: Sequence[Any],
    epsilon: Any,
    min_cop_separation: Any,
) -> dict[str, Any]:
    """Exact 2D spatial ghost-collision check (linear observation model y = K p).

    COLLISION iff: p1, p2 >= 0 with positive totals, |K(p1 - p2)|_inf <= 2*eps,
    and |CoP(p1) - CoP(p2)|^2 >= d^2. Otherwise UNRESOLVED (never SEPARATED).
    The saturating-threshold observation model is NOT applied here because its
    exact form is defined by the theory handoff (pending).
    """
    K = [[_F(v) for v in row] for row in K_rational]
    P1 = [_F(v) for v in p1]
    P2 = [_F(v) for v in p2]
    eps = _F(epsilon)
    d = _F(min_cop_separation)
    n = len(load_points)
    if any(len(row) != n for row in K) or len(P1) != n or len(P2) != n:
        raise ValueError("Dimension mismatch between K, load_points, p1, p2")
    if eps < 0 or d < 0:
        raise ValueError("epsilon and min_cop_separation must be non-negative")

    diff = [P1[j] - P2[j] for j in range(n)]
    obs = [abs(sum((row[j] * diff[j] for j in range(n)), Fraction(0))) for row in K]
    max_obs = max(obs) if obs else Fraction(0)
    nonneg = all(v >= 0 for v in P1 + P2)
    cop1 = center_of_pressure(load_points, P1) if nonneg and sum(P1) > 0 else None
    cop2 = center_of_pressure(load_points, P2) if nonneg and sum(P2) > 0 else None
    sep_sq = dist_sq(cop1, cop2) if cop1 and cop2 else None

    checks = {
        "nonneg_positive_totals": cop1 is not None and cop2 is not None,
        "obs_indistinguishable_linf_le_2eps": max_obs <= 2 * eps,
        "cop_separation_ge_d": sep_sq is not None and sep_sq >= d * d,
    }
    ok = all(checks.values())
    return {
        "status": (CertStatus.COLLISION if ok else CertStatus.UNRESOLVED).value,
        "exact_verified": ok,
        "checks": checks,
        "max_obs_diff": to_rational_str(max_obs),
        "allowed_2eps": to_rational_str(2 * eps),
        "cop1": None if cop1 is None else point_str(cop1),
        "cop2": None if cop2 is None else point_str(cop2),
        "cop_sep_sq": None if sep_sq is None else to_rational_str(sep_sq),
    }


# -----------------------------------------------------------------------------
# T02 rational anchors (quoted verbatim from the Run01-closure directive;
# theory/T02_handoff.md itself is NOT archived in the workspace).
# -----------------------------------------------------------------------------
T02_ANCHORS: dict[str, tuple[str, str]] = {
    "UG-6.c_A": ("0", "0"),
    "UG-6.c_B": ("0", "6/5"),
    "center": ("1/5", "0"),
    "corner": ("7/4", "7/4"),
}

PENDING_ITEMS = [
    ("UG-6 forward recomputation (sensor responses at c_A, c_B)",
     "PENDING_T02_HANDOFF",
     "Requires T02 sensor layout, kernel, kappa, epsilon; T02_handoff.md not archived."),
    ("Center (1/5, 0) forward recomputation",
     "PENDING_T02_HANDOFF",
     "Forward quantity and expected value undefined without T02_handoff.md."),
    ("Corner (7/4, 7/4) forward recomputation",
     "PENDING_T02_HANDOFF",
     "Forward quantity and expected value undefined without T02_handoff.md."),
    ("Noise-box collision pairs (p1, p2)",
     "PENDING_T02_V2",
     "Complete noise-box collision pairs not yet supplied by 59-T."),
]


def _run_self_tests() -> int:
    results: list[tuple[str, bool, str]] = []
    A = {k: to_point(v) for k, v in T02_ANCHORS.items()}

    # G1: lossless rational parsing of anchors.
    expected = {"UG-6.c_A": (Fraction(0), Fraction(0)), "UG-6.c_B": (Fraction(0), Fraction(6, 5)),
                "center": (Fraction(1, 5), Fraction(0)), "corner": (Fraction(7, 4), Fraction(7, 4))}
    results.append(("G1 anchors parsed exactly as Fraction", A == expected,
                    ", ".join(f"{k}={point_str(v)}" for k, v in A.items())))

    # G2: UG-6 pair separation |c_A c_B| = 6/5 exactly.
    dAB2 = dist_sq(A["UG-6.c_A"], A["UG-6.c_B"])
    dAB = exact_sqrt(dAB2)
    results.append(("G2 |c_A - c_B|^2 == 36/25 and |c_A - c_B| == 6/5",
                    dAB2 == Fraction(36, 25) and dAB == Fraction(6, 5),
                    f"d^2={to_rational_str(dAB2)}, d={None if dAB is None else to_rational_str(dAB)}"))

    # G3: CoP of a unit point load at each anchor equals the anchor.
    pts = list(A.values())
    cop_ok = all(center_of_pressure(pts, [1 if i == j else 0 for i in range(len(pts))]) == pts[j]
                 for j in range(len(pts)))
    results.append(("G3 CoP(unit point load at anchor) == anchor (all 4)", cop_ok, ""))

    # G4: CoP of equal split between c_A and c_B is (0, 3/5); weighted split (1/3, 2/3) is (0, 4/5).
    c_half = center_of_pressure([A["UG-6.c_A"], A["UG-6.c_B"]], ["1/2", "1/2"])
    c_w = center_of_pressure([A["UG-6.c_A"], A["UG-6.c_B"]], ["1/3", "2/3"])
    results.append(("G4 CoP mixtures on UG-6 pair: (0,3/5) and (0,4/5)",
                    c_half == (Fraction(0), Fraction(3, 5)) and c_w == (Fraction(0), Fraction(4, 5)),
                    f"half={point_str(c_half)}, weighted={point_str(c_w)}"))

    # G5: center-corner exact squared distance: (31/20)^2 + (7/4)^2 = 1093/200 (irrational root).
    dcc2 = dist_sq(A["center"], A["corner"])
    results.append(("G5 |center - corner|^2 == 1093/200 (sqrt irrational -> None)",
                    dcc2 == Fraction(1093, 200) and exact_sqrt(dcc2) is None,
                    f"d^2={to_rational_str(dcc2)}"))

    # I1: collision-check INTERFACE test on a SYNTHETIC kernel (not T02 data):
    # a single total-force sensor K=[[1,1]] cannot tell c_A from c_B.
    syn = spatial_collision_check([["1", "1"]], [A["UG-6.c_A"], A["UG-6.c_B"]],
                                  ["1", "0"], ["0", "1"], "0", "6/5")
    syn_bad = spatial_collision_check([["1", "0"], ["0", "1"]], [A["UG-6.c_A"], A["UG-6.c_B"]],
                                      ["1", "0"], ["0", "1"], "1/10", "6/5")
    try:
        center_of_pressure(pts, [1.0, 0, 0, 0])
        float_rejected = False
    except TypeError:
        float_rejected = True
    results.append(("I1 interface: synthetic total-force kernel -> COLLISION; identity kernel -> UNRESOLVED; float rejected",
                    syn["status"] == "COLLISION" and syn_bad["status"] == "UNRESOLVED" and float_rejected,
                    f"syn={syn['status']} (sep^2={syn['cop_sep_sq']}), identity={syn_bad['status']} "
                    f"(max_obs={syn_bad['max_obs_diff']} > 2eps={syn_bad['allowed_2eps']})"))

    print("=" * 72)
    print("src/spatial_topology.py — exact rational CoP / 2D spatial collision self-test")
    print("=" * 72)
    print("Anchor source: Run01-closure directive (theory/T02_handoff.md NOT archived)")
    for name, ok, detail in results:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}")
        if detail:
            print(f"       {detail}")
    n_pass = sum(1 for _, ok, _ in results if ok)
    print(f"\nGeometry/interface assertions: {n_pass}/{len(results)} PASS")
    print("\nPending (not computed — no parameters assumed):")
    for item, tag, why in PENDING_ITEMS:
        print(f"  [{tag}] {item}: {why}")
    third_party = [m for m in ("numpy", "scipy", "torch", "skfem") if m in __import__("sys").modules]
    print(f"\nThird-party modules loaded: {third_party if third_party else 'none'}")
    print("=" * 72)
    return 0 if n_pass == len(results) and not third_party else 1


if __name__ == "__main__":
    raise SystemExit(_run_self_tests())
