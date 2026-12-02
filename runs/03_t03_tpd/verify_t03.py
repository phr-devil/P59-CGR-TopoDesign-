"""Run03: Pure stdlib `fractions.Fraction` verifier for T03 Two-Point Discrimination (TPD)
+ exact rational grid search for sparse-sector TPD counterexamples.

Zero third-party dependencies (no NumPy/SciPy) and zero floating-point tolerances.
Verifies directly against `theory/T02_handoff.md` and `theory/T03_handoff.md`:
  1. `T03_UG6_SHORT_COLLIDE`: UG-U full-vector linf == 1/102 <= 1/25 (TPD_COLLISION).
  2. `T03_UG6_WIDE_SEP`: UG-U node (0, -1) diff == 9/118 > 1/25 (TPD_SEPARATED).
  3. Automatic exact `Fraction` grid search finding at least one sparse-sector TPD
     counterexample strictly satisfying:
         linf(BIO-H-orig) <= 1/25 < linf(UG-U)
     with full 6-channel exact rational readouts.
Outputs `runs/03_t03_tpd/t03_report.json`.
"""

from __future__ import annotations

import datetime
import json
import re
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Sequence

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.schemas import to_rational_str

T02_PATH = ROOT / "theory" / "T02_handoff.md"
T03_PATH = ROOT / "theory" / "T03_handoff.md"
OUT_JSON = Path(__file__).resolve().parent / "t03_report.json"

Point = tuple[Fraction, Fraction]


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "sympy", "cvxpy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_t03.py: {loaded}")


def _load_json_block(path: Path) -> dict[str, Any]:
    text = path.read_text(encoding="utf-8")
    m = re.search(r"```json\s*(\{.*?\})\s*```", text, re.DOTALL)
    if not m:
        raise RuntimeError(f"No JSON contract block found in {path}")
    return json.loads(m.group(1))


def d2_q(a: Point, b: Point) -> Fraction:
    dx = a[0] - b[0]
    dy = a[1] - b[1]
    return dx * dx + dy * dy


def kernel_q(x_i: Point, c: Point) -> Fraction:
    return Fraction(1, 1) / (Fraction(1, 1) + d2_q(x_i, c))


def tp_obs_q(
    nodes: Sequence[Point],
    thresholds: Sequence[Fraction],
    F0: Fraction,
    c1: Point,
    c2: Point,
) -> list[Fraction]:
    """Exact two-point contact observation: p_TP = F0*delta_{c1} + F0*delta_{c2}."""
    one = Fraction(1)
    return [
        min(one, (F0 * kernel_q(xi, c1) + F0 * kernel_q(xi, c2)) / ti)
        for xi, ti in zip(nodes, thresholds)
    ]


def sp_obs_q(
    nodes: Sequence[Point],
    thresholds: Sequence[Fraction],
    F0: Fraction,
    c0: Point,
) -> list[Fraction]:
    """Exact single-point contact observation: p_SP = (2*F0)*delta_{c0}."""
    one = Fraction(1)
    two_F0 = Fraction(2) * F0
    return [min(one, (two_F0 * kernel_q(xi, c0)) / ti) for xi, ti in zip(nodes, thresholds)]


def tpd_diffs(
    nodes: Sequence[Point],
    thresholds: Sequence[Fraction],
    F0: Fraction,
    c1: Point,
    c2: Point,
) -> tuple[list[Fraction], list[Fraction], list[Fraction], Fraction]:
    c0 = ((c1[0] + c2[0]) / 2, (c1[1] + c2[1]) / 2)
    y_tp = tp_obs_q(nodes, thresholds, F0, c1, c2)
    y_sp = sp_obs_q(nodes, thresholds, F0, c0)
    diffs = [abs(a - b) for a, b in zip(y_tp, y_sp)]
    return y_tp, y_sp, diffs, max(diffs)


def search_sparse_sector_counterexamples(
    ug_nodes: Sequence[Point],
    ug_T: Sequence[Fraction],
    bio_nodes: Sequence[Point],
    bio_T: Sequence[Fraction],
    two_delta: Fraction,
    F0: Fraction = Fraction(1, 2),
) -> list[dict[str, Any]]:
    """Exact Fraction grid search for sparse-sector TPD counterexamples:
        linf(BIO-H-orig) <= two_delta < linf(UG-U)
    with c1, c2 strictly inside [-1, 1]^2 and c0 = (c1 + c2)/2.
    """
    # Search clean rational centers near UG-6 corners & sparse BIO-6 sectors (denominator 5)
    centers = [
        (Fraction(k, 5), Fraction(m, 5))
        for k in (-4, -3, 3, 4)
        for m in (-4, -3, 3, 4)
    ]
    # Half-separation offsets (dx, dy) along cardinal & diagonal directions
    offsets = [
        (Fraction(1, 5), Fraction(0)),
        (Fraction(0), Fraction(1, 5)),
        (Fraction(1, 5), Fraction(1, 5)),
        (Fraction(1, 5), Fraction(-1, 5)),
        (Fraction(2, 5), Fraction(0)),
        (Fraction(0), Fraction(2, 5)),
        (Fraction(1, 4), Fraction(0)),
        (Fraction(0), Fraction(1, 4)),
        (Fraction(3, 10), Fraction(0)),
        (Fraction(0), Fraction(3, 10)),
    ]

    hits: list[dict[str, Any]] = []
    for c0 in centers:
        for dx, dy in offsets:
            c1 = (c0[0] - dx, c0[1] - dy)
            c2 = (c0[0] + dx, c0[1] + dy)
            if not (
                Fraction(-1) <= c1[0] <= Fraction(1)
                and Fraction(-1) <= c1[1] <= Fraction(1)
                and Fraction(-1) <= c2[0] <= Fraction(1)
                and Fraction(-1) <= c2[1] <= Fraction(1)
            ):
                continue
            y_bio_tp, y_bio_sp, d_bio, linf_bio = tpd_diffs(bio_nodes, bio_T, F0, c1, c2)
            if linf_bio > two_delta:
                continue
            y_ug_tp, y_ug_sp, d_ug, linf_ug = tpd_diffs(ug_nodes, ug_T, F0, c1, c2)
            if linf_ug <= two_delta:
                continue
            hits.append(
                {
                    "F0": to_rational_str(F0),
                    "c1": [to_rational_str(c1[0]), to_rational_str(c1[1])],
                    "c2": [to_rational_str(c2[0]), to_rational_str(c2[1])],
                    "c0": [to_rational_str(c0[0]), to_rational_str(c0[1])],
                    "sep_d2": to_rational_str(d2_q(c1, c2)),
                    "BIO-H-orig": {
                        "y_tp": [to_rational_str(v) for v in y_bio_tp],
                        "y_sp": [to_rational_str(v) for v in y_bio_sp],
                        "channel_diffs": [to_rational_str(v) for v in d_bio],
                        "linf": to_rational_str(linf_bio),
                        "status": "TPD_COLLISION",
                    },
                    "UG-U": {
                        "y_tp": [to_rational_str(v) for v in y_ug_tp],
                        "y_sp": [to_rational_str(v) for v in y_ug_sp],
                        "channel_diffs": [to_rational_str(v) for v in d_ug],
                        "linf": to_rational_str(linf_ug),
                        "status": "TPD_SEPARATED",
                    },
                    "_margin_ug_minus_bio": linf_ug - linf_bio,
                    "_linf_ug": linf_ug,
                    "_linf_bio": linf_bio,
                }
            )

    # Sort by largest separation gap (linf_ug - linf_bio) descending
    hits.sort(key=lambda h: (h["_margin_ug_minus_bio"], h["_linf_ug"]), reverse=True)
    for h in hits:
        del h["_margin_ug_minus_bio"]
        del h["_linf_ug"]
        del h["_linf_bio"]
    return hits


def main() -> int:
    _assert_zero_third_party()
    t02 = _load_json_block(T02_PATH)
    t03 = _load_json_block(T03_PATH)

    two_delta = Fraction(t03["two_delta"])
    layouts: dict[str, list[Point]] = {
        name: [(Fraction(x), Fraction(y)) for x, y in pts]
        for name, pts in t02["layouts"].items()
    }
    thresholds: dict[str, list[Fraction]] = {
        name: [Fraction(v) for v in vals]
        for name, vals in t02["thresholds"].items()
    }

    bench_results = []
    all_bench_ok = True
    for b in t03["benchmarks"]:
        nodes = layouts[b["layout"]]
        T = thresholds[b["thresholds"]]
        F0 = Fraction(b["F0"])
        c1: Point = (Fraction(b["c1"][0]), Fraction(b["c1"][1]))
        c2: Point = (Fraction(b["c2"][0]), Fraction(b["c2"][1]))
        c0: Point = (Fraction(b["c0"][0]), Fraction(b["c0"][1]))
        assert c0 == ((c1[0] + c2[0]) / 2, (c1[1] + c2[1]) / 2)

        y_tp, y_sp, diffs, linf = tpd_diffs(nodes, T, F0, c1, c2)
        status = "TPD_COLLISION" if linf <= two_delta else "TPD_SEPARATED"

        ok = status == b["expected_status"]
        if "expected_linf" in b:
            ok = ok and (linf == Fraction(b["expected_linf"]))
        if "expected_node_diff" in b:
            idx = int(b["check_node_index"])
            exp_node = (Fraction(b["check_node"][0]), Fraction(b["check_node"][1]))
            ok = ok and (nodes[idx] == exp_node) and (diffs[idx] == Fraction(b["expected_node_diff"]))

        all_bench_ok = all_bench_ok and ok
        bench_results.append(
            {
                "id": b["id"],
                "pass": ok,
                "status": status,
                "linf": to_rational_str(linf),
                "two_delta": to_rational_str(two_delta),
                "y_tp": [to_rational_str(v) for v in y_tp],
                "y_sp": [to_rational_str(v) for v in y_sp],
                "channel_diffs": [to_rational_str(v) for v in diffs],
            }
        )

    # Automatic exact Fraction search for sparse-sector TPD counterexample
    hits = search_sparse_sector_counterexamples(
        ug_nodes=layouts["UG-6"],
        ug_T=thresholds["UG-U"],
        bio_nodes=layouts["BIO-6"],
        bio_T=thresholds["BIO-H-orig"],
        two_delta=two_delta,
        F0=Fraction(t03["F0"]),
    )
    counterexample_ok = len(hits) >= 1
    best_ce = hits[0] if hits else None

    all_ok = all_bench_ok and counterexample_ok
    _assert_zero_third_party()

    report = {
        "contract": t03["contract"],
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "overall_pass": all_ok,
        "third_party_modules": [],
        "benchmarks": bench_results,
        "sparse_sector_counterexample_search": {
            "pass": counterexample_ok,
            "condition": "linf(BIO-H-orig) <= 1/25 < linf(UG-U)",
            "total_counterexamples_found": len(hits),
            "top_counterexample": best_ce,
            "top_3_counterexamples": hits[:3],
        },
    }
    OUT_JSON.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")

    print("=" * 76)
    print("P59 Run03 — verify_t03.py Exact TPD Validation & Sparse-Sector Search")
    print("=" * 76)
    for br in bench_results:
        print(
            f"[{'PASS' if br['pass'] else 'FAIL'}] {br['id']:<24} | "
            f"linf={br['linf']:<10} (2*delta={br['two_delta']}) | status={br['status']}"
        )
    if best_ce:
        print(
            f"\n[PASS] Sparse-sector TPD counterexample found ({len(hits)} total hits on grid):"
        )
        print(
            f"  F0={best_ce['F0']}, c1={best_ce['c1']}, c2={best_ce['c2']}, c0={best_ce['c0']} "
            f"(d^2={best_ce['sep_d2']})"
        )
        print(
            f"  BIO-H-orig linf = {best_ce['BIO-H-orig']['linf']} <= 1/25 (TPD_COLLISION)"
        )
        print(f"    y_tp  = {best_ce['BIO-H-orig']['y_tp']}")
        print(f"    y_sp  = {best_ce['BIO-H-orig']['y_sp']}")
        print(f"    diffs = {best_ce['BIO-H-orig']['channel_diffs']}")
        print(
            f"  UG-U       linf = {best_ce['UG-U']['linf']} >  1/25 (TPD_SEPARATED)"
        )
        print(f"    y_tp  = {best_ce['UG-U']['y_tp']}")
        print(f"    y_sp  = {best_ce['UG-U']['y_sp']}")
        print(f"    diffs = {best_ce['UG-U']['channel_diffs']}")
    else:
        print("\n[FAIL] No sparse-sector counterexample found on search grid!")
    print(f"\nOVERALL T03 REGRESSION: {'ALL PASS' if all_ok else 'FAIL'}")
    print(f"Saved report to: {OUT_JSON}")
    print("=" * 76)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
