"""P59 v4.1 (Run13): Zero-dependency exact rational verifier for Joint (F, c)
ALM co-design models (`CGR-16-v4`, `CGR-36-v4`), O(N) full split-tree disjointness
& ordered symmetric volume (== 256, unordered == 144), FULL leaf + COL-witness
rational replay (ZERO truncation), corrected superpose-then-clip TPD exact audit,
and exact resolution of v3.0 joint counterexamples J16, J36, and J36-F.

Strictly Python stdlib (`fractions.Fraction`, `json`, `sys`, `pathlib`).
Outputs `runs/13_v4_joint_fc_cert/run13_verify_report.txt`.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Sequence

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.schemas import to_rational_str

RESULTS_PATH = Path(__file__).resolve().parent / "run13_results.json"
REPORT_PATH = Path(__file__).resolve().parent / "run13_verify_report.txt"

ZERO = Fraction(0)
ONE = Fraction(1)
HALF = Fraction(1, 2)
TWO_DELTA = Fraction(1, 25)
EXPECTED_ORDERED_VOL6 = Fraction(256)
EXPECTED_UNORDERED_VOL6 = Fraction(144)


def _assert_zero_third_party() -> None:
    forbidden = ("numpy", "scipy", "torch", "skfem", "matplotlib", "sympy")
    loaded = [m for m in forbidden if m in sys.modules]
    if loaded:
        raise RuntimeError(f"Forbidden third-party modules loaded in verify_run13.py: {loaded}")


def _to_q(v: float, denom: int = 1024) -> Fraction:
    return Fraction(int(round(v * denom)), denom)


def _area_kernel_q(
    pts: Sequence[tuple[Fraction, Fraction]],
    r_sens: Fraction,
    quad: Sequence[tuple[Fraction, Fraction, Fraction]],
    c_q: tuple[Fraction, Fraction],
) -> list[Fraction]:
    out = []
    for xi in pts:
        acc = ZERO
        for qx, qy, wq in quad:
            px, py = xi[0] + r_sens * qx, xi[1] + r_sens * qy
            d2 = (px - c_q[0]) ** 2 + (py - c_q[1]) ** 2
            acc += wq / (ONE + d2)
        out.append(acc)
    return out


def _obs_hard_q(
    pts: Sequence[tuple[Fraction, Fraction]],
    thrs: Sequence[Fraction],
    r_sens: Fraction,
    quad: Sequence[tuple[Fraction, Fraction, Fraction]],
    F_q: Fraction,
    c_q: tuple[Fraction, Fraction],
) -> list[Fraction]:
    ks = _area_kernel_q(pts, r_sens, quad, c_q)
    return [min(ONE, max(ZERO, (F_q * k) / ti)) for k, ti in zip(ks, thrs)]


def _obs_two_point_hard_q(
    pts: Sequence[tuple[Fraction, Fraction]],
    thrs: Sequence[Fraction],
    r_sens: Fraction,
    quad: Sequence[tuple[Fraction, Fraction, Fraction]],
    F_tot_q: Fraction,
    c1_q: tuple[Fraction, Fraction],
    c2_q: tuple[Fraction, Fraction],
) -> list[Fraction]:
    k1 = _area_kernel_q(pts, r_sens, quad, c1_q)
    k2 = _area_kernel_q(pts, r_sens, quad, c2_q)
    return [min(ONE, max(ZERO, (HALF * F_tot_q * (a + b)) / ti)) for a, b, ti in zip(k1, k2, thrs)]


def _box_ch_bounds_q(
    xi: tuple[Fraction, Fraction],
    ti: Fraction,
    r_sens: Fraction,
    quad: Sequence[tuple[Fraction, Fraction, Fraction]],
    box: Sequence[Fraction],
) -> tuple[Fraction, Fraction]:
    F0, x0, y0, F1, x1, y1 = box
    k_lo = ZERO
    k_hi = ZERO
    for qx, qy, wq in quad:
        px, py = xi[0] + r_sens * qx, xi[1] + r_sens * qy
        dx_min = max(ZERO, x0 - px, px - x1)
        dy_min = max(ZERO, y0 - py, py - y1)
        r2_min = dx_min * dx_min + dy_min * dy_min
        dx_max = max(abs(px - x0), abs(px - x1))
        dy_max = max(abs(py - y0), abs(py - y1))
        r2_max = dx_max * dx_max + dy_max * dy_max
        k_lo += wq / (ONE + r2_max)
        k_hi += wq / (ONE + r2_min)
    return min(ONE, max(ZERO, (F0 * k_lo) / ti)), min(ONE, max(ZERO, (F1 * k_hi) / ti))


def _overlap_3d(a: Sequence[Fraction], b: Sequence[Fraction]) -> bool:
    return a[0] < b[3] and b[0] < a[3] and a[1] < b[4] and b[1] < a[4] and a[2] < b[5] and b[2] < a[5]


def _verify_full_tree_and_replay(
    pts: Sequence[tuple[Fraction, Fraction]],
    thrs: Sequence[Fraction],
    r_sens: Fraction,
    quad: Sequence[tuple[Fraction, Fraction, Fraction]],
    root_pairs: Sequence[dict[str, Any]],
    split_tree: Sequence[dict[str, Any]],
    all_leaves: Sequence[dict[str, Any]],
) -> tuple[bool, str]:
    # 1. Root pairs pairwise disjointness & exact ordered/unordered volume
    active: dict[int, tuple[list[Fraction], list[Fraction], int]] = {}
    roots_q = []
    root_ord = ZERO
    root_unord = ZERO
    for rp in root_pairs:
        nid = int(rp["node_id"])
        bA = [_to_q(x) for x in rp["bA"]]
        bB = [_to_q(x) for x in rp["bB"]]
        w = int(rp["weight"])
        v6 = (bA[3] - bA[0]) * (bA[4] - bA[1]) * (bA[5] - bA[2]) * (bB[3] - bB[0]) * (bB[4] - bB[1]) * (bB[5] - bB[2])
        root_ord += v6 * w
        root_unord += v6
        active[nid] = (bA, bB, w)
        roots_q.append((bA, bB))

    for i in range(len(roots_q)):
        for j in range(i + 1, len(roots_q)):
            if _overlap_3d(roots_q[i][0], roots_q[j][0]) and _overlap_3d(roots_q[i][1], roots_q[j][1]):
                return False, f"root overlap at ({i},{j})"

    if root_ord != EXPECTED_ORDERED_VOL6 or root_unord != EXPECTED_UNORDERED_VOL6:
        return False, f"root vol mismatch ord={root_ord} unord={root_unord}"

    # 2. O(N) full split-tree walk (NO truncation)
    for sp in split_tree:
        pid = int(sp["parent_id"])
        if pid not in active:
            return False, f"missing parent {pid}"
        pA, pB, pw = active.pop(pid)
        side = sp["side"]
        ax = int(sp["split_axis"])
        mid = _to_q(sp["split_mid"])
        lid, rid = int(sp["left_id"]), int(sp["right_id"])
        tgt = pA if side == "A" else pB
        if not (tgt[ax] < mid < tgt[ax + 3]):
            return False, f"bad split_mid at parent {pid}"
        bL, bR = list(tgt), list(tgt)
        bL[ax + 3] = mid
        bR[ax] = mid
        if side == "A":
            active[lid] = (bL, pB, pw)
            active[rid] = (bR, pB, pw)
        else:
            active[lid] = (pA, bL, pw)
            active[rid] = (pA, bR, pw)

    if len(active) != len(all_leaves):
        return False, f"frontier size {len(active)} != leaves {len(all_leaves)}"

    # 3. Full leaf bijection + exact rational replay of EVERY OUT, SEP, COL leaf (zero truncation)
    leaf_ord = ZERO
    leaf_unord = ZERO
    c_out = c_sep = c_col = c_unres = 0
    for lf in all_leaves:
        nid = int(lf["node_id"])
        if nid not in active:
            return False, f"leaf {nid} not in frontier"
        expA, expB, expW = active.pop(nid)
        bA = [_to_q(x) for x in lf["bA"]]
        bB = [_to_q(x) for x in lf["bB"]]
        w = int(lf["weight"])
        if bA != expA or bB != expB or w != expW:
            return False, f"leaf geom/weight mismatch at {nid}"
        v6 = (bA[3] - bA[0]) * (bA[4] - bA[1]) * (bA[5] - bA[2]) * (bB[3] - bB[0]) * (bB[4] - bB[1]) * (bB[5] - bB[2])
        leaf_ord += v6 * w
        leaf_unord += v6

        st = lf["status"]
        if st == "OUT":
            dF = max(abs(bA[3] - bB[0]), abs(bB[3] - bA[0]))
            dx = max(abs(bA[4] - bB[1]), abs(bB[4] - bA[1]))
            dy = max(abs(bA[5] - bB[2]), abs(bB[5] - bA[2]))
            if not (dF < ONE and (dx * dx + dy * dy) < ONE):
                return False, f"OUT leaf {nid} intersects task domain"
            c_out += 1
        elif st == "SEP":
            ch = int(lf["sep_channel"])
            yAlo, yAhi = _box_ch_bounds_q(pts[ch], thrs[ch], r_sens, quad, bA)
            yBlo, yBhi = _box_ch_bounds_q(pts[ch], thrs[ch], r_sens, quad, bB)
            if max(yAlo - yBhi, yBlo - yAhi) <= TWO_DELTA:
                return False, f"SEP leaf {nid} failed exact separation"
            c_sep += 1
        elif st == "COL":
            wit = lf.get("witness")
            if wit is None:
                return False, f"COL leaf {nid} missing witness"
            pA = [_to_q(x) for x in wit["p"]]
            pB = [_to_q(x) for x in wit["q"]]
            for k in range(3):
                if not (bA[k] <= pA[k] <= bA[k + 3] and bB[k] <= pB[k] <= bB[k + 3]):
                    return False, f"COL witness outside box at {nid}"
            if not (abs(pA[0] - pB[0]) >= ONE or (pA[1] - pB[1]) ** 2 + (pA[2] - pB[2]) ** 2 >= ONE):
                return False, f"COL witness violates d_g>=2 at {nid}"
            yA = _obs_hard_q(pts, thrs, r_sens, quad, pA[0], (pA[1], pA[2]))
            yB = _obs_hard_q(pts, thrs, r_sens, quad, pB[0], (pB[1], pB[2]))
            if max(abs(a - b) for a, b in zip(yA, yB)) > TWO_DELTA:
                return False, f"COL witness at {nid} is not a collision"
            c_col += 1
        elif st == "UNRESOLVED":
            c_unres += 1
        else:
            return False, f"unknown status {st}"

    if active or leaf_ord != EXPECTED_ORDERED_VOL6 or leaf_unord != EXPECTED_UNORDERED_VOL6:
        return False, f"final vol mismatch ord={leaf_ord} unord={leaf_unord}"

    msg = (
        f"leaves={len(all_leaves)} (OUT={c_out}, SEP={c_sep}, COL={c_col}, UNRES={c_unres}), "
        f"splits={len(split_tree)}, ord_vol6={to_rational_str(leaf_ord)}==256, "
        f"unord_vol6={to_rational_str(leaf_unord)}==144, O(N)_full_tree_disjoint=True"
    )
    return True, msg


def _exact_tpd_rate(
    pts: Sequence[tuple[Fraction, Fraction]],
    thrs: Sequence[Fraction],
    r_sens: Fraction,
    quad: Sequence[tuple[Fraction, Fraction, Fraction]],
    F_tot: Fraction,
) -> Fraction:
    passed = 0
    total = 0
    centers = [(ZERO, ZERO), (Fraction(2, 5), ZERO), (ZERO, Fraction(2, 5)), (Fraction(-2, 5), Fraction(-2, 5)), (Fraction(-2, 5), Fraction(2, 5)), (Fraction(2, 5), Fraction(-2, 5))]
    dirs = [(ONE, ZERO), (ZERO, ONE)]
    hs = [Fraction(1, 4), Fraction(2, 5), Fraction(3, 5)]
    for cx, cy in centers:
        for dx, dy in dirs:
            for h in hs:
                c1 = (cx - h * dx, cy - h * dy)
                c2 = (cx + h * dx, cy + h * dy)
                c0 = (cx, cy)
                if max(abs(c1[0]), abs(c1[1]), abs(c2[0]), abs(c2[1])) <= ONE:
                    ytp = _obs_two_point_hard_q(pts, thrs, r_sens, quad, F_tot, c1, c2)
                    ysp = _obs_hard_q(pts, thrs, r_sens, quad, F_tot, c0)
                    if max(abs(a - b) for a, b in zip(ytp, ysp)) > TWO_DELTA:
                        passed += 1
                    total += 1
    return Fraction(passed, total)


def main() -> int:
    _assert_zero_third_party()
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
    d_min = Fraction(data["d_min"])
    r_sens = Fraction(data["r_sens"])
    quad = [(Fraction(qx), Fraction(qy), Fraction(w)) for qx, qy, w in data["sens_quadrature"]]

    lines = [
        "=" * 86,
        "P59 v4.1 (Run13) — verify_run13.py Exact Rational Audit (O(N) Full Tree, Zero Truncation)",
        "=" * 86,
    ]
    all_ok = True

    parsed = {}
    for m_name in ("CGR-16-v3", "CGR-16-v4", "CGR-36-v3", "CGR-36-v4"):
        mblk = data["models"][m_name]
        cfg = mblk["config"]
        n_s = int(cfg["n_sensors"])
        pts = [(Fraction(x), Fraction(y)) for x, y in cfg["coords"]]
        thrs = [Fraction(t) for t in cfg["thresholds"]]
        parsed[m_name] = (pts, thrs)

        in_box = all(Fraction(-1) <= x <= ONE and Fraction(-1) <= y <= ONE for x, y in pts)
        bud_ok = len(pts) == n_s and len(thrs) == n_s and all(t > ZERO for t in thrs) and sum(thrs, ZERO) == Fraction(n_s)
        min_d2 = min((pts[i][0] - pts[j][0]) ** 2 + (pts[i][1] - pts[j][1]) ** 2 for i in range(n_s) for j in range(i + 1, n_s))
        sp_ok = min_d2 >= d_min * d_min

        bh = mblk["bnb_joint_hard"]
        s3 = (
            Fraction(str(bh["certified_sep_rate"]))
            + Fraction(str(bh["unresolved_rate"]))
            + Fraction(str(bh["collision_witnessed_leaf_fraction"]))
        )
        tri_ok = abs(s3 - ONE) <= Fraction(1, 10000)

        # Exact rational superpose-then-clip TPD audit
        t05_q = _exact_tpd_rate(pts, thrs, r_sens, quad, HALF)
        t10_q = _exact_tpd_rate(pts, thrs, r_sens, quad, ONE)
        tpd_ok = abs(float(t05_q) - mblk["tpd_Ftotal_0p5"]) < 1e-4 and abs(float(t10_q) - mblk["tpd_Ftotal_1p0"]) < 1e-4

        ok = in_box and bud_ok and sp_ok and tri_ok and tpd_ok
        all_ok = all_ok and ok
        lines.append(
            f"[{'PASS' if ok else 'FAIL'}] {m_name:<10} | sum(T)={to_rational_str(sum(thrs, ZERO))}, "
            f"min_d2={float(min_d2):.4f}>=0.0625 | 3-state={float(s3):.6f} | "
            f"TPD_exact(0.5/1.0)={to_rational_str(t05_q)}/{to_rational_str(t10_q)}"
        )

        if m_name.endswith("-v4"):
            cov_ok, cov_msg = _verify_full_tree_and_replay(
                pts, thrs, r_sens, quad,
                mblk["bnb_hard_root_pairs"],
                mblk["bnb_hard_split_tree"],
                mblk["bnb_hard_all_leaves"],
            )
            all_ok = all_ok and cov_ok
            lines.append(f"[{'PASS' if cov_ok else 'FAIL'}] {m_name:<10} Full BnB Replay | {cov_msg}")

    # Exact rational audit of J16, J36, J36-F
    checks_ce = [
        ("J16", "CGR-16-v3", "CGR-16-v4", Fraction(2), (ZERO, ZERO), Fraction(4), (Fraction(-1), ZERO), 1),
        ("J36", "CGR-36-v3", "CGR-36-v4", Fraction(3), (Fraction(1, 5), Fraction(-3, 5)), Fraction(4), (Fraction(3, 5), Fraction(-1)), 1),
        ("J36-F", "CGR-36-v3", "CGR-36-v4", Fraction(4), (Fraction(-2, 5), Fraction(-1)), Fraction(5), (Fraction(-2, 5), Fraction(-1)), 2),
    ]
    for cname, m_v3, m_v4, Fp, cp, Fq, cq, rank in checks_ce:
        p3, t3 = parsed[m_v3]
        p4, t4 = parsed[m_v4]
        d3 = sorted([abs(a - b) for a, b in zip(_obs_hard_q(p3, t3, r_sens, quad, Fp, cp), _obs_hard_q(p3, t3, r_sens, quad, Fq, cq))], reverse=True)[rank - 1]
        d4 = sorted([abs(a - b) for a, b in zip(_obs_hard_q(p4, t4, r_sens, quad, Fp, cp), _obs_hard_q(p4, t4, r_sens, quad, Fq, cq))], reverse=True)[rank - 1]
        ce_ok = (d3 <= TWO_DELTA) and (d4 > TWO_DELTA)
        all_ok = all_ok and ce_ok
        lines.append(
            f"[{'PASS' if ce_ok else 'FAIL'}] Joint Witness {cname:<5} (d_({rank})) | "
            f"{m_v3}={float(d3):.5f}<=0.04 (FAIL) -> {m_v4}={float(d4):.5f}>0.04 (RESOLVED)"
        )

    _assert_zero_third_party()
    lines.append("")
    lines.append(f"OVERALL RUN13 AUDIT : {'ALL PASS (EXACT FULL-TREE VERIFIED)' if all_ok else 'FAIL'}")
    lines.append("Third-party modules : none (pure Python stdlib fractions.Fraction)")
    lines.append("=" * 86)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
