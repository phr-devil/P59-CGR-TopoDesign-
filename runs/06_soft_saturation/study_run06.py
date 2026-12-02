"""P59 v2.0 (Run06): General Smooth Soft-Saturation Piecewise-Linear Exact
Rational Envelope & Certification Extension.

Response model (monotone strictly concave rational soft saturation, zero
transcendental approximation):
    psi(u) = u / (1 + u),   u = s_i / T_i = F / ((1 + ||x_i - c||^2) * T_i) >= 0.

Exact rational piecewise-linear envelope over rational knot sequence
0 = u_0 < u_1 < ... < u_M (canonical: [0, 1/4, 1/2, 1, 2, 4, 8, 16], tail [16, +inf)):
  - Lower envelope (secant on [u_k, u_{k+1}]):
      psi_lo(u) = u_k/(1+u_k) + (u - u_k) / ((1+u_k)(1+u_{k+1})) <= psi(u)
  - Upper envelope (capped tangent on [u_k, u_{k+1}]):
      psi_hi(u) = min(1, u_k/(1+u_k) + (u - u_k) / (1+u_k)^2) >= psi(u)
  - Tail [u_M, +inf):
      psi_lo(u) = u_M / (1 + u_M),  psi_hi(u) = 1.

Global maximum envelope half-width (exact Fraction):
    eps_env = (1/2) * max_u (psi_hi(u) - psi_lo(u)),
    delta_soft = delta + eps_env   (delta = 1/50).

Compares UG-U, BIO-H, B1-Dopt, CGR-TopoDesign under identical three-same
constraints (N=6, B=6, [-1, 1]^2) on both canonical and refined knot grids.
Outputs `runs/06_soft_saturation/run06_results.json`.
"""

from __future__ import annotations

import datetime
import json
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Sequence

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.baselines import config_to_rational_dict, coords_to_float
from src.schemas import to_rational_str

OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "run06_results.json"
RUN05_JSON = ROOT / "runs" / "05_cgr_topodesign" / "run05_cgr_results.json"

ONE = Fraction(1)
ZERO = Fraction(0)
DELTA = Fraction(1, 50)
TWO_DELTA = Fraction(1, 25)

CANONICAL_KNOTS: list[Fraction] = [
    Fraction(0),
    Fraction(1, 4),
    Fraction(1, 2),
    Fraction(1),
    Fraction(2),
    Fraction(4),
    Fraction(8),
    Fraction(16),
]

REFINED_KNOTS: list[Fraction] = [
    Fraction(0),
    Fraction(1, 8),
    Fraction(1, 4),
    Fraction(3, 8),
    Fraction(1, 2),
    Fraction(3, 4),
    Fraction(1),
    Fraction(3, 2),
    Fraction(2),
    Fraction(3),
    Fraction(4),
    Fraction(6),
    Fraction(8),
    Fraction(12),
    Fraction(16),
    Fraction(24),
    Fraction(32),
    Fraction(48),
]


def psi_exact_q(u: Fraction) -> Fraction:
    assert u >= ZERO
    return u / (ONE + u)


def psi_envelope_q(u: Fraction, knots: Sequence[Fraction]) -> tuple[Fraction, Fraction]:
    """Return exact rational (psi_lo(u), psi_hi(u)) bracketing psi(u) = u/(1+u)."""
    assert u >= ZERO
    u_last = knots[-1]
    if u >= u_last:
        return u_last / (ONE + u_last), ONE
    for k in range(len(knots) - 1):
        uk, uk1 = knots[k], knots[k + 1]
        if uk <= u <= uk1:
            base = uk / (ONE + uk)
            lo = base + (u - uk) / ((ONE + uk) * (ONE + uk1))
            hi = min(ONE, base + (u - uk) / ((ONE + uk) ** 2))
            return lo, hi
    raise ValueError(f"u={u} not covered by knots")


def compute_exact_envelope_stats(knots: Sequence[Fraction]) -> dict[str, Any]:
    """Compute exact rational per-interval max widths and global eps_env = max(hi - lo) / 2.

    On [u_k, u_{k+1}], hi(u) - lo(u) is concave piecewise linear with slope
    (1/(1+u_k)^2 - 1/((1+u_k)(1+u_{k+1}))) > 0 for u <= 2*u_k + 1 and
    (-1/((1+u_k)(1+u_{k+1}))) < 0 for u > 2*u_k + 1, so the exact maximum
    is achieved at u_star = min(2*u_k + 1, u_{k+1}).
    """
    intervals = []
    max_width = ZERO
    argmax_u = ZERO
    for k in range(len(knots) - 1):
        uk, uk1 = knots[k], knots[k + 1]
        u_star = min(2 * uk + ONE, uk1)
        lo, hi = psi_envelope_q(u_star, knots)
        width = hi - lo
        if width > max_width:
            max_width = width
            argmax_u = u_star
        intervals.append(
            {
                "interval": [to_rational_str(uk), to_rational_str(uk1)],
                "u_argmax": to_rational_str(u_star),
                "max_width": to_rational_str(width),
                "half_width": to_rational_str(width / 2),
            }
        )
    u_last = knots[-1]
    tail_width = ONE - u_last / (ONE + u_last)
    if tail_width > max_width:
        max_width = tail_width
        argmax_u = u_last
    intervals.append(
        {
            "interval": [to_rational_str(u_last), "+inf"],
            "u_argmax": to_rational_str(u_last),
            "max_width": to_rational_str(tail_width),
            "half_width": to_rational_str(tail_width / 2),
        }
    )
    eps_env = max_width / 2
    delta_soft = DELTA + eps_env
    return {
        "knots": [to_rational_str(k) for k in knots],
        "n_intervals": len(intervals),
        "argmax_u": to_rational_str(argmax_u),
        "max_full_width": to_rational_str(max_width),
        "eps_env": to_rational_str(eps_env),
        "eps_env_float": round(float(eps_env), 6),
        "delta": to_rational_str(DELTA),
        "delta_soft": to_rational_str(delta_soft),
        "two_delta_soft": to_rational_str(2 * delta_soft),
        "two_delta_soft_float": round(float(2 * delta_soft), 6),
        "intervals": intervals,
    }


def _d2_q(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> Fraction:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def _soft_obs_q(
    nodes: Sequence[tuple[Fraction, Fraction]],
    thr: Sequence[Fraction],
    F: Fraction,
    c: tuple[Fraction, Fraction],
    knots: Sequence[Fraction],
) -> dict[str, list[Fraction]]:
    us = [F / ((ONE + _d2_q(xi, c)) * ti) for xi, ti in zip(nodes, thr)]
    ys = [psi_exact_q(u) for u in us]
    los, his, mids = [], [], []
    for u in us:
        lo, hi = psi_envelope_q(u, knots)
        los.append(lo)
        his.append(hi)
        mids.append((lo + hi) / 2)
    return {"u": us, "y": ys, "lo": los, "hi": his, "mid": mids}


def _soft_obs_np(X: np.ndarray, T: np.ndarray, F: float, pts: np.ndarray) -> np.ndarray:
    r2 = np.sum((X[:, None, :] - pts[None, :, :]) ** 2, axis=2)
    u = F / ((1.0 + r2) * T[:, None])
    return u / (1.0 + u)


def _envelope_mid_np(U: np.ndarray, knots_f: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized piecewise-linear lower, upper, and midpoint envelopes for U >= 0."""
    lo = np.empty_like(U)
    hi = np.empty_like(U)
    u_last = knots_f[-1]
    tail = U >= u_last
    lo[tail] = u_last / (1.0 + u_last)
    hi[tail] = 1.0
    for k in range(len(knots_f) - 1):
        uk, uk1 = knots_f[k], knots_f[k + 1]
        mask = (~tail) & (U >= uk) & (U <= uk1)
        if np.any(mask):
            um = U[mask]
            base = uk / (1.0 + uk)
            lo[mask] = base + (um - uk) / ((1.0 + uk) * (1.0 + uk1))
            hi[mask] = np.minimum(1.0, base + (um - uk) / ((1.0 + uk) ** 2))
    return lo, hi, 0.5 * (lo + hi)


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 78)
    print("P59 v2.0 (Run06) — Smooth Soft-Saturation Exact Rational Envelope & Study")
    print("=" * 78)

    r05 = json.loads(RUN05_JSON.read_text(encoding="utf-8"))
    configs: dict[str, dict[str, Any]] = {}
    for name in ("UG-U", "BIO-H", "B1-Dopt", "CGR-TopoDesign"):
        raw = r05["configs"][name]
        configs[name] = {
            "name": name,
            "geometry": raw["geometry"],
            "threshold_mode": raw["threshold_mode"],
            "n_sensors": int(raw["n_sensors"]),
            "coords": [(Fraction(x), Fraction(y)) for x, y in raw["coords"]],
            "thresholds": [Fraction(t) for t in raw["thresholds"]],
            "budget": Fraction(raw["budget"]),
            "provisional": False,
        }

    # 1. Exact rational envelope parameters (canonical & refined knots)
    env_canon = compute_exact_envelope_stats(CANONICAL_KNOTS)
    env_refined = compute_exact_envelope_stats(REFINED_KNOTS)
    print(
        f"[1/3] Canonical knots (M={len(CANONICAL_KNOTS)-1}): "
        f"eps_env={env_canon['eps_env']} ({env_canon['eps_env_float']:.5f}), "
        f"delta_soft={env_canon['delta_soft']}, 2*delta_soft={env_canon['two_delta_soft']} ({env_canon['two_delta_soft_float']:.5f})"
    )
    print(
        f"      Refined knots   (M={len(REFINED_KNOTS)-1}): "
        f"eps_env={env_refined['eps_env']} ({env_refined['eps_env_float']:.5f}), "
        f"delta_soft={env_refined['delta_soft']}, 2*delta_soft={env_refined['two_delta_soft']} ({env_refined['two_delta_soft_float']:.5f})"
    )

    # 2. Contact grid & separated pairs (identical to Run05 oracle grid, d^2 > 1)
    g5_q = [Fraction(k, 5) for k in (-4, -2, 0, 2, 4)]
    grid_pts_q = [(x, y) for x in g5_q for y in g5_q] + [
        (Fraction(-3, 5), Fraction(0)),
        (Fraction(3, 5), Fraction(0)),
        (Fraction(0), Fraction(-3, 5)),
        (Fraction(0), Fraction(3, 5)),
    ]
    seen_p = set()
    uniq_pts_q: list[tuple[Fraction, Fraction]] = []
    for p in grid_pts_q:
        if p not in seen_p:
            seen_p.add(p)
            uniq_pts_q.append(p)
    pts_np = np.array([[float(x), float(y)] for x, y in uniq_pts_q], dtype=np.float64)

    sep_pairs = [
        (i, j)
        for i in range(len(uniq_pts_q))
        for j in range(i + 1, len(uniq_pts_q))
        if _d2_q(uniq_pts_q[i], uniq_pts_q[j]) > ONE
    ]
    ia_arr = np.array([i for i, _ in sep_pairs], dtype=np.int64)
    ib_arr = np.array([j for _, j in sep_pairs], dtype=np.int64)

    # Load sweep across moderate -> severe soft-saturation compression regimes
    F_sweep_q = [Fraction(5), Fraction(10), Fraction(20), Fraction(30), Fraction(60)]
    knots_canon_f = np.array([float(k) for k in CANONICAL_KNOTS], dtype=np.float64)
    knots_ref_f = np.array([float(k) for k in REFINED_KNOTS], dtype=np.float64)
    two_delta_soft_canon = float(Fraction(env_canon["two_delta_soft"]))
    two_delta_soft_ref = float(Fraction(env_refined["two_delta_soft"]))

    print("\n[2/3] Evaluating soft-saturation centroid ghost-collision rates...")
    comparison: dict[str, Any] = {}
    for name, cfg in configs.items():
        X_f = coords_to_float(cfg["coords"])
        T_f = np.array([float(t) for t in cfg["thresholds"]], dtype=np.float64)
        per_load: dict[str, Any] = {}
        tot_exact_col = 0
        tot_band_uncert = 0
        tot_mid_col_canon = 0
        tot_mid_col_ref = 0
        tot_pairs = len(sep_pairs) * len(F_sweep_q)

        for F_q in F_sweep_q:
            F_f = float(F_q)
            r2 = np.sum((X_f[:, None, :] - pts_np[None, :, :]) ** 2, axis=2)
            U = F_f / ((1.0 + r2) * T_f[:, None])
            Y = U / (1.0 + U)
            linf_exact = np.max(np.abs(Y[:, ia_arr] - Y[:, ib_arr]), axis=0)
            n_col_exact = int(np.sum(linf_exact <= 0.04 + 1e-12))
            min_linf_exact = float(np.min(linf_exact))

            lo_c, hi_c, mid_c = _envelope_mid_np(U, knots_canon_f)
            # Direct interval band gap: max_i max(lo_A - hi_B, lo_B - hi_A)
            band_gap_c = np.max(
                np.maximum(lo_c[:, ia_arr] - hi_c[:, ib_arr], lo_c[:, ib_arr] - hi_c[:, ia_arr]),
                axis=0,
            )
            n_band_uncert = int(np.sum(band_gap_c <= 0.04 + 1e-12))
            linf_mid_c = np.max(np.abs(mid_c[:, ia_arr] - mid_c[:, ib_arr]), axis=0)
            n_mid_col_c = int(np.sum(linf_mid_c <= two_delta_soft_canon + 1e-12))

            _, _, mid_r = _envelope_mid_np(U, knots_ref_f)
            linf_mid_r = np.max(np.abs(mid_r[:, ia_arr] - mid_r[:, ib_arr]), axis=0)
            n_mid_col_r = int(np.sum(linf_mid_r <= two_delta_soft_ref + 1e-12))

            tot_exact_col += n_col_exact
            tot_band_uncert += n_band_uncert
            tot_mid_col_canon += n_mid_col_c
            tot_mid_col_ref += n_mid_col_r

            per_load[f"F={to_rational_str(F_q)}"] = {
                "exact_collision_rate": round(n_col_exact / len(sep_pairs), 6),
                "exact_collisions": f"{n_col_exact}/{len(sep_pairs)}",
                "min_linf_exact": round(min_linf_exact, 6),
                "canonical_envelope_unseparated_rate": round(n_band_uncert / len(sep_pairs), 6),
                "canonical_delta_soft_unseparated_rate": round(n_mid_col_c / len(sep_pairs), 6),
                "refined_delta_soft_unseparated_rate": round(n_mid_col_r / len(sep_pairs), 6),
            }

        comparison[name] = {
            "overall_exact_collision_rate": round(tot_exact_col / tot_pairs, 6),
            "overall_exact_collisions": f"{tot_exact_col}/{tot_pairs}",
            "overall_canonical_band_unseparated_rate": round(tot_band_uncert / tot_pairs, 6),
            "overall_canonical_delta_soft_unseparated_rate": round(tot_mid_col_canon / tot_pairs, 6),
            "overall_refined_delta_soft_unseparated_rate": round(tot_mid_col_ref / tot_pairs, 6),
            "per_load": per_load,
        }
        print(
            f"  {name:<15} | Exact soft col={tot_exact_col:>3}/{tot_pairs} "
            f"({100*tot_exact_col/tot_pairs:5.1f}%) | "
            f"F=30 col={per_load['F=30']['exact_collision_rate']*100:5.1f}% | "
            f"F=60 col={per_load['F=60']['exact_collision_rate']*100:5.1f}% | "
            f"Refined-env unsep={100*tot_mid_col_ref/tot_pairs:5.1f}%"
        )

    # 3. Exact Fraction high-load soft-saturation witnesses (F=10, F=30, F=60)
    # Canonical pair c_A=(-3/5, 0), c_B=(3/5, 0) (d^2=36/25 > 1)
    print("\n[3/3] Building exact Fraction soft-saturation witnesses & envelope band checks...")
    cA_w = (Fraction(-3, 5), Fraction(0))
    cB_w = (Fraction(3, 5), Fraction(0))
    witnesses: dict[str, Any] = {}
    for F_w in (Fraction(10), Fraction(30), Fraction(60)):
        key = f"F={to_rational_str(F_w)}"
        readouts = {}
        for name, cfg in configs.items():
            oA_c = _soft_obs_q(cfg["coords"], cfg["thresholds"], F_w, cA_w, CANONICAL_KNOTS)
            oB_c = _soft_obs_q(cfg["coords"], cfg["thresholds"], F_w, cB_w, CANONICAL_KNOTS)
            oA_r = _soft_obs_q(cfg["coords"], cfg["thresholds"], F_w, cA_w, REFINED_KNOTS)
            oB_r = _soft_obs_q(cfg["coords"], cfg["thresholds"], F_w, cB_w, REFINED_KNOTS)

            linf_exact = max(abs(a - b) for a, b in zip(oA_c["y"], oB_c["y"]))
            band_gap_c = max(
                max(loA - hiB, loB - hiA)
                for loA, hiA, loB, hiB in zip(oA_c["lo"], oA_c["hi"], oB_c["lo"], oB_c["hi"])
            )
            linf_mid_c = max(abs(a - b) for a, b in zip(oA_c["mid"], oB_c["mid"]))
            band_gap_r = max(
                max(loA - hiB, loB - hiA)
                for loA, hiA, loB, hiB in zip(oA_r["lo"], oA_r["hi"], oB_r["lo"], oB_r["hi"])
            )
            linf_mid_r = max(abs(a - b) for a, b in zip(oA_r["mid"], oB_r["mid"]))

            readouts[name] = {
                "y_A": [to_rational_str(v) for v in oA_c["y"]],
                "y_B": [to_rational_str(v) for v in oB_c["y"]],
                "linf_exact": to_rational_str(linf_exact),
                "linf_exact_float": round(float(linf_exact), 6),
                "exact_status": "COLLISION" if linf_exact <= TWO_DELTA else "SEPARATED",
                "canonical_band_gap": to_rational_str(band_gap_c),
                "canonical_band_certified": bool(band_gap_c > TWO_DELTA),
                "canonical_mid_linf": to_rational_str(linf_mid_c),
                "canonical_delta_soft_certified": bool(linf_mid_c > Fraction(env_canon["two_delta_soft"])),
                "refined_band_gap": to_rational_str(band_gap_r),
                "refined_band_certified": bool(band_gap_r > TWO_DELTA),
                "refined_mid_linf": to_rational_str(linf_mid_r),
                "refined_delta_soft_certified": bool(linf_mid_r > Fraction(env_refined["two_delta_soft"])),
            }
        witnesses[key] = {
            "F": to_rational_str(F_w),
            "c_A": [to_rational_str(cA_w[0]), to_rational_str(cA_w[1])],
            "c_B": [to_rational_str(cB_w[0]), to_rational_str(cB_w[1])],
            "d2": to_rational_str(_d2_q(cA_w, cB_w)),
            "readouts": readouts,
        }
        print(
            f"  Witness {key:<4} | "
            + " | ".join(
                f"{n}={readouts[n]['linf_exact_float']:.4f}({readouts[n]['exact_status'][:3]})"
                for n in ("UG-U", "B1-Dopt", "BIO-H", "CGR-TopoDesign")
            )
        )

    payload = {
        "contract": "P59_v2.0_Run06_SoftSaturation",
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "response_model": "psi(u) = u / (1 + u), u = F / ((1 + ||x_i - c||^2) * T_i)",
        "delta": to_rational_str(DELTA),
        "two_delta": to_rational_str(TWO_DELTA),
        "envelope_canonical": env_canon,
        "envelope_refined": env_refined,
        "configs": {k: config_to_rational_dict(v) for k, v in configs.items()},
        "soft_saturation_comparison": comparison,
        "exact_soft_witnesses": witnesses,
        "exact_verified": False,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Run06 results to: {OUT_JSON}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
