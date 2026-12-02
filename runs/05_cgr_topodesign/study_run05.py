"""Batch 3 (Run05): CGR-TopoDesign — Counterexample-Guided Co-Design of Sensor
Topology & Heterogeneous Thresholds under Strict Three-Same Constraints.

Strict three-same constraints:
  - N = 6 sensors, coordinates (x_i, y_i) in [-1, 1]^2,
  - Total threshold budget sum_{i=1}^6 T_i == 6 (exact Fraction), T_i > 0.

Algorithm (CGR-TopoDesign):
  - Outer loop: L-BFGS-B jointly optimizes coordinates X and positive simplex
    thresholds T(w) (with sum T = 6) to maximize core Fisher logdet + TPD
    resolution margin while penalizing any counterexample in the active cut set W.
  - Inner loop (counterexample oracle): searches separated contact pairs (d^2 > 1)
    across loads F in {1, 5/2, 3, 4, 5} for worst-case hard-saturation ghost
    collisions (linf <= 1/25). Any discovered counterexample is added as a cutting
    plane to W until high-load collisions are eliminated or max_iters is reached.
  - Final continuous solution is rationalized to exact `Fraction` coordinates and
    thresholds (exact sum == 6) and benchmarked against UG-U, BIO-H, and B1-Dopt
    on both the frozen analytical kernel and 3D scikit-fem thin-layer elasticity
    (H/pitch = 1/2).

Outputs `runs/05_cgr_topodesign/run05_cgr_results.json`.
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
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.baselines import (
    config_to_rational_dict,
    coords_to_float,
    lorentzian_fisher_logdet,
    make_frozen_2x2_configs,
)
from src.elastic_kernel import check_fem_force_balance, make_sensor_response_fn
from src.schemas import KernelSpec, to_rational_str

OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "run05_cgr_results.json"
RUN04_JSON = ROOT / "runs" / "04_ablation_and_baselines" / "run04_results.json"

N_SENSORS = 6
BUDGET = Fraction(6)
TWO_DELTA = Fraction(1, 25)
T_MIN_FLOOR = 0.45
PITCH_M = 0.01


def _d2_q(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> Fraction:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def _obs_lorentz_q(
    nodes: Sequence[tuple[Fraction, Fraction]],
    thr: Sequence[Fraction],
    F: Fraction,
    c: tuple[Fraction, Fraction],
) -> list[Fraction]:
    one = Fraction(1)
    return [min(one, F / ((one + _d2_q(xi, c)) * ti)) for xi, ti in zip(nodes, thr)]


def _linf_q(u: Sequence[Fraction], v: Sequence[Fraction]) -> Fraction:
    return max(abs(a - b) for a, b in zip(u, v))


def _unpack_params(z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Map unconstrained z (len 18) -> X in [-1,1]^(6x2) and T > 0 with sum(T) == 6."""
    X = z[: 2 * N_SENSORS].reshape(N_SENSORS, 2)
    w = z[2 * N_SENSORS :]
    w_shift = w - np.max(w)
    e = np.exp(w_shift)
    probs = e / np.sum(e)
    T = T_MIN_FLOOR + (float(BUDGET) - N_SENSORS * T_MIN_FLOOR) * probs
    return X, T


def _obs_lorentz_np(X: np.ndarray, T: np.ndarray, F: float, pts: np.ndarray) -> np.ndarray:
    """Return Y of shape (m, n_pts) with y_i = min(1, F / ((1 + ||x_i - c||^2) * T_i))."""
    r2 = np.sum((X[:, None, :] - pts[None, :, :]) ** 2, axis=2)
    return np.minimum(1.0, F / ((1.0 + r2) * T[:, None]))


def _smooth_linf(diff: np.ndarray, beta: float = 40.0) -> float:
    """Smooth lower-bound approximation to max(abs(diff)) for L-BFGS-B."""
    a = np.abs(diff)
    m = float(np.max(a))
    return m + float(np.log(np.mean(np.exp(beta * (a - m))))) / beta


def _rationalize_design(
    X_f: np.ndarray,
    T_f: np.ndarray,
    coord_den: int = 1000,
    thr_den: int = 100,
) -> tuple[list[tuple[Fraction, Fraction]], list[Fraction]]:
    """Rationalize (X, T) strictly preserving [-1, 1]^2 and exact sum(T) == 6, T_i > 0."""
    coords_q = [
        (
            min(max(Fraction(float(x)).limit_denominator(coord_den), Fraction(-1)), Fraction(1)),
            min(max(Fraction(float(y)).limit_denominator(coord_den), Fraction(-1)), Fraction(1)),
        )
        for x, y in X_f
    ]
    thr_q = [max(Fraction(1, thr_den), Fraction(float(t)).limit_denominator(thr_den)) for t in T_f[:-1]]
    rem = BUDGET - sum(thr_q, Fraction(0))
    if rem <= Fraction(1, thr_den):
        # Fallback exact rescaling if rounding overshot
        raw = [max(Fraction(1, thr_den), Fraction(float(t)).limit_denominator(thr_den)) for t in T_f]
        s = sum(raw, Fraction(0))
        thr_q = [BUDGET * v / s for v in raw]
    else:
        thr_q.append(rem)
    assert len(thr_q) == N_SENSORS and all(t > 0 for t in thr_q) and sum(thr_q, Fraction(0)) == BUDGET
    return coords_q, thr_q


def run_cgr_topodesign(b1_coords_f: np.ndarray) -> dict[str, Any]:
    """Execute Counterexample-Guided Co-Design starting from B1-Dopt."""
    # Core evaluation points for Fisher D-optimality
    g_core = np.linspace(-0.25, 0.25, 7)
    core_pts = np.array([[x, y] for x in g_core for y in g_core if x * x + y * y <= 0.25**2 + 1e-12])

    # Rational contact grid for inner adversarial counterexample oracle
    g5_q = [Fraction(k, 5) for k in (-4, -2, 0, 2, 4)]
    grid_pts_q = [(x, y) for x in g5_q for y in g5_q] + [
        (Fraction(-3, 5), Fraction(0)),
        (Fraction(3, 5), Fraction(0)),
        (Fraction(0), Fraction(-3, 5)),
        (Fraction(0), Fraction(3, 5)),
    ]
    # Deduplicate
    seen_p = set()
    uniq_pts_q: list[tuple[Fraction, Fraction]] = []
    for p in grid_pts_q:
        if p not in seen_p:
            seen_p.add(p)
            uniq_pts_q.append(p)
    pts_np = np.array([[float(x), float(y)] for x, y in uniq_pts_q], dtype=np.float64)

    sep_pairs = []
    for i in range(len(uniq_pts_q)):
        for j in range(i + 1, len(uniq_pts_q)):
            if _d2_q(uniq_pts_q[i], uniq_pts_q[j]) > Fraction(1):
                sep_pairs.append((i, j))

    # TPD evaluation ensemble (F0 = 1/2)
    tpd_pairs_f = []
    for cx, cy in ((0.0, 0.0), (0.4, 0.0), (0.0, 0.4), (-0.4, -0.4)):
        for dx, dy in ((1.0, 0.0), (0.0, 1.0)):
            for h in (0.2, 0.4, 0.6):
                c1 = np.array([cx - h * dx, cy - h * dy])
                c2 = np.array([cx + h * dx, cy + h * dy])
                c0 = np.array([cx, cy])
                if max(np.max(np.abs(c1)), np.max(np.abs(c2))) <= 1.0 + 1e-12:
                    tpd_pairs_f.append((c1, c2, c0))

    # Initial vector: B1-Dopt coordinates + uniform thresholds (w = 0)
    z = np.concatenate([b1_coords_f.ravel(), np.zeros(N_SENSORS, dtype=np.float64)])
    bounds = [(-1.0, 1.0)] * (2 * N_SENSORS) + [(-4.0, 4.0)] * N_SENSORS

    # Active counterexample cut set W: list of (F_q, idx_A, idx_B)
    cuts: list[tuple[Fraction, int, int]] = []
    cut_keys: set[tuple[Fraction, int, int]] = set()
    history: list[dict[str, Any]] = []

    F_oracle_list = [Fraction(1), Fraction(5, 2), Fraction(3), Fraction(4), Fraction(5)]
    target_margin = 0.14  # > 3.5x two_delta (0.04) so cuts push well into SEPARATED interior

    for it in range(1, 9):
        X_cur, T_cur = _unpack_params(z)
        fisher_mean, fisher_min = lorentzian_fisher_logdet(X_cur, core_pts)

        # Inner oracle: find worst-case collisions across sep_pairs x F_oracle_list
        worst_linf = 1e9
        worst_list: list[tuple[float, Fraction, int, int]] = []
        n_col_total = 0
        for F_q in F_oracle_list:
            Y = _obs_lorentz_np(X_cur, T_cur, float(F_q), pts_np)
            for ia, ib in sep_pairs:
                linf = float(np.max(np.abs(Y[:, ia] - Y[:, ib])))
                if linf <= 0.04 + 1e-12:
                    n_col_total += 1
                if linf < worst_linf:
                    worst_linf = linf
                if linf < target_margin:
                    worst_list.append((linf, F_q, ia, ib))

        worst_list.sort(key=lambda t: t[0])
        added = 0
        for linf, F_q, ia, ib in worst_list:
            key = (F_q, ia, ib)
            if key not in cut_keys:
                cut_keys.add(key)
                cuts.append(key)
                added += 1
                if added >= 6:
                    break

        history.append(
            {
                "iter": it,
                "active_cuts": len(cuts),
                "added_cuts": added,
                "oracle_collisions": n_col_total,
                "oracle_total_checks": len(sep_pairs) * len(F_oracle_list),
                "worst_linf_float": round(worst_linf, 6),
                "fisher_mean_logdet": round(fisher_mean, 6),
                "thresholds_float": [round(float(t), 4) for t in T_cur],
            }
        )
        print(
            f"  [CGR iter {it}] cuts={len(cuts):>2} (+{added}) | "
            f"collisions={n_col_total:>4}/{len(sep_pairs)*len(F_oracle_list)} | "
            f"worst_linf={worst_linf:.4f} | Fisher={fisher_mean:+.4f}"
        )

        if n_col_total == 0 and worst_linf >= 0.08:
            break

        # Outer co-design optimization with active cutting-plane penalties
        def outer_obj(z_vec: np.ndarray) -> float:
            X, T = _unpack_params(z_vec)
            # 1. Core Fisher D-optimality
            f_mean, _ = lorentzian_fisher_logdet(X, core_pts)
            # 2. TPD smooth margin encouragement
            tpd_bonus = 0.0
            for c1, c2, c0 in tpd_pairs_f:
                pts3 = np.vstack([c1, c2, c0])
                r2 = np.sum((X[:, None, :] - pts3[None, :, :]) ** 2, axis=2)
                K3 = 1.0 / (1.0 + r2)
                y_tp = np.minimum(1.0, (0.5 * K3[:, 0] + 0.5 * K3[:, 1]) / T)
                y_sp = np.minimum(1.0, (1.0 * K3[:, 2]) / T)
                tpd_bonus += min(0.12, float(np.max(np.abs(y_tp - y_sp))))
            tpd_bonus /= len(tpd_pairs_f)

            # 3. Counterexample cutting-plane hinge penalty
            cut_pen = 0.0
            for F_q, ia, ib in cuts:
                pts2 = pts_np[[ia, ib]]
                Y2 = _obs_lorentz_np(X, T, float(F_q), pts2)
                gap = _smooth_linf(Y2[:, 0] - Y2[:, 1])
                shortfall = max(0.0, target_margin - gap)
                cut_pen += shortfall * shortfall

            return -(1.0 * f_mean + 8.0 * tpd_bonus) + 800.0 * cut_pen

        # Small symmetry-breaking perturbation on thresholds at iter 1 so L-BFGS-B leaves uniform ridge
        z_start = z.copy()
        if it == 1:
            z_start[2 * N_SENSORS :] = np.array([1.2, -0.3, -0.3, 1.2, -0.3, -0.3])

        res = minimize(outer_obj, z_start, method="L-BFGS-B", bounds=bounds, options={"maxiter": 250})
        z = res.x

    X_fin, T_fin = _unpack_params(z)
    coords_q, thr_q = _rationalize_design(X_fin, T_fin, coord_den=1000, thr_den=100)

    # Record rationalized cut set for exact verification
    cuts_rational = [
        {
            "F": to_rational_str(F_q),
            "c_A": [to_rational_str(uniq_pts_q[ia][0]), to_rational_str(uniq_pts_q[ia][1])],
            "c_B": [to_rational_str(uniq_pts_q[ib][0]), to_rational_str(uniq_pts_q[ib][1])],
            "d2": to_rational_str(_d2_q(uniq_pts_q[ia], uniq_pts_q[ib])),
        }
        for F_q, ia, ib in cuts
    ]

    return {
        "config": {
            "name": "CGR-TopoDesign",
            "geometry": "CGR-TopoDesign",
            "threshold_mode": "H-CGR",
            "n_sensors": N_SENSORS,
            "coords": coords_q,
            "thresholds": thr_q,
            "budget": BUDGET,
            "provisional": False,
        },
        "history": history,
        "cuts_rational": cuts_rational,
        "sep_pairs_q": [(uniq_pts_q[ia], uniq_pts_q[ib]) for ia, ib in sep_pairs],
        "tpd_pairs_f": tpd_pairs_f,
    }


def _norm_to_phys(xy_norm: np.ndarray) -> np.ndarray:
    return (xy_norm + 2.0) * PITCH_M


def evaluate_all_configs(
    configs: dict[str, dict[str, Any]],
    sep_pairs_q: list[tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]],
    tpd_pairs_f: list[tuple[np.ndarray, np.ndarray, np.ndarray]],
) -> dict[str, Any]:
    """Compare UG-U, BIO-H, B1-Dopt, CGR-TopoDesign on analytical kernel & 3D FEM (H/p=1/2)."""
    g_core = np.linspace(-0.25, 0.25, 7)
    core_pts = np.array([[x, y] for x in g_core for y in g_core if x * x + y * y <= 0.25**2 + 1e-12])

    # 1. Analytical kernel metrics & exact witnesses at F=5/2 and F=5
    cA_w = (Fraction(-3, 5), Fraction(0))
    cB_w = (Fraction(3, 5), Fraction(0))
    analytical_table = {}
    witnesses_exact = {}
    for F_w in (Fraction(5, 2), Fraction(5)):
        witnesses_exact[f"F={to_rational_str(F_w)}"] = {
            "F": to_rational_str(F_w),
            "c_A": ["-3/5", "0"],
            "c_B": ["3/5", "0"],
            "d2": "36/25",
            "readouts": {},
        }

    for name, cfg in configs.items():
        X_f = coords_to_float(cfg["coords"])
        T_f = np.array([float(t) for t in cfg["thresholds"]], dtype=np.float64)
        f_mean, f_min = lorentzian_fisher_logdet(X_f, core_pts)

        # Exact witnesses F=5/2 and F=5
        for F_w in (Fraction(5, 2), Fraction(5)):
            yA = _obs_lorentz_q(cfg["coords"], cfg["thresholds"], F_w, cA_w)
            yB = _obs_lorentz_q(cfg["coords"], cfg["thresholds"], F_w, cB_w)
            linf = _linf_q(yA, yB)
            witnesses_exact[f"F={to_rational_str(F_w)}"]["readouts"][name] = {
                "y_A": [to_rational_str(v) for v in yA],
                "y_B": [to_rational_str(v) for v in yB],
                "linf": to_rational_str(linf),
                "status": "COLLISION" if linf <= TWO_DELTA else "SEPARATED",
            }

        # Analytical collision rate across sep_pairs_q x F in {1, 2.5, 5}
        n_col = 0
        n_tot = len(sep_pairs_q) * 3
        for F_val in (1.0, 2.5, 5.0):
            for pA, pB in sep_pairs_q:
                pts2 = np.array([[float(pA[0]), float(pA[1])], [float(pB[0]), float(pB[1])]])
                Y2 = _obs_lorentz_np(X_f, T_f, F_val, pts2)
                if float(np.max(np.abs(Y2[:, 0] - Y2[:, 1]))) <= 0.04 + 1e-12:
                    n_col += 1

        # Analytical TPD resolution rate (F0 = 0.5)
        n_tpd = 0
        for c1, c2, c0 in tpd_pairs_f:
            pts3 = np.vstack([c1, c2, c0])
            r2 = np.sum((X_f[:, None, :] - pts3[None, :, :]) ** 2, axis=2)
            K3 = 1.0 / (1.0 + r2)
            y_tp = np.minimum(1.0, (0.5 * K3[:, 0] + 0.5 * K3[:, 1]) / T_f)
            y_sp = np.minimum(1.0, (1.0 * K3[:, 2]) / T_f)
            if float(np.max(np.abs(y_tp - y_sp))) > 0.04:
                n_tpd += 1

        analytical_table[name] = {
            "fisher_mean_logdet": round(f_mean, 6),
            "fisher_min_logdet": round(f_min, 6),
            "spatial_collision_rate": round(n_col / n_tot, 6),
            "spatial_collisions": f"{n_col}/{n_tot}",
            "tpd_resolution_rate": round(n_tpd / len(tpd_pairs_f), 6),
            "tpd_resolved": f"{n_tpd}/{len(tpd_pairs_f)}",
        }

    # 2. 3D FEM thin-layer benchmark (H/pitch = 1/2)
    g5 = np.linspace(-0.8, 0.8, 5)
    grid25 = np.array([[x, y] for x in g5 for y in g5], dtype=np.float64)
    origin_pt = np.array([[0.0, 0.0]], dtype=np.float64)
    tpd_pts = np.vstack([np.vstack([c1, c2, c0]) for c1, c2, c0 in tpd_pairs_f])
    all_contacts_norm = np.vstack([grid25, origin_pt, tpd_pts])
    all_contacts_phys = _norm_to_phys(all_contacts_norm)

    spec = KernelSpec(
        kernel_type="fem_3d",
        domain_size=(4.0 * PITCH_M, 4.0 * PITCH_M),
        thickness=0.5 * PITCH_M,
        youngs_modulus=1.0e5,
        poissons_ratio=0.45,
        load_points=[(float(x), float(y)) for x, y in all_contacts_phys],
        mesh_nx=12,
        mesh_ny=12,
        mesh_nz=2,
        observable="uz",
    )
    bal = check_fem_force_balance(spec, load_xy=None, fz=-1.0, tol=1e-10)
    assert bal["passed"]
    f_fem = make_sensor_response_fn(spec)
    idx_origin = len(grid25)
    k_peak = float(f_fem(_norm_to_phys(np.array([[0.0, 0.0]])))[0, idx_origin])

    sep_grid25 = [
        (i, j)
        for i in range(len(grid25))
        for j in range(i + 1, len(grid25))
        if float(np.sum((grid25[i] - grid25[j]) ** 2)) > 1.0 + 1e-12
    ]

    fem_table = {}
    for name, cfg in configs.items():
        X_p = _norm_to_phys(coords_to_float(cfg["coords"]))
        T_f = np.array([float(t) for t in cfg["thresholds"]], dtype=np.float64)
        K_m = f_fem(X_p) / k_peak

        # Spatial collision rate over sep_grid25 x F in {1, 3, 5}
        n_col = 0
        n_tot = len(sep_grid25) * 3
        for F_val in (1.0, 3.0, 5.0):
            Yg = np.minimum(1.0, (F_val * K_m[:, : len(grid25)]) / T_f[:, None])
            for i, j in sep_grid25:
                if float(np.max(np.abs(Yg[:, i] - Yg[:, j]))) <= 0.04 + 1e-15:
                    n_col += 1

        # TPD resolution rate at F0 = 0.5
        n_tpd = 0
        base = idx_origin + 1
        for k in range(len(tpd_pairs_f)):
            i1, i2, i0 = base + 3 * k, base + 3 * k + 1, base + 3 * k + 2
            y_tp = np.minimum(1.0, (0.5 * K_m[:, i1] + 0.5 * K_m[:, i2]) / T_f)
            y_sp = np.minimum(1.0, (1.0 * K_m[:, i0]) / T_f)
            if float(np.max(np.abs(y_tp - y_sp))) > 0.04:
                n_tpd += 1

        fem_table[name] = {
            "spatial_collision_rate": round(n_col / n_tot, 6),
            "spatial_collisions": f"{n_col}/{n_tot}",
            "tpd_resolution_rate": round(n_tpd / len(tpd_pairs_f), 6),
            "tpd_resolved": f"{n_tpd}/{len(tpd_pairs_f)}",
        }

    return {
        "analytical_comparison": analytical_table,
        "exact_breakdown_witnesses": witnesses_exact,
        "fem_half_pitch_benchmark": {
            "H_over_pitch": "1/2",
            "force_balance": {
                "passed": bal["passed"],
                "rel_err_z": bal["relative_balance_error_z"],
                "rel_err_l2": bal["relative_balance_error_l2"],
            },
            "layouts": fem_table,
        },
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 76)
    print("P59 Batch 3 (Run05) — CGR-TopoDesign Co-Design Prototype")
    print("=" * 76)

    # Load frozen 2x2 and B1-Dopt from Run04 so B1-Dopt is 100% identical across Run04 & Run05
    r04 = json.loads(RUN04_JSON.read_text(encoding="utf-8"))
    frozen = make_frozen_2x2_configs()
    b1_raw = r04["configs"]["B1-Dopt"]
    b1_cfg = {
        "name": "B1-Dopt",
        "geometry": "B1-Dopt",
        "threshold_mode": "U",
        "n_sensors": 6,
        "coords": [(Fraction(x), Fraction(y)) for x, y in b1_raw["coords"]],
        "thresholds": [Fraction(t) for t in b1_raw["thresholds"]],
        "budget": Fraction(6),
        "provisional": False,
    }

    print("[1/2] Running CGR-TopoDesign counterexample-guided outer/inner loop...")
    cgr = run_cgr_topodesign(coords_to_float(b1_cfg["coords"]))
    cgr_cfg = cgr["config"]
    print(f"  Final rational thresholds: {[to_rational_str(t) for t in cgr_cfg['thresholds']]}")

    compare_configs = {
        "UG-U": frozen["UG-U"],
        "BIO-H": frozen["BIO-H"],
        "B1-Dopt": b1_cfg,
        "CGR-TopoDesign": cgr_cfg,
    }

    print("\n[2/2] Evaluating UG-U, BIO-H, B1-Dopt, CGR-TopoDesign (analytical + 3D FEM H/p=1/2)...")
    eval_res = evaluate_all_configs(compare_configs, cgr["sep_pairs_q"], cgr["tpd_pairs_f"])

    for name in ("UG-U", "BIO-H", "B1-Dopt", "CGR-TopoDesign"):
        a = eval_res["analytical_comparison"][name]
        f = eval_res["fem_half_pitch_benchmark"]["layouts"][name]
        w5 = eval_res["exact_breakdown_witnesses"]["F=5"]["readouts"][name]
        print(
            f"  {name:<15} | Fisher={a['fisher_mean_logdet']:+.4f} | "
            f"Ana col={a['spatial_collision_rate']:.3f} TPD={a['tpd_resolution_rate']:.3f} | "
            f"F=5 linf={w5['linf']:<10} ({w5['status']:<9}) | "
            f"FEM(1/2) col={f['spatial_collision_rate']:.3f} TPD={f['tpd_resolution_rate']:.3f}"
        )

    payload = {
        "contract": "THEORY_FREEZE_v1.0",
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "configs": {k: config_to_rational_dict(v) for k, v in compare_configs.items()},
        "cgr_history": cgr["history"],
        "cgr_cuts_rational": cgr["cuts_rational"],
        **eval_res,
        "exact_verified": False,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Run05 results to: {OUT_JSON}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
