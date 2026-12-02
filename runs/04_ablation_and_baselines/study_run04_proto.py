"""Run04 prototype: 2x2 ablation + strong baseline B1 over an H/pitch thickness window.

STATUS: SCAFFOLD. All physical/scenario numbers below are engineering scaffold defaults
(not T04 parameters) and every output record carries `scaffold=True`. The hard-saturation
adversarial audit (the actual Run04 claim) needs the exact saturating observation model
from T01/T02, which is not on disk -> reported as PENDING, never simulated with a guess.

What runs now (per H/pitch in {0.25, 0.5, 1, 2, 4}):
  1. fem_3d response closure (FE solve once per thickness; sensors probed anywhere).
  2. UG-U, UG-H, HEX-U, HEX-H from src.baselines (equal N, exactly equal budgets).
  3. B1 D-optimal layout (linear, no saturation), rationalized coordinates.
  4. Linear-model information metrics (log det, rank, condition number) with one fixed lam.
  5. Linear-model collision audit: HiGHS candidate (src.collision_cert) ->
     exact Fraction verification (src.verify_cert). Thresholds do NOT enter a linear
     model, so U vs H must give identical linear results -- this is asserted.

Usage: python runs/04_ablation_and_baselines/study_run04_proto.py [--quick]
"""

from __future__ import annotations

import argparse
import datetime
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.baselines import (  # noqa: E402
    config_to_rational_dict,
    coords_to_float,
    d_optimal_layout,
    logdet_information,
    make_2x2_factorial,
)
from src.collision_cert import find_collision_candidate  # noqa: E402
from src.elastic_kernel import make_sensor_response_fn, resolve_load_points  # noqa: E402
from src.schemas import KernelSpec, TaskRiskSpec, matrix_to_rational_strings, to_rational_str  # noqa: E402
from src.verify_cert import verify_collision_certificate  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent
H_OVER_PITCH = [Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)]

# ---- Scaffold defaults (NOT theory parameters) ----
SCAFFOLD = {
    "n_sensors": 6,
    "pitch_m": Fraction(1, 100),
    "domain_pitches": 6,           # square domain side = 6 * pitch
    "load_grid": (8, 8),
    "youngs_modulus_pa": 1.0e5,
    "poissons_ratio": 0.45,
    "mesh_xy": 12,
    "t_bar": Fraction(1),          # threshold budget unit (unused by linear model)
    "eps_rel": 0.01,               # eps = eps_rel * max|K_UG-U|
    "risk_margin_pitches": Fraction(1, 2),  # CoP_x shift >= pitch/2
    "lam_rel": 1e-3,
}


def kernel_spec_for(ratio: Fraction) -> KernelSpec:
    p = float(SCAFFOLD["pitch_m"])
    L = SCAFFOLD["domain_pitches"] * p
    H = float(ratio) * p
    nz = int(min(8, max(2, math.ceil(H / (p / 2)))))
    return KernelSpec(
        kernel_type="fem_3d", domain_size=(L, L), thickness=H,
        youngs_modulus=SCAFFOLD["youngs_modulus_pa"], poissons_ratio=SCAFFOLD["poissons_ratio"],
        load_grid=SCAFFOLD["load_grid"], mesh_nx=SCAFFOLD["mesh_xy"], mesh_ny=SCAFFOLD["mesh_xy"],
        mesh_nz=nz, observable="uz",
    )


def linear_metrics(K: np.ndarray, lam: float) -> dict:
    s = np.linalg.svd(K, compute_uv=False)
    rank = int(np.sum(s > s[0] * 1e-12)) if s.size and s[0] > 0 else 0
    return {
        "logdet": logdet_information(K, lam),
        "rank": rank,
        "cond": float(s[0] / s[-1]) if s[-1] > 0 else float("inf"),
        "sigma_max": float(s[0]),
        "sigma_min": float(s[-1]),
    }


def linear_collision_audit(K: np.ndarray, load_xy: np.ndarray, eps: float, kappa) -> dict:
    n = K.shape[1]
    c = [Fraction(float(x)).limit_denominator(10**6) for x in load_xy[:, 0]]
    margin = SCAFFOLD["risk_margin_pitches"] * SCAFFOLD["pitch_m"]
    risk = TaskRiskSpec.from_numeric(
        mode="linear_gap", risk_weights=c, total_load_min=1, total_load_max=1, risk_margin=margin,
        description="scaffold: CoP_x shift >= pitch/2 under unit total load",
    )
    kappa_f = [float(t) for t in kappa]
    cand = find_collision_candidate(K, kappa_f, eps, risk)
    ver = verify_collision_certificate(
        K_rational=matrix_to_rational_strings(K.tolist()),
        kappa_rational=[to_rational_str(t) for t in kappa],
        epsilon_rational=to_rational_str(eps), risk_spec=risk, candidate=cand,
    )
    out = {
        "candidate_status": None if cand.candidate_status is None else cand.candidate_status.value,
        "status": ver.status.value,
        "exact_verified": ver.exact_verified,
    }
    if ver.exact_verified:
        m = ver.verification_log["exact_metrics"]
        out["cop_x_gap"] = m["risk"]["gap_c_p1_minus_p2"]
        out["max_obs_diff_float"] = float(Fraction(m["max_obs_diff_linf"]))
    _ = n
    return out


def run(ratios, n_restarts: int) -> dict:
    p = SCAFFOLD["pitch_m"]
    L = SCAFFOLD["domain_pitches"] * p
    center = (L / 2, L / 2)
    configs = make_2x2_factorial(SCAFFOLD["n_sensors"], p, SCAFFOLD["t_bar"], center)
    bounds = ((float(p / 2), float(L - p / 2)),) * 2

    results = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
               "scaffold": True,
               "scaffold_defaults": {k: (to_rational_str(v) if isinstance(v, Fraction) else v)
                                     for k, v in SCAFFOLD.items()},
               "configs": {k: config_to_rational_dict(v) for k, v in configs.items()},
               "saturation_audit": "PENDING_T01_T02_SATURATION_MODEL",
               "scan": []}

    for ratio in ratios:
        t0 = time.perf_counter()
        spec = kernel_spec_for(ratio)
        f = make_sensor_response_fn(spec)
        load_xy = resolve_load_points(spec)
        t_fem = time.perf_counter() - t0

        X_ug = coords_to_float(configs["UG-U"]["coords"])
        b1 = d_optimal_layout(f, X_ug, bounds, lam_rel=SCAFFOLD["lam_rel"], n_restarts=n_restarts, seed=0)
        lam = b1["lam"]
        eps = SCAFFOLD["eps_rel"] * float(np.max(np.abs(f(X_ug))))

        rows = {}
        layouts = {name: (cfg["coords"], cfg["thresholds"]) for name, cfg in configs.items()}
        layouts["B1-Dopt"] = (b1["coords"], configs["UG-U"]["thresholds"])  # budget-matched uniform
        for name, (coords, thr) in layouts.items():
            K = f(coords_to_float(coords))
            rows[name] = {**linear_metrics(K, lam), "linear_audit": linear_collision_audit(K, load_xy, eps, thr),
                          "saturation_audit": "PENDING_T01_T02_SATURATION_MODEL"}

        # Linear model is threshold-blind: U and H must coincide exactly in linear metrics.
        for g in ("UG", "HEX"):
            assert rows[f"{g}-U"]["logdet"] == rows[f"{g}-H"]["logdet"], f"{g}: U/H linear logdet differ"

        results["scan"].append({
            "H_over_pitch": to_rational_str(ratio),
            "thickness_m": spec.thickness,
            "mesh": [spec.mesh_nx, spec.mesh_ny, spec.mesh_nz],
            "fem_setup_s": round(t_fem, 3),
            "eps": eps,
            "lam": lam,
            "B1": {"coords": [[to_rational_str(x), to_rational_str(y)] for x, y in b1["coords"]],
                   "logdet_initial_UG": b1["logdet_initial"],
                   "logdet_at_rational_coords": b1["logdet_at_rational_coords"],
                   "restarts": b1["restarts"]},
            "layouts": rows,
            "elapsed_s": round(time.perf_counter() - t0, 3),
        })
    return results


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="2 thickness ratios, 2 restarts")
    args = ap.parse_args()
    ratios = [Fraction(1, 2), Fraction(2)] if args.quick else H_OVER_PITCH
    res = run(ratios, n_restarts=2 if args.quick else 4)

    out_json = OUT_DIR / "run04_proto_results.json"
    out_json.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")

    hdr = f"{'H/p':>5} {'layout':>8} {'logdet':>10} {'rank':>4} {'cond':>10} {'lin_audit':>10}"
    lines = ["P59 Run04 prototype (SCAFFOLD; saturation audit PENDING)", hdr, "-" * len(hdr)]
    for s in res["scan"]:
        for name, r in s["layouts"].items():
            lines.append(f"{s['H_over_pitch']:>5} {name:>8} {r['logdet']:>10.2f} {r['rank']:>4} "
                         f"{r['cond']:>10.3e} {r['linear_audit']['status']:>10}")
        lines.append(f"      (FEM setup {s['fem_setup_s']} s, total {s['elapsed_s']} s)")
    summary = "\n".join(lines) + "\n"
    (OUT_DIR / "run04_proto_summary.txt").write_text(summary, encoding="utf-8")
    print(summary)
    print(f"Saved: {out_json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
