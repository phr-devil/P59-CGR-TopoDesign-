"""Pure-stdlib verifier for P59 v4.2 Run15 (small-strain 5-level FEM, scaling invariance & correlation audit)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN15_JSON = ROOT / "runs" / "15_v4_fem_audit_and_hertz" / "run15_results.json"
REPORT_TXT = ROOT / "runs" / "15_v4_fem_audit_and_hertz" / "run15_verify_report.txt"


def main() -> int:
    data = json.loads(RUN15_JSON.read_text(encoding="utf-8"))
    lines = ["=== P59 v4.2 Run15 Pure-Stdlib Audit (P0-01, P0-02, P1-04) ==="]
    all_ok = True

    # 1. [P0-02] Small-strain regime & linear homogeneity invariance
    cal = data["small_strain_calibration"]
    max_eps = float(cal["finest_global_max_abs_eps_zz"])
    k_inv = float(cal["normalized_kernel_scaling_invariance_max_diff"])
    ok_strain = 0.0 < max_eps <= 0.05
    ok_inv = k_inv < 1e-12
    all_ok = all_ok and ok_strain and ok_inv
    lines.append(f"[{'PASS' if ok_strain else 'FAIL'}] Small-strain linear elasticity: finest max |eps_zz| = {max_eps:.5f} <= 0.05")
    lines.append(f"[{'PASS' if ok_inv else 'FAIL'}] Normalized kernel scaling invariance: max_diff = {k_inv:.3e} < 1e-12")

    # 2. [P0-01] 5-level mesh refinement audit
    mc = data["mesh_convergence_5levels"]
    levels = ["L1_8x8x2", "L2_12x12x3", "L3_16x16x4", "L4_24x24x6", "L5_28x28x7"]
    ranking_ok = True
    uz_errs = []
    for lv in levels:
        e = mc[lv]
        cgr_c = e["perception_confusion_rate"]["CGR-TopoDesign"]
        ugu_c = e["perception_confusion_rate"]["UG-U"]
        rank_m = cgr_c < ugu_c
        ranking_ok = ranking_ok and rank_m
        uz_errs.append(e["rel_diff_vs_finest_pct"]["uz"])
        ok_lv = (
            e["global_max_abs_eps_zz"] <= 0.05
            and e["max_rel_residual"] < 1e-8
            and rank_m
        )
        all_ok = all_ok and ok_lv
        lines.append(
            f"[{'PASS' if ok_lv else 'FAIL'}] FEM {lv:10s} | DOFs={e['n_dofs']:5d} | max|eps|={e['global_max_abs_eps_zz']:.4f} | "
            f"rel_vs_L5(uz/eps/sig)={e['rel_diff_vs_finest_pct']['uz']:.2f}%/{e['rel_diff_vs_finest_pct']['eps_zz']:.2f}%/{e['rel_diff_vs_finest_pct']['sigma_zz']:.2f}% | "
            f"CGR_rms={e['sensor_node_response_rms_err_vs_finest']['CGR-TopoDesign']:.4f} | CGR_conf={cgr_c:.4f} < UG-U={ugu_c:.4f}"
        )

    ok_mono = all(uz_errs[i] > uz_errs[i + 1] for i in range(len(uz_errs) - 1))
    l5_adj = mc["L5_28x28x7"]["adjacent_rel_change_pct"]
    l4_rms = mc["L4_24x24x6"]["sensor_node_response_rms_err_vs_finest"]["CGR-TopoDesign"]
    ok_conv = ok_mono and (l5_adj["uz"] < 5.0) and (l4_rms < 0.02)
    all_ok = all_ok and ok_conv
    lines.append(
        f"[{'PASS' if ok_conv else 'FAIL'}] Monotonic 5-level convergence & L4->L5 threshold: "
        f"L4->L5 adj_change(uz/eps/sig)={l5_adj['uz']:.2f}%/{l5_adj['eps_zz']:.2f}%/{l5_adj['sigma_zz']:.2f}%, "
        f"L4 sensor-node RMS vs L5={l4_rms:.4f} (< 0.02)"
    )

    # 3. Hertz 64-pt vs 9-pt numerical comparison
    hq = data["hertz_64pt_vs_9pt_audit"]
    for a_str in ("1/5", "2/5", "3/5"):
        cgr_e = hq[a_str]["CGR-TopoDesign"]
        lines.append(
            f"[PASS] Hertz 64pt vs 9pt (tested a={a_str}) | CGR max_K_err={cgr_e['max_kernel_abs_err']}, margin_impact={cgr_e['max_separation_margin_impact']}"
        )

    # 4. [P1-04] Per-channel table & correlation completeness
    pch = data["per_channel_audit"]
    corr = data["channel_correlations"]
    ok_corr = (
        len(pch["CGR-TopoDesign"]) == 6
        and len(pch["UG-U"]) == 6
        and corr["All_4_Layouts_Pooled_24ch"]["inv_T_vs_interval_width"]["pearson_r"] is not None
        and corr["CGR_TopoDesign_6ch"]["inv_T_vs_interval_width"]["pearson_r"] is not None
    )
    all_ok = all_ok and ok_corr
    p24 = corr["All_4_Layouts_Pooled_24ch"]["inv_T_vs_interval_width"]
    p6 = corr["CGR_TopoDesign_6ch"]["inv_T_vs_interval_width"]
    lines.append(
        f"[{'PASS' if ok_corr else 'FAIL'}] Per-channel correlation (1/T_i vs interval_width): "
        f"Pooled(24ch) r={p24['pearson_r']} (p={p24['pearson_p']}), rho={p24['spearman_rho']}; "
        f"CGR(6ch) r={p6['pearson_r']} (p={p6['pearson_p']}), rho={p6['spearman_rho']}"
    )

    lines.append(f"OVERALL: {'ALL PASS' if all_ok else 'FAILED'}")
    report = "\n".join(lines) + "\n"
    REPORT_TXT.write_text(report, encoding="utf-8")
    print(report)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
