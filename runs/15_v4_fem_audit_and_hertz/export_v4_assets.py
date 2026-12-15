"""Export P59 v4.2 publication-grade vector figures (PDF + 300 DPI PNG) to
`artifacts/figures_v4/` and generate the sole freeze manifest
`artifacts/FREEZE_MANIFEST_v4.2.json`.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = ROOT / "artifacts" / "figures_v4"
FIG_DIR.mkdir(parents=True, exist_ok=True)
MANIFEST_V42 = ROOT / "artifacts" / "FREEZE_MANIFEST_v4.2.json"

RUN13_JSON = ROOT / "runs" / "13_v4_joint_fc_cert" / "run13_results.json"
RUN14_JSON = ROOT / "runs" / "14_v4_fair_baselines_and_noise" / "run14_results.json"
RUN15_JSON = ROOT / "runs" / "15_v4_fem_audit_and_hertz" / "run15_results.json"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def _save(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig1_joint_bnb(r13: dict) -> None:
    models = ["CGR-16-v3", "CGR-16-v4", "CGR-36-v3", "CGR-36-v4"]
    cert = [100.0 * r13["models"][m]["bnb_joint_hard"]["certified_sep_rate"] for m in models]
    unres = [100.0 * r13["models"][m]["bnb_joint_hard"]["unresolved_rate"] for m in models]
    col_lf = [100.0 * r13["models"][m]["bnb_joint_hard"]["collision_witnessed_leaf_fraction"] for m in models]

    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))
    x = np.arange(len(models))

    ax = axes[0]
    ax.bar(x, cert, label="Certified Separated", color="#2a9d8f", width=0.55)
    ax.bar(x, unres, bottom=cert, label="Unresolved (Conservative)", color="#e9c46a", width=0.55)
    ax.bar(x, col_lf, bottom=np.array(cert) + np.array(unres), label="Collision-Witnessed Leaf Frac.", color="#e76f51", width=0.55)
    ax.set_xticks(x)
    ax.set_xticklabels(models, rotation=15)
    ax.set_ylabel("Covered Task-Intersecting Leaf Vol. (%)")
    ax.set_title("A. 6D Joint BnB Leaf Partition (Ord. Vol = 256)")
    ax.set_ylim(0, 105)
    ax.legend(loc="lower right", frameon=True)
    ax.grid(axis="y", alpha=0.25)

    ax = axes[1]
    d1 = [100.0 * r13["models"][m]["joint_grid_fault_col_rates"]["nominal_d1_col_rate"] for m in models]
    d2 = [100.0 * r13["models"][m]["joint_grid_fault_col_rates"]["fixed_fault_d2_col_rate"] for m in models]
    d3 = [100.0 * r13["models"][m]["joint_grid_fault_col_rates"]["arbitrary_sub_d3_col_rate"] for m in models]
    w = 0.25
    ax.bar(x - w, d1, width=w, label="Nominal $d_{(1)}$", color="#264653")
    ax.bar(x, d2, width=w, label="Fixed Fault $d_{(2)}$", color="#f4a261")
    ax.bar(x + w, d3, width=w, label="Arb. Sub. $d_{(3)}$", color="#e76f51")
    ax.set_xticks(x)
    ax.set_xticklabels(models, rotation=15)
    ax.set_ylabel("Joint (F, c) Grid Collision Rate (%)")
    ax.set_title("B. Dual-Mode Fault Order-Statistic Audit")
    ax.legend(frameon=True)
    ax.grid(axis="y", alpha=0.25)

    ax = axes[2]
    rep_txt = (ROOT / "runs" / "13_v4_joint_fc_cert" / "run13_verify_report.txt").read_text(encoding="utf-8")
    w_names = ["J16 ($d_{(1)}$)", "J36 ($d_{(1)}$)", "J36-F ($d_{(2)}$)"]
    v3_vals, v4_vals = [], []
    for tag in ("J16", "J36", "J36-F"):
        m_re = re.search(rf"Joint Witness {re.escape(tag)}\s+[^|]+\|\s+CGR-\d+-v3=([0-9.]+)<=0\.04 \(FAIL\) -> CGR-\d+-v4=([0-9.]+)>0\.04", rep_txt)
        v3_vals.append(float(m_re.group(1)))
        v4_vals.append(float(m_re.group(2)))
    xw = np.arange(len(w_names))
    ax.bar(xw - 0.18, v3_vals, width=0.34, label="v3.0 (Fail $\\leq 0.04$)", color="#d62828")
    ax.bar(xw + 0.18, v4_vals, width=0.34, label="v4.2 (Resolved $> 0.04$)", color="#2a9d8f")
    ax.axhline(0.04, color="black", linestyle="--", linewidth=1.2, label="Noise Threshold $2\\delta = 0.04$")
    ax.set_xticks(xw)
    ax.set_xticklabels(w_names)
    ax.set_ylabel("Exact Separation Margin")
    ax.set_title("C. Resolution of Exact Joint Counterexamples")
    ax.legend(frameon=True)
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    _save(fig, "fig1_v4_joint_fc_bnb_three_state")


def plot_fig2_equal_nfe(r14: dict) -> None:
    methods = list(r14["equal_nfe_baselines"].keys())
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.3))

    # Panel A: Common NFE Checkpoints (10k..80k)
    ax = axes[0]
    cps = r14["protocol"]["nfe_checkpoints"]
    colors = ["#2a9d8f", "#264653", "#457b9d", "#e9c46a", "#f4a261", "#9b5de5", "#e76f51"]
    for m, col in zip(methods, colors):
        curve = r14["equal_nfe_baselines"][m]["nfe_margin_curve_mean"]
        ys = [curve[str(cp)] for cp in cps]
        lw = 2.4 if m == "CGR-16-v4" else 1.4
        ax.plot([cp / 1000.0 for cp in cps], ys, marker="o", linewidth=lw, label=m, color=col)
    ax.axhline(0.0, color="black", linestyle="--", linewidth=1.0, alpha=0.7)
    ax.set_xlabel("Common NFE Checkpoints (thousands, cap = 80k)")
    ax.set_ylabel("Best-so-Far Joint Excess Margin")
    ax.set_title("A. Matched NFE-Cap Convergence (5-Seed)")
    ax.legend(fontsize=6.8, loc="lower right", frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: Uniform Pareto Trade-Off (Cert vs TPD 1.0)
    ax = axes[1]
    x = np.arange(len(methods))
    cert = [100.0 * r14["equal_nfe_baselines"][m]["certified_sep_rate"]["mean"] for m in methods]
    cert_s = [100.0 * r14["equal_nfe_baselines"][m]["certified_sep_rate"]["std"] for m in methods]
    tpd10 = [100.0 * r14["equal_nfe_baselines"][m]["tpd_F10_rate"]["mean"] for m in methods]
    col_lf = [100.0 * r14["equal_nfe_baselines"][m]["collision_witnessed_leaf_fraction"]["mean"] for m in methods]
    w = 0.28
    ax.bar(x - w, cert, yerr=cert_s, capsize=2, width=w, label="Certified Sep (%)", color="#2a9d8f")
    ax.bar(x, tpd10, width=w, label="TPD $F=1.0$ (%)", color="#457b9d")
    ax.bar(x + w, col_lf, width=w, label="Col.-Witnessed Leaf (%)", color="#e76f51")
    ax.set_xticks(x)
    ax.set_xticklabels(methods, rotation=28, ha="right")
    ax.set_ylabel("Rate / Fraction (%)")
    ax.set_title("B. Uniform Pareto Trade-Off (Cap 80k NFE)")
    ax.legend(fontsize=6.8, frameon=True)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: 2x2 Hotspot Factorial Paired Comparison (Off-Center-Hotspot (0.4, 0.3))
    ax = axes[2]
    arms = ["Grid+Uniform-T", "Opt-X+Uniform-T", "Grid+Opt-T", "Opt-X+Opt-T (CGR-16-v4.2)"]
    short = ["Grid\n+Uni-T", "Opt-X\n+Uni-T", "Grid\n+Opt-T", "Opt-X+Opt-T\n(CGR)"]
    xh = np.arange(len(arms))
    h_cert = [100.0 * r14["hotspot_2x2_factorial"][a]["certified_sep_rate"]["mean"] for a in arms]
    h_tpd1 = [100.0 * r14["hotspot_2x2_factorial"][a]["hotspot_tpd_F10_rate"]["mean"] for a in arms]
    h_mgn = [100.0 * r14["hotspot_2x2_factorial"][a]["hotspot_weighted_sep_margin"]["mean"] for a in arms]
    ax.bar(xh - 0.26, h_cert, width=0.25, label="Global Cert (%)", color="#2a9d8f")
    ax.bar(xh, h_tpd1, width=0.25, label="Hotspot TPD 1.0 (%)", color="#457b9d")
    ax.bar(xh + 0.26, h_mgn, width=0.25, label="Hotspot Margin (×100)", color="#f4a261")
    ax.set_xticks(xh)
    ax.set_xticklabels(short)
    ax.set_ylabel("Score (% / ×100)")
    ax.set_title("C. 2×2 Hotspot Factorial (5 Shared Seeds)")
    ax.legend(fontsize=6.8, loc="upper left", frameon=True)
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    _save(fig, "fig2_v4_equal_nfe_and_gain_noise")


def plot_fig3_fem_regime(r15: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.1))

    # Panel A: 5-Level Small-Strain FEM Mesh Convergence
    ax = axes[0]
    levels = ["L1_8x8x2", "L2_12x12x3", "L3_16x16x4", "L4_24x24x6", "L5_28x28x7"]
    x = np.arange(len(levels))
    mc = r15["mesh_convergence_5levels"]
    u_err = [mc[m]["rel_diff_vs_finest_pct"]["uz"] for m in levels]
    e_err = [mc[m]["rel_diff_vs_finest_pct"]["eps_zz"] for m in levels]
    s_err = [mc[m]["rel_diff_vs_finest_pct"]["sigma_zz"] for m in levels]
    rms_err = [100.0 * mc[m]["sensor_node_response_rms_err_vs_finest"]["CGR-TopoDesign"] for m in levels]
    ax.plot(x, u_err, marker="o", label="$|u_z|$ Rel. Diff (%)", color="#264653")
    ax.plot(x, e_err, marker="s", label="$|\\varepsilon_{zz}|$ Rel. Diff (%)", color="#2a9d8f")
    ax.plot(x, s_err, marker="^", label="$|\\sigma_{zz}|$ Rel. Diff (%)", color="#e76f51")
    ax.plot(x, rms_err, marker="d", linestyle="--", label="CGR Node RMS (%)", color="#9b5de5")
    ax.axhline(5.0, color="gray", linestyle=":", linewidth=1.0, label="5% Ref. Line")
    ax.set_xticks(x)
    ax.set_xticklabels(["8×8×2", "12×12×3", "16×16×4", "24×24×6", "28×28×7"], rotation=15)
    ax.set_ylabel("Difference vs Finest 28×28×7 (%)")
    ax.set_title("A. 5-Level Small-Strain FEM ($\\varepsilon_{\\max}=2.79\\%$)")
    ax.legend(fontsize=6.8, frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: 64-pt vs 9-pt Hertzian Quadrature Numerical Comparison
    ax = axes[1]
    a_list = ["1/5", "2/5", "3/5"]
    xa = np.arange(len(a_list))
    hq = r15["hertz_64pt_vs_9pt_audit"]
    k_err = [hq[a]["CGR-TopoDesign"]["max_kernel_abs_err"] for a in a_list]
    m_imp = [hq[a]["CGR-TopoDesign"]["max_separation_margin_impact"] for a in a_list]
    ax.bar(xa - 0.17, k_err, width=0.32, label="Max $|K_{64} - K_9|$", color="#457b9d")
    ax.bar(xa + 0.17, m_imp, width=0.32, label="Max Margin Impact", color="#f4a261")
    ax.set_xticks(xa)
    ax.set_xticklabels([f"$a = {a}$" for a in a_list])
    ax.set_ylabel("Numerical Difference (Tested Radii)")
    ax.set_title("B. 64-pt vs 9-pt Hertzian Comparison")
    ax.legend(frameon=True)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Per-Channel 1/T_i vs Clamped Interval Width Correlation (P1-04)
    ax = axes[2]
    pch = r15["per_channel_audit"]
    style = {
        "UG-U": ("#264653", "o"),
        "BIO-H": ("#457b9d", "s"),
        "B1-Dopt": ("#f4a261", "^"),
        "CGR-TopoDesign": ("#e76f51", "D"),
    }
    for lname, (col, mk) in style.items():
        rows = pch[lname]
        xs = [r["inv_T_i"] for r in rows]
        ys = [r["mean_clamped_interval_width"] for r in rows]
        ax.scatter(xs, ys, color=col, marker=mk, s=42, alpha=0.85, label=lname)
    corr_p = r15["channel_correlations"]["All_4_Layouts_Pooled_24ch"]["inv_T_vs_interval_width"]
    corr_c = r15["channel_correlations"]["CGR_TopoDesign_6ch"]["inv_T_vs_interval_width"]
    ax.set_xlabel("Channel Inverse Threshold $1 / T_i$ (Gain)")
    ax.set_ylabel("Mean Clamped Interval Width")
    ax.set_title(f"C. Per-Channel Gain vs Width ($r_{{24}}={corr_p['pearson_r']:.2f}$, $r_{{\\mathrm{{CGR}}}}={corr_c['pearson_r']:.2f}$)")
    ax.legend(fontsize=6.8, loc="lower right", frameon=True)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    _save(fig, "fig3_v4_fem_5metric_hertz_regime")


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_freeze_manifest_v42() -> None:
    rel_files = [
        "theory/THEORY_FREEZE_v4.2.md",
        "src/schemas.py",
        "src/baselines.py",
        "src/elastic_kernel.py",
        "src/p59_core/__init__.py",
        "src/p59_core/nfe_tracker.py",
        "src/p59_core/forward_model.py",
        "src/p59_core/fault_metrics.py",
        "src/p59_core/bnb_certifier.py",
        "src/p59_core/reference_configs.json",
        "tests/test_p59_core.py",
        "runs/09_v3_fem_physics/study_run09.py",
        "runs/09_v3_fem_physics/verify_run09.py",
        "runs/09_v3_fem_physics/run09_results.json",
        "runs/09_v3_fem_physics/run09_verify_report.txt",
        "runs/10_v3_continuous_bnb/study_run10.py",
        "runs/10_v3_continuous_bnb/verify_run10.py",
        "runs/10_v3_continuous_bnb/run10_results.json",
        "runs/10_v3_continuous_bnb/run10_verify_report.txt",
        "runs/11_v3_emergence_ablation/study_run11.py",
        "runs/11_v3_emergence_ablation/verify_run11.py",
        "runs/11_v3_emergence_ablation/run11_results.json",
        "runs/11_v3_emergence_ablation/run11_verify_report.txt",
        "runs/13_v4_joint_fc_cert/study_run13.py",
        "runs/13_v4_joint_fc_cert/verify_run13.py",
        "runs/13_v4_joint_fc_cert/run13_results.json",
        "runs/13_v4_joint_fc_cert/run13_verify_report.txt",
        "runs/14_v4_fair_baselines_and_noise/study_run14.py",
        "runs/14_v4_fair_baselines_and_noise/verify_run14.py",
        "runs/14_v4_fair_baselines_and_noise/run14_results.json",
        "runs/14_v4_fair_baselines_and_noise/run14_verify_report.txt",
        "runs/15_v4_fem_audit_and_hertz/study_run15.py",
        "runs/15_v4_fem_audit_and_hertz/verify_run15.py",
        "runs/15_v4_fem_audit_and_hertz/export_v4_assets.py",
        "runs/15_v4_fem_audit_and_hertz/run15_results.json",
        "runs/15_v4_fem_audit_and_hertz/run15_verify_report.txt",
        "artifacts/figures_v3/fig2_v3_fem_multiphysics_convergence.pdf",
        "artifacts/figures_v3/fig2_v3_fem_multiphysics_convergence.png",
        "artifacts/figures_v3/fig3_v3_bnb_continuous_cert.pdf",
        "artifacts/figures_v3/fig3_v3_bnb_continuous_cert.png",
        "artifacts/figures_v3/fig4_v3_emergence_deprioritized.pdf",
        "artifacts/figures_v3/fig4_v3_emergence_deprioritized.png",
        "artifacts/figures_v4/fig1_v4_joint_fc_bnb_three_state.pdf",
        "artifacts/figures_v4/fig1_v4_joint_fc_bnb_three_state.png",
        "artifacts/figures_v4/fig2_v4_equal_nfe_and_gain_noise.pdf",
        "artifacts/figures_v4/fig2_v4_equal_nfe_and_gain_noise.png",
        "artifacts/figures_v4/fig3_v4_fem_5metric_hertz_regime.pdf",
        "artifacts/figures_v4/fig3_v4_fem_5metric_hertz_regime.png",
    ]
    entries = []
    for rel in rel_files:
        p = ROOT / rel
        if not p.exists():
            raise FileNotFoundError(f"Missing v4.2 asset for freeze manifest: {rel}")
        entries.append({"path": rel, "bytes": p.stat().st_size, "sha256": _sha256(p)})

    manifest = {
        "project": "P59-CGR-TopoDesign",
        "version": "v4.2",
        "frozen_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "n_files": len(entries),
        "files": entries,
    }
    MANIFEST_V42.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"[v4.2 Freeze] Wrote {MANIFEST_V42} ({len(entries)} files)")


def main() -> int:
    r13 = json.loads(RUN13_JSON.read_text(encoding="utf-8"))
    r14 = json.loads(RUN14_JSON.read_text(encoding="utf-8"))
    r15 = json.loads(RUN15_JSON.read_text(encoding="utf-8"))
    plot_fig1_joint_bnb(r13)
    plot_fig2_equal_nfe(r14)
    plot_fig3_fem_regime(r15)
    print(f"[v4.2 Figures] Exported 3 PDF+PNG pairs to {FIG_DIR}")
    build_freeze_manifest_v42()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
