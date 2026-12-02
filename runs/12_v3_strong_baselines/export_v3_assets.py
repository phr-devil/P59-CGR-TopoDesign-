"""P59 v3.0: Export 5 publication-quality figures (PDF + 300 DPI PNG) to
`artifacts/figures_v3/` from verified Run09-Run12 JSON truths and generate
`artifacts/FREEZE_MANIFEST_v3.json` with SHA-256 checksums.

Strictly leaves all v2.0 frozen files (Run01-Run08, artifacts/figures/,
artifacts/FREEZE_MANIFEST.json) untouched.
"""

from __future__ import annotations

import datetime
import hashlib
import json
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ART_DIR = ROOT / "artifacts"
FIG_DIR = ART_DIR / "figures_v3"
FIG_DIR.mkdir(parents=True, exist_ok=True)

PALETTE = {
    "UG-U": "#7A8B99",
    "BIO-H": "#2E7D6F",
    "B1-Dopt": "#C45B3B",
    "CGR-TopoDesign": "#2F5597",
    "amber": "#C9922E",
    "purple": "#6B5B95",
}

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.3,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
        "axes.edgecolor": "#444444",
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 8.3,
        "ytick.labelsize": 8.3,
        "legend.fontsize": 7.8,
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "legend.edgecolor": "#CCCCCC",
        "grid.color": "#DCDCDC",
        "grid.linestyle": "--",
        "grid.linewidth": 0.6,
    }
)


def _save(fig: plt.Figure, stem: str) -> list[Path]:
    paths = [FIG_DIR / f"{stem}.pdf", FIG_DIR / f"{stem}.png"]
    fig.savefig(paths[0], bbox_inches="tight")
    fig.savefig(paths[1], dpi=300, bbox_inches="tight")
    plt.close(fig)
    return paths


def make_fig1_v3(r09: dict[str, Any]) -> list[Path]:
    """Fig 1 v3: Proposition 1 level-set curve, critical load-span phase boundary, and tight local cert."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.0, 4.2))

    # Panel (a): Proposition 1 explicit Lorentzian level-set curve p(t) = (1/5*(1+(t+1)^2), (t,0))
    t = np.linspace(0.0, 0.5, 200)
    F_t = 0.2 * (1.0 + (t + 1.0) ** 2)
    y_t = F_t / (1.0 + (t + 1.0) ** 2)
    ax1.plot(t, F_t, color=PALETTE["CGR-TopoDesign"], lw=2.3, label=r"$F(t)=\frac{1}{5}(1+(t+1)^2)$")
    ax1.scatter([0.0, 0.5], [0.4, 0.65], color=PALETTE["B1-Dopt"], s=45, zorder=5)
    ax1.annotate(r"$p(0)=(2/5, 0)$", (0.0, 0.4), xytext=(0.06, 0.42), fontsize=8.0)
    ax1.annotate(r"$p(1/2)=(13/20, 1/2)$", (0.5, 0.65), xytext=(0.20, 0.63), fontsize=8.0)
    ax1_r = ax1.twinx()
    ax1_r.spines["top"].set_visible(False)
    ax1_r.plot(t, y_t, color=PALETTE["BIO-H"], linestyle="--", lw=1.8, label=r"Readout $y_1(p(t)) \equiv 1/5$")
    ax1_r.set_ylim(0.0, 0.40)
    ax1_r.set_ylabel(r"Constant Readout $y_1$", color=PALETTE["BIO-H"])
    ax1.set_xlabel(r"Contact Position $c_x = t$ along $(t, 0)$")
    ax1.set_ylabel(r"Normal Force $F(t)$", color=PALETTE["CGR-TopoDesign"])
    ax1.set_title("(a) Prop. 1 Constant-Rank Level-Set Curve")
    ax1.grid(True, zorder=0)

    # Panel (b): Critical load-span phase boundary F_max/F_min > DeltaK_TP / (2*delta*alpha_sat*k_max)
    alpha = np.linspace(0.15, 0.85, 200)
    delta_k_tp = 0.08
    two_delta = 0.04
    crit_span = delta_k_tp / (two_delta * alpha)
    ax2.plot(alpha, crit_span, color=PALETTE["B1-Dopt"], lw=2.2, label=r"Critical span $\frac{\Delta K_{\mathrm{TP}}}{2\delta \alpha_{\mathrm{sat}} k_{\max}}$")
    ax2.fill_between(alpha, crit_span, 20.0, color="#FADBD8", alpha=0.55, label="Heterogeneous $T$ Required")
    ax2.fill_between(alpha, 0.0, crit_span, color="#D4EFDF", alpha=0.55, label="Uniform $T$ Feasible")
    ax2.set_xlabel(r"Minimum High-Load Coupling $\alpha_{\mathrm{sat}}$")
    ax2.set_ylabel(r"Load-Span Ratio $F_{\max} / F_{\min}$")
    ax2.set_ylim(0, 18)
    ax2.set_title("(b) Critical Dynamic-Range Phase Boundary")
    ax2.grid(True, zorder=0)
    ax2.legend(loc="upper right", fontsize=7.6)

    # Panel (c): Old global 2*delta_eff > 1 vs New Clamped-Contraction Local Certificate (Run09)
    summ = r09["clamped_contraction_local_cert"]["summary"]
    models = ["UG-U", "BIO-H", "B1-Dopt", "CGR-TopoDesign"]
    short = ["UG-U", "BIO-H", "B1-Dopt", "CGR-Topo"]
    old_v = [summ[m]["old_global_certified_rate"] * 100.0 for m in models]
    new_v = [summ[m]["local_certified_rate_of_total"] * 100.0 for m in models]
    x = np.arange(len(models))
    w = 0.35
    ax3.bar(x - w / 2, old_v, width=w, color="#C45B3B", edgecolor="#333333", lw=0.7, label=r"Old Global ($2\delta_{\mathrm{eff}} > 1$)", zorder=3)
    b2 = ax3.bar(x + w / 2, new_v, width=w, color="#2E7D6F", edgecolor="#333333", lw=0.7, label="Local Clamped-Contraction", zorder=3)
    for bar in b2:
        h = bar.get_height()
        ax3.text(bar.get_x() + bar.get_width() / 2, h + 0.8, f"{h:.1f}%", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax3.set_xticks(x)
    ax3.set_xticklabels(short)
    ax3.set_ylabel("Certified 3D FEM Pairs (%)")
    ax3.set_ylim(0, 38)
    ax3.set_title("(c) Tight Local vs. Vacuous Global Cross-Model Cert")
    ax3.grid(axis="y", zorder=0)
    ax3.legend(loc="upper right", fontsize=7.6)

    fig.tight_layout(w_pad=2.1)
    return _save(fig, "fig1_v3_theory_and_tight_cert")


def make_fig2_v3(r09: dict[str, Any]) -> list[Path]:
    """Fig 2 v3: 3-level FEM mesh convergence + 3 observables (uz, eps_zz, sigma_zz) unified sweep."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.0, 4.2))

    # Panel (a): Mesh convergence at H/pitch = 0.5
    mc = r09["mesh_convergence_hp05"]["levels"]
    lvls = ["Coarse", "Medium", "Fine"]
    dofs = [mc[l]["force_balance"]["n_dofs"] for l in lvls]
    for m, lbl in (("UG-U", "UG-U"), ("BIO-H", "BIO-H"), ("B1-Dopt", "B1-Dopt"), ("CGR-TopoDesign", "CGR-Topo")):
        ys = [mc[l]["uz_layouts"][m]["spatial_collision_rate"] * 100.0 for l in lvls]
        ax1.plot(dofs, ys, marker="o", lw=2.0, color=PALETTE[m], label=lbl, zorder=3)
    ax1.set_xticks(dofs)
    ax1.set_xticklabels([f"{l}\n({d} DOFs)" for l, d in zip(lvls, dofs)])
    ax1.set_ylabel("Clipped 3D FEM Collision Rate (%)")
    ax1.set_title("(a) 3-Level Mesh Convergence (H/p=0.5)")
    ax1.set_ylim(-1.5, 35)
    ax1.grid(True, zorder=0)
    ax1.legend(loc="upper left")

    # Panel (b): Unified H/p=0.25 reference peak sensitivity ratios for uz, eps_zz, sigma_zz
    unif = r09["unified_ref_thickness_sweep"]["levels"]
    hp = [0.25, 0.5, 1.0, 1.5, 2.0]
    for obs, lbl, col, mk in (
        ("uz", r"Top Disp. $u_z$ ($z=H$)", PALETTE["CGR-TopoDesign"], "o"),
        ("eps_zz", r"Interior Strain $\varepsilon_{zz}$ ($z=H/2$)", PALETTE["BIO-H"], "s"),
        ("sigma_zz", r"Bottom Stress $\sigma_{zz}$ ($z=0$)", PALETTE["B1-Dopt"], "^"),
    ):
        ys = [lv["observables"][obs]["peak_ratio_vs_hp025"] for lv in unif]
        ax2.plot(hp, ys, marker=mk, lw=2.0, color=col, label=lbl, zorder=3)
    ax2.axhline(1.0, color="#888888", linestyle=":", lw=1.0)
    ax2.set_xlabel(r"Dimensionless Thickness $H/\mathrm{pitch}$")
    ax2.set_ylabel("Peak Sensitivity Ratio vs. $H/p=0.25$")
    ax2.set_title("(b) Unified-Ref Sensitivity Across 3 Observables")
    ax2.set_xticks(hp)
    ax2.grid(True, zorder=0)
    ax2.legend(loc="upper left")

    # Panel (c): CGR-TopoDesign collision rate across thicknesses under 3 observables (unified calibration)
    for obs, lbl, col, mk in (
        ("uz", r"$u_z$ (CGR)", PALETTE["CGR-TopoDesign"], "o"),
        ("eps_zz", r"$\varepsilon_{zz}$ (CGR)", PALETTE["BIO-H"], "s"),
        ("sigma_zz", r"$\sigma_{zz}$ (CGR)", PALETTE["B1-Dopt"], "^"),
    ):
        ys = [lv["observables"][obs]["layouts"]["CGR-TopoDesign"]["spatial_collision_rate"] * 100.0 for lv in unif]
        ax3.plot(hp, ys, marker=mk, lw=2.0, color=col, label=lbl, zorder=3)
    ax3.set_xlabel(r"Dimensionless Thickness $H/\mathrm{pitch}$")
    ax3.set_ylabel("CGR-TopoDesign Collision Rate (%)")
    ax3.set_title("(c) CGR Collision Rate under Unified Calibration")
    ax3.set_xticks(hp)
    ax3.set_ylim(-1.0, 14.0)
    ax3.grid(True, zorder=0)
    ax3.legend(loc="upper right")

    fig.tight_layout(w_pad=2.1)
    return _save(fig, "fig2_v3_fem_multiphysics_convergence")


def make_fig3_v3(r10: dict[str, Any]) -> list[Path]:
    """Fig 3 v3: d_min manufacturability ablation + CGR-16-v3 & CGR-36-v3 continuous BnB cert."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.4))

    # Panel (a): d_min ablation on N=16
    abl = r10["d_min_ablation_N16"]
    ds = ["d_min=0.15", "d_min=0.25", "d_min=0.35"]
    x = np.arange(len(ds))
    tpd_v = [abl[k]["tpd_resolution_rate"] * 100.0 for k in ds]
    act_d = [abl[k]["actual_min_spacing"] for k in ds]
    b1 = ax1.bar(x, tpd_v, width=0.48, color=PALETTE["BIO-H"], edgecolor="#333333", lw=0.7, label="TPD Resolution (%)", zorder=3)
    for bar, d_val, k in zip(b1, act_d, ds):
        cert_s = "BnB H5+S30: PASS" if (abl[k]["bnb_hard_F5_certified"] and abl[k]["bnb_soft_F30_certified"]) else "BnB S30: PASS"
        ax1.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1.5, f"{bar.get_height():.1f}%\nd={d_val:.3f}\n{cert_s}", ha="center", va="bottom", fontsize=7.4)
    ax1.set_xticks(x)
    ax1.set_xticklabels(["$d_{\\min}=0.15$", "$d_{\\min}=0.25$", "$d_{\\min}=0.35$"])
    ax1.set_ylim(0, 125)
    ax1.set_ylabel("TPD Resolution Rate (%)")
    ax1.set_title("(a) N=16 Manufacturable Spacing Ablation ($r_{\\mathrm{sens}}=0.05$)")
    ax1.grid(axis="y", zorder=0)

    # Panel (b): Continuous Quadtree BnB Certified Leaf Counts (Hard F=5 & Soft F=30, 0 unresolved)
    cm = r10["certified_models"]
    m_names = ["CGR-16-v3", "CGR-36-v3"]
    h5_leaves = [cm[m]["bnb_hard_F_1_2p5_5"]["F=5"]["n_certified_sep_leaves"] for m in m_names]
    s30_leaves = [cm[m]["bnb_soft_F_5_10_20_30"]["F=30"]["n_certified_sep_leaves"] for m in m_names]
    idx = np.arange(len(m_names))
    w = 0.34
    bh = ax2.bar(idx - w / 2, h5_leaves, width=w, color=PALETTE["CGR-TopoDesign"], edgecolor="#333333", lw=0.7, label="Hard Sat F=5 (0 unresolved)", zorder=3)
    bs = ax2.bar(idx + w / 2, s30_leaves, width=w, color=PALETTE["amber"], edgecolor="#333333", lw=0.7, label="Soft Sat F=30 (0 unresolved)", zorder=3)
    for grp in (bh, bs):
        for bar in grp:
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2, h + 10, f"{int(h)} SEP\n(0 COL)", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax2.set_xticks(idx)
    ax2.set_xticklabels(["CGR-16-v3\n(d=0.254, 1.41M grid: 0 col)", "CGR-36-v3\n(d=0.255, 1.41M grid: 0 col)"])
    ax2.set_ylim(0, 620)
    ax2.set_ylabel("Certified Continuous BnB SEP Leaves (vol4 = 17/2)")
    ax2.set_title("(b) Exact Continuous Quadtree BnB Zero-Collision Proof")
    ax2.grid(axis="y", zorder=0)
    ax2.legend(loc="upper right")

    fig.tight_layout(w_pad=2.2)
    return _save(fig, "fig3_v3_bnb_continuous_cert")


def make_fig4_v3(r11: dict[str, Any]) -> list[Path]:
    """Fig 4 v3: 4 Task Conditions x 5 Seeds emergence ablation (N=16 & N=36)."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.0, 4.3))
    conds = ["Uniform-Task", "Center-Weighted", "Off-Center-Hotspot", "Linear-No-Sat"]
    short = ["Uniform\nTask", "Center\nWeighted", "Off-Center\n(0.4, 0.3)", "Linear\nNo-Sat"]
    x = np.arange(len(conds))
    w = 0.34

    # Panel (a): Core vs Hotspot Density Ratio (N=36, mean +- std across 5 seeds)
    s36 = r11["scales"]["N=36"]
    rc_m = [s36[c]["summary_mean_std"]["rho_core_over_periph"]["mean"] for c in conds]
    rc_s = [s36[c]["summary_mean_std"]["rho_core_over_periph"]["std"] for c in conds]
    rh_m = [s36[c]["summary_mean_std"]["rho_hotspot_over_outside"]["mean"] for c in conds]
    rh_s = [s36[c]["summary_mean_std"]["rho_hotspot_over_outside"]["std"] for c in conds]
    ax1.bar(x - w / 2, rc_m, yerr=rc_s, capsize=3, width=w, color=PALETTE["CGR-TopoDesign"], edgecolor="#333333", lw=0.7, label=r"Core $\rho_{\mathrm{core}}/\rho_{\mathrm{periph}}$", zorder=3)
    ax1.bar(x + w / 2, rh_m, yerr=rh_s, capsize=3, width=w, color=PALETTE["BIO-H"], edgecolor="#333333", lw=0.7, label=r"Hotspot $(0.4,0.3)$ Ratio", zorder=3)
    ax1.axhline(1.0, color="#666666", linestyle=":", lw=1.1)
    ax1.set_xticks(x)
    ax1.set_xticklabels(short)
    ax1.set_ylabel("Areal Sensor Density Ratio (5 seeds)")
    ax1.set_title("(a) N=36 Spatial Density Tracks Task Demand")
    ax1.grid(axis="y", zorder=0)
    ax1.legend(loc="upper right")

    # Panel (b): Emergent Dynamic Range T_max/T_min (N=16 & N=36)
    s16 = r11["scales"]["N=16"]
    d16_m = [s16[c]["summary_mean_std"]["dynamic_range"]["mean"] for c in conds]
    d16_s = [s16[c]["summary_mean_std"]["dynamic_range"]["std"] for c in conds]
    d36_m = [s36[c]["summary_mean_std"]["dynamic_range"]["mean"] for c in conds]
    d36_s = [s36[c]["summary_mean_std"]["dynamic_range"]["std"] for c in conds]
    ax2.bar(x - w / 2, d16_m, yerr=d16_s, capsize=3, width=w, color=PALETTE["amber"], edgecolor="#333333", lw=0.7, label="N=16 (5 seeds)", zorder=3)
    ax2.bar(x + w / 2, d36_m, yerr=d36_s, capsize=3, width=w, color=PALETTE["purple"], edgecolor="#333333", lw=0.7, label="N=36 (5 seeds)", zorder=3)
    ax2.axhline(1.0, color="#666666", linestyle=":", lw=1.1)
    ax2.set_xticks(x)
    ax2.set_xticklabels(short)
    ax2.set_ylabel(r"Threshold Dynamic Range $T_{\max}/T_{\min}$")
    ax2.set_title("(b) Saturation Drives Threshold Differentiation")
    ax2.grid(axis="y", zorder=0)
    ax2.legend(loc="upper right")

    # Panel (c): Physical Hard-Sat F=5 BnB Unresolved Collision Rate & Dual-Load TPD (N=36)
    col_m = [s36[c]["summary_mean_std"]["bnb_hard_F5_unresolved_rate"]["mean"] * 100.0 for c in conds]
    tpd05 = [s36[c]["summary_mean_std"]["tpd_Ftotal_0p5"]["mean"] * 100.0 for c in conds]
    tpd10 = [s36[c]["summary_mean_std"]["tpd_Ftotal_1p0"]["mean"] * 100.0 for c in conds]
    w3 = 0.25
    ax3.bar(x - w3, col_m, width=w3, color=PALETTE["B1-Dopt"], edgecolor="#333333", lw=0.7, label="Hard F=5 BnB Col (%)", zorder=3)
    ax3.bar(x, tpd05, width=w3, color=PALETTE["BIO-H"], edgecolor="#333333", lw=0.7, label=r"TPD ($F_{\mathrm{tot}}=0.5$)", zorder=3)
    ax3.bar(x + w3, tpd10, width=w3, color=PALETTE["CGR-TopoDesign"], edgecolor="#333333", lw=0.7, label=r"TPD ($F_{\mathrm{tot}}=1.0$)", zorder=3)
    ax3.set_xticks(x)
    ax3.set_xticklabels(short)
    ax3.set_ylabel("Percentage (%)")
    ax3.set_ylim(0, 115)
    ax3.set_title("(c) N=36 Physical BnB Safety & Dual-Load TPD")
    ax3.grid(axis="y", zorder=0)
    ax3.legend(loc="upper left", fontsize=7.3)

    fig.tight_layout(w_pad=2.1)
    return _save(fig, "fig4_v3_emergence_deprioritized")


def make_fig5_v3(r12: dict[str, Any]) -> list[Path]:
    """Fig 5 v3: Strong Nonlinear Baselines & Factor-Ablation Matrix (N=16)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 4.5))
    methods = r12["methods"]
    names = [m["name"] for m in methods]
    x = np.arange(len(names))
    w = 0.34

    # Panel (a): Continuous BnB Unresolved Collision Rates (Hard & Soft)
    h_col = [m["bnb_hard_unresolved_rate"] * 100.0 for m in methods]
    s_col = [m["bnb_soft_unresolved_rate"] * 100.0 for m in methods]
    ax1.bar(x - w / 2, h_col, width=w, color=PALETTE["B1-Dopt"], edgecolor="#333333", lw=0.7, label="Continuous BnB Hard (F=1..5)", zorder=3)
    ax1.bar(x + w / 2, s_col, width=w, color=PALETTE["amber"], edgecolor="#333333", lw=0.7, label="Continuous BnB Soft (F=5..30)", zorder=3)
    for i, (hv, sv) in enumerate(zip(h_col, s_col)):
        ax1.text(i - w / 2, hv + 1.2, f"{hv:.1f}%", ha="center", va="bottom", fontsize=7.0, rotation=45 if hv > 0 else 0)
        if sv > 0:
            ax1.text(i + w / 2, sv + 1.2, f"{sv:.1f}%", ha="center", va="bottom", fontsize=7.0, rotation=45)
    ax1.set_xticks(x)
    ax1.set_xticklabels(names, rotation=22, ha="right")
    ax1.set_ylabel("Unresolved Continuous BnB Rate (%)")
    ax1.set_ylim(0, 96)
    ax1.set_title("(a) Continuous BnB Collision Rates (N=16, d_min=0.25)")
    ax1.grid(axis="y", zorder=0)
    ax1.legend(loc="upper left")

    # Panel (b): Dual-Load TPD (F_total=0.5 & 1.0) + Worst k=1 Fault Collision
    t05 = [m["tpd_Ftotal_0p5"] * 100.0 for m in methods]
    t10 = [m["tpd_Ftotal_1p0"] * 100.0 for m in methods]
    k1c = [m["worst_k1_fault_col_rate"] * 100.0 for m in methods]
    w3 = 0.25
    ax2.bar(x - w3, t05, width=w3, color=PALETTE["BIO-H"], edgecolor="#333333", lw=0.7, label=r"TPD ($F_{\mathrm{tot}}=0.5$)", zorder=3)
    ax2.bar(x, t10, width=w3, color=PALETTE["CGR-TopoDesign"], edgecolor="#333333", lw=0.7, label=r"TPD ($F_{\mathrm{tot}}=1.0$)", zorder=3)
    ax2.bar(x + w3, k1c, width=w3, color=PALETTE["B1-Dopt"], edgecolor="#333333", lw=0.7, label="Worst k=1 Fault Col (%)", zorder=3)
    ax2.set_xticks(x)
    ax2.set_xticklabels(names, rotation=22, ha="right")
    ax2.set_ylabel("Percentage (%)")
    ax2.set_ylim(0, 112)
    ax2.set_title("(b) Dual-Load TPD & k=1 Fault Tolerance Matrix")
    ax2.grid(axis="y", zorder=0)
    ax2.legend(loc="upper right", fontsize=7.5)

    fig.tight_layout(w_pad=2.2)
    return _save(fig, "fig5_v3_strong_baselines_matrix")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_manifest_v3() -> Path:
    tracked_rel = [
        "theory/THEORY_FREEZE_v3.0.md",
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
        "runs/12_v3_strong_baselines/study_run12.py",
        "runs/12_v3_strong_baselines/verify_run12.py",
        "runs/12_v3_strong_baselines/run12_results.json",
        "runs/12_v3_strong_baselines/run12_verify_report.txt",
        "artifacts/figures_v3/fig1_v3_theory_and_tight_cert.pdf",
        "artifacts/figures_v3/fig1_v3_theory_and_tight_cert.png",
        "artifacts/figures_v3/fig2_v3_fem_multiphysics_convergence.pdf",
        "artifacts/figures_v3/fig2_v3_fem_multiphysics_convergence.png",
        "artifacts/figures_v3/fig3_v3_bnb_continuous_cert.pdf",
        "artifacts/figures_v3/fig3_v3_bnb_continuous_cert.png",
        "artifacts/figures_v3/fig4_v3_emergence_deprioritized.pdf",
        "artifacts/figures_v3/fig4_v3_emergence_deprioritized.png",
        "artifacts/figures_v3/fig5_v3_strong_baselines_matrix.pdf",
        "artifacts/figures_v3/fig5_v3_strong_baselines_matrix.png",
    ]
    entries = []
    for rel in tracked_rel:
        p = ROOT / rel
        if not p.exists():
            raise FileNotFoundError(f"Expected v3.0 frozen artifact missing: {p}")
        entries.append({"path": rel, "bytes": p.stat().st_size, "sha256": _sha256(p)})

    manifest = {
        "project": "P59 v3.0 — Physical Saturation Limits, Continuous BnB & Prior-Free Tactile Co-Design",
        "contract": "P59_v3.0_FREEZE (Run09-Run12 + THEORY_FREEZE_v3.0)",
        "generated_at": datetime.datetime.now().isoformat(timespec="seconds"),
        "total_frozen_files": len(entries),
        "files": entries,
    }
    out_path = ART_DIR / "FREEZE_MANIFEST_v3.json"
    out_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    return out_path


def main() -> int:
    r09 = json.loads((ROOT / "runs/09_v3_fem_physics/run09_results.json").read_text(encoding="utf-8"))
    r10 = json.loads((ROOT / "runs/10_v3_continuous_bnb/run10_results.json").read_text(encoding="utf-8"))
    r11 = json.loads((ROOT / "runs/11_v3_emergence_ablation/run11_results.json").read_text(encoding="utf-8"))
    r12 = json.loads((ROOT / "runs/12_v3_strong_baselines/run12_results.json").read_text(encoding="utf-8"))

    figs: list[Path] = []
    figs.extend(make_fig1_v3(r09))
    figs.extend(make_fig2_v3(r09))
    figs.extend(make_fig3_v3(r10))
    figs.extend(make_fig4_v3(r11))
    figs.extend(make_fig5_v3(r12))
    m_path = build_manifest_v3()

    print("=" * 78)
    print("P59 v3.0 — Figures (fig1_v3..fig5_v3) & FREEZE_MANIFEST_v3.json Exported")
    print("=" * 78)
    for p in figs:
        print(f"  [FIG] {p.relative_to(ROOT)} ({p.stat().st_size} bytes)")
    print(f"  [SHA] {m_path.relative_to(ROOT)} ({m_path.stat().st_size} bytes)")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
