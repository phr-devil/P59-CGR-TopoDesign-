"""P59 v2.0: Export publication-quality figures fig4 & fig5 (PDF + 300 DPI PNG)
from verified Run06-Run08 JSON truths and update artifacts/FREEZE_MANIFEST.json
with SHA-256 checksums for all Run01-Run08 frozen assets.
"""

from __future__ import annotations

import datetime
import hashlib
import json
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ART_DIR = ROOT / "artifacts"
FIG_DIR = ART_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

PALETTE = {
    "UG-U": "#7A8B99",
    "BIO-H": "#2E7D6F",
    "B1-Dopt": "#C45B3B",
    "CGR-TopoDesign": "#2F5597",
    "accent_amber": "#C9922E",
    "dark": "#2B2D42",
    "muted": "#6C757D",
}

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.3,
        "axes.edgecolor": "#444444",
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
        "legend.fontsize": 7.9,
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "legend.edgecolor": "#CCCCCC",
        "grid.color": "#DCDCDC",
        "grid.linestyle": "--",
        "grid.linewidth": 0.6,
    }
)


def _f(val: Any) -> float:
    return float(Fraction(str(val)))


def _save_fig(fig: plt.Figure, stem: str) -> list[Path]:
    paths = [FIG_DIR / f"{stem}.pdf", FIG_DIR / f"{stem}.png"]
    fig.savefig(paths[0], bbox_inches="tight")
    fig.savefig(paths[1], dpi=300, bbox_inches="tight")
    plt.close(fig)
    return paths


def make_fig4(r06: dict[str, Any], r07: dict[str, Any]) -> list[Path]:
    """Fig 4: Run06 Soft-Saturation Breakdown + Run07 Hertzian 3D FEM & k=1 Fault Tolerance."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.0, 4.3))

    models = ["UG-U", "B1-Dopt", "BIO-H", "CGR-TopoDesign"]
    short = {"UG-U": "UG-U", "B1-Dopt": "B1-Dopt", "BIO-H": "BIO-H", "CGR-TopoDesign": "CGR-Topo"}
    markers = {"UG-U": "s", "B1-Dopt": "X", "BIO-H": "o", "CGR-TopoDesign": "D"}

    # Panel (a): Run06 Soft-Saturation Collision Rate vs Load F
    loads = [5, 10, 20, 30, 60]
    load_keys = ["F=5", "F=10", "F=20", "F=30", "F=60"]
    for m in models:
        ys = [r06["soft_saturation_comparison"][m]["per_load"][lk]["exact_collision_rate"] * 100.0 for lk in load_keys]
        lw = 2.2 if m in ("B1-Dopt", "CGR-TopoDesign") else 1.6
        ax1.plot(loads, ys, marker=markers[m], color=PALETTE[m], lw=lw, ms=6, label=short[m], zorder=3)
    ax1.set_xlabel(r"Contact Load $F$ under $\psi(u)=u/(1+u)$")
    ax1.set_ylabel("Soft-Saturation Collision Rate (%)")
    ax1.set_title(r"(a) Run06 Smooth Soft Saturation ($\varepsilon_{\mathrm{env}}$: $2/45 \to 1/72$)")
    ax1.set_xticks(loads)
    ax1.set_ylim(-3, 105)
    ax1.grid(True, zorder=0)
    ax1.legend(loc="upper left")
    ax1.annotate(
        "F=60 witness (d^2=36/25):\nUG-U & B1 COL (<=0.04)\nBIO-H & CGR SEP (>0.04)",
        xy=(60, 0),
        xytext=(15, 58),
        fontsize=7.6,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#F7F9FC", "edgecolor": "#999999", "lw": 0.8},
    )

    # Panel (b): Run07 3D FEM (H/p=1/2) Finite-Area Hertzian Contact Sweep
    radii = [0.0, 0.2, 0.4, 0.6]
    r_keys = ["a=0", "a=1/5", "a=2/5", "a=3/5"]
    fem_r = r07["fem_hertz_benchmark"]["per_radius_collision_rates"]
    for m in models:
        ys = [fem_r[rk][m]["spatial_collision_rate"] * 100.0 for rk in r_keys]
        lw = 2.2 if m in ("UG-U", "CGR-TopoDesign") else 1.6
        ax2.plot(radii, ys, marker=markers[m], color=PALETTE[m], lw=lw, ms=6, label=short[m], zorder=3)
    ax2.set_xlabel(r"Hertzian Contact Radius $a$ (normalized)")
    ax2.set_ylabel("3D FEM (H/p=1/2) Collision Rate (%)")
    ax2.set_title("(b) Run07 Hertzian Patch-Load 3D FEM Validation")
    ax2.set_xticks(radii)
    ax2.set_xticklabels(["0", "1/5", "2/5", "3/5"])
    ax2.set_ylim(-1.5, 35)
    ax2.grid(True, zorder=0)
    ax2.legend(loc="upper right")
    ax2.annotate(
        "Cross-scale W1 & W2:\nUG-U=0, B1=0 (COL)\nCGR=0.394 / 0.353 (SEP)",
        xy=(0.4, 2.7),
        xytext=(0.14, 19.5),
        fontsize=7.6,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#F7F9FC", "edgecolor": "#999999", "lw": 0.8},
    )

    # Panel (c): Run07 k=1 Single-Channel Fault Tolerance (Nominal vs Worst k=1 Collision)
    ft = r07["fault_tolerance_k1"]
    kw = r07["exact_k1_fault_witness"]["readouts"]
    x = np.arange(len(models))
    w = 0.34
    nom_vals = [ft[m]["nominal_collision_rate"] * 100.0 for m in models]
    k1_vals = [ft[m]["worst_single_channel_collision_rate"] * 100.0 for m in models]

    b1 = ax3.bar(x - w / 2, nom_vals, width=w, color="#6C9AC3", edgecolor="#333333", lw=0.7, label="Nominal (k=0)", zorder=3)
    b2 = ax3.bar(x + w / 2, k1_vals, width=w, color="#C45B3B", edgecolor="#333333", lw=0.7, label="Worst k=1 Fault", zorder=3)
    for bars_g in (b1, b2):
        for bar in bars_g:
            h = bar.get_height()
            ax3.text(bar.get_x() + bar.get_width() / 2, h + 0.8, f"{h:.1f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax3.set_xticks(x)
    ax3.set_xticklabels([short[m] for m in models])
    ax3.set_ylabel("Spatial Centroid Collision Rate (%)")
    ax3.set_title("(c) Run07 k=1 Dropout / Stuck-at-1 Fault Audit")
    ax3.set_ylim(0, 48)
    ax3.grid(axis="y", zorder=0)
    ax3.legend(loc="upper left")
    ax3.annotate(
        f"BIO-H ch1 (T=2) fails:\n13.1% -> 37.2% (F=5: 0)\nCGR k=1 F=5: {kw['CGR-TopoDesign']['worst_k1_linf_float']:.3f} (SEP)",
        xy=(2 + w / 2, 37.2),
        xytext=(2.32, 20.5),
        arrowprops={"arrowstyle": "->", "color": "#333333", "lw": 0.9},
        fontsize=7.3,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#FFF8F5", "edgecolor": PALETTE["B1-Dopt"], "lw": 0.8},
    )

    fig.tight_layout(w_pad=2.1)
    return _save_fig(fig, "fig4_v2_soft_sat_hertz_fault")


def make_fig5(r08: dict[str, Any]) -> list[Path]:
    """Fig 5: Run08 Large-Scale (N=16, N=36) Prior-Free Spontaneous Bionic Emergence."""
    fig = plt.figure(figsize=(13.6, 8.2))
    gs = fig.add_gridspec(2, 2, wspace=0.28, hspace=0.34)

    # Panel (a) & (b): Spatial Topology & Emergent Thresholds for CGR-16 and CGR-36
    for idx, (n_s, panel_lbl) in enumerate(((16, "(a)"), (36, "(b)"))):
        ax = fig.add_subplot(gs[0, idx])
        sblock = r08["scales"][f"N={n_s}"]
        cfg = sblock["configs"][f"CGR-{n_s}"]
        em = sblock["metrics"][f"CGR-{n_s}"]["emergence"]

        coords = [(_f(x), _f(y)) for x, y in cfg["coords"]]
        thrs = [_f(t) for t in cfg["thresholds"]]
        xs = [p[0] for p in coords]
        ys = [p[1] for p in coords]

        ax.add_patch(patches.Rectangle((-1, -1), 2, 2, fill=False, edgecolor="#666666", lw=1.0))
        ax.add_patch(
            patches.Circle(
                (0, 0),
                0.5,
                fill=True,
                facecolor="#E8F2F8",
                edgecolor="#2F5597",
                lw=1.1,
                linestyle="--",
                label=r"Core disk $\|x\|_2 \le 1/2$",
            )
        )
        sizes = [55 + 95 * t for t in thrs]
        sc = ax.scatter(xs, ys, s=sizes, c=thrs, cmap="viridis", vmin=0.5, vmax=2.6, edgecolors="#222222", linewidths=0.8, zorder=4)
        cbar = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label(r"Threshold $T_i$ ($\sum T_i = N$)", fontsize=8.3)

        ax.set_xlim(-1.18, 1.18)
        ax.set_ylim(-1.18, 1.18)
        ax.set_aspect("equal")
        ax.set_xticks([-1, -0.5, 0, 0.5, 1])
        ax.set_yticks([-1, -0.5, 0, 0.5, 1])
        ax.grid(True, alpha=0.35)
        ax.set_title(
            f"{panel_lbl} Prior-Free Evolved CGR-{n_s} "
            f"($\\rho_{{\\mathrm{{core}}}}/\\rho_{{\\mathrm{{periph}}}} = {em['density_ratio_core_over_periph']:.2f}$)"
        )
        ax.set_xlabel(
            f"Core: {em['n_core_r_le_half']}/{n_s}  |  SA1(T>1.2): {em['n_high_T_gt_1p2_SA1']}  |  "
            f"RA1(T<0.8): {em['n_low_T_lt_0p8_RA1']}  |  Tmax/Tmin: {em['dynamic_range_float']:.2f}",
            fontsize=8.2,
            labelpad=6,
        )

    # Panel (c): Spontaneous Bimodal Threshold Differentiation (CGR-16 & CGR-36 vs uniform T=1)
    ax_c = fig.add_subplot(gs[1, 0])
    t16 = sorted([_f(t) for t in r08["scales"]["N=16"]["configs"]["CGR-16"]["thresholds"]])
    t36 = sorted([_f(t) for t in r08["scales"]["N=36"]["configs"]["CGR-36"]["thresholds"]])
    q16 = np.linspace(0, 1, len(t16))
    q36 = np.linspace(0, 1, len(t36))
    ax_c.axhspan(0.4, 0.8, color="#E6F4F1", alpha=0.75, label="RA1-like low-threshold (T < 0.8)")
    ax_c.axhspan(1.2, 2.75, color="#FDF0E6", alpha=0.75, label="SA1-like high-threshold (T > 1.2)")
    ax_c.axhline(1.0, color="#666666", linestyle=":", lw=1.2, label="Initial uniform T = 1.0")
    ax_c.plot(q16, t16, marker="o", ms=4.8, lw=1.9, color=PALETTE["BIO-H"], label="CGR-16 (Tmax/Tmin = 2.27)", zorder=4)
    ax_c.plot(q36, t36, marker="s", ms=4.0, lw=1.9, color=PALETTE["CGR-TopoDesign"], label="CGR-36 (Tmax/Tmin = 4.64)", zorder=4)
    ax_c.set_xlabel("Sorted Sensor Quantile (Rank / N)")
    ax_c.set_ylabel(r"Evolved Rational Threshold $T_i$")
    ax_c.set_title("(c) Spontaneous Bimodal Threshold Differentiation (Zero Prior)")
    ax_c.set_ylim(0.42, 2.75)
    ax_c.grid(True, zorder=0)
    ax_c.legend(loc="upper left", fontsize=7.7)

    # Panel (d): Scaling Performance Summary (Collision, k=1 Fault Collision, TPD)
    ax_d = fig.add_subplot(gs[1, 1])
    labels = ["UG-16", "B1-16", "CGR-16", "UG-36", "B1-36", "CGR-36"]
    keys = [
        ("N=16", "UG-16"),
        ("N=16", "B1-Dopt-16"),
        ("N=16", "CGR-16"),
        ("N=36", "UG-36"),
        ("N=36", "B1-Dopt-36"),
        ("N=36", "CGR-36"),
    ]
    col_v = [r08["scales"][sk]["metrics"][mk]["spatial_collision_rate"] * 100.0 for sk, mk in keys]
    k1_v = [r08["scales"][sk]["metrics"][mk]["worst_k1_collision_rate"] * 100.0 for sk, mk in keys]
    tpd_v = [r08["scales"][sk]["metrics"][mk]["tpd_resolution_rate"] * 100.0 for sk, mk in keys]

    x = np.arange(len(labels))
    w = 0.26
    ax_d.bar(x - w, col_v, width=w, color="#C45B3B", edgecolor="#333333", lw=0.7, label="Hard-Sat Collision (%)", zorder=3)
    ax_d.bar(x, k1_v, width=w, color="#C9922E", edgecolor="#333333", lw=0.7, label="Worst k=1 Fault Col (%)", zorder=3)
    ax_d.bar(x + w, tpd_v, width=w, color="#2E7D6F", edgecolor="#333333", lw=0.7, label="TPD Resolution (%)", zorder=3)
    for i, (cv, kv, tv) in enumerate(zip(col_v, k1_v, tpd_v)):
        ax_d.text(i - w, cv + 1.5, f"{cv:.1f}", ha="center", va="bottom", fontsize=6.8)
        ax_d.text(i, kv + 1.5, f"{kv:.1f}", ha="center", va="bottom", fontsize=6.8)
        ax_d.text(i + w, tv + 1.5, f"{tv:.0f}", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
    ax_d.axvline(2.5, color="#888888", linestyle="--", lw=1.0)
    ax_d.set_xticks(x)
    ax_d.set_xticklabels(labels)
    ax_d.set_ylabel("Percentage (%)")
    ax_d.set_ylim(0, 114)
    ax_d.set_title("(d) Scale-Up Performance: N=16 & N=36 (Zero Bionic Prior)")
    ax_d.grid(axis="y", zorder=0)
    ax_d.legend(loc="center left", fontsize=7.6)

    return _save_fig(fig, "fig5_v2_scale_emergence_n16_n36")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_freeze_manifest_v2() -> Path:
    tracked_rel = [
        "theory/THEORY_FREEZE_v1.0.md",
        "theory/T01_handoff.md",
        "theory/T02_handoff.md",
        "theory/T03_handoff.md",
        "runs/01_t01_regression/t01_results.json",
        "runs/01_t01_regression/t01_verify_report.txt",
        "runs/02_t02_spatial/t02_report.json",
        "runs/03_t03_tpd/t03_report.json",
        "runs/04_ablation_and_baselines/run04_results.json",
        "runs/04_ablation_and_baselines/run04_verify_report.txt",
        "runs/05_cgr_topodesign/run05_cgr_results.json",
        "runs/05_cgr_topodesign/run05_verify_report.txt",
        "runs/06_soft_saturation/run06_results.json",
        "runs/06_soft_saturation/run06_verify_report.txt",
        "runs/07_hertz_and_fault/run07_results.json",
        "runs/07_hertz_and_fault/run07_verify_report.txt",
        "runs/08_scale_bio_emergence/run08_results.json",
        "runs/08_scale_bio_emergence/run08_verify_report.txt",
        "artifacts/figures/fig1_t01_minimax_and_b1_breakdown.pdf",
        "artifacts/figures/fig1_t01_minimax_and_b1_breakdown.png",
        "artifacts/figures/fig2_fem_scaling_and_ablation.pdf",
        "artifacts/figures/fig2_fem_scaling_and_ablation.png",
        "artifacts/figures/fig3_topology_and_tpd_anisotropy.pdf",
        "artifacts/figures/fig3_topology_and_tpd_anisotropy.png",
        "artifacts/figures/fig4_v2_soft_sat_hertz_fault.pdf",
        "artifacts/figures/fig4_v2_soft_sat_hertz_fault.png",
        "artifacts/figures/fig5_v2_scale_emergence_n16_n36.pdf",
        "artifacts/figures/fig5_v2_scale_emergence_n16_n36.png",
    ]
    entries = []
    for rel in tracked_rel:
        p = ROOT / rel
        if not p.exists():
            raise FileNotFoundError(f"Expected frozen artifact missing: {p}")
        entries.append(
            {
                "path": rel,
                "bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            }
        )

    manifest = {
        "project": "P59 — Bionic Heterogeneous Sensor Array Topology & Spatial Information Limits",
        "contract": "P59_v2.0_FREEZE (Run01-Run08)",
        "generated_at": datetime.datetime.now().isoformat(timespec="seconds"),
        "total_frozen_files": len(entries),
        "files": entries,
    }
    out_path = ART_DIR / "FREEZE_MANIFEST.json"
    out_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    return out_path


def main() -> int:
    r06 = json.loads((ROOT / "runs/06_soft_saturation/run06_results.json").read_text(encoding="utf-8"))
    r07 = json.loads((ROOT / "runs/07_hertz_and_fault/run07_results.json").read_text(encoding="utf-8"))
    r08 = json.loads((ROOT / "runs/08_scale_bio_emergence/run08_results.json").read_text(encoding="utf-8"))

    fig_paths: list[Path] = []
    fig_paths.extend(make_fig4(r06, r07))
    fig_paths.extend(make_fig5(r08))
    manifest_path = build_freeze_manifest_v2()

    print("=" * 76)
    print("P59 v2.0 — Publication Figures (fig4, fig5) & SHA-256 FREEZE_MANIFEST Exported")
    print("=" * 76)
    for p in fig_paths:
        print(f"  [FIG] {p.relative_to(ROOT)} ({p.stat().st_size} bytes)")
    print(f"  [SHA] {manifest_path.relative_to(ROOT)} ({manifest_path.stat().st_size} bytes)")
    print("=" * 76)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
