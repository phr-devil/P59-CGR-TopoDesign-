"""Batch 3 (Run05): Export 3 publication-quality figures (PDF + 300 DPI PNG)
from verified Run01-Run05 JSON truths and generate SHA-256 FREEZE_MANIFEST.json.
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

# Low-saturation academic palette
PALETTE = {
    "UG-U": "#7A8B99",
    "UG-H": "#A3B4C2",
    "BIO-U": "#6BA3A0",
    "BIO-H": "#2E7D6F",
    "B1-Dopt": "#C45B3B",
    "CGR-TopoDesign": "#2F5597",
    "accent_amber": "#C9922E",
    "dark": "#2B2D42",
    "muted": "#6C757D",
    "bg_band": "#E9F2F0",
    "bg_thick": "#F4EFEA",
}

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.edgecolor": "#444444",
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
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


def make_fig1(t01: dict[str, Any], r04: dict[str, Any], r05: dict[str, Any]) -> list[Path]:
    """Fig 1: T01 Minimax Force Error + Hard-Saturation Breakdown (B1-Dopt vs BIO-H vs CGR)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.3), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # Panel (a): T01 6 cases
    cases = t01["cases"]
    short_names = [
        "FULL\nU-U",
        "FULL\nH-S",
        "ZERO-N\nU-U",
        "LOW\nH-S",
        "MID-NEG\nU-U",
        "MID-NEG\nH-S",
    ]
    r_vals = [_f(c["computed_R_star"]) for c in cases]
    r_strs = [c["computed_R_star"] for c in cases]
    colors = [
        PALETTE["B1-Dopt"] if c["computed_cert_status"] == "COLLISION"
        else (PALETTE["accent_amber"] if c["id"] == "T01_MID_NEG_HS" else PALETTE["BIO-H"])
        for c in cases
    ]
    x = np.arange(len(cases))
    bars = ax1.bar(x, r_vals, width=0.58, color=colors, edgecolor="#333333", linewidth=0.7, zorder=3)
    ax1.axhline(0.5, color="#B23A48", linestyle="--", linewidth=1.3, zorder=4, label=r"Risk threshold $\tau = 1/2$")
    for bar, s_val in zip(bars, r_strs):
        h = bar.get_height()
        ax1.text(bar.get_x() + bar.get_width() / 2, h + 0.04, s_val, ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(short_names)
    ax1.set_ylim(0, 1.85)
    ax1.set_ylabel(r"Exact Minimax Force Error $R^*_{\mathrm{force}}$")
    ax1.set_title("(a) T01 6-Benchmark Exact Minimax Risk (diff = 0)")
    ax1.grid(axis="y", zorder=0)
    # Custom legend entries
    handles = [
        patches.Patch(facecolor=PALETTE["B1-Dopt"], edgecolor="#333333", label="COLLISION (FAIL)"),
        patches.Patch(facecolor=PALETTE["BIO-H"], edgecolor="#333333", label="SEPARATED (Farkas verified)"),
        patches.Patch(facecolor=PALETTE["accent_amber"], edgecolor="#333333", label="MID-NEG H-S trade-off (< 1/2)"),
        plt.Line2D([0], [0], color="#B23A48", linestyle="--", lw=1.3, label=r"$\tau = 1/2$"),
    ]
    ax1.legend(handles=handles, loc="upper right")

    # Panel (b): B1-Dopt vs BIO-H vs CGR-TopoDesign on F=5/2 and F=5
    w_52 = r05["exact_breakdown_witnesses"]["F=5/2"]["readouts"]
    w_5 = r05["exact_breakdown_witnesses"]["F=5"]["readouts"]
    models = ["B1-Dopt", "UG-U", "BIO-H", "CGR-TopoDesign"]
    m_labels = ["B1-Dopt\n(Fisher +1.54)", "UG-U\n(Fisher -2.00)", "BIO-H\n(Fisher +0.65)", "CGR-Topo\n(Co-Design)"]
    y_52 = [_f(w_52[m]["linf"]) for m in models]
    y_5 = [_f(w_5[m]["linf"]) for m in models]

    idx = np.arange(len(models))
    w_bar = 0.34
    b1 = ax2.bar(idx - w_bar / 2, y_52, width=w_bar, color="#5C8AB5", edgecolor="#333333", lw=0.7, label=r"$F = 5/2$", zorder=3)
    b2 = ax2.bar(idx + w_bar / 2, y_5, width=w_bar, color="#2E7D6F", edgecolor="#333333", lw=0.7, label=r"$F = 5$", zorder=3)
    ax2.axhline(0.04, color="#B23A48", linestyle="--", lw=1.3, zorder=4, label=r"Noise bound $2\delta = 1/25$")

    for bars_grp, w_dict in ((b1, w_52), (b2, w_5)):
        for bar, m in zip(bars_grp, models):
            h = bar.get_height()
            s = w_dict[m]["linf"]
            label_txt = "0" if s == "0" else f"{h:.3f}"
            ax2.text(bar.get_x() + bar.get_width() / 2, h + 0.015, label_txt, ha="center", va="bottom", fontsize=7.8)

    ax2.set_xticks(idx)
    ax2.set_xticklabels(m_labels)
    ax2.set_ylim(0, max(max(y_52), max(y_5)) * 1.22 + 0.05)
    ax2.set_ylabel(r"Observation Separation $\|y(c_A) - y(c_B)\|_\infty$")
    ax2.set_title(r"(b) Hard-Saturation Breakdown ($d^2=36/25 > 1$)")
    ax2.grid(axis="y", zorder=0)
    ax2.legend(loc="upper left")

    fig.tight_layout(w_pad=2.2)
    return _save_fig(fig, "fig1_t01_minimax_and_b1_breakdown")


def make_fig2(r04: dict[str, Any]) -> list[Path]:
    """Fig 2: 3D FEM 5-level H/pitch Scaling Law (Collision Rate, TPD, sigma_eff & T-R2 bound)."""
    sweep = r04["fem_5level_sweep"]
    hp = [_f(rec["H_over_pitch"]) for rec in sweep]
    layouts = ["UG-U", "UG-H", "BIO-U", "BIO-H", "B1-Dopt"]
    markers = {"UG-U": "s", "UG-H": "D", "BIO-U": "^", "BIO-H": "o", "B1-Dopt": "X"}
    lstyles = {"UG-U": "--", "UG-H": ":", "BIO-U": "-.", "BIO-H": "-", "B1-Dopt": "-"}

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.6, 4.1))

    # Shaded regime bands on ax1 & ax2
    for ax in (ax1, ax2):
        ax.axvspan(0.2, 1.05, color=PALETTE["bg_band"], alpha=0.65, zorder=0)
        ax.axvspan(1.45, 2.08, color=PALETTE["bg_thick"], alpha=0.65, zorder=0)
        ax.grid(True, zorder=1)
        ax.set_xlabel(r"Dimensionless Thickness $H/\mathrm{pitch}$")
        ax.set_xticks(hp)

    # Panel (a): Spatial collision rate
    for name in layouts:
        ys = [rec["layouts"][name]["spatial_collision_rate"] * 100.0 for rec in sweep]
        lw = 2.1 if name in ("BIO-H", "B1-Dopt") else 1.4
        ax1.plot(hp, ys, marker=markers[name], linestyle=lstyles[name], color=PALETTE[name], lw=lw, ms=6, label=name, zorder=3)
    ax1.set_ylabel("Spatial Centroid Collision Rate (%)")
    ax1.set_title("(a) 3D FEM Collision Rate vs. Thickness")
    ax1.set_ylim(-1.5, 35)
    ax1.text(0.58, 32.0, "Thin/Mid\n(BIO-H advantage)", fontsize=7.6, color="#2E5E54", ha="center", va="top")
    ax1.text(1.76, 32.0, "Thick\nlow-pass", fontsize=7.6, color="#7A5A42", ha="center", va="top")
    ax1.legend(loc="center right", fontsize=7.8)

    # Panel (b): TPD resolution rate
    for name in layouts:
        ys = [rec["layouts"][name]["tpd_resolution_rate"] * 100.0 for rec in sweep]
        lw = 2.1 if name in ("BIO-H", "B1-Dopt") else 1.4
        ax2.plot(hp, ys, marker=markers[name], linestyle=lstyles[name], color=PALETTE[name], lw=lw, ms=6, label=name, zorder=3)
    ax2.set_ylabel("TPD Resolution Rate (%)")
    ax2.set_title("(b) 3D FEM Two-Point Discrimination")
    ax2.set_ylim(0, 110)
    ax2.legend(loc="center right", fontsize=7.8)

    # Panel (c): sigma_eff(H) + T-R2 delta_eff bound vs empirical obs error
    sig_eff = [rec["mechanical_lowpass"]["sigma_eff_fit"] for rec in sweep]
    rhs_bound = [_f(rec["tr2_delta_eff_audit"]["bound_rhs_delta_eff_minus_delta"]) for rec in sweep]
    emp_err = [_f(rec["tr2_delta_eff_audit"]["empirical_max_obs_diff_rational"]) for rec in sweep]

    ax3.grid(True, zorder=0)
    l1 = ax3.plot(hp, sig_eff, marker="o", color=PALETTE["CGR-TopoDesign"], lw=2.0, ms=6, label=r"Effective width $\sigma_{\mathrm{eff}}(H)$", zorder=3)
    ax3.set_xlabel(r"Dimensionless Thickness $H/\mathrm{pitch}$")
    ax3.set_xticks(hp)
    ax3.set_ylabel(r"Effective Smoothing Width $\sigma_{\mathrm{eff}}$", color=PALETTE["CGR-TopoDesign"])
    ax3.tick_params(axis="y", labelcolor=PALETTE["CGR-TopoDesign"])
    ax3.set_ylim(0.25, 0.46)

    ax3b = ax3.twinx()
    ax3b.spines["top"].set_visible(False)
    l2 = ax3b.plot(hp, rhs_bound, marker="^", linestyle="--", color=PALETTE["B1-Dopt"], lw=1.7, ms=5.5, label=r"T-R2 bound $\delta_{\mathrm{eff}}-\delta$")
    l3 = ax3b.plot(hp, emp_err, marker="s", linestyle="-", color=PALETTE["BIO-H"], lw=1.7, ms=5.5, label=r"Empirical max $|\Delta y|$")
    ax3b.set_ylabel("Observation Deviation / Bound", color="#444444")
    ax3b.set_ylim(0, 6.2)

    ax3.set_title(r"(c) Mechanical Low-Pass & T-R2 Bound")
    lines_all = l1 + l2 + l3
    ax3.legend(lines_all, [l.get_label() for l in lines_all], loc="lower left", fontsize=7.5)

    fig.tight_layout(w_pad=2.0)
    return _save_fig(fig, "fig2_fem_scaling_and_ablation")


def make_fig3(t03: dict[str, Any], r05: dict[str, Any]) -> list[Path]:
    """Fig 3: Same-Aperture Topologies & Thresholds + Run03 Sparse-Sector TPD Counterexample."""
    fig = plt.figure(figsize=(12.2, 5.0))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.0, 1.45], wspace=0.34, hspace=0.38)

    cfgs = r05["configs"]
    panel_order = [
        ("UG-U", (0, 0), "UG-6 (Uniform T=1)"),
        ("BIO-H", (0, 1), "BIO-6 (Heterogeneous BIO-H)"),
        ("B1-Dopt", (1, 0), "B1-Dopt (Linear Fisher, T=1)"),
        ("CGR-TopoDesign", (1, 1), "CGR-TopoDesign (Co-Design)"),
    ]
    for name, (r_i, c_i), title in panel_order:
        ax = fig.add_subplot(gs[r_i, c_i])
        coords = [(_f(x), _f(y)) for x, y in cfgs[name]["coords"]]
        thrs = [_f(t) for t in cfgs[name]["thresholds"]]
        thr_strs = cfgs[name]["thresholds"]

        # Aperture boundary [-1, 1]^2 and core disk ||c|| <= 1/4
        ax.add_patch(patches.Rectangle((-1, -1), 2, 2, fill=False, edgecolor="#888888", lw=0.9, linestyle="-"))
        ax.add_patch(patches.Circle((0, 0), 0.25, fill=True, facecolor="#E6F0FA", edgecolor="#5C8AB5", lw=0.8, linestyle="--"))

        xs = [p[0] for p in coords]
        ys = [p[1] for p in coords]
        sizes = [90 + 140 * t for t in thrs]
        sc = ax.scatter(xs, ys, s=sizes, c=thrs, cmap="viridis", vmin=0.4, vmax=2.2, edgecolors="#222222", linewidths=0.9, zorder=4)
        for (px, py), t_val, ts in zip(coords, thrs, thr_strs):
            dy_off = -0.19 if py > 0.72 else 0.14
            lbl = ts if len(ts) <= 6 else f"{t_val:.2f}"
            ax.text(px, py + dy_off, lbl, ha="center", va="center", fontsize=7.0, fontweight="bold", color="#222222", zorder=5)

        ax.set_xlim(-1.22, 1.22)
        ax.set_ylim(-1.22, 1.22)
        ax.set_aspect("equal")
        ax.set_xticks([-1, 0, 1])
        ax.set_yticks([-1, 0, 1])
        ax.set_title(title, fontsize=9.2)
        ax.grid(True, alpha=0.4)

    # Right panel spanning both rows: Run03 sparse-sector TPD counterexample
    ax_r = fig.add_subplot(gs[:, 2])
    ce = t03["sparse_sector_counterexample_search"]["top_counterexample"]
    bio_d = [_f(v) for v in ce["BIO-H-orig"]["channel_diffs"]]
    ug_d = [_f(v) for v in ce["UG-U"]["channel_diffs"]]
    ch = np.arange(6)
    w = 0.36
    ax_r.bar(ch - w / 2, bio_d, width=w, color=PALETTE["BIO-H"], edgecolor="#333333", lw=0.7, label=f"BIO-H-orig (linf={ce['BIO-H-orig']['linf']})", zorder=3)
    ax_r.bar(ch + w / 2, ug_d, width=w, color=PALETTE["B1-Dopt"], edgecolor="#333333", lw=0.7, label=f"UG-U (linf={ce['UG-U']['linf']})", zorder=3)
    ax_r.axhline(0.04, color="#B23A48", linestyle="--", lw=1.3, zorder=4, label=r"$2\delta = 1/25 = 0.04$")

    ax_r.set_xticks(ch)
    ax_r.set_xticklabels([f"Ch {i}" for i in range(6)])
    ax_r.set_ylim(0, max(ug_d) * 1.32)
    ax_r.set_ylabel(r"Per-Channel TPD Signal Diff $|y_i^{\mathrm{TP}} - y_i^{\mathrm{SP}}|$")
    ax_r.set_title(
        f"Run03 Sparse-Sector TPD Counterexample\n"
        f"c1=({ce['c1'][0]},{ce['c1'][1]}), c2=({ce['c2'][0]},{ce['c2'][1]}), F0={ce['F0']}"
    )
    ax_r.grid(axis="y", zorder=0)
    ax_r.legend(loc="upper right", fontsize=8.0)

    # Annotation highlighting corner node Ch 0
    ax_r.annotate(
        f"UG-6 corner (-1,-1)\n{ce['UG-U']['linf']} > 1/25\n(TPD_SEPARATED)",
        xy=(0 + w / 2, ug_d[0]),
        xytext=(1.65, ug_d[0] * 0.92),
        arrowprops={"arrowstyle": "->", "color": "#333333", "lw": 1.0},
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#FFF8F5", "edgecolor": PALETTE["B1-Dopt"], "lw": 0.8},
    )
    ax_r.annotate(
        f"BIO-H-orig max\n{ce['BIO-H-orig']['linf']} <= 1/25\n(TPD_COLLISION)",
        xy=(0 - w / 2, bio_d[0]),
        xytext=(1.65, 0.014),
        arrowprops={"arrowstyle": "->", "color": "#333333", "lw": 1.0},
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#F2FAF8", "edgecolor": PALETTE["BIO-H"], "lw": 0.8},
    )

    return _save_fig(fig, "fig3_topology_and_tpd_anisotropy")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_freeze_manifest(fig_paths: list[Path]) -> Path:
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
    ]
    all_files = [ROOT / rel for rel in tracked_rel] + list(fig_paths)
    entries = []
    for p in all_files:
        if not p.exists():
            raise FileNotFoundError(f"Expected frozen artifact missing: {p}")
        entries.append(
            {
                "path": str(p.relative_to(ROOT)).replace("\\", "/"),
                "bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            }
        )

    manifest = {
        "project": "P59 — Bionic Heterogeneous Sensor Array Topology & Spatial Information Limits",
        "contract": "THEORY_FREEZE_v1.0",
        "generated_at": datetime.datetime.now().isoformat(timespec="seconds"),
        "total_frozen_files": len(entries),
        "files": entries,
    }
    out_path = ART_DIR / "FREEZE_MANIFEST.json"
    out_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    return out_path


def main() -> int:
    t01 = json.loads((ROOT / "runs/01_t01_regression/t01_results.json").read_text(encoding="utf-8"))
    t03 = json.loads((ROOT / "runs/03_t03_tpd/t03_report.json").read_text(encoding="utf-8"))
    r04 = json.loads((ROOT / "runs/04_ablation_and_baselines/run04_results.json").read_text(encoding="utf-8"))
    r05 = json.loads((ROOT / "runs/05_cgr_topodesign/run05_cgr_results.json").read_text(encoding="utf-8"))

    fig_paths: list[Path] = []
    fig_paths.extend(make_fig1(t01, r04, r05))
    fig_paths.extend(make_fig2(r04))
    fig_paths.extend(make_fig3(t03, r05))

    manifest_path = build_freeze_manifest(fig_paths)
    print("=" * 74)
    print("P59 Batch 3 — Paper Assets & SHA-256 FREEZE_MANIFEST Exported")
    print("=" * 74)
    for p in fig_paths:
        print(f"  [FIG] {p.relative_to(ROOT)} ({p.stat().st_size} bytes)")
    print(f"  [SHA] {manifest_path.relative_to(ROOT)} ({manifest_path.stat().st_size} bytes)")
    print("=" * 74)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
