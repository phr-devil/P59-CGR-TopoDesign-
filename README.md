# P59 (v4.2): CGR-TopoDesign — Physical Saturation Limits, Joint $(F, c)$ Interval BnB Certification & Matched-NFE-Cap Tactile Co-Design

> 收到本项目 URL 后，先读 README、manifest 和 AGENTS，再按索引阅读核心理论、代码、原始结果及接续材料，固定实际 Git 版本。报告研究问题、理论与边界、算法、真实成果及证据、失败与未完成事项、复现条件和后续建议。注明来源及不可读内容；无需额外 Prompt 或 Skill。默认只读，除非用户要求继续开发。

[![v4.2 Verification](https://img.shields.io/badge/P59%20v4.2%20Audit-6%2F6%20Suites%20%2B%2048%20SHA--256%20%2B%207%20Unit%20Tests%20PASS-1B7F5C)](#tier-1-zero-dependency-exact-rational-verification-seconds)
[![License: MIT](https://img.shields.io/badge/License-MIT-7A8B99)](LICENSE)

---

## Quick Navigation (Single-Version v4.2 Self-Contained Entrypoints)

| Resource | Path | Purpose |
| :--- | :--- | :--- |
| **AI & Collaborator Guide** | [`AGENTS.md`](AGENTS.md) | Operating rules, 4 reviewer-defense red lines, figure redraw rules, 3 PI checkpoints |
| **Machine-Readable Index** | [`manifest.json`](manifest.json) | Single-version `v4.2` provenance, claim–evidence index, plotting & JSON field map |
| **Single-Source Core Library** | [`src/p59_core/`](src/p59_core/) + [`tests/test_p59_core.py`](tests/test_p59_core.py) | Unified superpose-then-clip TPD, dual noise, dual-mode faults, $O(N)$ 6D BnB certifier, hard-cap NFE tracker |
| **Collaborator Docs Pack** | [`docs/`](docs/) | Writing prompt (`00`), paper outline (`01`), full LaTeX proofs, $T_i$ hardware map & boundaries (`02`), verified data master (`03`), checkpoints (`04`), algorithms & plotting map (`05`) |
| **Frozen Theory Contract** | [`theory/THEORY_FREEZE_v4.2.md`](theory/THEORY_FREEZE_v4.2.md) | Sole authoritative mathematical contract (Theorems 1–5 + scope disclosures) |
| **Publication Figures** | [`artifacts/figures_v4/`](artifacts/figures_v4/) & [`artifacts/figures_v3/`](artifacts/figures_v3/) | Core v4.2 figures (`fig1_v4`–`fig3_v4`) + supporting studies (`fig2_v3`–`fig4_v3`), PDF + 300 DPI PNG |
| **One-Click Verifier** | [`verify_all.py`](verify_all.py) | Single zero-dependency stdlib verifier (`Run09`–`11`, `Run13`–`15` + 48 SHA-256 checksums) |

---

## Core Scientific Contributions (P59 v4.2 — Pure Theoretical & Computational Study)

> **Scope Disclosure (`P0-04`)**: This work is a purely theoretical, 3D linear-elasticity FEM (small-strain regime $\varepsilon_{\max} = 0.0279 \le 0.05$), and exact interval-arithmetic certification study. The budget $\sum_{i=1}^N T_i = N$ is a **normalized mathematical resource constraint**, not a validated hardware power or fabrication-cost law; physical multi-threshold hardware calibration is independent future experimental work.

1. **Unified Core Library, Superpose-Then-Clip TPD & Full $O(N)$ 6D Joint $(F, c)$ BnB Replay (`src/p59_core/`, `Run13`)**
   - Enforces mechanical linear superposition before electronic clipping for two-point TPD (`observe_two_point` / `observe_two_point_exact`).
   - Upgrades 6D joint $(F, c) \in [1, 5] \times [-1, 1]^2$ BnB certification to ordered symmetric weighting (exact ordered total volume `256 == 256`, unordered `144 == 144`) and $O(N)$ zero-truncation full split-tree + leaf/witness rational replay (`4,754` leaves for `CGR-16-v4`, `4,218` leaves for `CGR-36-v4`).
   - Reports covering-leaf volume statistics (`P1-01`) over `covered_task_intersecting_leaf_volume`: `CertifiedSepRate` (`58.0% -> 70.3%` for $N=16$, `74.6% -> 75.1%` for $N=36$) as identifiable lower bound, `1 - CertifiedSepRate` as uncertified upper bound (uncertified regions are NOT certified separated, `P1-05`), and `Collision-Witnessed Leaf Fraction` (`1.9% -> 0.1%`, `0.0%` for $N=36$; NOT claimed as a lower bound on true collision measure).

2. **Matched NFE Budget Cap (`opt_nfe <= 80,000`), Uniform Pareto Trade-Off & 2×2 Hotspot Paired Study (`Run14`, `Run11`)**
   - Benchmarks 7 methods across 5 independent random seeds under a **matched NFE budget cap (`opt_nfe <= 80,000`, `P1-02`)** with common NFE checkpoints (`10k, 20k, 40k, 60k, 80k`).
   - **Honest Pareto Positioning (`P1-03`)**: On the globally uniform joint $(F, c)$ domain, `Grid+Opt-T` (`77.37% ± 0.32%` `CertifiedSepRate`, `0.00%` `ColLeaf`) and `Direct-Maximin` (`75.67% ± 0.79%`, `0.02%`) lead `CGR-16-v4` (`73.01% ± 0.92%`, `0.08%`) on `CertifiedSepRate`, while fixed-uniform-threshold `Opt-X+Uniform-T` lags substantially (`67.52% ± 0.06%`). Conversely, under superpose-then-clip TPD, **`CGR-16-v4` expands the Pareto frontier on `F=1.0` TPD (`85.56%` vs `63.33%` for `Grid+Opt-T`, `+22.2 pp`)**.
   - **2×2 Hotspot Paired Factorial (`Off-Center-Hotspot` $(0.4, 0.3)$, `P0-03`)**: Across 5 shared seeds at `opt_nfe <= 80,000`, `Opt-X+Opt-T (CGR-16-v4.2)` exhibits clear **layout adaptation** (`rho_hot = 0.69` vs `0.35`), modest gains in hotspot-weighted margin (`+0.2420` vs `+0.2382`, paired diff `+0.0038 ± 0.0137`) and global `CertifiedSepRate` (`73.61%` vs `72.67%`), while tying `Grid+Opt-T` on `HotTPD(1.0)` (`65.33%` vs `65.33%`). Thus **`Opt-T` is the primary physical lever breaking saturation non-identifiability**, hotspot clustering is characterized honestly as **layout adaptation**, and `Opt-X`'s strongest verified empirical benefit is **uniform-task Pareto-frontier expansion (`+22.2 pp` TPD at `F=1.0`)**.

3. **Small-Strain 5-Level 3D FEM Convergence ($\varepsilon_{\max} = 2.79\% \le 5\%$) & Per-Channel Correlation Audit (`Run15`, `Run09`, `Run10`)**
   - Calibrates physical micro-indentation load to $F_{\mathrm{ref}}/E = 5\times 10^{-7}\,\mathrm{m}^2$ ($F_{\mathrm{ref}} = 0.05\,\mathrm{N}, E = 10^5\,\mathrm{Pa}$) so finest-mesh peak strain is **`max |eps_zz| = 0.0279 <= 0.05` (`P0-02`)**, and verifies exact linear-homogeneity invariance of normalized $K_{\mathrm{fem}}$ (`max_diff = 1.998e-15 < 1e-12`).
   - Converges across **5 3D Hex1 mesh levels** (`8×8×2` → `12×12×3` → `16×16×4` → `24×24×6` → `28×28×7`, `729` → `20,184` DOFs, `P0-01`): finest adjacent change (`L4 -> L5`) reaches **`0.38%` in $|u_z|$**, **`1.92%` in $|\varepsilon_{zz}|$**, **`0.63%` in sensor-node RMS**, and `7.55%` in localized bottom $|\sigma_{zz}|$, with identical confusion rates across `L3/L4/L5` (`CGR = 23.68% < UG-U = 53.07%`).
   - Quantifies per-channel $1/T_i$ vs. clamped interval width correlations (`P1-04`): **Pearson $r = 0.8990$ ($p = 0.0148$, Spearman $\rho = 0.9429$) on `CGR-TopoDesign` (6 ch)** and **$r = 0.6733$ ($p = 0.0003$, $\rho = 0.6920$) pooled across all 4 layouts (24 ch)** (statistical association, distinct from causal proof).

---

## Key Publication Visuals

### 1. Joint $(F, c)$ 6D BnB Leaf Partition, Dual-Mode Faults & Exact Witness Resolution (`Run13`)
![Fig 1 v4: Joint (F,c) BnB](artifacts/figures_v4/fig1_v4_joint_fc_bnb_three_state.png)

### 2. Equal-NFE 5-Seed Convergence, Baseline Matrix & Gain-Noise Audit (`Run14`)
![Fig 2 v4: Equal-NFE Baselines & Gain Noise](artifacts/figures_v4/fig2_v4_equal_nfe_and_gain_noise.png)

### 3. 3D FEM Monotonic Refinement, 64-pt Hertzian Comparison & Local Proof-Rate Attribution (`Run15`)
![Fig 3 v4: FEM 5-Metric & Regime Audit](artifacts/figures_v4/fig3_v4_fem_5metric_hertz_regime.png)

### 4. Supporting Studies: Multi-Observable FEM Sweep (`Run09`), $d_{\min}$ Ablation (`Run10`) & 4-Task Emergence (`Run11`)
![Fig 2 v3: FEM Multiphysics Sweep](artifacts/figures_v3/fig2_v3_fem_multiphysics_convergence.png)
![Fig 3 v3: d_min Ablation & Fixed-Load BnB](artifacts/figures_v3/fig3_v3_bnb_continuous_cert.png)
![Fig 4 v3: Deprioritized Emergence Ablation](artifacts/figures_v3/fig4_v3_emergence_deprioritized.png)

---

## Repository Structure (Single-Version v4.2)

```text
.
├── README.md                            # Project overview, key figures & quick navigation
├── AGENTS.md                            # Self-contained operating guide for collaborators & AI
├── manifest.json                        # Machine-readable provenance & claim-evidence index
├── verify_all.py                        # Single zero-dep verifier (6 active suites + 48 SHA-256)
├── requirements.txt                     # Minimal dependencies for Tier 2 recomputation
├── LICENSE                              # MIT License
├── docs/                                # Self-contained writing, proof, data & plotting guides (00-05)
├── src/
│   ├── p59_core/                        # Single-source-of-truth forward, fault, BnB, NFE & ref configs
│   ├── elastic_kernel.py                # 3D linear-elasticity Hex1 FEM solver (scikit-fem)
│   ├── baselines.py                     # Coordinate/threshold helpers
│   └── schemas.py                       # Rational serialization & KernelSpec
├── tests/test_p59_core.py               # 7 unit tests (N06 TPD, N07 NFE cap, O(N) vol 256, J16/J36/J36-F)
├── theory/
│   └── THEORY_FREEZE_v4.2.md            # Sole authoritative mathematical contract (Theorems 1-5)
├── runs/
│   ├── 09_v3_fem_physics/               # Supporting: 3-observable FEM thickness sweep & local cert
│   ├── 10_v3_continuous_bnb/            # Supporting: d_min spacing ablation & fixed-load BnB
│   ├── 11_v3_emergence_ablation/        # Supporting: 4-task x 5-seed deprioritized emergence ablation
│   ├── 13_v4_joint_fc_cert/             # Core: Joint (F, c) ALM co-design & O(N) full-tree BnB replay
│   ├── 14_v4_fair_baselines_and_noise/  # Core: Matched-NFE-cap 5-seed showdown, 2x2 Hotspot & gain noise
│   └── 15_v4_fem_audit_and_hertz/       # Core: Small-strain 5-level FEM, 64-pt Hertz, correlation & exporter
└── artifacts/
    ├── FREEZE_MANIFEST_v4.2.json        # Single SHA-256 manifest of all 48 frozen v4.2 files
    ├── figures_v4/                      # Core figures fig1_v4..fig3_v4 (PDF + 300 DPI PNG)
    └── figures_v3/                      # Supporting figures fig2_v3..fig4_v3 (PDF + 300 DPI PNG)
```

---

## Reproduction Guide

### Tier 1: Zero-Dependency Exact Rational Verification (Seconds)
Requires **only Python 3.10+ standard library** (`fractions.Fraction`, `hashlib`, `json`) — zero third-party packages:

```bash
# Single unified verifier (Run09-11, Run13-15 + 48 SHA-256 checksums)
python verify_all.py

# Core library unit tests (requires numpy)
python -m unittest discover -s tests -v
```

### Tier 2: Full Numerical Recomputation (3D FEM, Optimization & Figures)
```bash
pip install -r requirements.txt

python runs/13_v4_joint_fc_cert/study_run13.py
python runs/14_v4_fair_baselines_and_noise/study_run14.py
python runs/15_v4_fem_audit_and_hertz/study_run15.py
python runs/15_v4_fem_audit_and_hertz/export_v4_assets.py

# Re-run exact verification suite
python verify_all.py
```
