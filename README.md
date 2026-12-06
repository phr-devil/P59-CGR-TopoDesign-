# P59 (v3.0): CGR-TopoDesign — Physical Saturation Limits, Continuous BnB Certification & Task-Driven Tactile Co-Design

> 收到本项目 URL 后，先读 README、manifest 和 AGENTS，再按索引阅读核心理论、代码、原始结果及接续材料，固定实际 Git 版本。报告研究问题、理论与边界、算法、真实成果及证据、失败与未完成事项、复现条件和后续建议。注明来源及不可读内容；无需额外 Prompt 或 Skill。默认只读，除非用户要求继续开发。

[![v3.0 Verification](https://img.shields.io/badge/v3.0%20Audit-4%2F4%20Suites%20%2B%2027%20SHA--256%20PASS-2E7D6F)](#tier-1-zero-dependency-exact-rational-verification-seconds)
[![v2.0 Verification](https://img.shields.io/badge/v2.0%20Audit-8%2F8%20Suites%20%2B%2028%20SHA--256%20PASS-2F5597)](#tier-1-zero-dependency-exact-rational-verification-seconds)
[![License: MIT](https://img.shields.io/badge/License-MIT-7A8B99)](LICENSE)

---

## Quick Navigation (Self-Contained Delivery Entrypoints)

| Resource | Path | Purpose |
| :--- | :--- | :--- |
| **AI & Collaborator Guide** | [`AGENTS.md`](AGENTS.md) | Operating rules, 3 reviewer-defense red lines, figure redraw rules, 3 PI checkpoints |
| **Machine-Readable Index** | [`manifest.json`](manifest.json) | Version map, claim–evidence index, plotting script & JSON field provenance |
| **Collaborator Docs Pack** | [`docs/`](docs/) | Paper outline (`01`), full LaTeX proofs & boundaries (`02`), verified data master (`03`), checkpoints (`04`), algorithms & plotting map (`05`) |
| **Frozen Theory Contracts** | [`theory/THEORY_FREEZE_v3.0.md`](theory/THEORY_FREEZE_v3.0.md) | Current v3.0 formal theory (v1.0/v2.0 preserved read-only in [`theory/`](theory/)) |
| **v3.0 Main Figures** | [`artifacts/figures_v3/`](artifacts/figures_v3/) | `fig1_v3`–`fig5_v3` (PDF + 300 DPI PNG) |
| **One-Click Verifiers** | [`verify_all_v3.py`](verify_all_v3.py) / [`verify_all.py`](verify_all.py) | Pure Python stdlib exact `Fraction` + SHA-256 audits (`27` v3.0 + `28` v2.0 files) |

---

## Core Scientific Contributions (v3.0 Main vs. v2.0 Historical Baseline)

1. **Constant-Rank Indistinguishability, Dynamic-Range Phase Boundary & Clamped-Contraction Local Certification (`THEORY_FREEZE_v3.0`, `Run09`)**
   - Establishes decoder-independent zero-noise force–position non-identifiability via the Constant-Rank Theorem and explicit Lorentzian level-set curve $p(t) = (\frac{1}{5}(1+(t+1)^2), (t, 0))$ ($t \in [0, 1/2]$, $y_1 \equiv 1/5$).
   - Proves the critical load-span inequality $\frac{F_{\max}}{F_{\min}} > \frac{\Delta K_{\mathrm{TP}}}{2\delta \alpha_{\mathrm{sat}} k_{\max}}$, above which multi-tier heterogeneous threshold allocation is mathematically necessary.
   - Replaces vacuous global cross-model bounds ($2\delta_{\mathrm{eff}} > 1 \implies 0.0\%$ certified) with a **per-channel, per-state clamped-contraction local certificate** whose uncertainty vanishes identically in deep saturation and dead zones, certifying `24.2%–29.8%` of 3D FEM pairs (`43/450` on `CGR-TopoDesign`, `6/6` exact rational witnesses PASS).

2. **Unified Non-Negative Clipped 3D FEM Multi-Physics & Mesh Convergence (`Run09`)**
   - Enforces strict non-negative rectified readout $y = \operatorname{clip}(F K / T, 0, 1) \in [0, 1]$ across all FEM and Hertzian evaluations.
   - Verifies 3-level 3D Hex1 `scikit-fem` mesh convergence (`Coarse 8×8×2`, `Medium 12×12×3`, `Fine 16×16×4`, force balance $\le 8.22 \times 10^{-15}$) under regularized finite-patch indentation ($a_{\mathrm{reg}} = 0.30$).
   - Compares **three real sensing observables** — top displacement $u_z$ ($z=H$), interior vertical strain $\varepsilon_{zz}$ ($z=H/2$), and bottom normal stress $\sigma_{zz}$ ($z=0$) — under **unified $H/\mathrm{pitch}=0.25$ reference calibration** across $H/\mathrm{pitch} \in \{1/4, 1/2, 1, 3/2, 2\}$, quantifying `7.3×` attenuation in $\varepsilon_{zz}$ and `27.8×` attenuation in $\sigma_{zz}$ in thick elastomers.

3. **Manufacturable Minimum Spacing ($d_{\min}$), Finite Sensing Area ($r_{\mathrm{sens}}=0.05$) & Fixed-Load Continuous Quadtree BnB Certification (`Run10`)**
   - Enforces hard pairwise sensor center spacing $\|x_i - x_j\|_2 \ge d_{\min}$ ($d_{\min} \in \{0.15, 0.25, 0.35\}$) with 9-point disk area integration ($r_{\mathrm{sens}} = 0.05$).
   - Certifies **global zero collision over the uncountable continuous 2D spatial domain** $\mathcal{D}_{\mathrm{sep}} = \{(c_A, c_B) \in [-1,1]^4 : \|c_A - c_B\|_2 \ge 1\}$ **at each fixed load level** ($F \in \{1, 2.5, 5\}$ hard saturation; $F \in \{5, 10, 20, 30\}$ soft saturation) via exact dyadic quadtree BnB ($h_{\min} = 2^{-7} = 1/128$, exact 4D hypervolume `17/2`), replayed in pure Python `fractions.Fraction` (`verify_run10.py`) and cross-validated with **0 collisions** on a 0.05-step ultra-dense grid (**1,681 points, 1,412,040 pairs**).

4. **Task- and Physics-Driven Spatial Concentration & Multi-Tier Allocation Ablation (`Run11`)**
   - Standardizes dual-load TPD reporting at $F_{\mathrm{total}} = 0.5$ and $F_{\mathrm{total}} = 1.0$.
   - Across 4 task distributions × 5 independent random seeds: (a) even under **100% uniform task demand** (`Uniform-Task`, zero center bias), physical boundaries and saturation spontaneously induce multi-tier threshold differentiation ($T_{\max}/T_{\min} = 5.14 \pm 1.85$ at $N=36$) and mild fovea-like core concentration ($\rho_{\mathrm{core}}/\rho_{\mathrm{periph}} = 1.35 \pm 0.39$) at `0.0%` BnB collision; (b) `Off-Center-Hotspot` $(0.4, 0.3)$ shifts sensor concentration directly to the asymmetric task hotspot ($\rho_{\mathrm{hot}} = 1.46 \pm 0.20$ at $N=16$, `1.23 ± 0.32` at $N=36$); and (c) removing saturation (`Linear-No-Sat`) collapses real-world Hard $F=5$ BnB safety to `44.7%–49.0%` unresolved collisions.

5. **Fair 6-Baseline Strong Nonlinear Comparison & Factor-Ablation Matrix (`Run12`)**
   - Under identical $N=16, d_{\min}=0.25, r_{\mathrm{sens}}=0.05$ constraints, benchmarks `CGR-16-v3` against `Sat-Aware-Dopt`, `Robust-Eopt`, `Direct-Maximin`, `Grid+Opt-T`, `Opt-X+Uniform-T`, and `Diff-Evolution`: `Opt-X+Uniform-T` (`76.8%` Hard BnB col), `Robust-Eopt` (`81.4%`), and `Diff-Evolution` (`60.2%` Hard / `55.4%` Soft) fail continuous saturation safety, while `CGR-16-v3` achieves `0.0%` fixed-load Hard & Soft BnB collisions with balanced dual-load TPD (`75.0% / 77.8%`) and fixed-channel $k=1$ fault resilience (`3.16%`).

---

## Key v3.0 Visual Results

### 1. Constant-Rank Level-Set, Critical Load-Span Boundary & Tight Local Cross-Model Certification
![Fig 1 v3: Theory and Tight Local Cert](artifacts/figures_v3/fig1_v3_theory_and_tight_cert.png)

### 2. 3D FEM Mesh Convergence & Multi-Observable Unified-Reference Thickness Sweep
![Fig 2 v3: FEM Multiphysics Convergence](artifacts/figures_v3/fig2_v3_fem_multiphysics_convergence.png)

### 3. Manufacturable Minimum Spacing & Fixed-Load Continuous Quadtree BnB Zero-Collision Certification
![Fig 3 v3: Continuous BnB Certification](artifacts/figures_v3/fig3_v3_bnb_continuous_cert.png)

### 4. Deprioritized 4-Condition × 5-Seed Task-Distribution Ablation
![Fig 4 v3: Deprioritized Emergence Ablation](artifacts/figures_v3/fig4_v3_emergence_deprioritized.png)

### 5. Strong Nonlinear Baselines & Factor-Ablation Matrix ($N=16$)
![Fig 5 v3: Strong Baselines Matrix](artifacts/figures_v3/fig5_v3_strong_baselines_matrix.png)

---

## Quantitative Benchmark Summary (v3.0)

### Run10: Fixed-Load Continuous Quadtree BnB Certification ($d_{\min}=0.25$, $r_{\mathrm{sens}}=0.05$, $h_{\min}=1/128$)
| Model | Actual $d_{\min}$ | TPD | Continuous BnB Hard ($F\in\{1,2.5,5\}$) | Continuous BnB Soft ($F\in\{5,10,20,30\}$) | 1,412,040-Pair Grid Col. | Pure-`Fraction` Replay |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`CGR-16-v3`** | `0.2544` | `89.6%` | **`0.0%` (616 leaves)** | **`0.0%` (847 leaves)** | **`0` Hard / `0` Soft** | **`PASS` (`vol4=17/2`)** |
| **`CGR-36-v3`** | `0.2545` | **`100.0%`** | **`0.0%` (433 leaves)** | **`0.0%` (634 leaves)** | **`0` Hard / `0` Soft** | **`PASS` (`vol4=17/2`)** |

### Run11: 4-Condition × 5-Seed Task-Distribution Ablation ($N=36$, `mean ± std`)
| Condition | $\rho_{\mathrm{core}}/\rho_{\mathrm{periph}}$ | Hotspot $(0.4,0.3)$ Ratio | $T_{\max}/T_{\min}$ | Hard $F=5$ BnB Col. | Soft $F=30$ BnB Col. | TPD ($F_{\mathrm{tot}}=0.5 / 1.0$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Uniform-Task`** (zero center bias) | `1.35 ± 0.39` | `0.60 ± 0.07` | `5.14 ± 1.85` | **`0.0%`** | **`0.0%`** | `66.7% / 100.0%` |
| `Center-Weighted` | `1.29 ± 0.20` | `0.79 ± 0.16` | `7.33 ± 2.15` | `1.4%` | `0.0%` | `68.9% / 94.4%` |
| `Off-Center-Hotspot` $(0.4, 0.3)$ | `0.51 ± 0.09` | **`1.23 ± 0.32`** | `7.38 ± 1.71` | `0.2%` | `0.0%` | `70.7% / 86.7%` |
| `Linear-No-Sat` (no clip) | `2.05 ± 0.00` | `1.10 ± 0.09` | `1.55 ± 0.04` | **`49.0%`** | `0.0%` | `66.7% / 97.0%` |

### Run12: 6 Strong Nonlinear Baselines vs. `CGR-16-v3` ($N=16$, $d_{\min}=0.25$, $r_{\mathrm{sens}}=0.05$)
| Method | BnB Hard Col. | BnB Soft Col. | Worst Hard Margin | TPD ($F_{\mathrm{tot}}=0.5 / 1.0$) | Fixed-Ch $k=1$ Col. | Wall Time |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`CGR-16-v3`** | **`0.00%` (CERT)** | **`0.00%` (CERT)** | `0.0703` (`SEP`) | **`75.0% / 77.8%`** | `3.16%` | `9.80s` |
| `Sat-Aware-Dopt` | `0.00%` (CERT) | `0.00%` (CERT) | `0.1362` (`SEP`) | `55.6% / 66.7%` | `0.10%` | `3.28s` |
| `Robust-Eopt` | `81.43%` (FAIL) | `0.00%` (CERT) | `0.0000` (`COL`) | `55.6% / 88.9%` | `2.40%` | `0.01s` |
| `Direct-Maximin` | `0.00%` (CERT) | `0.00%` (CERT) | `0.1688` (`SEP`) | `83.3% / 66.7%` | `0.09%` | `2.70s` |
| `Grid+Opt-T` | `0.00%` (CERT) | `0.00%` (CERT) | `0.1780` (`SEP`) | `88.9% / 66.7%` | `0.00%` | `0.01s` |
| `Opt-X+Uniform-T` | `76.77%` (FAIL) | `0.00%` (CERT) | `0.0000` (`COL`) | `66.7% / 100.0%` | `2.05%` | `0.10s` |
| `Diff-Evolution` | `60.21%` (FAIL) | `55.36%` (FAIL) | `0.0031` (`COL`) | `91.7% / 83.3%` | `3.08%` | `0.84s` |

---

## Repository Structure

```text
.
├── README.md                            # Project overview, key figures & quick navigation
├── AGENTS.md                            # Self-contained operating guide for collaborators & AI
├── manifest.json                        # Machine-readable provenance & claim-evidence index
├── verify_all_v3.py                     # One-click zero-dep v3.0 verifier (Run09-12 + 27 SHA-256)
├── verify_all.py                        # One-click zero-dep v2.0 verifier (Run01-08 + 28 SHA-256)
├── requirements.txt                     # Minimal dependencies for Tier 2 recomputation
├── LICENSE                              # MIT License
├── docs/                                # Self-contained writing, proof, data & plotting guides (00-05)
├── src/                                 # Core library (3D FEM kernel, baselines, exact certifiers)
├── theory/                              # Frozen theoretical contracts (THEORY_FREEZE_v3.0 & v1.0)
├── runs/
│   ├── 01_t01_regression/ .. 08_scale_bio_emergence/   # Frozen v2.0 historical baseline (read-only)
│   ├── 09_v3_fem_physics/               # Clipped FEM, 3-level mesh conv, 3 observables & local cert
│   ├── 10_v3_continuous_bnb/            # d_min ablation, r_sens=0.05 & continuous quadtree BnB
│   ├── 11_v3_emergence_ablation/        # 4 task conditions x 5 seeds & dual-load TPD
│   └── 12_v3_strong_baselines/          # 6 strong nonlinear baselines & v3.0 figure exporter
└── artifacts/
    ├── FREEZE_MANIFEST_v3.json          # SHA-256 manifest of 27 v3.0 frozen files
    ├── FREEZE_MANIFEST.json             # SHA-256 manifest of 28 v2.0 frozen files
    ├── figures_v3/                      # v3.0 main figures fig1_v3..fig5_v3 (PDF + 300 DPI PNG)
    └── figures/                         # v2.0 SI baseline figures fig1..fig5 (PDF + 300 DPI PNG)
```

---

## Reproduction Guide

### Tier 1: Zero-Dependency Exact Rational Verification (Seconds)
Requires **only Python 3.10+ standard library** (`fractions.Fraction`, `hashlib`, `json`) — zero third-party packages:

```bash
# Audit v3.0 frozen suite (Run09-Run12 + 27 SHA-256 checksums)
python verify_all_v3.py

# Audit v2.0 historical baseline suite (Run01-Run08 + 28 SHA-256 checksums)
python verify_all.py
```

### Tier 2: Full Numerical Recomputation (3D FEM, Optimization & Figures)
```bash
pip install -r requirements.txt

# v3.0 studies (Run09-Run12) & v3.0 publication figures
python runs/09_v3_fem_physics/study_run09.py
python runs/10_v3_continuous_bnb/study_run10.py
python runs/11_v3_emergence_ablation/study_run11.py
python runs/12_v3_strong_baselines/study_run12.py
python runs/12_v3_strong_baselines/export_v3_assets.py

# Re-run both zero-dependency exact verification suites
python verify_all_v3.py
python verify_all.py
```
