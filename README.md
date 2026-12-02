# P59: CGR-TopoDesign — Physical Saturation Limits & Prior-Free Bionic Emergence in Tactile Sensor Arrays

[![Exact Verification](https://img.shields.io/badge/Exact%20Verification-8%2F8%20Suites%20%2B%2028%20SHA--256%20PASS-2E7D6F)](#tier-1-zero-dependency-exact-rational-verification-seconds)
[![Zero-Dep Verifier](https://img.shields.io/badge/Verifier%20Deps-Pure%20Python%20stdlib%20(fractions.Fraction)-2F5597)](#tier-1-zero-dependency-exact-rational-verification-seconds)
[![License: MIT](https://img.shields.io/badge/License-MIT-7A8B99)](LICENSE)

> **Exact rational certification, 3D continuum elasticity validation, and counterexample-guided topology–threshold co-design (`CGR-TopoDesign`) for saturating tactile sensor arrays.**

---

## Core Scientific Contributions

1. **Decoder-Independent Physical Sensing Limits under Saturation & Mechanical Low-Pass Filtering (`Run01`–`Run03`)**
   - Establishes exact rational minimax force-error bounds ($R^*_{\mathrm{force}}$) and branch-tree Farkas infeasibility certificates (`diff == Fraction(0)` across all 6 T01 benchmarks), including the mid-range heterogeneous trade-off (`MID-NEG H-S`) and sparse-sector two-point discrimination (TPD) degeneracy counterexamples (`16` exact rational counterexamples inside $[-1, 1]^2$).
   - Proves rigorous kernel-perturbation error propagation ($\delta_{\mathrm{eff}} = \delta + F_{\max}\varepsilon_K / T_{\min}$), validated with strict margin across 5 thickness regimes ($H/\mathrm{pitch} \in \{1/4, 1/2, 1, 3/2, 2\}$) in 3D linear elasticity (`scikit-fem`, force-balance residual $\le 4.44 \times 10^{-15}$).

2. **Breakdown of Linear No-Saturation Fisher/CRLB Optimality (`Run04`)**
   - Under strict three-same constraints ($N=6$, aperture $[-1,1]^2$, exact threshold budget $\sum_{i=1}^6 T_i = 6$), the linear Fisher D-optimal baseline (`B1-Dopt`, core $\log\det = +1.5431$) clusters sensors into a uniform-threshold ring and suffers **complete simultaneous saturation** ($\|y(c_A) - y(c_B)\|_\infty = 0 \le 1/25$, `COLLISION`) already at $F = 5/2$ and $F = 5$, whereas heterogeneous `BIO-H` remains strictly `SEPARATED`.

3. **Counterexample-Guided Topology & Threshold Co-Design (`CGR-TopoDesign`, `Run05`)**
   - Jointly optimizes continuous sensor coordinates and simplex-constrained thresholds against an active adversarial saturation-collision cutting-plane oracle, followed by exact `Fraction` rationalization (`sum(T_i) == 6`).
   - Eliminates `48/48` analytical hard-saturation cuts (`0.0%` collision rate vs `35.5%` for `B1-Dopt` and `13.1%` for `BIO-H`) and generalizes to 3D `scikit-fem` thin-layer elasticity ($H/\mathrm{pitch} = 1/2$) with **`1.3%`** collision rate (4.5× lower than `BIO-H`, 24× lower than `UG-U`) and **`100.0%`** TPD resolution.

4. **Generalization to Smooth Soft Saturation, Hertzian Contact Area & Single-Channel Faults (`Run06`–`Run07`)**
   - **Smooth Soft Saturation (`Run06`)**: Derives exact rational secant/capped-tangent piecewise-linear envelopes for $\psi(u) = \frac{u}{1+u}$ with zero transcendental approximation ($\varepsilon_{\mathrm{env}} = 2/45 \to 1/72$ upon knot refinement). Across $F \in \{5, 10, 20, 30, 60\}$, `B1-Dopt` collapses to `21.5%` overall (`94.7%` at $F=60$), while `CGR-TopoDesign` maintains **`0.0%` (`0/940`)** soft-saturation collisions.
   - **Hertzian Indentation & $k=1$ Fault Tolerance (`Run07`)**: Introduces an exact 9-point rational Hertz disk quadrature matching $\sum w = 1$, exact CoP, and exact 2D Hertz second radial moment $\mathbb{E}[r^2] = \frac{2}{5}a^2$. Exposes cross-scale *"large-area light press vs. small-area heavy press"* ghost collisions (`UG-U = 0`, `B1-Dopt = 0`) that `BIO-H` and `CGR-TopoDesign` strictly separate, validated in 3D FEM ($H/\mathrm{pitch} = 1/2$, `CGR = 0.4%` at $a=3/5$). Under worst-case $k=1$ dropout ($y_j \equiv 0$) or stuck-at-saturation ($y_j \equiv 1$), `BIO-H`'s single high-threshold channel fails catastrophically (`13.1% -> 37.2%`), whereas `CGR-TopoDesign`'s dual high-threshold redundancy caps worst-case $k=1$ collisions at **`4.6%`** and keeps $F=5$ strictly separated (`0.4048`) under all 6 single-channel faults.

5. **Large-Scale ($N=16, 36$) Prior-Free Spontaneous Emergence of Bionic Architecture (`Run08`)**
   - Initialized purely from uniform square grids ($4\times 4$, $6\times 6$) and uniform thresholds ($T_i = 1$) with **zero geometric or threshold prior**, scalable `CGR-TopoDesign` spontaneously evolves both hallmark features of human fingertip mechanoreceptors:
     - **Foveal spatial density gradient**: $\rho_{\mathrm{core}}/\rho_{\mathrm{periph}} = \mathbf{6.82}$ (`CGR-16`) and $\mathbf{2.92}$ (`CGR-36`, 5.7× higher than initial `UG-36`'s `0.51`);
     - **Bimodal SA1/RA1 threshold differentiation**: high-threshold wide-range channels ($T_i > 1.2$, Merkel SA1-like) co-evolving with low-threshold high-gradient channels ($T_i < 0.8$, Meissner RA1-like), reaching dynamic range $T_{\max}/T_{\min} = \mathbf{4.64}$ (`51/11`) with **`0.0%`** nominal & **`0.0%`** $k=1$ fault collision and **`100.0%`** TPD resolution on `CGR-36`.

---

## Key Visual Results

### 1. Exact T01 Minimax Risk & Hard-Saturation Breakdown of Linear Fisher Optimality
![Fig 1: T01 Minimax and B1-Dopt Breakdown](artifacts/figures/fig1_t01_minimax_and_b1_breakdown.png)

### 2. Smooth Soft Saturation, Hertzian Finite-Area 3D FEM & $k=1$ Fault Tolerance
![Fig 4: Soft Saturation, Hertzian 3D FEM, and k=1 Fault Tolerance](artifacts/figures/fig4_v2_soft_sat_hertz_fault.png)

### 3. Large-Scale ($N=16, 36$) Prior-Free Spontaneous Bionic Emergence
![Fig 5: Large-Scale N=16 and N=36 Prior-Free Bionic Emergence](artifacts/figures/fig5_v2_scale_emergence_n16_n36.png)

---

## Quantitative Benchmark Summary

### Three-Same $N=6$ Benchmark ($[-1, 1]^2$, exact $\sum_{i=1}^6 T_i = 6$)
| Configuration | Analytical Hard-Sat Col. | 3D FEM ($H/p=1/2$) Col. | 3D FEM ($H/p=1/2$) TPD | Soft-Sat Col. ($F \le 60$) | Worst $k=1$ Fault Col. | $F=5$ $k=1$ Witness $\ell_\infty$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `UG-U` (Uniform Grid, $T=1$) | `2.1%` | `30.9%` | `25.0%` | `0.2%` (`F=60: COL`) | `5.7%` | `0.0000` (`COL`) |
| `B1-Dopt` (Linear Fisher, $T=1$) | `35.5%` | `6.2%` | `100.0%` | `21.5%` (`F=60: 94.7%`) | `36.2%` | `0.0000` (`COL`) |
| `BIO-H` (Bionic Heterogeneous) | `13.1%` | `5.8%` | `100.0%` | `8.5%` (`F=60: 42.6%`) | `37.2%` | `0.0000` (`COL`, ch 1) |
| **`CGR-TopoDesign`** | **`0.0%`** | **`1.3%`** | **`100.0%`** | **`0.0%`** (`0/940`) | **`4.6%`** | **`0.4048` (`SEP`, all 6 ch)** |

### Large-Scale Zero-Prior Emergence ($N=16, 36$, exact $\sum_{i=1}^N T_i = N$)
| Scale & Configuration | Hard-Sat Col. | Worst $k=1$ Col. | TPD Resolution | Worst $k=1$ TPD | $F=5$ Witness $\ell_\infty$ | $\rho_{\mathrm{core}}/\rho_{\mathrm{periph}}$ | SA1 ($T>1.2$) / RA1 ($T<0.8$) | $T_{\max}/T_{\min}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `UG-16` ($4\times 4$, $T=1$) | `2.1%` | `4.3%` | `83.3%` | `79.2%` | `0.000` (`COL`) | `1.36` | `0 / 0` | `1.00` |
| `B1-Dopt-16` (Fisher, $T=1$) | `35.5%` | `35.5%` | `87.5%` | `87.5%` | `0.000` (`COL`) | `0.00` | `0 / 0` | `1.00` |
| **`CGR-16` (Zero Prior)** | **`0.0%`** | **`1.4%`** | **`100.0%`** | **`95.8%`** | **`0.217` (`SEP`)** | **`6.82`** (`10/16`) | **`3 / 3`** | **`2.27`** (`152/67`) |
| `UG-36` ($6\times 6$, $T=1$) | `2.1%` | `2.1%` | `100.0%` | `100.0%` | `0.000` (`COL`) | `0.51` | `0 / 0` | `1.00` |
| `B1-Dopt-36` (Fisher, $T=1$) | `35.5%` | `35.5%` | `87.5%` | `87.5%` | `0.000` (`COL`) | `0.00` | `0 / 0` | `1.00` |
| **`CGR-36` (Zero Prior)** | **`0.0%`** | **`0.0%`** | **`100.0%`** | **`100.0%`** | **`0.510` (`SEP`)** | **`2.92`** (`15/36`) | **`4 / 13`** | **`4.64`** (`51/11`) |

---

## Repository Structure

```text
.
├── verify_all.py                        # One-click zero-dependency verifier (8 suites + 28 SHA-256)
├── requirements.txt                     # Minimal dependencies for Tier 2 recomputation
├── LICENSE                              # MIT License
├── src/                                 # Core library (elastic FEM kernel, baselines, exact certifiers)
│   ├── schemas.py                       # Pure-stdlib rational certificate schemas
│   ├── verify_cert.py                   # Pure-stdlib Farkas branch-tree & minimax verifier
│   ├── spatial_topology.py              # Pure-stdlib exact CoP & 2D spatial collision utilities
│   ├── collision_cert.py                # LP interior-margin collision & Phase-I dual hook
│   ├── elastic_kernel.py                # 3D Hex1 scikit-fem linear elasticity & Boussinesq/Gaussian kernels
│   └── baselines.py                     # Frozen 2x2 factorial layouts & Fisher D-optimal B1-Dopt
├── theory/                              # Frozen theoretical specifications (T01-T03, THEORY_FREEZE_v1.0)
├── runs/
│   ├── 01_t01_regression/               # T01 6-case minimax & Farkas verification
│   ├── 02_t02_spatial/                  # T02 high-load separation, corner trade-off & T-R2 bound
│   ├── 03_t03_tpd/                      # T03 TPD benchmarks & 16 sparse-sector counterexamples
│   ├── 04_ablation_and_baselines/       # B1-Dopt breakdown & 5-level 3D FEM H/pitch sweep
│   ├── 05_cgr_topodesign/               # N=6 CGR-TopoDesign co-design & fig1..fig3 exporter
│   ├── 06_soft_saturation/              # Smooth soft-saturation psi(u)=u/(1+u) rational envelope
│   ├── 07_hertz_and_fault/              # 9-pt Hertzian contact (analytic + 3D FEM) & k=1 fault audit
│   └── 08_scale_bio_emergence/          # N=16, 36 zero-prior bionic emergence & fig4..fig5 exporter
└── artifacts/
    ├── FREEZE_MANIFEST.json             # SHA-256 manifest of all 28 frozen files (Run01-Run08 + figs)
    └── figures/                         # Publication figures fig1..fig5 (PDF + 300 DPI PNG)
```

---

## Reproduction Guide

### Tier 1: Zero-Dependency Exact Rational Verification (Seconds)
Requires **only Python 3.10+ standard library** (`fractions.Fraction`, `hashlib`, `json`) — no NumPy, SciPy, or FEM packages needed:

```bash
python verify_all.py
```

This executes all 8 exact rational verifier scripts (`Run01`–`Run08`) in isolated subprocesses and verifies all 28 SHA-256 checksums listed in `artifacts/FREEZE_MANIFEST.json`.

### Tier 2: Full Numerical Recomputation (3D FEM, Optimization & Figures)
Install minimal scientific dependencies:

```bash
pip install -r requirements.txt
```

Then recompute any or all study pipelines from scratch:

```bash
python runs/01_t01_regression/study_t01.py
python runs/04_ablation_and_baselines/study_run04.py
python runs/05_cgr_topodesign/study_run05.py
python runs/06_soft_saturation/study_run06.py
python runs/07_hertz_and_fault/study_run07.py
python runs/08_scale_bio_emergence/study_run08.py

# Re-export publication figures (PDF + 300 DPI PNG) & update SHA-256 manifest
python runs/05_cgr_topodesign/export_paper_assets.py
python runs/08_scale_bio_emergence/export_v2_assets.py

# Re-run zero-dependency exact verification suite
python verify_all.py
```
