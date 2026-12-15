# Verified Quantitative Data Master (P59 v4.2: Core Run13–Run15 + Supporting Run09–Run11)

> **Integrity Guarantee**: Every value below is extracted verbatim from frozen JSON outputs verified by `python verify_all.py` (**6/6 suites PASS, 48/48 SHA-256 PASS** in `artifacts/FREEZE_MANIFEST_v4.2.json`). **Terminology Rule (`P1-01`, `P1-05`)**: `CertifiedSepRate` is a lower bound on the identifiable fraction over `covered_task_intersecting_leaf_volume` (ordered symmetric total vol `256`, unordered `144`), `1 - CertifiedSepRate` is an upper bound on the uncertified/potentially colliding fraction (uncertified != separated), and `Collision-Witnessed Leaf Fraction` (`ColLeaf`) reports only the volume fraction of leaves containing a collision witness (NOT a lower bound on true collision measure).

---

## 0. v4.2 Verified Quantitative Results (`Run13`–`Run15`)

### 0.1 Run13 — Joint $(F, c) \in [1, 5] \times [-1, 1]^2$ ALM Co-Design & Full $O(N)$ 6D BnB Replay
Source: `runs/13_v4_joint_fc_cert/run13_results.json` & `run13_verify_report.txt` ($d_{\min}=1/4$, $r_{\mathrm{sens}}=1/20$, ordered symmetric vol `256 == 256`, unordered `144 == 144`, $O(N)$ full split-tree disjointness with zero truncation; TPD strictly superpose-then-clip).

| Model | 6D BnB Hard (`Cert` / `Unres` / `ColLeaf`) | Full Tree Replay (`Leaves`, `Splits`) | Joint Grid Fault (`d_(1)` / `d_(2)` / `d_(3)`) | Exact TPD (`F=0.5 / 1.0`) | Exact Witness Resolution (`> 0.04`) |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `CGR-16-v3` | `58.0% / 40.1% / 1.9%` | — | `0.4% / 7.3% / 30.1%` | `3/4` (`75.0%`) / `7/9` (`77.8%`) | `J16`: `0.00000` (FAIL) |
| **`CGR-16-v4`** | **`70.3% / 29.7% / 0.1%`** | **`4,754` leaves, `4,718` splits** | **`0.0% / 0.8% / 5.7%`** | **`31/36` (`86.1%`) / `23/36` (`63.9%`)** | **`J16`: `0.48101` (RESOLVED)** |
| `CGR-36-v3` | `74.6% / 25.3% / 0.0%` | — | `0.0% / 0.2% / 3.1%` | `2/3` (`66.7%`) / `1` (`100.0%`) | `J36`: `0.01852`, `J36-F`: `0.03131` (FAIL) |
| **`CGR-36-v4`** | **`75.1% / 24.9% / 0.0%`** | **`4,218` leaves, `4,182` splits** | **`0.0% / 0.1% / 0.5%`** | **`2/3` (`66.7%`) / `35/36` (`97.2%`)** | **`J36`: `0.13935`, `J36-F`: `0.15764` (RESOLVED)** |

- **TPD Implementation Note**: Pre-v4.2 historical studies (`Run03`, `Run08`, `Run10`, `Run11`, `Run12`) were audited prior to pruning and confirmed to have used mechanical linear superposition before clipping (`superpose-then-clip`). All v4.2 studies (`Run13`–`Run14`) enforce this via `src/p59_core/forward_model.py` (`observe_two_point` / `observe_two_point_exact`).

### 0.2 Run14 — Equal-NFE 5-Seed Showdown (`opt_nfe <= 80,000`), `Off-Center-Hotspot` Paired Test & Gain-Noise Audit
Source: `runs/14_v4_fair_baselines_and_noise/run14_results.json` & `run14_verify_report.txt` (5 seeds `1401..1405`, hard pre-eval cap `5,000 <= opt_nfe <= 80,000` verified per seed).

#### Uniform Joint $(F, c)$ Equal-NFE Matrix
| Method | `opt_nfe` Mean (`Max`) | 6D BnB `CertifiedSepRate` | `ColLeaf` (`Collision-Witnessed Leaf Frac.`) | TPD (`F_tot = 1.0`, superpose-then-clip) |
| :--- | :---: | :---: | :---: | :---: |
| **`CGR-16-v4`** | `79,995` (`79,995`) | `73.01% ± 0.92%` | `0.08%` | **`85.56%`** |
| `Direct-Maximin` | `79,992` (`79,992`) | `75.67% ± 0.79%` | `0.02%` | `69.44%` |
| `Sat-Aware-Dopt` | `79,992` (`79,992`) | `69.74% ± 2.40%` | `0.43%` | `80.00%` |
| `Robust-Eopt` | `79,992` (`79,992`) | `64.10% ± 2.52%` | `1.34%` | `88.33%` |
| `Grid+Opt-T` | `62,474` (`79,992`) | **`77.37% ± 0.32%`** | **`0.00%`** | `63.33%` |
| `Opt-X+Uniform-T` | `35,213` (`60,768`) | `67.52% ± 0.06%` | `0.72%` | `88.89%` |
| `Diff-Evolution` (equal NFE) | `79,992` (`79,992`) | `68.44% ± 3.52%` | `0.57%` | `78.89%` |

#### Paired 2×2 Factorial `Off-Center-Hotspot` $(0.4, 0.3)$ Study (`P0-03`, 5 shared seeds, matched cap `opt_nfe <= 80,000`)
| 2×2 Factorial Arm | `opt_nfe_max` | $\rho_{\mathrm{hot}}$ | Hotspot Margin | Hotspot TPD (`F=0.5 / 1.0`) | Global `CertifiedSepRate` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Grid+Uniform-T` (fixed baseline) | `0` | `0.35` | `+0.1371` | `43.33% / 66.67%` | `68.50%` |
| `Opt-X+Uniform-T` | `79,964` | `0.35` | `+0.1369` | `40.00% / 66.67%` | `68.45%` |
| `Grid+Opt-T` | `79,964` | `0.35` | `+0.2382` | `54.67% / 65.33%` | `72.67%` |
| **`Opt-X+Opt-T (CGR-16-v4.2)`** | `79,964` | **`0.69`** | **`+0.2420`** | `50.67% / 65.33%` | **`73.61%`** |

- **Per-Seed Paired Differences (`Opt-X+Opt-T` minus `Grid+Opt-T`)**: `rho_hot = +0.3347 ± 0.3217` (3/5 positive), `HotMargin = +0.0038 ± 0.0137` (2/5 positive), `HotTPD(0.5) = -4.00% ± 13.06%`, `HotTPD(1.0) = 0.00% ± 2.11%`, `Cert = +0.94% ± 1.58%` (4/5 positive). Hotspot clustering is classified honestly as **layout adaptation**; `Opt-X`'s primary verified empirical benefit is **uniform-task Pareto-frontier expansion (`F=1.0` TPD `+22.2 pp` over `Grid+Opt-T`)**.
- **Gain-Noise Excess-Margin Witness** ($\delta_i(T_i) = 0.01 + 0.01/T_i$, sorted by $e_i = |y_i(p) - y_i(q)| - 2\delta_i(T_i)$): `UG-16 e_(1) = -0.040000 <= 0` (COL) vs. **`CGR-16-v4 e_(1) = +0.229918 > 0`** (`e_(2) = +0.229918`, `e_(3) = +0.176763`; `verify_run14.py` PASS).

### 0.3 Run15 — Small-Strain 5-Level 3D FEM Convergence (`max |eps_zz| = 0.0279 <= 0.05`) & Per-Channel Correlation Audit
Source: `runs/15_v4_fem_audit_and_hertz/run15_results.json` & `run15_verify_report.txt` ($H/\mathrm{pitch}=0.5$, $a_{\mathrm{reg}}=0.30$, $F_{\mathrm{ref}}=0.05\,\mathrm{N}$, $E=10^5\,\mathrm{Pa}$; linear-homogeneity normalized kernel invariance `max_diff = 1.998e-15 < 1e-12`).

| Mesh | DOFs | Solver (`t`) | Max $|\varepsilon_{zz}|$ | Rel. Diff vs L5 (`u_z / eps / sig`) | `CGR` Node RMS vs L5 | `CGR` vs `UG-U` Conf. |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| `L1_8x8x2` | `729` | Direct LU (`0.40s`) | `0.0121` | `47.13% / 47.25% / 38.92%` | `0.0399` | `13.60% < 40.79%` |
| `L2_12x12x3` | `2,028` | Direct LU (`3.04s`) | `0.0181` | `23.37% / 20.52% / 45.79%` | `0.0219` | `17.11% < 40.79%` |
| `L3_16x16x4` | `4,335` | Direct LU (`8.23s`) | `0.0230` | `10.59% / 4.12% / 36.27%` | `0.0138` | `23.68% < 53.07%` |
| `L4_24x24x6` | `13,125` | Jacobi-CG (`40.27s`) | `0.0278` | **`0.38% / 1.92%`** / `7.55%` | **`0.0063`** | **`23.68% < 53.07%`** |
| `L5_28x28x7` | `20,184` | Jacobi-CG (`57.19s`) | **`0.0279`** | `0.00% / 0.00% / 0.00%` | `0.0000` | **`23.68% < 53.07%`** |

- **64-pt Polar Gauss-Legendre vs 9-pt Rational Hertzian Numerical Comparison (`CGR-TopoDesign`, tested radii only)**:
  - $a = 1/5$: `max |K_64 - K_9| = 2.2e-5`, `margin_impact = 4.1e-5`; $a = 2/5$: `3.07e-4` / `6.55e-4`; $a = 3/5$: `1.246e-3` / `3.049e-3`.
- **Per-Channel Quantitative Correlation Audit (`1/T_i` vs. Clamped Interval Width, `P1-04`, correlation != causation)**:
  - `CGR-TopoDesign` (6 ch): **Pearson $r = 0.8990$ ($p = 0.0148$), Spearman $\rho = 0.9429$**
  - `All 4 Layouts Pooled` (24 ch): **Pearson $r = 0.6733$ ($p = 0.0003$), Spearman $\rho = 0.6920$**

---

## 1. Run09 — 3D FEM Mesh Convergence, 3 Observables & Clamped-Contraction Local Cert
Source: `runs/09_v3_fem_physics/run09_results.json` (`y = clip(F*K/T, 0, 1)`, regularized $a_{\mathrm{reg}}=0.30$).

### 1.1 3-Level Mesh Convergence at $H/\mathrm{pitch} = 0.5$
| Mesh | Shape | DOFs | Force Balance $\mathrm{rel\_err}_z$ | `UG-U` Col. | `BIO-H` Col. | `B1-Dopt` Col. | `CGR-TopoDesign` Col. | `CGR` TPD |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Coarse` | `8×8×2` | `729` | `1.11e-15` | `12.7%` | `0.0%` | `0.0%` | `0.0%` | `95.8%` |
| `Medium` | `12×12×3` | `2028` | `8.22e-15` | `22.0%` | `2.7%` | `1.3%` | `3.3%` | `83.3%` |
| `Fine` | `16×16×4` | `4335` | `4.44e-15` | `30.0%` | `8.7%` | `3.3%` | `2.4%` | `87.5%` |
- Kernel max diff vs. Fine: `Coarse = 0.18497` → `Medium = 0.13691`.
- Clipped Fine FEM Hertzian witnesses (all readouts & diffs $\in [0, 1]$):
  - `W1`: `UG-U=0.0000 (COL)`, `B1-Dopt=1.0000 (SEP)`, `BIO-H=1.0000 (SEP)`, `CGR-TopoDesign=1.0000 (SEP)`.
  - `W2`: `UG-U=0.0000 (COL)`, `BIO-H=0.0000 (COL)`, `B1-Dopt=0.1722 (SEP)`, `CGR-TopoDesign=0.3218 (SEP)`.

### 1.2 Unified Reference ($H/\mathrm{pitch}=0.25$) 3-Observable Sweep
| $H/\mathrm{pitch}$ | $u_z$ Peak Ratio (`CGR` Col.) | $\varepsilon_{zz}$ Peak Ratio (`CGR` Col.) | $\sigma_{zz}$ Peak Ratio (`CGR` Col.) |
| :---: | :---: | :---: | :---: |
| `1/4` | `1.000` (`10.4%`) | `1.000` (`10.4%`) | `1.000` (`9.8%`) |
| `1/2` | `1.623` (`2.0%`) | `0.844` (`4.0%`) | `0.545` (`3.1%`) |
| `1` | `2.028` (`0.0%`) | `0.468` (`0.0%`) | `0.168` (`0.0%`) |
| `3/2` | `2.114` (`0.0%`) | `0.250` (`0.0%`) | `0.068` (`0.4%`) |
| `2` | `2.124` (`0.0%`) | `0.137` (`0.0%`, 7.3× drop) | `0.036` (`7.8%`, 27.8× drop) |

### 1.3 Clamped-Contraction Local Certificate vs. Vacuous Global Bound (Fine FEM $H/p=0.5$)
| Config | FEM Actually Sep. | Local Clamped Cert. | Old Global ($2\delta_{\mathrm{eff}}$) | Zero-Err Clamped Ch. |
| :--- | :---: | :---: | :---: | :---: |
| `UG-U` | `315/450` (`70.0%`) | **`109/450` (`24.2%`)** | `0/450` (`1.35`) | `0.4%` |
| `BIO-H` | `411/450` (`91.3%`) | **`134/450` (`29.8%`)** | `0/450` (`5.45`) | `2.7%` |
| `B1-Dopt` | `435/450` (`96.7%`) | **`130/450` (`28.9%`)** | `0/450` (`3.61`) | `2.2%` |
| `CGR-TopoDesign` | `439/450` (`97.6%`) | **`43/450` (`9.6%`)** (`6/6` exact `Fraction` witnesses PASS) | `0/450` (`9.89`) | `2.2%` |

---

## 2. Run10 — Manufacturable $d_{\min}$, Finite $r_{\mathrm{sens}}=0.05$ & Fixed-Load Continuous BnB
Source: `runs/10_v3_continuous_bnb/run10_results.json` ($h_{\min} = 1/128$, exact 4D cover volume `17/2`).

### 2.1 $N=16$ Spacing Ablation
| Target $d_{\min}$ | Actual $d_{\min}$ | TPD | $\rho_{\mathrm{core}}/\rho_{\mathrm{periph}}$ | High ($T>1.2$) / Low ($T<0.8$) | BnB Hard $F=5$ | BnB Soft $F=30$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.15` (`3/20`) | `0.2194` | `97.9%` | `1.36` | `3 / 9` | `False` | `True` |
| `0.25` (`1/4`) | `0.2544` | `89.6%` | `0.27` | `2 / 13` | **`True`** | **`True`** |
| `0.35` (`7/20`) | `0.3540` | `100.0%` | `1.36` | `2 / 10` | **`True`** | **`True`** |

### 2.2 Certified Continuous-Domain Models ($d_{\min}=0.25$, $r_{\mathrm{sens}}=0.05$)
| Model | Actual $d_{\min}$ | TPD | Fixed-Load BnB Hard ($F\in\{1,2.5,5\}$) | Fixed-Load BnB Soft ($F\in\{5,10,20,30\}$) | 1,412,040-Pair Grid Col. | Pure-`Fraction` Replay |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`CGR-16-v3`** | `0.2544` (`min_d2=0.06472`) | `89.6%` | **`0.0%`** (`F=5`: 616 leaves, 364 SEP + 252 OUT) | **`0.0%`** (`F=30`: 847 leaves, 487 SEP + 360 OUT) | **`0` Hard / `0` Soft** | **`PASS` (`vol4=17/2`)** |
| **`CGR-36-v3`** | `0.2545` (`min_d2=0.06479`) | **`100.0%`** | **`0.0%`** (`F=5`: 433 leaves, 254 SEP + 179 OUT) | **`0.0%`** (`F=30`: 634 leaves, 373 SEP + 261 OUT) | **`0` Hard / `0` Soft** | **`PASS` (`vol4=17/2`)** |

---

## 3. Run11 — Deprioritized 4-Condition × 5-Seed Task-Distribution Ablation ($d_{\min}=0.25, r_{\mathrm{sens}}=0.05$)
Source: `runs/11_v3_emergence_ablation/run11_results.json` (`mean ± std` across 5 independent random seeds).

| Scale | Condition | $\rho_{\mathrm{core}}/\rho_{\mathrm{periph}}$ | Hotspot $(0.4,0.3)$ Ratio | $T_{\max}/T_{\min}$ | Hard $F=5$ BnB Uncert. | Soft $F=30$ BnB Uncert. | TPD ($F_{\mathrm{tot}}=0.5$) | TPD ($F_{\mathrm{tot}}=1.0$) |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `N=16` | **`Uniform-Task`** | `1.46 ± 0.20` | `0.58 ± 0.00` | `2.06 ± 0.45` | `0.1%` | `0.0%` | `66.7%` | `100.0%` |
| `N=16` | `Center-Weighted` | `1.28 ± 0.17` | `0.94 ± 0.00` | `5.94 ± 0.42` | `13.3%` | `0.0%` | `65.6%` | `84.8%` |
| `N=16` | `Off-Center-Hotspot` | `0.52 ± 0.12` | **`1.46 ± 0.20`** | `6.20 ± 0.53` | `8.4%` | `0.4%` | `63.7%` | `78.1%` |
| `N=16` | `Linear-No-Sat` | `7.69 ± 1.07` | `2.12 ± 0.53` | `2.42 ± 0.16` | **`44.7%`** | `0.5%` | `78.5%` | `97.0%` |
| `N=36` | **`Uniform-Task`** | `1.35 ± 0.39` | `0.60 ± 0.07` | `5.14 ± 1.85` | **`0.0%`** | **`0.0%`** | `66.7%` | `100.0%` |
| `N=36` | `Center-Weighted` | `1.29 ± 0.20` | `0.79 ± 0.16` | `7.33 ± 2.15` | `1.4%` | `0.0%` | `68.9%` | `94.4%` |
| `N=36` | `Off-Center-Hotspot` | `0.51 ± 0.09` | **`1.23 ± 0.32`** | `7.38 ± 1.71` | `0.2%` | `0.0%` | `70.7%` | `86.7%` |
| `N=36` | `Linear-No-Sat` | `2.05 ± 0.00` | `1.10 ± 0.09` | `1.55 ± 0.04` | **`49.0%`** | `0.0%` | `66.7%` | `97.0%` |
