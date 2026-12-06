# Verified Quantitative Data Master (v3.0 Run09–Run12 + v2.0 Run01–Run08 Reference)

> **Integrity Guarantee**: Every value below is extracted verbatim from frozen JSON outputs verified by `python verify_all_v3.py` (**4/4 suites PASS, 27/27 SHA-256 PASS**) and `python verify_all.py` (**8/8 suites PASS, 28/28 SHA-256 PASS**). Both exact rational fractions (`fractions.Fraction`) and 3–4 decimal approximations are provided.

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

| Scale | Condition | $\rho_{\mathrm{core}}/\rho_{\mathrm{periph}}$ | Hotspot $(0.4,0.3)$ Ratio | $T_{\max}/T_{\min}$ | Hard $F=5$ BnB Col. | Soft $F=30$ BnB Col. | TPD ($F_{\mathrm{tot}}=0.5$) | TPD ($F_{\mathrm{tot}}=1.0$) |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `N=16` | **`Uniform-Task`** | `1.46 ± 0.20` | `0.58 ± 0.00` | `2.06 ± 0.45` | `0.1%` | `0.0%` | `66.7%` | `100.0%` |
| `N=16` | `Center-Weighted` | `1.28 ± 0.17` | `0.94 ± 0.00` | `5.94 ± 0.42` | `13.3%` | `0.0%` | `65.6%` | `84.8%` |
| `N=16` | `Off-Center-Hotspot` | `0.52 ± 0.12` | **`1.46 ± 0.20`** | `6.20 ± 0.53` | `8.4%` | `0.4%` | `63.7%` | `78.1%` |
| `N=16` | `Linear-No-Sat` | `7.69 ± 1.07` | `2.12 ± 0.53` | `2.42 ± 0.16` | **`44.7%`** | `0.5%` | `78.5%` | `97.0%` |
| `N=36` | **`Uniform-Task`** | `1.35 ± 0.39` | `0.60 ± 0.07` | `5.14 ± 1.85` | **`0.0%`** | **`0.0%`** | `66.7%` | `100.0%` |
| `N=36` | `Center-Weighted` | `1.29 ± 0.20` | `0.79 ± 0.16` | `7.33 ± 2.15` | `1.4%` | `0.0%` | `68.9%` | `94.4%` |
| `N=36` | `Off-Center-Hotspot` | `0.51 ± 0.09` | **`1.23 ± 0.32`** | `7.38 ± 1.71` | `0.2%` | `0.0%` | `70.7%` | `86.7%` |
| `N=36` | `Linear-No-Sat` | `2.05 ± 0.00` | `1.10 ± 0.09` | `1.55 ± 0.04` | **`49.0%`** | `0.0%` | `66.7%` | `97.0%` |

---

## 4. Run12 — 6 Strong Nonlinear Baselines vs. `CGR-16-v3` ($N=16$, $d_{\min}=0.25$, $r_{\mathrm{sens}}=0.05$)
Source: `runs/12_v3_strong_baselines/run12_results.json`.

| Method | Actual $d_{\min}$ | BnB Hard Col. | BnB Soft Col. | Worst Hard Margin | TPD ($F_{\mathrm{tot}}=0.5$) | TPD ($F_{\mathrm{tot}}=1.0$) | Fixed-Ch $k=1$ Col. | Wall Time |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`CGR-16-v3`** | `0.2544` | **`0.00%` (CERT)** | **`0.00%` (CERT)** | `0.0703` (`SEP`) | **`75.0%`** | **`77.8%`** | `3.16%` | `9.80s` |
| `Sat-Aware-Dopt` | `0.2560` | `0.00%` (CERT) | `0.00%` (CERT) | `0.1362` (`SEP`) | `55.6%` | `66.7%` | `0.10%` | `3.28s` |
| `Robust-Eopt` | `0.6667` | **`81.43%` (FAIL)** | `0.00%` (CERT) | `0.0000` (`COL`) | `55.6%` | `88.9%` | `2.40%` | `0.01s` |
| `Direct-Maximin` | `0.2579` | `0.00%` (CERT) | `0.00%` (CERT) | `0.1688` (`SEP`) | `83.3%` | `66.7%` | `0.09%` | `2.70s` |
| `Grid+Opt-T` | `0.6667` | `0.00%` (CERT) | `0.00%` (CERT) | `0.1780` (`SEP`) | `88.9%` | `66.7%` | `0.00%` | `0.01s` |
| `Opt-X+Uniform-T` | `0.5754` | **`76.77%` (FAIL)** | `0.00%` (CERT) | `0.0000` (`COL`) | `66.7%` | `100.0%` | `2.05%` | `0.10s` |
| `Diff-Evolution` | `0.2548` | **`60.21%` (FAIL)** | **`55.36%` (FAIL)** | `0.0031` (`COL`) | `91.7%` | `83.3%` | `3.08%` | `0.84s` |

---

## 5. Historical v2.0 Frozen Baseline Quick-Reference (`Run01`–`Run08`)
- **Run01 (T01 Minimax, `diff == 0`)**: `FULL_UU = 39/25` (`1.5600`, COL), `FULL_HS = 39/200` (`0.1950`, SEP), `ZERO_NOISE_UU = 3/2` (`1.5000`, COL), `LOW_HS = 3/200` (`0.0150`, SEP), `MID_NEG_UU = 3/50` (`0.0600`, SEP), `MID_NEG_HS = 39/200` (`0.1950`, SEP trade-off).
- **Run02–03 (Spatial & TPD)**: T-R1.1 $F=5$ (`UG-U=0`, `BIO-H=23/148 ≈ 0.1554`); corner negative (`UG-6=4/17 ≈ 0.2353` vs `BIO-6=20/149 ≈ 0.1342`); T-R2 $\delta_{\mathrm{eff}}=13/150$; Run03 sparse-sector TPD counterexample (`BIO-H-orig=100/10089 ≈ 0.0099 <= 1/25 < UG-U=50/783 ≈ 0.0639`).
- **Run04–05 ($N=6$ `CGR-TopoDesign`)**: `B1-Dopt` Fisher `+1.5431` collapses to `0` at $F=5/2, 5$; `CGR-TopoDesign` clears `48/48` cuts (`0.0%` ana col, `F=5 linf = 97674557/241183307 ≈ 0.4050`, `1.3%` 3D FEM $H/p=1/2$ col, `100%` FEM TPD).
- **Run06–07 (Soft Sat, Hertz & $k=1$ Fault)**: Soft-sat rational envelope $\varepsilon_{\mathrm{env}} = 2/45 \to 1/72$ (`CGR=0.0%` vs `B1-Dopt=94.7%` at $F=60$); 9-pt Hertz quadrature ($\mathbb{E}[r^2]=2/5\,a^2$); $k=1$ fixed-channel fault (`BIO-H` `13.1% -> 37.2%` on ch 1 vs `CGR` `0.0% -> 4.6%`, `F=5 k=1 = 17/42 ≈ 0.4048` SEP across all 6 ch).
- **Run08 (Unconstrained $N=16, 36$)**: `CGR-16` (`0.0%` col, `1.4%` $k=1$, `100%` TPD, $\rho=6.82$, `dyn=152/67 ≈ 2.27`); `CGR-36` (`0.0%` col, `0.0%` $k=1$, `100%` TPD, $\rho=2.92$, `dyn=51/11 ≈ 4.64`).
