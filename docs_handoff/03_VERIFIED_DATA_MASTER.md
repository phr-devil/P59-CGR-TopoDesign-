# Verified Quantitative Data Master (Run01–Run08, P59 v2.0)

> **Integrity Guarantee**: Every number in this document is extracted verbatim from the frozen JSON outputs audited by `python verify_all.py` (**8/8 exact rational verifiers PASS, 28/28 SHA-256 PASS**). Collaborators and AI writing assistants should cite directly from these tables without opening raw JSON files. Both exact rational fractions (`fractions.Fraction`) and 3–4 decimal approximations are provided.

---

## 1. Run01 — T01 Exact Minimax Force Estimation (6 Benchmarks)
Source: `runs/01_t01_regression/t01_results.json` ($N=4$, $B=4$, $K_i = 1/3$, $\tau_{\mathrm{force}} = 1/2$, `diff == Fraction(0)` across all 6 cases).

| Case ID | Profile | Load Range $[F_{\min}, F_{\max}]$ | Noise $\delta$ | Exact $R^*_{\mathrm{force}}$ | Approx. $R^*_{\mathrm{force}}$ | Witness $(F_1^*, F_2^*)$ | Status vs. $\tau=1/2$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `T01_FULL_UU` | `U-U` (`[1,1,1,1]`) | `[1/4, 6]` | `1/50` (`0.02`) | `39/25` | `1.5600` | `(72/25, 6)` | `COLLISION` (`FAIL`) |
| `T01_FULL_HS` | `H-S` (`[1/4,1/4,1/4,13/4]`) | `[1/4, 6]` | `1/50` (`0.02`) | `39/200` | `0.1950` | `(18/25, 111/100)` | `SEPARATED` (`PASS`) |
| `T01_ZERO_NOISE_UU` | `U-U` | `[1/4, 6]` | `0` | `3/2` | `1.5000` | `(3, 6)` | `COLLISION` (`FAIL`) |
| `T01_LOW_HS` | `H-S` | `[1/4, 7/10]` | `1/50` (`0.02`) | `3/200` | `0.0150` | `(1/4, 7/25)` | `SEPARATED` (`PASS`) |
| `T01_MID_NEG_UU` | `U-U` | `[1, 2]` | `1/50` (`0.02`) | `3/50` | `0.0600` | `(1, 28/25)` | `SEPARATED` (`NEG_PASS`) |
| `T01_MID_NEG_HS` | `H-S` | `[1, 2]` | `1/50` (`0.02`) | `39/200` | `0.1950` | `(1, 139/100)` | `SEPARATED` (`NEG_FAIL` trade-off) |

---

## 2. Run02 & Run03 — Spatial Centroid Separation, Corner Trade-Off, T-R2 & TPD
Sources: `runs/02_t02_spatial/t02_report.json`, `runs/03_t03_tpd/t03_report.json` ($N=6$, $B=6$, $\delta=1/50$, $2\delta=1/25=0.04$).

| Check / Benchmark | Exact Rational Result | Decimal Approx. | Status / Interpretation |
| :--- | :--- | :---: | :--- |
| **T-R1.1** ($F=5$, $c_A=(-3/5,0)$, $c_B=(3/5,0)$, $d^2=36/25$) | `UG-U`: `0`; `BIO-U`: `0`; `BIO-H`: `23/148` (node 1: `125/148` vs `1`) | `0.0000` vs `0.1554` | `UG-U`/`BIO-U` `COLLISION`; `BIO-H` `SEPARATED` |
| **T02 Core Disk** ($\|c\|_2 \le 1/4$) | $\max d^2 = 1/4 < 1$ (49 sampled points) | `0.2500` | All core pairs within separation tolerance |
| **T02 Corner Negative** ($F=1/2$, $c=(7/4, 7/4)$) | `UG-6` node `(1,1)`: `4/17`; `BIO-6` max signal: `20/149` | `0.2353` vs `0.1342` | Peripheral coverage trade-off preserved |
| **T-R2 Kernel Perturbation** ($\varepsilon_K=1/100, F_{\max}=6, T_{\min}=9/10$) | $\delta_{\mathrm{eff}} = 13/150$; $2\delta_{\mathrm{eff}} = 13/75$ | `0.0867` / `0.1733` | Exact perturbation bound check PASS |
| **T03 `T03_UG6_SHORT_COLLIDE`** ($c_1=(-1/5,0), c_2=(1/5,0), F_0=1/2$) | `UG-U` $\ell_\infty = 1/102 \le 1/25$ | `0.0098` | `TPD_COLLISION` |
| **T03 `T03_UG6_WIDE_SEP`** ($c_1=(-3/5,0), c_2=(3/5,0), F_0=1/2$) | `UG-U` node `(0,-1)` diff $= 9/118 > 1/25$ | `0.0763` | `TPD_SEPARATED` |
| **T03 Sparse-Sector TPD Counterexamples** (16 found; top hit: $c_1=(-1,-3/5), c_2=(-3/5,-1), c_0=(-4/5,-4/5)$) | `BIO-H-orig`: `100/10089 <= 1/25` vs `UG-U`: `50/783 > 1/25` | `0.0099` vs `0.0639` | `BIO-H-orig` `TPD_COLLISION`; `UG-U` `TPD_SEPARATED` |

---

## 3. Run04 & Run05 — Linear Fisher Breakdown, 3D FEM Scaling Law & $N=6$ `CGR-TopoDesign`
Sources: `runs/04_ablation_and_baselines/run04_results.json`, `runs/05_cgr_topodesign/run05_cgr_results.json`.

### 3.1 Analytical & 3D FEM ($H/\mathrm{pitch} = 1/2$) Head-to-Head ($N=6$, exact $\sum T_i = 6$)
- **`CGR-TopoDesign` exact rational thresholds** (sum $= 6$): `["21/44", "61/71", "22/45", "35/19", "24/49", "241183307/130879980"]` ($\approx [0.477, 0.859, 0.489, 1.842, 0.490, 1.843]$).
- **`CGR-TopoDesign` cuts cleared**: `48/48` (`min_cut_linf = 106/581 ≈ 0.1824 > 1/25`).

| Configuration | Core Fisher $\log\det$ | Ana. Hard-Sat Col. | Ana. TPD | $F=5/2$ Witness $\ell_\infty$ | $F=5$ Witness $\ell_\infty$ | 3D FEM ($H/p=1/2$) Col. | 3D FEM ($H/p=1/2$) TPD |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `UG-U` | `-2.0001` | `2.1%` (`12/564`) | `41.7%` (`10/24`) | `103/228` (`0.4518`, SEP) | `0` (`0.0000`, COL) | `30.9%` (`139/450`) | `16.7%` (`4/24`) |
| `BIO-H` | `+0.6517` | `13.1%` (`74/564`) | `66.7%` (`16/24`) | `171/296` (`0.5777`, SEP) | `23/148` (`0.1554`, SEP) | `5.8%` (`26/450`) | `100.0%` (`24/24`) |
| `B1-Dopt` | **`+1.5431`** | `35.5%` (`200/564`) | `66.7%` (`16/24`) | **`0` (`0.0000`, COL)** | **`0` (`0.0000`, COL)** | `6.2%` (`28/450`) | `100.0%` (`24/24`) |
| **`CGR-TopoDesign`** | `+0.6059` | **`0.0%` (`0/564`)** | `66.7%` (`16/24`) | `125/378` (`0.3307`, SEP) | **`97674557/241183307` (`0.4050`, SEP)** | **`1.3%` (`6/450`)** | **`100.0%` (`24/24`)** |

### 3.2 5-Level 3D `scikit-fem` Linear Elasticity Thickness Sweep (`Run04`)
| $H_{\mathrm{el}}/\mathrm{pitch}$ | Force Balance $\mathrm{rel\_err}_z$ | $\sigma_{\mathrm{eff}}(H)$ | `UG-U` Col. | `UG-H` Col. | `BIO-U` Col. | `BIO-H` Col. | `B1-Dopt` Col. | `UG-U` TPD | `BIO-H` TPD | T-R2 Emp. Max $|\Delta y|$ | T-R2 Bound $\delta_{\mathrm{eff}}-\delta$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1/4` | `4.44e-15` | `0.3088` | `17.6%` | `14.0%` | `8.0%` | `5.1%` | `6.9%` | `25.0%` | `100.0%` | `2161453/1000000` (`2.161`) | `439521/80000` (`5.494`) |
| `1/2` | `1.11e-15` | `0.3088` | `30.9%` | `20.2%` | `10.2%` | `5.8%` | `6.2%` | `16.7%` | `100.0%` | `812479/500000` (`1.625`) | `2059389/400000` (`5.148`) |
| `1` | `5.55e-16` | `0.3649` | `8.7%` | `12.2%` | `1.1%` | `0.9%` | `2.9%` | `8.3%` | `87.5%` | `499591/500000` (`0.999`) | `1875189/400000` (`4.688`) |
| `3/2` | `2.22e-16` | `0.4070` | `1.1%` | `0.7%` | `0.2%` | `0.2%` | `0.0%` | `8.3%` | `87.5%` | `935919/1000000` (`0.936`) | `357771/80000` (`4.472`) |
| `2` | `6.66e-16` | `0.4070` | `0.7%` | `0.7%` | `0.0%` | `0.0%` | `0.0%` | `8.3%` | `87.5%` | `819597/1000000` (`0.820`) | `34737/8000` (`4.342`) |

---

## 4. Run06 — Smooth Soft-Saturation $\psi(u) = u/(1+u)$ Exact Rational Envelope
Source: `runs/06_soft_saturation/run06_results.json` ($\delta = 1/50$, $2\delta = 1/25 = 0.04$).

- **Canonical knots** ($M=7$, `[0, 1/4, 1/2, 1, 2, 4, 8, 16]`): $\varepsilon_{\mathrm{env}} = 2/45$ (`0.04444`), $\delta_{\mathrm{soft}} = 29/450$ (`0.06444`), $2\delta_{\mathrm{soft}} = 29/225$ (`0.12889`).
- **Refined knots** ($M=17$, up to `48`): $\varepsilon_{\mathrm{env}} = 1/72$ (`0.01389`), $\delta_{\mathrm{soft}} = 61/1800$ (`0.03389`), $2\delta_{\mathrm{soft}} = 61/900$ (`0.06778`).

| Configuration | Overall Soft Col. ($F \in \{5,10,20,30,60\}$) | $F=30$ Col. | $F=60$ Col. | Refined-Env Unsep. | Witness $F=10$ $\ell_\infty$ | Witness $F=30$ $\ell_\infty$ | Witness $F=60$ $\ell_\infty$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `UG-U` | `0.2%` (`2/940`) | `0.0%` | `1.1%` | `15.4%` | `1875/13832` (`0.1356`, SEP) | `625/9648` (`0.0648`, SEP) | `2500/69671` (**`0.0359`, COL**) |
| `BIO-H` | `8.5%` (`80/940`) | `0.0%` | `42.6%` | `23.4%` | `6000/30049` (`0.1997`, SEP) | `18000/180049` (`0.1000`, SEP) | `1125/19982` (`0.0563`, SEP) |
| `B1-Dopt` | `21.5%` (`202/940`) | `12.8%` | `94.7%` | `42.1%` | `0.0867` (SEP) | **`0.0351` (COL)** | **`0.0185` (COL)** |
| **`CGR-TopoDesign`** | **`0.0%` (`0/940`)** | **`0.0%`** | **`0.0%`** | **`1.9%`** | `0.1719` (SEP) | **`0.1017` (SEP)** | **`0.0606` (SEP)** |

*(Exact rational fractions for `B1-Dopt` and `CGR-TopoDesign` soft witnesses are stored in `run06_results.json` and audited zero-tolerance in `verify_run06.py`.)*

---

## 5. Run07 — Hertzian Finite Contact Area & $k=1$ Single-Channel Fault Tolerance
Source: `runs/07_hertz_and_fault/run07_results.json` (9-pt exact rational Hertz quadrature: $\sum w = 1$, $\mathbb{E}[r^2] = 2/5\,a^2$; 3D FEM $H/p=1/2$ force balance `1.11e-15`).

### 5.1 Cross-Scale Hertzian Witnesses & 3D FEM ($H/p=1/2$) Patch-Load Sweep
| Configuration | Ana. `W1` (`F=5,a=3/5` vs `F=7,a=1/5`, $d^2=36/25$) | Ana. `W2` (`F=3,a=3/5` vs `F=5,a=0`, $d^2=0$) | FEM $a=0$ Col. | FEM $a=1/5$ Col. | FEM $a=2/5$ Col. | FEM $a=3/5$ Col. | FEM `W1` $\ell_\infty$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `UG-U` | `0` (`0.0000`, COL) | `0` (`0.0000`, COL) | `30.9%` | `30.9%` | `15.3%` | `12.2%` | `0.0239` (COL) |
| `B1-Dopt` | `0` (`0.0000`, COL) | `0` (`0.0000`, COL) | `6.2%` | `6.2%` | `4.9%` | `2.0%` | `1.0271` (SEP) |
| `BIO-H` | `0.1451` (SEP) | `0.1086` (SEP) | `5.8%` | `11.6%` | `1.3%` | `0.9%` | `1.0076` (SEP) |
| **`CGR-TopoDesign`** | **`0.3937` (SEP)** | **`0.3527` (SEP)** | **`1.3%`** | **`2.7%`** | `2.7%` | **`0.4%`** | **`1.0918` (SEP)** |

### 5.2 $k=1$ Single-Channel Dropout ($y_j \equiv 0$) / Stuck-at-1 ($y_j \equiv 1$) Fault Audit
| Configuration | Nom. Col. | Worst $k=1$ Col. (Worst Ch) | Nom. TPD | Worst $k=1$ TPD (Retention) | Exact $F=5$ $k=1$ Witness $\ell_\infty$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `UG-U` | `2.1%` | `5.7%` (ch 0) | `41.7%` | `33.3%` (`80.0%`) | `0` (`0.0000`, COL) |
| `BIO-H` | `13.1%` | **`37.2%` (ch 1, $T=2$)** | `66.7%` | `62.5%` (`93.8%`) | **`0` (`0.0000`, COL)** |
| `B1-Dopt` | `35.5%` | `36.2%` (ch 0) | `66.7%` | `66.7%` (`100.0%`) | `0` (`0.0000`, COL) |
| **`CGR-TopoDesign`** | **`0.0%`** | **`4.6%` (ch 3)** | `66.7%` | `20.8%` (`31.2%`)* | **`17/42` (`0.4048`, SEP, all 6 ch)** |

*\*Resolved when scaling to $N=16, 36$ in Run08 (`CGR-16` $k=1$ TPD `95.8%`; `CGR-36` `100.0%`).*

---

## 6. Run08 — Large-Scale ($N=16, 36$) Zero-Prior Spontaneous Bionic Emergence
Source: `runs/08_scale_bio_emergence/run08_results.json` (pure uniform square grid + $T_i = 1$ start, zero bionic prior, exact $\sum_{i=1}^N T_i = N$).

| Scale & Config | Core Fisher $\log\det$ | Hard-Sat Col. | Worst $k=1$ Col. | TPD Res. | Worst $k=1$ TPD | $F=5$ Witness $\ell_\infty$ | Core Count ($\|x\|\le 1/2$) | $\rho_{\mathrm{core}}/\rho_{\mathrm{periph}}$ | SA1 ($T>1.2$) / RA1 ($T<0.8$) | Dynamic Range $T_{\max}/T_{\min}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `UG-16` | `+2.8117` | `2.1%` | `4.3%` | `83.3%` | `79.2%` | `0` (COL) | `4/16` | `1.36` | `0 / 0` | `1` (`1.00`) |
| `B1-Dopt-16` | `+4.4856` | `35.5%` | `35.5%` | `87.5%` | `87.5%` | `0` (COL) | `0/16` | `0.00` | `0 / 0` | `1` (`1.00`) |
| **`CGR-16`** | `+2.4963` | **`0.0%`** | **`1.4%`** | **`100.0%`** | **`95.8%`** | **`173/798` (`0.2168`, SEP)** | **`10/16`** | **`6.82`** | **`3 / 3`** | **`152/67` (`2.27`)** |
| `UG-36` | `+5.5744` | `2.1%` | `2.1%` | `100.0%` | `100.0%` | `0` (COL) | `4/36` | `0.51` | `0 / 0` | `1` (`1.00`) |
| `B1-Dopt-36` | `+6.9184` | `35.5%` | `35.5%` | `87.5%` | `87.5%` | `0` (COL) | `0/36` | `0.00` | `0 / 0` | `1` (`1.00`) |
| **`CGR-36`** | `+5.6630` | **`0.0%`** | **`0.0%`** | **`100.0%`** | **`100.0%`** | **`451411492397/884611492397` (`0.5103`, SEP)** | **`15/36`** | **`2.92`** | **`4 / 13`** | **`51/11` (`4.64`)** |
