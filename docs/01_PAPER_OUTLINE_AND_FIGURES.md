# Paper Outline, Target Framing, and Figure-to-Text Mapping (P59 v3.0)

**Target Venues**: *Nature Communications* / *Science Advances* / *PNAS*  
**Framing**: Decoder-independent physical saturation limits, fixed-load continuous-domain exact certification, multi-observable 3D continuum elasticity FEM, and task- and physics-driven tactile co-design (purely theoretical and computational; no hardware fabrication).

---

## 1. Recommended Titles
1. **Primary**: *Physical Saturation Limits Drive Manufacturable Multi-Tier Tactile Sensor Architectures with Continuous-Domain Certification*
2. **Alternative A**: *Decoder-Independent Saturation Limits and Continuous Branch-and-Bound Co-Design of Heterogeneous Tactile Arrays*
3. **Alternative B**: *Task- and Physics-Driven Foveation and Multi-Tier Dynamic-Range Allocation in Saturating Tactile Arrays*

---

## 2. Full Section Outline (Main Text + Supplementary Information)
- **Abstract (~190 words)**: Context (elastomer low-pass + transducer saturation) → Gap (linear Fisher/CRLB fails under saturation; discrete grids miss continuous collisions; global cross-model bounds are vacuous) → Theory & Method (Constant-Rank indistinguishability fiber, critical load-span phase boundary, clamped-contraction local cert, fixed-load continuous quadtree BnB + manufacturable `CGR-TopoDesign` with $d_{\min}$ & $r_{\mathrm{sens}}$) → Results (Run09 3-observable FEM & local cert, Run10 fixed-load 0-collision continuous BnB + 1.41M grid, Run11 4-condition × 5-seed deprioritized ablation, Run12 6-baseline matrix) → Implication (task- and physics-driven foveation and multi-tier dynamic-range allocation).
- **Section 1: Introduction**
- **Section 2: Results**
  - **2.1 Constant-Rank Indistinguishability, Dynamic-Range Phase Boundary & Clamped-Contraction Local Certification** (`THEORY_FREEZE_v3.0`, `Run09`; **Fig. 1 v3**)
  - **2.2 Multi-Observable 3D Continuum Elasticity ($u_z, \varepsilon_{zz}, \sigma_{zz}$) & Mesh Convergence** (`Run09`; **Fig. 2 v3**)
  - **2.3 Manufacturable Spacing ($d_{\min}$), Finite Sensing Area ($r_{\mathrm{sens}}$) & Fixed-Load Continuous Quadtree BnB Certification** (`Run10`; **Fig. 3 v3**)
  - **2.4 Task- and Physics-Driven Spatial Concentration & Multi-Tier Allocation Ablation (4 Conditions × 5 Seeds)** (`Run11`; **Fig. 4 v3**)
  - **2.5 Fair Comparison Against 6 Strong Nonlinear Baselines & Factor Ablations** (`Run12`; **Fig. 5 v3**)
- **Section 3: Discussion** (co-adaptation of physical constraints and task demand, qualitative structural analogy to biological fingertips without temporal SA1/RA1 claims, design guidelines, and all 6 explicit Limitations & Boundaries)
- **Section 4: Methods** (rectified readout $\operatorname{clip}(s/T, 0, 1)$, dual-load TPD convention $F_{\mathrm{total}} \in \{0.5, 1.0\}$, 3D Hex1 FEM with $a_{\mathrm{reg}}=0.30$, interval quadtree BnB, `CGR-TopoDesign` with $d_{\min}$ barrier, pure-stdlib `Fraction` replay verification)
- **Supplementary Information (SI)**:
  - SI S1: Complete step-by-step proofs (`02_THEORY_AND_BOUNDARIES.md`).
  - SI S2: Complete v3.0 (`Run09–12`) and v2.0 (`Run01–08`) verified data tables (`03_VERIFIED_DATA_MASTER.md`).
  - SI S3: Historical v2.0 baseline figures (`artifacts/figures/fig1..fig5`) for point-load, soft-saturation envelope, Hertzian cross-scale, and unconstrained $N=6/16/36$ comparison.
  - SI S4: Zero-dependency reproducibility guide (`python verify_all_v3.py`, `python verify_all.py`).

---

## 3. Main-Text v3.0 Figure Placement Guide (`artifacts/figures_v3/`)

| Figure File | Main Text Placement | Panel Breakdown & Key Takeaway |
| :--- | :--- | :--- |
| **`fig1_v3_theory_and_tight_cert.{pdf,png}`** | **Results 2.1** | **(a)** Prop. 1 explicit Lorentzian level-set curve $p(t) = (\frac{1}{5}(1+(t+1)^2), (t,0))$ keeping $y_1 \equiv 1/5$ identically across $F \in [2/5, 13/20]$, $c_x \in [0, 1/2]$. **(b)** Critical dynamic-range phase boundary $F_{\max}/F_{\min} > \Delta K_{\mathrm{TP}}/(2\delta\alpha_{\mathrm{sat}} k_{\max})$ separating uniform-feasible vs. multi-tier-required regimes. **(c)** Old vacuous global bound ($2\delta_{\mathrm{eff}} > 1 \implies 0.0\%$) vs. new clamped-contraction local cert (`24.2%–29.8%` on `UG-U/BIO-H/B1-Dopt`, `9.6%` on `CGR-TopoDesign`, `6/6` exact rational witnesses). |
| **`fig2_v3_fem_multiphysics_convergence.{pdf,png}`** | **Results 2.2** | **(a)** 3-level 3D Hex1 mesh convergence (`Coarse 729`, `Medium 2028`, `Fine 4335` DOFs, $a_{\mathrm{reg}}=0.30$, bal $\le 8.22\times 10^{-15}$). **(b)** Unified $H/p=0.25$ reference peak sensitivity ratios for $u_z$ (`1.0 -> 2.12`), $\varepsilon_{zz}$ (`1.0 -> 0.137`, 7.3× drop), and $\sigma_{zz}$ (`1.0 -> 0.036`, 27.8× drop). **(c)** `CGR-TopoDesign` clipped collision rates across $H/p \in [1/4, 2]$ under all 3 observables (showing bottom $\sigma_{zz}$ collision rebound to `7.8%` at $H/p=2$). |
| **`fig3_v3_bnb_continuous_cert.{pdf,png}`** | **Results 2.3** | **(a)** $N=16$ manufacturable spacing ablation $d_{\min} \in \{0.15, 0.25, 0.35\}$ with $r_{\mathrm{sens}}=0.05$ (`d_min=0.25` & `0.35` certify both fixed-load Hard $F=5$ & Soft $F=30$). **(b)** Continuous quadtree BnB certified SEP leaf counts for `CGR-16-v3` (364 Hard / 487 Soft SEP leaves) and `CGR-36-v3` (254 Hard / 373 Soft SEP leaves), exact `vol4 = 17/2`, 0 collisions on 1,412,040-pair dense grid. |
| **`fig4_v3_emergence_deprioritized.{pdf,png}`** | **Results 2.4** | **(a)** $N=36$ core vs. hotspot $(0.4,0.3)$ density ratios (`mean ± std`, 5 seeds): `Uniform-Task` yields `1.35 ± 0.39` core ratio; `Off-Center-Hotspot` shifts density directly to hotspot (`1.23 ± 0.32` vs. core `0.51 ± 0.09`). **(b)** Multi-tier threshold dynamic range $T_{\max}/T_{\min}$ across $N=16, 36$: strong differentiation (`5.14–7.38`) under saturation vs. collapse to `1.55 ± 0.04` in `Linear-No-Sat`. **(c)** $N=36$ Hard $F=5$ BnB collision (`0.0%` Uniform-Task vs. `49.0%` Linear-No-Sat) and dual-load TPD ($F_{\mathrm{tot}}=0.5, 1.0$). |
| **`fig5_v3_strong_baselines_matrix.{pdf,png}`** | **Results 2.5** | **(a)** Fixed-load continuous BnB Hard & Soft collision rates across 7 methods ($N=16, d_{\min}=0.25$): `Robust-Eopt` (`81.4%`), `Opt-X+Uniform-T` (`76.8%`), `Diff-Evolution` (`60.2% / 55.4%`) fail vs. `0.0%` for `CGR-16-v3`, `Sat-Aware-Dopt`, `Direct-Maximin`, `Grid+Opt-T`. **(b)** Dual-load TPD ($F_{\mathrm{tot}}=0.5 / 1.0$) & fixed-channel $k=1$ fault collision, highlighting `CGR-16-v3`'s balanced Pareto frontier (`75.0% / 77.8%` TPD at `0.0%` BnB). |

---

## 4. Supplementary Information Historical v2.0 Figure Index (`artifacts/figures/`)
- **`fig1_t01_minimax_and_b1_breakdown.{pdf,png}`** (SI Fig. S1): T01 6-case exact minimax risk (`diff = 0`) & $N=6$ linear Fisher `B1-Dopt` hard-saturation breakdown at $F=5/2, 5$.
- **`fig2_fem_scaling_and_ablation.{pdf,png}`** (SI Fig. S2): v2.0 per-thickness-normalized 5-level 3D FEM sweep ($H/p \in \{1/4..2\}$) & T-R2 bound.
- **`fig3_topology_and_tpd_anisotropy.{pdf,png}`** (SI Fig. S3): $N=6$ same-aperture layouts & Run03 sparse-sector TPD counterexample (`100/10089 <= 1/25 < 50/783`).
- **`fig4_v2_soft_sat_hertz_fault.{pdf,png}`** (SI Fig. S4): Run06 smooth soft-saturation rational envelope ($\varepsilon_{\mathrm{env}}: 2/45 \to 1/72$), Run07 Hertzian cross-scale witnesses, and $N=6$ fixed-channel $k=1$ fault audit.
- **`fig5_v2_scale_emergence_n16_n36.{pdf,png}`** (SI Fig. S5): Unconstrained ($d_{\min}=0$) $N=16, 36$ baseline comparison motivating the Run10 manufacturable $d_{\min}$ constraint.
