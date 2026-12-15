# Paper Outline, Target Framing, and Figure-to-Text Mapping (P59 v4.0)

**Target Venues**: *Nature Communications* / *Science Advances* / *PNAS*  
**Central Thesis (Primary vs. Secondary Physical Levers)**: Heterogeneous dynamic-range allocation (`Opt-T`) is the **primary physical lever** for breaking transducer saturation non-identifiability across wide force–position domains, whereas non-uniform spatial topology co-optimization (`Opt-X`) is the **secondary physical lever** that adapts sensor density to spatially non-uniform task resolution demand (`Run14` + `Run11`). `CGR-TopoDesign` is framed honestly as a certifiable, constraint-driven co-design framework rather than a universal optimizer dominating every metric.  
**Scope**: Purely theoretical, 3D linear-elasticity FEM, and exact interval-arithmetic certification study (no hardware fabrication).

---

## 1. Recommended Titles
1. **Primary**: *Physical Saturation Limits Reveal Heterogeneous Dynamic Range as the Primary Lever in Certifiable Tactile Array Co-Design*
2. **Alternative A**: *Decoder-Independent Saturation Limits, Joint Force–Position BnB Certification, and Primary/Secondary Physical Levers in Tactile Sensing*
3. **Alternative B**: *Task- and Physics-Driven Foveation and Multi-Tier Dynamic-Range Allocation in Saturating Tactile Arrays*

---

## 2. Full Section Outline (Main Text + Supplementary Information)
- **Abstract (~190 words)**: Context (elastomer low-pass + transducer saturation) → Gap (linear Fisher/CRLB fails under saturation; fixed-load certification misses joint $(F, c)$ collisions; prior comparisons conflated unresolved boxes with collisions) → Theory & Method (Constant-Rank indistinguishability fiber, critical load-span phase boundary under constant and gain-dependent noise, strict three-state 6D joint $(F, c)$ BnB certifier, homotopy+ALM co-design) → Key Findings (`Run13` resolves `J16/J36/J36-F` and cuts $d_{(3)}$ nearly 10×; `Run14` matched-NFE-cap (opt_nfe <= 80,000) 5-seed showdown proves `Grid+Opt-T` `71.18%` and `Direct-Maximin` `69.48%` slightly lead `CGR-16-v4` `67.28%` on uniform joint $(F, c)$ while `Opt-X+Uniform-T` lags at `61.61%`, establishing `Opt-T` as the primary lever and `Run11` `Opt-X` as the secondary task-adaptation lever; `Run15` 5-metric FEM convergence, 64-pt Hertzian audit, and physical regime proof-rate explanation) → Implication (principled two-lever design rules + three flexible-hardware realizations of $T_i$).
- **Section 1: Introduction**
- **Section 2: Results**
  - **2.1 Constant-Rank Indistinguishability, Dynamic-Range Necessary Condition & Clamped-Contraction Local Certification** (`THEORY_FREEZE_v4.2`, `Run09` + `Run15`)
  - **2.2 Joint $(F, c)$ 6D Three-State BnB Certification, Dual-Mode Faults & Exact Witness Resolution** (`Run13`; **Fig. 1 v4**)
  - **2.3 Primary vs. Secondary Physical Levers: Equal-NFE 5-Seed Showdown, Gain-Noise Cost & Task-Distribution Ablation** (`Run14` + `Run11`; **Fig. 2 v4**, **Fig. 4 v3**)
  - **2.4 3D Continuum FEM 5-Metric Mesh Convergence, 64-pt Hertzian Quadrature & Physical Regime Proof-Rate Analysis** (`Run15` + `Run09`; **Fig. 3 v4**, **Fig. 2 v3**)
- **Section 3: Discussion** (primary `Opt-T` vs. secondary `Opt-X` physical hierarchy, honest positioning of `CGR` vs. `Grid+Opt-T`/`Direct-Maximin`, three flexible-hardware engineering realizations of $T_i$ in `docs/02`, qualitative structural analogy to biological fingertips without SA1/RA1 temporal claims, and all 6 explicit Limitations & Boundaries)
- **Section 4: Methods** (unified `src/p59_core/`, rectified hard/soft readouts, constant vs. gain-dependent noise $\delta_i(T_i)=0.01+0.01/T_i$, dual-load TPD $F_{\mathrm{total}}\in\{0.5, 1.0\}$, dual-mode fault order statistics $d_{(k+1)}/d_{(2k+1)}$, strict three-state 6D BnB with leaf disjointness & volume `144`, homotopy+ALM, matched-NFE-cap (opt_nfe <= 80,000) `NFETracker`, 3D Hex1 FEM with $a_{\mathrm{reg}}=0.30$ and 64-pt polar Gauss-Legendre Hertzian quadrature)
- **Supplementary Information (SI)**:
  - SI S1: Complete step-by-step proofs (`docs/02_THEORY_AND_BOUNDARIES.md`, `theory/THEORY_FREEZE_v4.2.md`).
  - SI S2: Complete verified data tables (`Run13`–`15` + supporting `Run09`–`11` in `docs/03_VERIFIED_DATA_MASTER.md`).
  - SI S3: Supporting figures (`fig2_v3` FEM sweep, `fig3_v3` $d_{\min}$ ablation & fixed-load BnB, `fig4_v3` deprioritized emergence ablation).
  - SI S4: Zero-dependency reproducibility guide (`python verify_all.py`, `python -m unittest discover -s tests -v`).

---

## 3. Main-Text v4.2 Figure Placement Guide (`artifacts/figures_v4/`)

| Figure File | Main Text Placement | Panel Breakdown & Key Takeaway |
| :--- | :--- | :--- |
| **`fig1_v4_joint_fc_bnb_three_state.{pdf,png}`** | **Results 2.2** | **(A)** 6D Joint $(F, c)$ BnB leaf partition over `covered_task_intersecting_leaf_volume` (ordered symmetric vol `256`, $O(N)$ zero-truncation full-tree replay: `4,754` leaves for `CGR-16-v4`, `4,218` for `CGR-36-v4`), lifting `CertifiedSepRate` (`58.0% -> 70.3%` for $N=16$, `74.6% -> 75.1%` for $N=36$) and reporting `Collision-Witnessed Leaf Fraction` (`1.9% -> 0.1%`, `0.0%` for $N=36$; NOT claimed as true collision lower bound). **(B)** Dual-mode fault collision rates (`d_(1)`, `d_(2)`, `d_(3)`) showing sharp reduction in arbitrary-substitution fault rate $d_{(3)}$ (`30.1% -> 5.7%` for $N=16$, `3.1% -> 0.5%` for $N=36$). **(C)** Exact rational witness resolution (`J16`: `0.000 -> 0.481`, `J36`: `0.019 -> 0.139`, `J36-F`: `0.031 -> 0.158`, all strictly above $2\delta = 0.04$). |
| **`fig2_v4_equal_nfe_and_gain_noise.{pdf,png}`** | **Results 2.3** | **(A)** Equal-NFE (hard pre-eval cap `opt_nfe <= 80,000`, 5-seed mean) worst-case joint margin convergence curves across all 7 methods. **(B)** Equal-NFE 5-seed matrix honestly showing `Grid+Opt-T` (`77.37%`, `0.00%` ColLeaf) and `Direct-Maximin` (`75.67%`, `0.02%`) above `CGR-16-v4` (`73.01%`, `0.08%`) on uniform CertifiedSepRate while `Opt-X+Uniform-T` drops to `67.52%`, whereas `CGR-16-v4` achieves `85.56%` superpose-then-clip TPD(1.0) vs. `63.33%` for `Grid+Opt-T`. **(C)** Input-equivalent gain-noise audit ($\delta_i(T_i) = 0.01 + 0.01/T_i$) comparing `UG-16`, `Opt-X+Uniform-T`, and `CGR-16-v4`. |
| **`fig3_v4_fem_5metric_hertz_regime.{pdf,png}`** | **Results 2.4** | **(A)** 3D FEM ($H/\mathrm{pitch}=0.5$, $a_{\mathrm{reg}}=0.30$) Coarse/Medium/Fine monotonic refinement trend across $|u_z|$, $|\varepsilon_{zz}|$ (`max=0.3456` linear-elasticity extrapolation boundary), $|\sigma_{zz}|$, and CGR node RMS error. **(B)** Empirical 64-pt vs. 9-pt Hertzian comparison at tested radii $a \in \{1/5, 2/5, 3/5\}$ (`<= 1.25e-3`, margin impact `<= 3.05e-3`). **(C)** Regime occupancy vs. local proof rate and actual FEM confusion rate (attributing CGR's `11.84%` proof rate to $1/T_i$ local mismatch amplification and interval relaxation rather than occupancy). |

---

## 4. Supporting Figure Index (`artifacts/figures_v3/`)
- **`fig2_v3_fem_multiphysics_convergence.{pdf,png}`** (Results 2.4): Unified $H/p=0.25$ reference peak attenuation across $H/p \in [1/4, 2]$ (`7.3×` $\varepsilon_{zz}$, `27.8×` $\sigma_{zz}$).
- **`fig3_v3_bnb_continuous_cert.{pdf,png}`** (SI): Manufacturable spacing $d_{\min} \in \{0.15, 0.25, 0.35\}$ ablation and fixed-load continuous BnB (`Run10`, 1.41M grid).
- **`fig4_v3_emergence_deprioritized.{pdf,png}`** (Results 2.3): Run11 4-condition × 5-seed ablation proving `Opt-X` secondary lever (`Off-Center-Hotspot` relocates density directly to $(0.4, 0.3)$) and `Linear-No-Sat` failure (`44.7%–49.0%` uncertified).
