# Paper Outline, Target Framing, and Figure-to-Text Mapping (P59 v2.0)

**Target Venues**: *Science Advances* / *PNAS* / *Nature Communications*  
**Study Type**: Theoretical sensing limits, exact rational certification, 3D continuum elasticity FEM, and counterexample-guided co-design (purely theoretical and computational; no hardware fabrication).

---

## 1. Recommended Titles

1. **Primary (Balanced, Multidisciplinary)**:  
   *Physical Saturation Limits Drive Prior-Free Emergence of Bionic Tactile Sensor Architectures*
2. **Alternative A (Mechanism-Forward)**:  
   *Decoder-Independent Saturation Limits and Counterexample-Guided Co-Design of Heterogeneous Tactile Arrays*
3. **Alternative B (Bionics & Physics Focus)**:  
   *Why Fingertips Need Heterogeneous Thresholds: Saturation-Induced Sensing Limits and Emergent Tactile Topologies*

---

## 2. Abstract Blueprint (~180–200 words)

1. **Context (1–2 sentences)**: Soft tactile skins embed mechanoreceptor arrays beneath an elastic elastomer, where mechanical low-pass filtering and finite transducer dynamic range jointly constrain contact perception.
2. **Gap (1–2 sentences)**: Conventional array optimization maximizes local Fisher information under linear, unsaturated models, leaving a critical blind spot when realistic high-load contact saturates clustered sensors simultaneously.
3. **Method & Theory (2 sentences)**: We establish a decoder-independent, exact rational certification framework for saturating tactile arrays and introduce `CGR-TopoDesign`, a counterexample-guided co-design method that jointly optimizes sensor coordinates and thresholds under strict equal-count, equal-aperture, and equal-budget constraints.
4. **Key Quantitative Results (3 sentences)**: Linear Fisher D-optimal arrays (`B1-Dopt`) fail via complete simultaneous saturation already at moderate loads ($F=5/2$), whereas `CGR-TopoDesign` eliminates analytical saturation collisions (`0.0%` vs `35.5%`), reduces 3D finite-element thin-layer collisions to `1.3%` at `100%` two-point discrimination, and extends rigorously to smooth soft saturation (`0.0%` vs `94.7%` at $F=60$), Hertzian finite-area contact, and single-channel faults. Scaled to $N=16$ and $N=36$ from uniform grids with zero bionic prior, `CGR-TopoDesign` spontaneously evolves foveal core clustering ($\rho_{\text{core}}/\rho_{\text{periph}}$ up to `6.82`) and bimodal Merkel/Meissner-like threshold differentiation ($T_{\max}/T_{\min}$ up to `4.64`), achieving `0.0%` nominal and single-fault collisions at `100%` two-point resolution.
5. **Implication (1 sentence)**: These results show that hallmark biological skin architectures emerge directly from physical saturation and spatial-coupling constraints rather than biological contingency.

---

## 3. Full Manuscript & Supplementary Information Outline

### Main Text
- **Section 1: Introduction**
  - The dual physics of soft tactile sensing: elastic kernel smoothing ($K$) and transducer saturation ($\min(1, s/T)$ or $\psi(u) = u/(1+u)$).
  - Why decoder-side deep learning cannot invert physical "ghost collisions" where distinct contacts produce observationally indistinguishable readouts ($\|y(p_1) - y(p_2)\|_\infty \le 2\delta$).
  - Why biological fingertip skins combine spatial density gradients (foveation) with heterogeneous mechanoreceptor classes (slow-adapting high-threshold SA1 Merkel vs. rapid-adapting low-threshold RA1 Meissner).
  - Summary of our four contributions and strict three-same fairness protocol ($N$, aperture $[-1,1]^2$, exact budget $\sum T_i = N$).

- **Section 2: Results**
  - **2.1 Decoder-Independent Minimax Limits and the Breakdown of Linear Fisher Optimality** (`Run01`, `Run02`, `Run04`; **Fig. 1**)
    - T01 exact minimax force error across 6 benchmarks (`diff == 0` via exact rational Farkas branch-trees), including the honest mid-range heterogeneous trade-off (`MID-NEG H-S`: $39/200$ vs `U-U`: $3/50$).
    - Same-aperture $N=6$ breakdown of linear Fisher D-optimal `B1-Dopt` (`logdet = +1.5431` yet `linf = 0` at $F=5/2, 5$) vs. heterogeneous `BIO-H` (`171/296`, `23/148`) and `CGR-TopoDesign`.
  - **2.2 3D Continuum Elasticity Scaling Law and Kernel Perturbation Robustness** (`Run04`; **Fig. 2**)
    - 5-level 3D `scikit-fem` linear elasticity sweep ($H/\text{pitch} \in \{1/4, 1/2, 1, 3/2, 2\}$, force balance $\le 4.44\times 10^{-15}$).
    - Mechanical low-pass width $\sigma_{\text{eff}}(H)$ rises from `0.309` to `0.407`: thin layers suffer under-coupling blind spots (`UG-U` `30.9%`), whereas thick layers ($H/p \ge 3/2$) suppress collisions at the cost of TPD loss (`BIO-H` `100% -> 87.5%`, `UG-U` `25% -> 8.3%`).
    - Exact rational verification of the kernel-perturbation bound $\Delta y_{\max} \le \delta_{\text{eff}} - \delta$ across all 5 thicknesses.
  - **2.3 Counterexample-Guided Co-Design and Anisotropic TPD Trade-offs** (`Run03`, `Run05`; **Fig. 3**)
    - `CGR-TopoDesign` clears `48/48` active saturation cuts (`0.0%` analytical collision, `1.3%` 3D FEM $H/p=1/2$ collision, `100%` FEM TPD) while evolving bimodal thresholds (`~1.84` vs `~0.48–0.86`, exact $\sum T_i = 6$).
    - Honest anisotropic boundary: `Run03` sparse-sector TPD counterexample (`16` exact rational counterexamples; top hit `BIO-H-orig` `100/10089 <= 1/25 < UG-U` `50/783`) and `Run02` corner coverage trade-off (`4/17` vs `20/149`).
  - **2.4 Generalization to Smooth Soft Saturation, Hertzian Contact, and Single-Channel Faults** (`Run06`, `Run07`; **Fig. 4**)
    - Smooth soft saturation $\psi(u)=u/(1+u)$ with exact rational linear envelopes ($\varepsilon_{\text{env}} = 2/45 \to 1/72$): `B1-Dopt` collapses (`94.7%` at $F=60$) while `CGR-TopoDesign` stays at `0.0%`.
    - Hertzian 9-point quadrature ($\mathbb{E}[r^2] = 2/5\,a^2$): cross-scale large-light vs. small-heavy ghost collisions (`W1/W2`) break `UG-U` and `B1-Dopt`, verified in 3D FEM (`CGR` `0.4%` at $a=3/5$).
    - $k=1$ dropout/stuck-at-1 equivalence: `BIO-H` suffers single-channel catastrophe (`13.1% -> 37.2%`) when `ch 1` ($T=2$) fails, while `CGR-TopoDesign` dual high-threshold redundancy caps worst-case collisions at `4.6%` (`F=5` $k=1$ `linf = 0.4048`).
  - **2.5 Prior-Free Spontaneous Emergence of Bionic Tactile Architecture at Scale ($N=16, 36$)** (`Run08`; **Fig. 5**)
    - Pure uniform grid + $T_i = 1$ initialization with zero bionic prior.
    - Spontaneous foveation ($\rho_{\text{core}}/\rho_{\text{periph}} = 6.82$ at $N=16$, `2.92` at $N=36$) and bimodal SA1/RA1 threshold differentiation ($T_{\max}/T_{\min} = 2.27$ and `4.64`), unlocking `100%` TPD (including $h=0.25$ impossible for uniform $T=1$) and `0.0%` nominal & `0.0%` $k=1$ fault collision on `CGR-36`.

- **Section 3: Discussion**
  - Physical origin of biological mechanoreceptor diversity (SA1 vs. RA1 + fingertip foveation as an optimal minimax response to saturation and TPD).
  - Design rules for next-generation robotic e-skins (matching elastomer thickness $H/\text{pitch} \in [0.5, 1.0]$, allocating $\ge 2$ high-threshold channels for $k=1$ fault resilience, keeping RA1 floor above low-load TPD clipping).
  - Explicit scope and physical boundaries (no hardware fabrication, quasi-static linear elasticity without viscoelastic hysteresis or tangential shear, thick-layer low-pass ceiling, and edge blind spots).

- **Section 4: Methods**
  - Exact rational certification architecture (`src/verify_cert.py`, zero-tolerance `fractions.Fraction`, compute-vs-verify separation).
  - 3D hexahedral linear elasticity FEM formulation (`src/elastic_kernel.py`, consistent work-equivalent nodal loads, direct sparse LU).
  - Vectorized `CGR-TopoDesign` algorithm (inner adversarial oracle, cutting-plane outer L-BFGS-B with desaturation gradient escape, exact rational projection).
  - Smooth soft-saturation envelope construction, 9-point exact rational Hertz quadrature, and $k=1$ fault audit protocol.

- **Supplementary Information (SI)**
  - SI Section S1: Complete step-by-step proofs of Theorems 1–5 (directly from `docs_handoff/02_THEORY_AND_BOUNDARIES.md`).
  - SI Section S2: Complete rational coordinates, thresholds, and exact witness tables (directly from `docs_handoff/03_VERIFIED_DATA_MASTER.md`).
  - SI Section S3: Zero-dependency reproducibility guide (`python verify_all.py` and SHA-256 manifest audit).

---

## 4. Figure-by-Figure & Panel-by-Panel Placement Guide

All 5 figures are frozen in `artifacts/figures/` (both `.pdf` vector and 300 DPI `.png`).

| Figure File | Main Text Placement | Panel Breakdown & Key Takeaway |
| :--- | :--- | :--- |
| **`fig1_t01_minimax_and_b1_breakdown.{pdf,png}`** | **Results 2.1** | **Panel (a)**: Exact T01 minimax force error $R^*_{\text{force}}$ across 6 benchmarks (`diff = 0`). Highlights `U-U` high-load collision (`39/25`, `3/2`), `H-S` Farkas-verified separation (`39/200`, `3/200`), and the honest `MID-NEG H-S` trade-off (`39/200` vs `3/50`, still $< \tau = 1/2$).<br>**Panel (b)**: Same-aperture $N=6$ hard-saturation breakdown at $F=5/2$ and $F=5$ ($d^2=36/25 > 1$). `B1-Dopt` (highest linear Fisher `+1.54`) collapses to `0` at both loads; `UG-U` collapses to `0` at $F=5$; `BIO-H` (`0.578`, `0.155`) and `CGR-TopoDesign` (`0.331`, `0.405`) stay strictly above $2\delta = 0.04$. |
| **`fig2_fem_scaling_and_ablation.{pdf,png}`** | **Results 2.2** | **Panel (a)**: 3D `scikit-fem` spatial collision rate vs. dimensionless thickness $H/\text{pitch} \in \{1/4, 1/2, 1, 3/2, 2\}$ across 2×2 factorial + `B1-Dopt`. Shows thin/mid `BIO-H` advantage (`5.1%–5.8%` vs `UG-U` `17.6%–30.9%`) and thick-layer collision suppression.<br>**Panel (b)**: 3D FEM TPD resolution vs. $H/\text{pitch}$. Exposes mechanical low-pass degradation in thick layers (`BIO-H` `100% -> 87.5%`, `UG-U` `25% -> 8.3%`).<br>**Panel (c)**: Fitted smoothing width $\sigma_{\text{eff}}(H)$ (`0.309 -> 0.407`) alongside exact T-R2 bound $\delta_{\text{eff}} - \delta$ vs. empirical max $|\Delta y|$, confirming strict bound validity at all 5 thicknesses. |
| **`fig3_topology_and_tpd_anisotropy.{pdf,png}`** | **Results 2.3** | **Left 2×2 grid**: Same-aperture sensor layouts and rational thresholds on $[-1,1]^2$ for `UG-U`, `BIO-H`, `B1-Dopt`, and `CGR-TopoDesign` (marker size & color encode $T_i$, core disk $\|c\|\le 1/4$ shaded). Visually contrasts `B1-Dopt`'s uniform ring against `CGR-TopoDesign`'s bimodal high/low threshold placement.<br>**Right panel**: `Run03` sparse-sector TPD counterexample ($F_0=1/2$, $c_1=(-1,-3/5), c_2=(-3/5,-1)$). Per-channel signal difference shows `UG-U` corner node `(-1,-1)` resolves it (`50/783 > 1/25`) while `BIO-H-orig` collapses (`100/10089 <= 1/25`). |
| **`fig4_v2_soft_sat_hertz_fault.{pdf,png}`** | **Results 2.4** | **Panel (a)**: `Run06` smooth soft-saturation $\psi(u)=u/(1+u)$ collision rate vs. load $F \in \{5, 10, 20, 30, 60\}$ (with exact rational envelope $\varepsilon_{\text{env}}: 2/45 \to 1/72$). `B1-Dopt` climbs to `94.7%` and `BIO-H` to `42.6%` at $F=60$, while `CGR-TopoDesign` stays at `0.0%`.<br>**Panel (b)**: `Run07` 3D FEM ($H/p=1/2$) finite-area Hertzian patch-load collision rate across $a \in \{0, 1/5, 2/5, 3/5\}$, plus cross-scale `W1/W2` witness annotation (`CGR` drops to `0.4%` at $a=3/5$).<br>**Panel (c)**: `Run07` $k=1$ dropout/stuck-at-1 fault audit comparing nominal vs. worst single-channel collision rate. Highlights `BIO-H` single-point failure (`13.1% -> 37.2%` on `ch 1`) vs. `CGR-TopoDesign` dual-channel resilience (`0.0% -> 4.6%`, $F=5$ $k=1$ `0.405` SEP). |
| **`fig5_v2_scale_emergence_n16_n36.{pdf,png}`** | **Results 2.5** | **Panel (a) & (b)**: Prior-free evolved spatial layouts of `CGR-16` ($\rho_{\text{core}}/\rho_{\text{periph}} = 6.82$, `10/16` in core) and `CGR-36` ($\rho_{\text{core}}/\rho_{\text{periph}} = 2.92$, `15/36` in core, 4 high-threshold SA1 anchors spontaneously positioned near the 4 corners while RA1 channels pack the central fovea).<br>**Panel (c)**: Sorted threshold quantile curves for `CGR-16` and `CGR-36` vs. initial $T \equiv 1$, clearly showing spontaneous bimodal SA1 ($T>1.2$) / RA1 ($T<0.8$) differentiation ($T_{\max}/T_{\min} = 2.27$ and `4.64`).<br>**Panel (d)**: Grouped bar comparison of `UG`, `B1-Dopt`, and `CGR` at $N=16$ and $N=36$ on Hard-Sat Collision, Worst $k=1$ Fault Collision, and TPD Resolution (`CGR-36`: `0.0%`, `0.0%`, `100%`). |
