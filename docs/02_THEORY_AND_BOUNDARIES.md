# Complete v3.0 Mathematical Theory, Step-by-Step LaTeX Proofs, and Reviewer-Defense Boundaries (P59 v3.0)

This document consolidates `theory/THEORY_FREEZE_v3.0.md` and v2.0 foundations into publication-ready LaTeX `Theorem` + `Proof` blocks, exact verifier mappings, and a 6-item reviewer-defense **Limitations & Boundaries** checklist with recommended English academic phrasing.

---

## 1. Unified Conflict-Free LaTeX Symbol Table

| Symbol | LaTeX | Domain / Value | Definition |
| :--- | :--- | :--- | :--- |
| Sensing aperture | `\Omega` | `[-1, 1]^2` | Normalized 2D tactile domain (area $4$). |
| Sensor count / coordinates | `N, x_i` | `N \in \{4,6,16,36\},\; x_i \in \Omega` | Sensor centers satisfying manufacturable spacing $\|x_i - x_j\|_2 \ge d_{\min}$. |
| Minimum spacing / element radius | `d_{\min}, r_{\mathrm{sens}}` | `d_{\min} \in \{0.15, 0.25, 0.35\},\; r_{\mathrm{sens}} = 1/20` | Hard pairwise center spacing and 9-pt disk integration radius. |
| Thresholds & budget | `T_i, B` | `T_i > 0,\; \sum_{i=1}^N T_i = B = N` | Channel saturation scales under exact budget conservation. |
| Rectified hard readout | `y_i^{\mathrm{hard}}(p)` | `\operatorname{clip}(s_i(p)/T_i, 0, 1)` | Strict $[0, 1]$ non-negative clipped transducer output. |
| Smooth soft readout | `y_i^{\mathrm{soft}}(p)` | `\psi(\max(0, s_i/T_i)),\; \psi(u)=u/(1+u)` | Monotone strictly concave rational soft-saturation output. |
| Noise & separation bounds | `\delta, \tau_c` | `\delta = 1/50,\; 2\delta = 1/25,\; 2\tau_c = 1` | Additive per-channel noise bound and minimum centroid separation. |
| Rational Lipschitz constants | `L_{kc}^{\mathbb{Q}}, L_F(i)` | `15/16,\; 1/T_i` | Exact rational spatial and force Lipschitz upper bounds ($\sigma = 1$). |
| Quadtree minimum half-width | `h_{\min}` | `2^{-7} = 1/128` | Finest dyadic box half-width in fixed-load continuous BnB certification. |
| Dual-load TPD total load | `F_{\mathrm{total}}` | `\{1/2,\; 1\}` | Total normal load ($p_{\mathrm{SP}} = F_{\mathrm{total}}\delta_{c_0}$ vs. $p_{\mathrm{TP}} = \frac{F_{\mathrm{total}}}{2}(\delta_{c_1}+\delta_{c_2})$). |
| Fixed-channel fault order stat. | `d_{(k+1)}` | `(k+1)`-th largest `|y_i(A)-y_i(B)|` | Exact separation margin under $k$ fixed unknown faulty channels ($d_{(2)}$ for $k=1$). |
| Three 3D FEM observables | `u_z, \varepsilon_{zz}, \sigma_{zz}` | `z = H,\; H/2,\; 0` | Top displacement, interior vertical strain, bottom interface normal stress. |
| Task-demand density ratios | `\rho_{\mathrm{core}}/\rho_{\mathrm{periph}},\; \rho_{\mathrm{hot}}` | Disk radius `0.5` at `(0,0)` or `(0.4,0.3)` | Ratio of areal sensor density inside vs. outside the target disk. |

---

## 2. Complete Step-by-Step LaTeX Theorems and Proofs (v3.0)

### Theorem 1 (Revised Proposition 1): Constant-Rank Fiber Indistinguishability & Explicit Lorentzian Level-Set Curve
```latex
\begin{theorem}[Constant-Rank Indistinguishability and Explicit Lorentzian Level-Set]
\label{thm:const_rank_v3}
Let $\mathcal{P} \subset \mathbb{R}_{>0} \times \Omega$ be an open contact-state domain ($\dim\mathcal{P} = d$) and $y_i(p) = \operatorname{clip}(F K_i(c)/T_i, 0, 1)$.
\begin{enumerate}
  \item If $p_0 \in U \subset \mathcal{P}$ has constant unsaturated active set $\mathcal{A} = \{i : 0 < s_i(p) < T_i\}$ and constant active Jacobian rank $r = \mathrm{rank}(D y_{\mathcal{A}}(p)) < d$ on $U$, then the level set $\mathcal{M} = \{p \in U : y(p) = y(p_0)\}$ is a smooth embedded $(d-r)$-dimensional submanifold through $p_0$, forcing strictly positive minimax risk $R(\hat{g}) \ge \frac{1}{2}\sup_{p_1, p_2 \in \mathcal{M}} \|g(p_1) - g(p_2)\| > 0$ even at $\delta = 0$.
  \item For a single unsaturated channel $x_1 = (-1, 0)$, $T_1 = 1$, $K(x_1, c) = (1 + \|x_1 - c\|_2^2)^{-1}$, the explicit smooth curve
  \[
    p(t) = \left(\frac{1}{5}\bigl(1 + (t+1)^2\bigr),\;\; (t, 0)\right), \qquad t \in \left[0, \frac{1}{2}\right],
  \]
  yields identically constant readout $y_1(p(t)) \equiv 1/5$ while spanning $F \in [2/5, 13/20]$ and $c_x \in [0, 1/2]$.
\end{enumerate}
\end{theorem}
\begin{proof}
(1) Channels $i \notin \mathcal{A}$ are locally constant ($0$ or $1$) on $U$. By the Constant-Rank Theorem applied to the $C^\infty$ map $y_{\mathcal{A}}: U \to \mathbb{R}^{|\mathcal{A}|}$ of constant rank $r < d$, there exist local diffeomorphisms flattening $y_{\mathcal{A}}$ to $(z_1,\dots,z_d) \mapsto (z_1,\dots,z_r,0,\dots,0)$. Fixing $(z_1,\dots,z_r)$ gives a smooth $(d-r)$-dimensional fiber $\mathcal{M}$ along which $y \equiv y(p_0)$. Le Cam's two-point bound yields $R(\hat{g}) \ge \frac{1}{2}\|g(p_1)-g(p_2)\|$ at $\delta = 0$.
(2) Direct substitution gives $\|x_1 - (t,0)\|_2^2 = (t+1)^2$, so $s_1(p(t)) = \frac{1}{5}(1+(t+1)^2)\cdot (1+(t+1)^2)^{-1} \equiv 1/5 \in (0,1)$, hence $y_1(p(t)) \equiv 1/5$ for all $t \in [0, 1/2]$.
\end{proof}
```
- **Verifier**: `runs/01_t01_regression/verify_t01.py`, `src/verify_cert.py` (`verify_minimax_optimality`, `verify_separated_certificate`).

---

### Theorem 2: Exact Interval-Arithmetic Quadtree BnB Fixed-Load Continuous Certification & Rational Lipschitz Constants
```latex
\begin{theorem}[Fixed-Load Continuous-Domain Quadtree BnB Certification]
\label{thm:bnb_cont_v3}
Let $K_i^{\mathrm{area}}(c) = \sum_{q=1}^9 w_q (1 + \|x_{i,q} - c\|_2^2)^{-1}$ ($w_q > 0$, $\sum w_q = 1$) and fix any known load level $F > 0$.
\begin{enumerate}
  \item Every channel satisfies exact rational Lipschitz bounds $\|\nabla_c K_i^{\mathrm{area}}(c)\|_2 \le \frac{3\sqrt{3}}{8} < \frac{15}{16} = L_{kc}^{\mathbb{Q}}$ and $|\partial_F y_i| \le \frac{1}{T_i} = L_F(i)$ under both rectified hard clip and smooth soft saturation $\psi(u) = u/(1+u)$.
  \item For any axis-aligned box $B = [a_x, b_x]\times[a_y, b_y]$, exact rational squared-distance bounds $r_{\min}^2(p, B) \le \|p-c\|_2^2 \le r_{\max}^2(p, B)$ induce sound output intervals $[\underline{y}_i(B), \overline{y}_i(B)]$ containing $y_i(F, c)$ for all $c \in B$. If a finite dyadic partition $\{(B_{A,\ell}, B_{B,\ell})\}_{\ell=1}^L$ of the unordered domain $[-1,1]^4$ (exact 4D hypervolume $17/2$) certifies every leaf as either \texttt{OUT} ($d_{\max}^2(B_{A,\ell}, B_{B,\ell}) < 1$) or \texttt{SEP} ($\exists i: \max(\underline{y}_i(B_{A,\ell}) - \overline{y}_i(B_{B,\ell}),\, \underline{y}_i(B_{B,\ell}) - \overline{y}_i(B_{A,\ell})) > 2\delta$), then zero ghost collisions exist anywhere in the uncountable continuous 2D spatial domain $\mathcal{D}_{\mathrm{sep}} = \{(c_A, c_B) \in [-1,1]^4 : \|c_A - c_B\|_2 \ge 1\}$ at load $F$.
\end{enumerate}
\end{theorem}
\begin{proof}
(1) For $f(r) = (1+r^2)^{-1}$, $|f'(r)| = 2r(1+r^2)^{-2}$ peaks at $r^* = 1/\sqrt{3}$ with value $3\sqrt{3}/8$, and $(3\sqrt{3}/8)^2 = 108/256 < 225/256 = (15/16)^2$. Convexity of $\|\cdot\|_2$ transfers the bound to $K_i^{\mathrm{area}}$; $1$-Lipschitzness of $\operatorname{clip}$ and $\psi$ plus $K_i^{\mathrm{area}} \le 1$ gives $|\partial_F y_i| \le 1/T_i$.
(2) Monotonicity of $r^2 \mapsto (1+r^2)^{-1}$, $w_q > 0$, and monotonicity of $\operatorname{clip}$/$\psi$ guarantee $\underline{y}_i(B) \le y_i(F, c) \le \overline{y}_i(B)$ for all $c \in B$. On `OUT` leaves, $\|c_A-c_B\|_2^2 < 1$; on `SEP` leaves, $|y_i(F, c_A) - y_i(F, c_B)| \ge \max(\underline{y}_i(B_A)-\overline{y}_i(B_B), \underline{y}_i(B_B)-\overline{y}_i(B_A)) > 2\delta$ for every $(c_A, c_B) \in B_A \times B_B$. Exact cover volume $17/2$ closes the global proof at load $F$.
\end{proof}
```
- **Verifier**: `runs/10_v3_continuous_bnb/verify_run10.py` (`_channel_box_bounds`, `_replay_bnb_tree`, `main`).

---

### Theorem 3: Per-State Clamped-Contraction Local Cross-Model Certification
```latex
\begin{theorem}[Clamped-Contraction Local Cross-Model Certificate]
\label{thm:local_clamped_v3}
If $|s_i^{\mathrm{phys}}(p) - s_i^{\mathrm{ana}}(p)| \le \Delta s_i(p) := F(\varepsilon_{K,i}(p) + L_K r_{\mathrm{mesh}})$, define $[\underline{y}_i^{\mathrm{phys}}(p), \overline{y}_i^{\mathrm{phys}}(p)] := [\operatorname{clip}((s_i^{\mathrm{ana}} - \Delta s_i)/T_i, 0, 1),\; \operatorname{clip}((s_i^{\mathrm{ana}} + \Delta s_i)/T_i, 0, 1)]$. Then: (1) $y_i^{\mathrm{phys}}(p) \in [\underline{y}_i^{\mathrm{phys}}(p), \overline{y}_i^{\mathrm{phys}}(p)]$; (2) uncertainty collapses identically to zero in deep saturation ($s_i^{\mathrm{ana}} - \Delta s_i \ge T_i \implies [1,1]$) and dead zones ($s_i^{\mathrm{ana}} + \Delta s_i \le 0 \implies [0,0]$); and (3) $\max_i \max(\underline{y}_i^{\mathrm{phys}}(p_A) - \overline{y}_i^{\mathrm{phys}}(p_B),\, \underline{y}_i^{\mathrm{phys}}(p_B) - \overline{y}_i^{\mathrm{phys}}(p_A)) > 2\delta$ rigorously implies $\|y^{\mathrm{phys}}(p_A) - y^{\mathrm{phys}}(p_B)\|_\infty > 2\delta$.
\end{theorem}
\begin{proof}
Monotonicity of $\operatorname{clip}(\cdot/T_i, 0, 1)$ applied to $s_i^{\mathrm{ana}} - \Delta s_i \le s_i^{\mathrm{phys}} \le s_i^{\mathrm{ana}} + \Delta s_i$ gives (1) and immediately collapses both endpoints to $1$ or $0$ in deep saturation or dead zones, proving (2). For (3), $\underline{y}_i^{\mathrm{phys}}(p_A) - \overline{y}_i^{\mathrm{phys}}(p_B) > 2\delta \implies y_i^{\mathrm{phys}}(p_A) - y_i^{\mathrm{phys}}(p_B) > 2\delta$ by (1).
\end{proof}
```
- **Verifier**: `runs/09_v3_fem_physics/verify_run09.py` (`_clip01`, `main`).

---

### Theorem 4: Critical Load-Span Inequality for Necessary Multi-Tier Threshold Allocation
```latex
\begin{theorem}[Critical Load-Span Ratio for Multi-Tier Threshold Allocation]
\label{thm:crit_load_span_v3}
Any $N$-channel array with peak kernel gain $k_{\max}$ that simultaneously resolves a low-load TPD task at $F_{\min}$ (maximum channel kernel contrast $\Delta K_{\mathrm{TP}}$) and avoids complete simultaneous saturation at $F_{\max}$ (where $\min_{i, c\in\{c_A,c_B\}} K_i(c) \ge \alpha_{\mathrm{sat}} k_{\max}$) cannot use uniform thresholds $T_i \equiv \bar{T}$ whenever
\[
  \frac{F_{\max}}{F_{\min}} \;>\; \frac{\Delta K_{\mathrm{TP}}}{2\delta\,\alpha_{\mathrm{sat}}\,k_{\max}}.
\]
\end{theorem}
\begin{proof}
Resolving TPD via $1$-Lipschitz $\operatorname{clip}$ requires $2\delta < F_{\min}\Delta K_{\mathrm{TP}} / \bar{T} \implies \bar{T} < F_{\min}\Delta K_{\mathrm{TP}} / (2\delta)$. Avoiding complete saturation at $F_{\max}$ requires at least one channel $i^*$ and contact $c$ with $F_{\max} K_{i^*}(c)/\bar{T} < 1 \implies \bar{T} > F_{\max}\alpha_{\mathrm{sat}} k_{\max}$. Combining both inequalities yields $F_{\max}/F_{\min} < \Delta K_{\mathrm{TP}} / (2\delta\alpha_{\mathrm{sat}} k_{\max})$; violation proves uniform $\bar{T}$ is infeasible.
\end{proof}
```
- **Verifier**: `runs/11_v3_emergence_ablation/verify_run11.py` & `runs/12_v3_strong_baselines/verify_run12.py`.

---

## 3. Reviewer-Defense Limitations & Physical Boundaries Checklist (6 Mandatory Disclosures)

| # | Boundary / Reviewer Defense Topic | Recommended Academic English Phrasing for Manuscript |
| :--- | :--- | :--- |
| **1** | **Fixed-Load Continuous Certification vs. Unknown Cross-Load Joint Coupling** | *"Our continuous quadtree Branch-and-Bound proofs certify zero spatial ghost collisions across the uncountable 2D position domain $\mathcal{D}_{\mathrm{sep}}$ at each fixed load level ($F \in \{1, 2.5, 5\}$ hard saturation; $F \in \{5, 10, 20, 30\}$ soft saturation). Extending exact interval certification to the joint unknown-load space $(F_A, c_A, F_B, c_B)$—where a light near-center contact can partially mimic a heavy peripheral contact—remains an important future extension."* |
| **2** | **Fixed-Channel Fault ($d_{(k+1)}$) vs. Independent Two-Hypothesis Substitution ($d_{(2k+1)}$)** | *"Single-channel fault tolerance ($k=1$) is audited under a fixed unknown faulty channel (dropout $y_j \equiv 0$ or stuck-at-saturation $y_j \equiv 1$ affecting the same channel $j$ across both hypotheses), governed by the $(k+1)$-th order statistic $d_{(k+1)} > 2\delta$. Stronger adversarial models allowing independent unknown fault sets across the two hypotheses require the $(2k+1)$-th order statistic $d_{(2k+1)} > 2\delta$."* |
| **3** | **Co-Adaptation of Task Demand and Physical Constraints (Run11)** | *"Our 4-condition, 5-seed ablation demonstrates that emergent architectures reflect task- and physics-driven foveation and multi-tier dynamic-range allocation: physical boundaries and saturation alone induce multi-tier thresholds ($T_{\max}/T_{\min} = 5.14 \pm 1.85$) and mild core concentration ($\rho_{\mathrm{core}} = 1.35 \pm 0.39$) even under uniform task demand, while shifting high-resolution demand to $(0.4, 0.3)$ relocates sensor density directly to the hotspot. Because our model is quasi-static, we draw only a structural analogy to biological fingertips rather than causal claims regarding temporal-adaptation mechanoreceptor classes."* |
| **4** | **Fair Positioning vs. Strong Baselines (`Direct-Maximin`, `Sat-Aware-Dopt`, `Grid+Opt-T`, Run12)** | *"Under identical $N=16, d_{\min}=0.25$ constraints, `Direct-Maximin`, `Sat-Aware-Dopt`, and `Grid+Opt-T` also achieve 0.00% fixed-load continuous BnB collisions, confirming that multi-tier threshold allocation is the primary driver of high-load saturation immunity. `CGR-TopoDesign` complements these baselines by providing explicit continuous-domain certifiability via active cutting planes while achieving a favorable Pareto balance across dual-load TPD (`75.0% / 77.8%`)."* |
| **5** | **Thick-Elastomer Attenuation ($H/\mathrm{pitch} \ge 1.5$) & Edge Blind Spots (Run09, Run02–03)** | *"Under unified $H/\mathrm{pitch}=0.25$ reference calibration, increasing elastomer thickness to $H/\mathrm{pitch}=2$ attenuates interior vertical strain $\varepsilon_{zz}$ by $7.3\times$ and bottom interface stress $\sigma_{zz}$ by $27.8\times$ (rebounding `CGR` $\sigma_{zz}$ collisions to `7.8%`). In addition, inward sensor concentration trades peripheral corner sensitivity (`UG-6` `4/17` vs. `BIO-6` `20/149`) and can induce sparse-sector TPD blind spots (`100/10089 <= 1/25`)."* |
| **6** | **Purely Theoretical & 3D Linear-Elasticity Simulation Scope** | *"This work is a theoretical, continuum-FEM (quasi-static linear isotropic elasticity, $\nu=0.45$, normal indentation with regularized patch $a_{\mathrm{reg}}=0.30$), and exact-certification study. Physical hardware fabrication, viscoelastic hysteresis, tangential shear coupling, and dynamic slip are outside the scope of this study and constitute next-stage experimental validation."* |
