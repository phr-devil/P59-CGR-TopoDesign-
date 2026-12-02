# Complete Mathematical Theory, Step-by-Step LaTeX Proofs, and Physical Boundaries (P59 v2.0)

This document unifies all frozen v1.0 theory (`theory/THEORY_FREEZE_v1.0.md`, `T01`–`T03`) and v2.0 mathematical extensions (`Run04`–`Run08`). All `Theorem` and `Proof` environments below are publication-ready LaTeX suitable for direct inclusion in the Main Text and Supplementary Information (SI).

---

## 1. Unified Conflict-Free Symbol Table

| Symbol | LaTeX | Domain / Value | Definition |
| :--- | :--- | :--- | :--- |
| Domain / Aperture | `\Omega` | `[-1, 1]^2` | Normalized 2D tactile sensing aperture (area $4$). |
| Sensor count | `N` | `\{4, 6, 16, 36\}` | Number of tactile sensing channels. |
| Sensor coordinates | `x_i` | `x_i \in \Omega` | 2D position of sensor $i \in \{0, \dots, N-1\}$. |
| Saturation threshold | `T_i` | `T_i > 0` | Saturation scale of channel $i$; exact budget $\sum_{i=1}^N T_i = B = N$. |
| Minimum threshold | `T_{\min}` | `\min_i T_i` | Smallest channel threshold in an array. |
| Spatial kernel | `K(x_i, c)` | `(1 + \|x_i - c\|_2^2 / \sigma^2)^{-1}` | Analytical Lorentzian elastic kernel ($\sigma = 1$), or normalized 3D FEM Green's function $K^{\mathrm{FEM}}$. |
| Contact load state | `p = (F, c, a)` | `F > 0, c \in \Omega, a \ge 0` | Normal force $F$, center of pressure (CoP) $c$, and Hertzian contact radius $a$ ($a=0$ for point load). |
| Unsaturated signal | `s_i(p)` | `\mathbb{R}_{\ge 0}` | Linear elastic response at sensor $i$ before saturation. |
| Normalized drive | `u_i(p)` | `s_i(p) / T_i` | Dimensionless load-to-threshold ratio at sensor $i$. |
| Hard-saturation readout | `y_i^{\mathrm{hard}}(p)` | `\min(1, u_i(p))` | Ideal clipped transducer readout on $[0, 1]$. |
| Soft-saturation readout | `y_i^{\mathrm{soft}}(p)` | `\psi(u_i) = u_i / (1 + u_i)` | Monotone strictly concave rational soft-saturation readout on $[0, 1)$. |
| Measurement noise bound | `\delta` | `1/50` (`0.02`) | Per-channel bounded observation noise ($2\delta = 1/25 = 0.04$). |
| Risk / separation thresholds | `\tau_{\mathrm{force}}, \tau_c` | `1/2, 1/2` | Force-error risk threshold and centroid separation half-bound ($(2\tau_c)^2 = 1$). |
| Kernel perturbation bound | `\varepsilon_K` | `\sup_{i,c} |K^{\mathrm{FEM}} - K|` | Uniform forward-model kernel mismatch bound; induces $\delta_{\mathrm{eff}} = \delta + F_{\max}\varepsilon_K / T_{\min}$. |
| Envelope half-width | `\varepsilon_{\mathrm{env}}` | `\frac{1}{2}\max_{u \ge 0}(\overline{\psi}(u)-\underline{\psi}(u))` | Exact global half-width of piecewise-linear rational envelope; induces $\delta_{\mathrm{soft}} = \delta + \varepsilon_{\mathrm{env}}$. |
| Elastomer thickness ratio | `H_{\mathrm{el}} / \mathrm{pitch}` | `\{1/4, 1/2, 1, 3/2, 2\}` | Dimensionless 3D FEM slab thickness ($\mathrm{pitch} = 0.01\text{ m}$, $E = 10^5\text{ Pa}$, $\nu = 0.45$). |
| Effective smoothing width | `\sigma_{\mathrm{eff}}(H_{\mathrm{el}})` | `[0.309, 0.407]` | Fitted spatial width of the 3D continuum elasticity displacement response. |
| Core-to-periphery density ratio | `\rho_{\mathrm{core}} / \rho_{\mathrm{periph}}` | `\frac{N_{\mathrm{core}}/(\pi/4)}{N_{\mathrm{periph}}/(4-\pi/4)}` | Ratio of sensor areal density inside $\|x\|_2 \le 1/2$ to outside $\|x\|_2 > 1/2$. |

---

## 2. Complete Step-by-Step Theorems and Proofs (LaTeX)

### Proposition 1: Active-Set Rank Deficiency, Single-Split Reduction, and Decoder-Independent Minimax No-Go Lower Bound

```latex
\begin{theorem}[Decoder-Independent Minimax Lower Bound and Exact Branch-Tree Certification]
\label{thm:minimax_nogo}
Let $\mathcal{P}$ be a compact set of admissible contact states, let $g:\mathcal{P}\to\mathbb{R}^d$ be a physical quantity of interest (such as total normal force $g(p)=F$ or center of pressure $g(p)=c$), and let $y:\mathcal{P}\to[0,1]^N$ be the deterministic sensor map corrupted by bounded additive noise $\|\eta\|_\infty \le \delta$.
\begin{enumerate}
  \item \textbf{(Ghost-Collision No-Go Lower Bound)} If there exist two admissible states $p_1, p_2 \in \mathcal{P}$ such that $\|y(p_1) - y(p_2)\|_\infty \le 2\delta$, then for \emph{every} (possibly randomized or nonlinear) decoder $\hat{g}:\mathbb{R}^N\to\mathbb{R}^d$, the worst-case estimation risk satisfies
  \begin{equation}
    R(\hat{g}) := \sup_{p\in\mathcal{P},\;\|\eta\|_\infty \le \delta} \| \hat{g}(y(p)+\eta) - g(p) \| \;\ge\; \frac{1}{2}\,\|g(p_1) - g(p_2)\|.
  \end{equation}
  In particular, under hard saturation $y_i(p)=\min(1, s_i(p)/T_i)$, let $\mathcal{A}(p)=\{i : s_i(p) < T_i\}$ be the unsaturated active set. Whenever $\mathcal{A}(p_1)=\mathcal{A}(p_2)=\mathcal{A}$ and the active Jacobian $J_{\mathcal{A}}$ is rank-deficient ($\mathrm{rank}(J_{\mathcal{A}}) < \dim(\mathcal{P})$), a nontrivial nullspace direction exists even at $\delta=0$, yielding strictly positive minimax risk $R^* > 0$.
  \item \textbf{(Exact Single-Split Reduction for 1D Force Estimation)} For scalar load $F \in [F_{\min}, F_{\max}]$ with $y_i(F) = \min(1, F / S_i)$ ($S_i = T_i / K_i > 0$) and ordered pair $F_1 \le F_2$, the nonconvex constraint $|y_i(F_2) - y_i(F_1)| \le 2\delta$ is \emph{exact-equivalent} to the single binary disjunction on $F_2$ at $S_i$:
  \begin{equation}
    \bigl(F_2 \le S_i \;\wedge\; F_2 - F_1 \le 2\delta S_i\bigr)
    \;\lor\;
    \bigl(F_2 \ge S_i \;\wedge\; F_1 \ge (1 - 2\delta) S_i\bigr).
  \end{equation}
  \item \textbf{(Exact Minimax Sandwich)} Consequently, the exact minimax risk $R_{\mathrm{force}}^* = \sup\{\frac{F_2-F_1}{2} : F_{\min} \le F_1 \le F_2 \le F_{\max},\; \|y(F_2)-y(F_1)\|_\infty \le 2\delta\}$ equals a rational value $R^*$ if and only if: (a) there exists a feasible witness $(F_1^*, F_2^*)$ with $(F_2^*-F_1^*)/2 = R^*$, and (b) every leaf of a complete binary branch tree over $\{F_2 \le S_i, F_2 \ge S_i\}$ admits either an exact Farkas infeasibility certificate ($y_{\mathrm{ub}} \ge 0$, $A^\top y \ge 0$, $b^\top y < 0$) or an exact LP dual upper bound ($y_{\mathrm{ub}} \ge 0$, $A^\top y \ge c$, $b^\top y \le R^*$).
\end{enumerate}
\end{theorem}

\begin{proof}
\textbf{Part 1 (Le Cam / Two-Point Indistinguishability).}
Define the midpoint observation $\bar{y} := \frac{1}{2}(y(p_1) + y(p_2)) \in [0,1]^N$, and set $\eta_1 := \bar{y} - y(p_1) = \frac{1}{2}(y(p_2) - y(p_1))$ and $\eta_2 := \bar{y} - y(p_2) = -\eta_1$. By hypothesis, $\|\eta_1\|_\infty = \|\eta_2\|_\infty = \frac{1}{2}\|y(p_2) - y(p_1)\|_\infty \le \delta$, so both $(p_1, \eta_1)$ and $(p_2, \eta_2)$ are admissible and produce the identical noisy measurement $\bar{y}$. For any decoder $\hat{g}$, the triangle inequality gives
\[
  \|g(p_1) - g(p_2)\|
  \le \|\hat{g}(\bar{y}) - g(p_1)\| + \|\hat{g}(\bar{y}) - g(p_2)\|
  \le 2 \max_{k\in\{1,2\}} \|\hat{g}(y(p_k)+\eta_k) - g(p_k)\|
  \le 2 R(\hat{g}).
\]
Dividing by $2$ yields the lower bound. When $\mathcal{A}(p) = \mathcal{A}$ is locally constant and $\mathrm{rank}(J_{\mathcal{A}}) < \dim(\mathcal{P})$, all saturated channels $i \notin \mathcal{A}$ satisfy $\nabla y_i \equiv 0$, so any nonzero vector $v \in \ker(J_{\mathcal{A}})$ perturbs $p_1 = p$ to $p_2 = p + \epsilon v$ with $y(p_2) = y(p_1)$ identically (even for $\delta = 0$). For example, in `T01_ZERO_NOISE_UU` ($S_i = 3$, $F \in [1/4, 6]$, $\delta = 0$), $\mathcal{A}(F) = \emptyset$ on $[3, 6]$, yielding witness $(F_1, F_2) = (3, 6)$ and $R^*_{\mathrm{force}} = 3/2$.

\textbf{Part 2 (Single-Split Equivalence).}
Since $F_1 \le F_2$ and $y_i(F) = \min(1, F/S_i)$ is nondecreasing, $|y_i(F_2)-y_i(F_1)| = y_i(F_2) - y_i(F_1)$.
\emph{Case A ($F_2 \le S_i$):} Then $F_1 \le F_2 \le S_i$, so $y_i(F_2) = F_2/S_i$ and $y_i(F_1) = F_1/S_i$. Thus $y_i(F_2)-y_i(F_1) \le 2\delta \iff F_2 - F_1 \le 2\delta S_i$.
\emph{Case B ($F_2 \ge S_i$):} Then $y_i(F_2) = 1$. Hence $1 - \min(1, F_1/S_i) \le 2\delta \iff \min(1, F_1/S_i) \ge 1 - 2\delta$. Since $\delta \ge 0$ implies $1 \ge 1 - 2\delta$ automatically, this holds if and only if $F_1/S_i \ge 1 - 2\delta$, i.e., $F_1 \ge (1 - 2\delta) S_i$.
Because $\{F_2 \le S_i\} \cup \{F_2 \ge S_i\} = \mathbb{R}$ is an exact closed cover, the disjunction is exact without splitting on $F_1$.

\textbf{Part 3 (Minimax Sandwich).}
A feasible witness $(F_1^*, F_2^*)$ proves $R_{\mathrm{force}}^* \ge R^*$ by Part 1. Conversely, because the binary branch tree partitions the feasible region into linear polyhedra $\mathcal{L}_\ell = \{x : A_\ell x \le b_\ell\}$, any leaf with a Farkas multiplier $y \ge 0$ satisfying $A_\ell^\top y = 0$ and $b_\ell^\top y < 0$ is empty (otherwise $0 = y^\top A_\ell x \le y^\top b_\ell < 0$, contradiction), and any leaf with a dual multiplier $y \ge 0$ satisfying $A_\ell^\top y = c$ and $b_\ell^\top y \le R^*$ satisfies $c^\top x = y^\top A_\ell x \le y^\top b_\ell \le R^*$ for all $x \in \mathcal{L}_\ell$. Taking the maximum over all leaves gives $R_{\mathrm{force}}^* \le R^*$, closing the sandwich with zero gap.
\end{proof}
```
- **Verifier cross-reference**: `src/verify_cert.py` (`verify_farkas_leaf`, `verify_dual_bound_leaf`, `verify_separated_certificate`, `verify_minimax_optimality`) and `runs/01_t01_regression/verify_t01.py` (`rebuild_t01_spec`, `obs_t01_exact`, `main`).

---

### Proposition 2: Strict Three-Same 2×2 Factor Decoupling and Breakdown of Linear Fisher Optimality

```latex
\begin{theorem}[Same-Aperture / Same-Budget Factor Decoupling and Fisher D-Optimal Breakdown]
\label{thm:three_same_breakdown}
Fix the three-same constraints: $N=6$ sensors, aperture $\Omega = [-1,1]^2$, exact threshold budget $\sum_{i=1}^6 T_i = 6$, Lorentzian kernel $K(x_i, c) = (1 + \|x_i - c\|_2^2)^{-1}$, and noise bound $\delta = 1/50$ ($2\delta = 1/25$). Consider the separated contact pair $c_A = (-3/5, 0)$ and $c_B = (3/5, 0)$ with squared separation $d^2 = \|c_A - c_B\|_2^2 = 36/25 > 1 = (2\tau_c)^2$.
\begin{enumerate}
  \item \textbf{(Uniform-Threshold Saturation Collapse)} Under uniform thresholds $T_i = 1$ ($i=1,\dots,6$), any layout $X \subset [-1,1]^2$ whose maximum squared distance to $c_A$ and $c_B$ satisfies $\max_i \|x_i - c\|_2^2 \le F - 1$ suffers complete simultaneous saturation $y^{\mathrm{hard}}(F, c_A) = y^{\mathrm{hard}}(F, c_B) = \mathbf{1}_6$, hence $\|y^{\mathrm{hard}}(F, c_A) - y^{\mathrm{hard}}(F, c_B)\|_\infty = 0 \le 1/25$ (\texttt{COLLISION}).
  \item \textbf{(Breakdown of Linear Fisher D-Optimal \texttt{B1-Dopt} at $F=5/2$)} Because the linear no-saturation Fisher information $\det(J(c)^\top J(c))$ for $K(r) = (1+r^2)^{-1}$ is maximized when sensors cluster near the peak gradient radius $r^* = 1/\sqrt{3} \approx 0.577$, \texttt{B1-Dopt} places all 6 sensors on a ring of radius $r \approx 0.525$ ($\log\det = +1.5431$). Every sensor satisfies $\|x_i - c_A\|_2^2 \le 3/2$ and $\|x_i - c_B\|_2^2 \le 3/2$, triggering complete saturation ($\ell_\infty = 0$, \texttt{COLLISION}) already at $F = 5/2$ (and $F = 5$).
  \item \textbf{(Strict Separation via Heterogeneous Budget Reallocation)} Both \texttt{UG-U} and \texttt{BIO-U} (uniform $T_i=1$) collapse to $\ell_\infty = 0$ at $F = 5$, proving that geometry alone without threshold heterogeneity fails at $F = 5$. Conversely, reallocating the exact same budget $B=6$ to \texttt{BIO-H} ($T = [4/5, 2, 4/5, 4/5, 4/5, 4/5]$) keeps node $x_1 = (4/5, 0)$ unsaturated at $c_A$, yielding exact separation $\ell_\infty = 23/148 > 1/25$ at $F=5$ (and $171/296 > 1/25$ at $F=5/2$).
\end{enumerate}
\end{theorem}

\begin{proof}
\textbf{Part 1.} For $T_i = 1$, $y_i^{\mathrm{hard}}(F, c) = \min\!\left(1, \frac{F}{1 + \|x_i - c\|_2^2}\right) = 1$ if and only if $1 + \|x_i - c\|_2^2 \le F$, i.e., $\|x_i - c\|_2^2 \le F - 1$. If this holds for all $i$ at both $c_A$ and $c_B$, then $y^{\mathrm{hard}}(F, c_A) = y^{\mathrm{hard}}(F, c_B) = \mathbf{1}_6$, so $\|y^{\mathrm{hard}}(F, c_A) - y^{\mathrm{hard}}(F, c_B)\|_\infty = 0 \le 2\delta$.

\textbf{Part 2.} For $K(r) = (1+r^2)^{-1}$, the radial derivative magnitude $|\partial_r K(r)| = 2r(1+r^2)^{-2}$ satisfies $\partial_r |\partial_r K| = 2(1-3r^2)(1+r^2)^{-3} = 0$ uniquely at $r^* = 1/\sqrt{3}$. Consequently, the core-disk Fisher D-optimal layout \texttt{B1-Dopt} concentrates all 6 rationalized sensors within $\|x_i\|_2 \le 0.530$. For $c \in \{(-3/5,0), (3/5,0)\}$, the farthest sensor in \texttt{B1-Dopt} is $x_5 = (-41/84, -108/557)$ relative to $c_B = (3/5, 0)$ (and symmetrically $x_0$ relative to $c_A$), giving
\[
  \|x_5 - c_B\|_2^2 = \left(\frac{41}{84} + \frac{3}{5}\right)^2 + \left(\frac{108}{557}\right)^2 < \frac{3}{2} = \frac{5}{2} - 1.
\]
By Part 1, all 6 channels saturate identically at $F = 5/2$ and $F = 5$, yielding $\ell_\infty = 0 \le 1/25$.

\textbf{Part 3.} For \texttt{UG-U} on $[-1,1]^2$, the maximum squared distance from $c_A = (-3/5, 0)$ is to corner $(1, \pm 1)$: $(8/5)^2 + 1^2 = 89/25 = 3.56 < 4 = 5 - 1$, so \texttt{UG-U} saturates all 6 channels ($\ell_\infty = 0$) at $F = 5$. For \texttt{BIO-U}, $\max_i \|x_i - c_A\|_2^2 = (7/5)^2 = 49/25 < 4$, so \texttt{BIO-U} also gives $\ell_\infty = 0$. For \texttt{BIO-H}, node $x_1 = (4/5, 0)$ has $T_1 = 2$ and $\|x_1 - c_A\|_2^2 = (7/5)^2 = 49/25$, whence at $F = 5$:
\[
  y_1^{\mathrm{hard}}(5, c_A) = \frac{5}{(1 + 49/25)\cdot 2} = \frac{125}{148} < 1, \qquad
  y_1^{\mathrm{hard}}(5, c_B) = \min\!\left(1, \frac{5}{(1 + 1/25)\cdot 2}\right) = 1.
\]
Hence $\|y^{\mathrm{hard}}(5, c_A) - y^{\mathrm{hard}}(5, c_B)\|_\infty = 1 - \frac{125}{148} = \frac{23}{148} > \frac{1}{25}$ (\texttt{SEPARATED}). At $F = 5/2$, $y_1^{\mathrm{hard}}(5/2, c_A) = 125/296$ and $y_1^{\mathrm{hard}}(5/2, c_B) = 1$, giving $\ell_\infty = 171/296 > 1/25$.
\end{proof}
```
- **Verifier cross-reference**: `runs/02_t02_spatial/verify_t02.py` (`obs_q`, `linf_q`, `main`) and `runs/04_ablation_and_baselines/verify_run04.py` (`_obs_lorentz`, `_linf`, `main`).

---

### Proposition 3: Kernel Perturbation Propagation Bound ($\delta_{\mathrm{eff}}$) and Mechanical Low-Pass Scaling Law

```latex
\begin{theorem}[T-R2 Kernel Perturbation Propagation Bound and 3D Elasticity Scaling]
\label{thm:kernel_perturbation}
Let $K$ and $\widetilde{K}$ be two nonnegative forward kernels on $\Omega$ satisfying the uniform mismatch bound $\sup_{i \in \{1,\dots,N\},\; c \in \Omega} |\widetilde{K}(x_i, c) - K(x_i, c)| \le \varepsilon_K$. For any contact force $F \in [0, F_{\max}]$, thresholds $T_i \ge T_{\min} > 0$, and any $1$-Lipschitz saturation nonlinearity $\phi:\mathbb{R}_{\ge 0}\to[0,1]$ (including both hard clip $\phi(u)=\min(1,u)$ and soft saturation $\phi(u)=u/(1+u)$), the observation discrepancy satisfies
\begin{equation}
  \|\widetilde{y}(F, c) - y(F, c)\|_\infty \;\le\; \frac{F_{\max}\,\varepsilon_K}{T_{\min}} \quad \forall c \in \Omega.
\end{equation}
Consequently, any separation certificate verified for kernel $K$ under the inflated effective noise bound
\begin{equation}
  \delta_{\mathrm{eff}} := \delta + \frac{F_{\max}\,\varepsilon_K}{T_{\min}}
\end{equation}
transfers soundly to the perturbed physical kernel $\widetilde{K}$ under noise bound $\delta$.
\end{theorem}

\begin{proof}
Fix any sensor $i \in \{1,\dots,N\}$ and any contact $(F, c)$ with $0 \le F \le F_{\max}$. Because $\phi$ is $1$-Lipschitz on $\mathbb{R}_{\ge 0}$ (for hard clip, $|\min(1,a)-\min(1,b)| \le |a-b|$; for soft saturation $\psi'(u) = (1+u)^{-2} \in (0, 1]$),
\[
  |\widetilde{y}_i(F, c) - y_i(F, c)|
  = \left|\phi\!\left(\frac{F\widetilde{K}(x_i,c)}{T_i}\right) - \phi\!\left(\frac{FK(x_i,c)}{T_i}\right)\right|
  \le \frac{F}{T_i}\,|\widetilde{K}(x_i, c) - K(x_i, c)|
  \le \frac{F_{\max}\,\varepsilon_K}{T_{\min}}.
\]
Taking the maximum over $i$ yields the first claim. Now suppose $\|y(p_1) - y(p_2)\|_\infty > 2\delta_{\mathrm{eff}}$ under $K$. By the triangle inequality,
\[
  \|\widetilde{y}(p_1) - \widetilde{y}(p_2)\|_\infty
  \ge \|y(p_1) - y(p_2)\|_\infty - \|\widetilde{y}(p_1) - y(p_1)\|_\infty - \|\widetilde{y}(p_2) - y(p_2)\|_\infty
  > 2\delta_{\mathrm{eff}} - 2\,\frac{F_{\max}\,\varepsilon_K}{T_{\min}}
  = 2\delta,
\]
proving strict separation under $\widetilde{K}$ at noise level $\delta$. In the canonical T-R2 check ($\delta=1/50$, $F_{\max}=6$, $T_{\min}=9/10$, $\varepsilon_K=1/100$), $\delta_{\mathrm{eff}} = \frac{1}{50} + \frac{6/100}{9/10} = \frac{1}{50} + \frac{1}{15} = \frac{13}{150}$ and $2\delta_{\mathrm{eff}} = \frac{13}{75}$. In 3D finite-thickness linear elasticity (`Run04`), increasing elastomer thickness $H_{\mathrm{el}}/\mathrm{pitch}$ from $1/4$ to $2$ widens the mechanical Green's function ($\sigma_{\mathrm{eff}}: 0.309 \to 0.407$), which monotonically reduces under-coupling collisions while attenuating high-frequency two-point contrast (TPD).
\end{proof}
```
- **Verifier cross-reference**: `runs/02_t02_spatial/verify_t02.py` (`main`), `runs/04_ablation_and_baselines/verify_run04.py` (`main`, 5/5 3D FEM thickness levels audited in exact `Fraction`).

---

### Proposition 4: Smooth Soft-Saturation Exact Rational Piecewise-Linear Envelope and Exact $\varepsilon_{\mathrm{env}}$

```latex
\begin{theorem}[Exact Rational Piecewise-Linear Envelope for $\psi(u) = u/(1+u)$]
\label{thm:soft_sat_envelope}
Consider the smooth soft-saturation response $\psi(u) = \frac{u}{1+u}$ on $u \in [0, \infty)$ and any strictly increasing rational knot sequence $0 = u_0 < u_1 < \dots < u_M$. Define the piecewise-linear lower and upper envelopes on each bounded interval $u \in [u_k, u_{k+1}]$ ($0 \le k < M$) by
\begin{align}
  \underline{\psi}_k(u) &:= \frac{u_k}{1+u_k} + \frac{u - u_k}{(1+u_k)(1+u_{k+1})}, \\
  \overline{\psi}_k(u) &:= \min\!\left(1,\; \frac{u_k}{1+u_k} + \frac{u - u_k}{(1+u_k)^2}\right),
\end{align}
and on the tail $u \in [u_M, \infty)$ by $\underline{\psi}_M(u) := \frac{u_M}{1+u_M}$ and $\overline{\psi}_M(u) := 1$. Then:
\begin{enumerate}
  \item \textbf{(Exact Global Bracketing)} $\underline{\psi}(u) \le \psi(u) \le \overline{\psi}(u)$ holds for every $u \ge 0$.
  \item \textbf{(Exact Rational Global Maximum Width)} On each interval $[u_k, u_{k+1}]$, the envelope width $w_k(u) := \overline{\psi}_k(u) - \underline{\psi}_k(u)$ attains its exact maximum at the rational point $u_k^* = \min(2u_k + 1, u_{k+1})$. Thus the global maximum half-width
  \begin{equation}
    \varepsilon_{\mathrm{env}} := \frac{1}{2}\max_{u \ge 0}\bigl(\overline{\psi}(u) - \underline{\psi}(u)\bigr)
    = \frac{1}{2}\max\!\left\{\max_{0 \le k < M} w_k(u_k^*),\;\; \frac{1}{1+u_M}\right\}
  \end{equation}
  is an exact rational number. For the canonical knot sequence $[0, 1/4, 1/2, 1, 2, 4, 8, 16]$, $\varepsilon_{\mathrm{env}} = 2/45$ (attained at $u=4$ on $[2, 4]$), giving $\delta_{\mathrm{soft}} = \delta + \varepsilon_{\mathrm{env}} = 29/450$. For the refined 17-interval sequence ($u_M = 48$), $\varepsilon_{\mathrm{env}} = 1/72$ and $\delta_{\mathrm{soft}} = 61/1800$.
  \item \textbf{(Sound Separation Certification)} Let $\hat{\psi}(u) := \frac{1}{2}(\underline{\psi}(u) + \overline{\psi}(u))$ be the piecewise-linear envelope midpoint. For any two states $p_A, p_B$, either $\|\hat{\psi}(u(p_A)) - \hat{\psi}(u(p_B))\|_\infty > 2\delta_{\mathrm{soft}}$ or positive band gap $\max_i \max(\underline{\psi}(u_{i,A}) - \overline{\psi}(u_{i,B}),\, \underline{\psi}(u_{i,B}) - \overline{\psi}(u_{i,A})) > 2\delta$ rigorously implies exact soft-saturation separation $\|y^{\mathrm{soft}}(p_A) - y^{\mathrm{soft}}(p_B)\|_\infty > 2\delta$.
\end{enumerate}
\end{theorem}

\begin{proof}
\textbf{Part 1.} Compute the derivatives of $\psi(u) = 1 - (1+u)^{-1}$: $\psi'(u) = (1+u)^{-2} > 0$ and $\psi''(u) = -2(1+u)^{-3} < 0$ for all $u \ge 0$, so $\psi$ is strictly increasing, strictly concave, and bounded above by $1$.
On $[u_k, u_{k+1}]$, $\underline{\psi}_k(u)$ is the secant line through $(u_k, \psi(u_k))$ and $(u_{k+1}, \psi(u_{k+1}))$, because its slope is $\frac{\psi(u_{k+1})-\psi(u_k)}{u_{k+1}-u_k} = \frac{1}{(1+u_k)(1+u_{k+1})}$. Strict concavity implies $\underline{\psi}_k(u) \le \psi(u)$ on $[u_k, u_{k+1}]$. Similarly, $t_k(u) := \psi(u_k) + \psi'(u_k)(u - u_k) = \frac{u_k}{1+u_k} + \frac{u-u_k}{(1+u_k)^2}$ is the tangent line at $u_k$, so concavity implies $\psi(u) \le t_k(u)$, while $\psi(u) < 1$ gives $\psi(u) \le \min(1, t_k(u)) = \overline{\psi}_k(u)$. On $[u_M, \infty)$, monotonicity gives $\frac{u_M}{1+u_M} = \psi(u_M) \le \psi(u) < 1$.

\textbf{Part 2.} On $[u_k, u_{k+1}]$, the tangent line hits $1$ at the unique point $u_k^{\mathrm{cap}}$ solving $\frac{u_k}{1+u_k} + \frac{u_k^{\mathrm{cap}}-u_k}{(1+u_k)^2} = 1 \iff u_k^{\mathrm{cap}} - u_k = 1 + u_k \iff u_k^{\mathrm{cap}} = 2u_k + 1$.
For $u \in [u_k, \min(2u_k+1, u_{k+1})]$, $w_k'(u) = (1+u_k)^{-2} - (1+u_k)^{-1}(1+u_{k+1})^{-1} > 0$ (since $u_{k+1} > u_k$), so $w_k$ is strictly increasing. For $u \in [\min(2u_k+1, u_{k+1}), u_{k+1}]$, $\overline{\psi}_k(u) \equiv 1$, so $w_k'(u) = -(1+u_k)^{-1}(1+u_{k+1})^{-1} < 0$ and $w_k$ is strictly decreasing. Hence $w_k$ attains its unique maximum on $[u_k, u_{k+1}]$ at $u_k^* = \min(2u_k+1, u_{k+1})$. On the tail $[u_M, \infty)$, the width is identically $1 - \frac{u_M}{1+u_M} = \frac{1}{1+u_M}$.
Evaluating the canonical knots $[0, 1/4, 1/2, 1, 2, 4, 8, 16]$ gives $u_k^{\mathrm{cap}} > u_{k+1}$ on every bounded interval, so $u_k^* = u_{k+1}$ and $w_k(u_{k+1}) = \frac{(u_{k+1}-u_k)^2}{(1+u_k)^2(1+u_{k+1})}$:
\[
  w_0 = \frac{1}{20},\; w_1 = \frac{2}{75},\; w_2 = \frac{1}{18},\; w_3 = \frac{1}{12},\;
  w_4 = \frac{4}{45},\; w_5 = \frac{16}{225},\; w_6 = \frac{64}{1377},\; w_{\mathrm{tail}} = \frac{1}{17}.
\]
The exact maximum is $w_4 = 4/45$ at $u = 4$, yielding $\varepsilon_{\mathrm{env}} = 2/45$ and $\delta_{\mathrm{soft}} = 1/50 + 2/45 = 29/450$.

\textbf{Part 3.} By Parts 1–2, $|\psi(u) - \hat{\psi}(u)| \le \frac{1}{2}(\overline{\psi}(u)-\underline{\psi}(u)) \le \varepsilon_{\mathrm{env}}$ for all $u \ge 0$. Thus for every channel $i$,
\[
  |\psi(u_{i,A}) - \psi(u_{i,B})| \ge |\hat{\psi}(u_{i,A}) - \hat{\psi}(u_{i,B})| - 2\varepsilon_{\mathrm{env}}.
\]
If $\|\hat{\psi}(u_A) - \hat{\psi}(u_B)\|_\infty > 2\delta_{\mathrm{soft}} = 2\delta + 2\varepsilon_{\mathrm{env}}$, then $\|\psi(u_A) - \psi(u_B)\|_\infty > 2\delta$. Likewise, if $\underline{\psi}(u_{i,A}) - \overline{\psi}(u_{i,B}) > 2\delta$, then $\psi(u_{i,A}) - \psi(u_{i,B}) \ge \underline{\psi}(u_{i,A}) - \overline{\psi}(u_{i,B}) > 2\delta$ directly.
\end{proof}
```
- **Verifier cross-reference**: `runs/06_soft_saturation/verify_run06.py` (`_psi`, `_psi_env`, `_verify_envelope_block`, `main`).

---

### Proposition 5: Exact Rational Hertzian Quadrature, Cross-Scale Ghost Collisions, and $k=1$ Fault Equivalence

```latex
\begin{theorem}[Exact Rational Hertzian Quadrature and $k=1$ Fault Equivalence]
\label{thm:hertz_and_fault}
\begin{enumerate}
  \item \textbf{(Exact 9-Point Rational Hertzian Quadrature)} For a 2D Hertzian contact pressure $p(r) = \frac{3F}{2\pi a^2}\sqrt{1 - (r/a)^2}$ on a disk of radius $a > 0$ centered at $c$, the exact second radial moment is $\mathbb{E}[r^2] = \frac{2}{5}a^2$. The 9-point symmetric rational quadrature $\mathcal{Q}_9$ placing weight $w_0 = 11/60$ at $(0,0)$, $w_1 = 1/10$ at $(\pm \frac{1}{2}a, 0), (0, \pm \frac{1}{2}a)$, and $w_2 = 5/48$ at $(\pm \frac{3}{5}a, \pm \frac{3}{5}a)$ lies strictly inside the open disk ($r_q < a$), has strictly positive rational weights, and matches total force ($\sum w_q = 1$), center of pressure ($\sum w_q \xi_q = 0$), and second radial moment ($\sum w_q \|\xi_q\|_2^2 = \frac{2}{5}a^2$) identically in $\mathbb{Q}$.
  \item \textbf{(Cross-Scale Ghost Collisions)} Under $\mathcal{Q}_9$, large-area lighter contact vs.\ small-area heavier contact induces exact hard-saturation ghost collisions ($\ell_\infty = 0 \le 1/25$) on both \texttt{UG-U} and \texttt{B1-Dopt} for separated centers (`W1`: $(F_A, c_A, a_A) = (5, (-3/5,0), 3/5)$ vs.\ $(7, (3/5,0), 1/5)$) and identical centers (`W2`: $(3, (0,0), 3/5)$ vs.\ $(5, (0,0), 0)$), whereas \texttt{BIO-H} and \texttt{CGR-TopoDesign} remain strictly separated.
  \item \textbf{(Exact Equivalence of $k=1$ Dropout and Stuck-at-Saturation Faults)} For any two contact states $p_A, p_B$ and any single faulty channel $j \in \{1,\dots,N\}$, let $y^{(j,\mathrm{drop})}(p)$ replace $y_j(p)$ with $0$ (open-circuit dropout) and $y^{(j,\mathrm{stuck})}(p)$ replace $y_j(p)$ with $1$ (stuck-at-saturation). Then for every $j$,
  \begin{equation}
    \|y^{(j,\mathrm{drop})}(p_A) - y^{(j,\mathrm{drop})}(p_B)\|_\infty
    \;=\;
    \|y^{(j,\mathrm{stuck})}(p_A) - y^{(j,\mathrm{stuck})}(p_B)\|_\infty
    \;=\;
    \max_{i \ne j} |y_i(p_A) - y_i(p_B)|.
  \end{equation}
  Consequently, an array retains $k=1$ fault-tolerant separation on $(p_A, p_B)$ if and only if at least \emph{two} distinct channels satisfy $|y_i(p_A) - y_i(p_B)| > 2\delta$.
\end{enumerate}
\end{theorem}

\begin{proof}
\textbf{Part 1.} Changing variables to $u = r/a \in [0,1]$,
\[
  \mathbb{E}[r^2] = a^2\,\frac{\int_0^1 u^3\sqrt{1-u^2}\,du}{\int_0^1 u\sqrt{1-u^2}\,du}
  = a^2\,\frac{2/15}{1/3} = \frac{2}{5}a^2.
\]
For $\mathcal{Q}_9$, every diagonal node has $r_2^2 = (3/5)^2 + (3/5)^2 = 18/25 < 1$, so all nodes lie strictly inside the disk. Direct rational summation yields:
\[
  \sum_{q=1}^9 w_q = \frac{11}{60} + 4\cdot\frac{1}{10} + 4\cdot\frac{5}{48} = \frac{11 + 24 + 25}{60} = 1,
\]
$\sum w_q \xi_q = (0,0)$ by reflection symmetry, and
\[
  \sum_{q=1}^9 w_q \|\xi_q\|_2^2 = 0 + 4\cdot\frac{1}{10}\cdot\frac{a^2}{4} + 4\cdot\frac{5}{48}\cdot\frac{18 a^2}{25} = \frac{1}{10}a^2 + \frac{3}{10}a^2 = \frac{2}{5}a^2.
\]

\textbf{Part 2.} Direct exact rational evaluation of $y_i(F,c,a) = \min\!\left(1, \frac{F}{T_i}\sum_{q=1}^9 w_q K(x_i, c + a\xi_q)\right)$ on `W1` and `W2` yields $\ell_\infty = 0$ for both \texttt{UG-U} and \texttt{B1-Dopt}, while \texttt{BIO-H} achieves $0.1451$ (`W1`) and $0.1086$ (`W2`) and \texttt{CGR-TopoDesign} achieves $0.3937$ (`W1`) and $0.3527$ (`W2`), all strictly $> 1/25$.

\textbf{Part 3.} Under either fault model, channel $j$ outputs a constant $c_0 \in \{0, 1\}$ independent of the contact state $p$, so $|y_j^{(j)}(p_A) - y_j^{(j)}(p_B)| = |c_0 - c_0| = 0$, while all channels $i \ne j$ remain unchanged. Hence the $\ell_\infty$ discrepancy equals $\max_{i \ne j}|y_i(p_A) - y_i(p_B)|$ in both cases. Taking the worst case over $j \in \{1,\dots,N\}$ yields the second-largest channel difference $\mathrm{secondmax}_i |y_i(p_A) - y_i(p_B)|$, which exceeds $2\delta$ if and only if at least two distinct channels individually exceed $2\delta$. This directly explains why \texttt{BIO-H} (only one high-threshold channel $T_1 = 2$) collapses to $\ell_\infty = 0$ at $F=5$ under failure of channel 1, whereas \texttt{CGR-TopoDesign} (two high-threshold channels $T_3 = 35/19$, $T_5 \approx 1.843$) retains $\ell_\infty = 17/42 \approx 0.4048 > 1/25$ under every single-channel fault.
\end{proof}
```
- **Verifier cross-reference**: `runs/07_hertz_and_fault/verify_run07.py` (`_hertz_obs`, `_linf`, `main`).

---

### Proposition 6 (Scaling Mechanism): Why Core TPD and Saturation Cuts Drive Bionic Emergence in `Run08`

For a two-point contact at half-spacing $h \in \{1/4, 2/5, 3/5\}$ ($c_1 = c_0 - h e$, $c_2 = c_0 + h e$, $F_0 = 1/2$), the unsaturated two-point vs. single-point contrast at sensor $x_i$ is $\Delta s_i = \bigl|K(x_i, c_0) - \frac{1}{2}\bigl(K(x_i, c_1) + K(x_i, c_2)\bigr)\bigr| \approx \frac{1}{2} h^2 |e^\top \nabla^2 K(x_i - c_0) e|$. Because the radial Laplacian $-\nabla^2 K(r)$ of $K(r) = (1+r^2)^{-1}$ attains its sharp maximum at $r = 0$, resolving fine core TPD pairs ($h = 1/4$) pulls sensors into the core ($\|x_i\|_2 \le 1/2$) while lowering their thresholds ($T_i \in [0.55, 0.80]$, RA1-like) to amplify $\Delta y_i = \Delta s_i / T_i$ above $2\delta = 1/25$ without clipping. Simultaneously, the active high-load cutting-plane oracle ($F \in \{1, 5/2, 4, 5\}$) with smooth desaturation gradient escape $\sum_c \max(0, \mathrm{softmin}_i \min(u_{i,A}, u_{i,B}) - 0.98)^2$ forces a small subset of peripheral/corner anchors to raise their thresholds ($T_i > 1.2$, SA1-like) under the exact budget $\sum_{i=1}^N T_i = N$. Thus foveal density concentration ($\rho_{\mathrm{core}}/\rho_{\mathrm{periph}} > 1$) and bimodal SA1/RA1 threshold differentiation emerge purely from task physics with zero geometric or threshold prior.
- **Verifier cross-reference**: `runs/08_scale_bio_emergence/verify_run08.py` (`_obs_lorentz`, `_linf`, `main`).

---

## 3. Honest Physical Boundaries and Scope Limitations (Mandatory Disclosures)

Collaborators **must** preserve all five boundaries transparently in Results and Discussion:

1. **Thick Elastomer Low-Pass Ceiling ($H_{\mathrm{el}}/\mathrm{pitch} \ge 3/2$)**: In 3D continuum elasticity (`Run04`), thick elastomers ($H_{\mathrm{el}}/\mathrm{pitch} \in \{3/2, 2\}$) broaden the mechanical kernel ($\sigma_{\mathrm{eff}} = 0.407$), driving spatial collisions to `0.0%` for `BIO-H` and `B1-Dopt` while degrading TPD resolution (`BIO-H`: `100% -> 87.5%`; `UG-U`: `25.0% -> 8.3%`). Thin-to-moderate layers ($H_{\mathrm{el}}/\mathrm{pitch} \in [1/4, 1]$) are the regime where topology–threshold co-design delivers its largest advantage.
2. **Edge and Corner Coverage Trade-Off (`Run02`)**: Concentrating sensors inward (`BIO-6`) reduces peripheral sensitivity compared to edge-mounted grids (`UG-6`). At $F = 1/2, c = (7/4, 7/4)$, `UG-6` corner `(1,1)` reads $4/17 \approx 0.2353$, whereas `BIO-6`'s strongest channel reads $20/149 \approx 0.1342$.
3. **Sparse-Sector Anisotropic TPD Degeneracy (`Run03`)**: Non-uniform layouts can create local TPD blind spots in sparse sectors. Exact rational search found **16** counterexamples inside $[-1,1]^2$ where `BIO-H-orig` fails TPD while `UG-U` succeeds (strongest witness: $F_0=1/2$, $c_1=(-1,-3/5), c_2=(-3/5,-1), c_0=(-4/5,-4/5)$: `BIO-H-orig` `100/10089 <= 1/25 < UG-U` `50/783`).
4. **Mid-Range Force Trade-Off (`Run01`) & Small-$N$ Fault TPD Trade-Off (`Run07` → `Run08`)**:
   - In `T01_MID_NEG`, `H-S` saturates its 3 low-threshold channels on $[1,2]$ and incurs $R^* = 39/200 = 0.195$ vs. `U-U`'s $R^* = 3/50 = 0.060$ (still strictly $< \tau = 1/2$).
   - At small scale $N=6$ (`Run07`), `CGR-TopoDesign` keeps worst-case $k=1$ spatial collisions at `4.6%` (`F=5` separated at `0.4048`), but losing one central low-threshold sensor drops worst-case $k=1$ TPD to `20.8%` (`31.2%` retention). Scaling to $N=16, 36$ (`Run08`) eliminates this trade-off (`CGR-16` $k=1$ TPD `95.8%`; `CGR-36` $k=1$ TPD `100.0%` and $k=1$ collision `0.0%`).
5. **Theoretical and Computational Scope**: This study is purely theoretical, continuum-FEM (`scikit-fem`, quasi-static linear isotropic elasticity, $\nu=0.45$, normal indentation), and exact-certification based. Physical hardware fabrication, viscoelastic hysteresis, tangential shear coupling, and dynamic slip are outside the scope of v2.0 and should be framed as future experimental validation.
