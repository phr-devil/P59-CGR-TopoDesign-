# THEORY_FREEZE_v3.0 — Project P59 v3.0 Mathematical Contract & Complete Proofs

**Status**: FROZEN (v3.0 Theoretical Upgrade; v1.0/v2.0 frozen files remain untouched)  
**Arithmetic Standard**: All formal certificates, interval bounds, and verification checks use exact rational arithmetic (`fractions.Fraction`) with zero floating-point tolerances.  
**Framing Standard**: Emergent architectures are rigorously framed as *fovea-like spatial concentration and multi-tier dynamic-range allocation driven by physical saturation and mechanical coupling*, rather than teleological biological imitation.

---

## 1. Unified Rectified Observation Model & Dual-Load TPD Convention

For any contact state $p = (F, c, a)$ with total normal force $F > 0$, center of pressure $c \in \Omega = [-1,1]^2$, and contact radius $a \ge 0$, the pre-saturation linear elastic signal at sensor $i \in \{1, \dots, N\}$ is $s_i(p) = F \cdot K_i(c, a)$ (for 3D continuum elasticity, $K_i$ may take small negative values due to Poisson rim bulging).

- **Unified Non-Negative Rectified Hard Saturation**:
  $$y_i^{\mathrm{hard}}(p) = \operatorname{clip}\!\left(\frac{s_i(p)}{T_i},\; 0,\; 1\right) := \min\!\left(1,\; \max\!\left(0,\; \frac{s_i(p)}{T_i}\right)\right) \in [0, 1],$$
  guaranteeing $y_i^{\mathrm{hard}}(p) \in [0, 1]$ and $|y_i^{\mathrm{hard}}(p_A) - y_i^{\mathrm{hard}}(p_B)| \in [0, 1]$ for all physical kernels (including 3D FEM $u_z, \varepsilon_{zz}, \sigma_{zz}$).
- **Smooth Concave Soft Saturation**:
  $$y_i^{\mathrm{soft}}(p) = \psi\!\left(\max\!\left(0, \frac{s_i(p)}{T_i}\right)\right), \qquad \psi(u) = \frac{u}{1 + u} \in [0, 1).$$
- **Unified Dual-Load TPD Convention**:
  For total normal load $F_{\mathrm{total}} \in \{1/2,\; 1\}$, a single-point contact $p_{\mathrm{SP}} = F_{\mathrm{total}}\,\delta_{c_0}$ is compared against an equal-total-load two-point contact $p_{\mathrm{TP}} = \frac{F_{\mathrm{total}}}{2}\,\delta_{c_1} + \frac{F_{\mathrm{total}}}{2}\,\delta_{c_2}$ with $c_0 = (c_1 + c_2)/2$:
  $$s_i^{\mathrm{SP}} = F_{\mathrm{total}}\,K_i(c_0), \qquad s_i^{\mathrm{TP}} = \frac{F_{\mathrm{total}}}{2}\bigl(K_i(c_1) + K_i(c_2)\bigr).$$
  Both $F_{\mathrm{total}} = 0.5$ and $F_{\mathrm{total}} = 1.0$ are reported side by side in all v3.0 benchmarks (`Run11`–`Run12`).

---

## 2. Theorem 1 (Revised Proposition 1): Constant-Rank Level-Set Indistinguishability & Explicit Lorentzian Fiber

### Statement
Let $\mathcal{P} \subset \mathbb{R}_{>0} \times \Omega$ be an open set of contact states $(F, c)$ with $\dim(\mathcal{P}) = d$, and let $y:\mathcal{P} \to [0,1]^N$ be the rectified hard-saturation map $y_i(p) = \operatorname{clip}(F K_i(c)/T_i, 0, 1)$ under bounded noise $\|\eta\|_\infty \le \delta$.
1. **Constant-Rank Fiber Indistinguishability**: Suppose $p_0 \in \mathcal{P}$ lies in an open neighborhood $U \subset \mathcal{P}$ on which the unsaturated active set $\mathcal{A} = \{i : 0 < s_i(p) < T_i\}$ is constant and the active Jacobian $J_{\mathcal{A}}(p) = D y_{\mathcal{A}}(p)$ has constant rank $r < d$. Then by the Constant-Rank Theorem, the level set $\mathcal{M} = \{p \in U : y(p) = y(p_0)\}$ is a smooth embedded submanifold of dimension $d - r \ge 1$ passing through $p_0$. Consequently, even at zero noise ($\delta = 0$), every decoder $\hat{g}$ incurs strictly positive minimax risk $R(\hat{g}) \ge \frac{1}{2}\sup_{p_1, p_2 \in \mathcal{M}} \|g(p_1) - g(p_2)\| > 0$.
2. **Explicit Lorentzian Level-Set Curve**: For a single unsaturated channel $x_1 = (-1, 0)$ with $T_1 = 1$ and Lorentzian kernel $K(x_1, c) = (1 + \|x_1 - c\|_2^2)^{-1}$ (all other channels saturated or dead), the explicit smooth curve
   $$p(t) = \bigl(F(t),\; c(t)\bigr) = \left(\frac{1}{5}\bigl(1 + (t+1)^2\bigr),\;\; (t, 0)\right), \qquad t \in \left[0, \frac{1}{2}\right],$$
   produces the **exact constant observation** $y_1(p(t)) \equiv \frac{1}{5}$ for all $t \in [0, 1/2]$, while spanning force $F \in [2/5, 13/20]$ ($\Delta F = 1/4$) and position $c_x \in [0, 1/2]$ ($\Delta c_x = 1/2$).

### Proof
1. On $U$, every channel $i \notin \mathcal{A}$ is locally constant ($y_i \equiv 0$ or $y_i \equiv 1$), so $y(p) = y(p_0)$ on $U$ iff $y_{\mathcal{A}}(p) = y_{\mathcal{A}}(p_0)$. Because $y_{\mathcal{A}}: U \to \mathbb{R}^{|\mathcal{A}|}$ is $C^\infty$ with constant Jacobian rank $r < d$, the Constant-Rank Theorem provides local diffeomorphisms $\phi: U' \to \mathbb{R}^d$ and $\psi: V' \to \mathbb{R}^{|\mathcal{A}|}$ around $p_0$ and $y_{\mathcal{A}}(p_0)$ such that $(\psi \circ y_{\mathcal{A}} \circ \phi^{-1})(z_1,\dots,z_d) = (z_1,\dots,z_r, 0,\dots,0)$. Setting $(z_1,\dots,z_r) = \text{const}$ yields a smooth $(d-r)$-dimensional submanifold $\mathcal{M} \subset U'$ along which $y(p) \equiv y(p_0)$ identically. By Le Cam's two-point inequality, any two distinct points $p_1, p_2 \in \mathcal{M}$ force $R(\hat{g}) \ge \frac{1}{2}\|g(p_1) - g(p_2)\|$ even for $\delta = 0$.
2. Substituting $x_1 = (-1, 0)$ and $c(t) = (t, 0)$ into $K(x_1, c(t))$ gives $\|x_1 - c(t)\|_2^2 = (t+1)^2$, so $K(x_1, c(t)) = (1 + (t+1)^2)^{-1}$. Multiplying by $F(t) = \frac{1}{5}(1 + (t+1)^2)$ yields
   $$s_1(p(t)) = \frac{1}{5}\bigl(1 + (t+1)^2\bigr) \cdot \frac{1}{1 + (t+1)^2} \equiv \frac{1}{5} \in (0, 1) \implies y_1(p(t)) \equiv \frac{1}{5} \quad \forall t \in [0, 1/2].$$
   Evaluating endpoints $t=0$ and $t=1/2$ gives $p(0) = (2/5, (0,0))$ and $p(1/2) = (13/20, (1/2, 0))$, proving exact zero-noise force-position non-identifiability. $\square$

---

## 3. Theorem 2: Exact Interval-Arithmetic Quadtree BnB Continuous Certification & Rational Lipschitz Constants

### Statement
Let $K^{\mathrm{area}}_i(c) = \sum_{q=1}^9 w_q (1 + \|x_{i,q} - c\|_2^2/\sigma^2)^{-1}$ ($w_q > 0$, $\sum w_q = 1$, $\sigma = 1$) be the finite-area Lorentzian kernel for sensor $i$.
1. **Exact Rational Lipschitz Constants**: For every $c \in \mathbb{R}^2$ and $F \ge 0$,
   $$\|\nabla_c K^{\mathrm{area}}_i(c)\|_2 \;\le\; \frac{3\sqrt{3}}{8} \;<\; \frac{15}{16} =: L_{kc}^{\mathbb{Q}}, \qquad \left|\frac{\partial y_i}{\partial F}\right| \;\le\; \frac{1}{T_i} =: L_F(i)$$
   under both rectified hard saturation and smooth soft saturation $\psi(u) = u/(1+u)$.
2. **Exact Box Monotonicity & Global Continuum Certification**: For any axis-aligned 2D rectangle $B = [a_x, b_x] \times [a_y, b_y]$ and point $p = (p_x, p_y)$, define exact rational squared-distance bounds
   $$r_{\min}^2(p, B) = \max(0, a_x - p_x, p_x - b_x)^2 + \max(0, a_y - p_y, p_y - b_y)^2,$$
   $$r_{\max}^2(p, B) = \max(|p_x - a_x|, |p_x - b_x|)^2 + \max(|p_y - a_y|, |p_y - b_y|)^2.$$
   Then for every $c \in B$, $\underline{y}_i(B) \le y_i(F, c) \le \overline{y}_i(B)$, where $\underline{K}_i(B) = \sum_{q=1}^9 w_q (1 + r_{\max}^2(x_{i,q}, B))^{-1}$ and $\overline{K}_i(B) = \sum_{q=1}^9 w_q (1 + r_{\min}^2(x_{i,q}, B))^{-1}$. If a finite collection of dyadic box pairs $\{(B_{A,\ell}, B_{B,\ell})\}_{\ell=1}^L$ covers all unordered pairs in $[-1,1]^2 \times [-1,1]^2$ (exact 4D hypervolume $\sum_\ell \mathrm{vol}_2(B_{A,\ell})\mathrm{vol}_2(B_{B,\ell}) = 17/2$ on the $4\times 4$ initial unordered cover) and every leaf satisfies either $d_{\max}^2(B_{A,\ell}, B_{B,\ell}) < 1$ (`OUT`) or $\exists i: \max(\underline{y}_i(B_{A,\ell}) - \overline{y}_i(B_{B,\ell}),\, \underline{y}_i(B_{B,\ell}) - \overline{y}_i(B_{A,\ell})) > 2\delta$ (`SEP`), then **no ghost collision exists anywhere in the uncountable continuous domain** $\mathcal{D}_{\mathrm{sep}} = \{(c_A, c_B) \in [-1,1]^4 : \|c_A - c_B\|_2 \ge 1\}$.

### Proof
1. For $f(r) = (1+r^2)^{-1}$, $|f'(r)| = 2r(1+r^2)^{-2}$ is maximized at $r^* = 1/\sqrt{3}$ where $|f'(r^*)| = 3\sqrt{3}/8 \approx 0.64952 < 0.9375 = 15/16$ (verified exactly: $(3\sqrt{3}/8)^2 = 27/64 = 108/256 < 225/256 = (15/16)^2$). By convexity of $\|\cdot\|_2$ and $\sum w_q = 1$, $\|\nabla_c K^{\mathrm{area}}_i(c)\|_2 \le \sum w_q \|\nabla_c K(x_{i,q}, c)\|_2 \le 15/16$. Since both $\operatorname{clip}(\cdot,0,1)$ and $\psi(u)=u/(1+u)$ are $1$-Lipschitz and $K^{\mathrm{area}}_i(c) \le 1$, $|\partial_F y_i| \le K^{\mathrm{area}}_i / T_i \le 1/T_i$.
2. Because $x \mapsto (p_x - x)^2$ is convex and minimized on $[a_x, b_x]$ at $\mathrm{proj}_{[a_x, b_x]}(p_x)$ and maximized at an endpoint $\{a_x, b_x\}$, we have $r_{\min}^2(p, B) \le \|p - c\|_2^2 \le r_{\max}^2(p, B)$ for all $c \in B$. Since $r^2 \mapsto (1+r^2)^{-1}$ is strictly decreasing and $w_q > 0$, $\underline{K}_i(B) \le K^{\mathrm{area}}_i(c) \le \overline{K}_i(B)$, and monotonicity of $\operatorname{clip}$ and $\psi$ yields $\underline{y}_i(B) \le y_i(F, c) \le \overline{y}_i(B)$. On any `OUT` leaf, $\|c_A - c_B\|_2^2 \le d_{\max}^2(B_A, B_B) < 1$ excludes $\mathcal{D}_{\mathrm{sep}}$. On any `SEP` leaf, if $\underline{y}_i(B_A) - \overline{y}_i(B_B) > 2\delta$, then for all $(c_A, c_B) \in B_A \times B_B$, $y_i(c_A) - y_i(c_B) \ge \underline{y}_i(B_A) - \overline{y}_i(B_B) > 2\delta$. Since the leaves form an exact partition of the unordered domain, zero collisions exist on $\mathcal{D}_{\mathrm{sep}}$. $\square$
- **Verifier**: `runs/10_v3_continuous_bnb/verify_run10.py` (`_channel_box_bounds`, `_replay_bnb_tree`, `main`).

---

## 4. Theorem 3: Per-State Clamped-Contraction Local Cross-Model Certification

### Statement
Let $s_i^{\mathrm{ana}}(p) = F K_i^{\mathrm{ana}}(c)$ be an analytical surrogate signal and $s_i^{\mathrm{phys}}(p) = F K_i^{\mathrm{FEM}}(c)$ be the physical continuum signal satisfying the local error bound $|s_i^{\mathrm{phys}}(p) - s_i^{\mathrm{ana}}(p)| \le \Delta s_i(p) := F(\varepsilon_{K,i}(p) + L_K r_{\mathrm{mesh}})$. Define the clamped physical output interval
$$[\underline{y}_i^{\mathrm{phys}}(p),\; \overline{y}_i^{\mathrm{phys}}(p)] := \left[\operatorname{clip}\!\left(\frac{s_i^{\mathrm{ana}}(p) - \Delta s_i(p)}{T_i}, 0, 1\right),\;\; \operatorname{clip}\!\left(\frac{s_i^{\mathrm{ana}}(p) + \Delta s_i(p)}{T_i}, 0, 1\right)\right].$$
Then: (1) $y_i^{\mathrm{phys}}(p) \in [\underline{y}_i^{\mathrm{phys}}(p), \overline{y}_i^{\mathrm{phys}}(p)]$ unconditionally; (2) in deep saturation ($s_i^{\mathrm{ana}}(p) - \Delta s_i(p) \ge T_i$) and dead zones ($s_i^{\mathrm{ana}}(p) + \Delta s_i(p) \le 0$), the interval width collapses identically to zero ($\overline{y}_i^{\mathrm{phys}} - \underline{y}_i^{\mathrm{phys}} = 0$); and (3) whenever $\max_i \max(\underline{y}_i^{\mathrm{phys}}(p_A) - \overline{y}_i^{\mathrm{phys}}(p_B),\, \underline{y}_i^{\mathrm{phys}}(p_B) - \overline{y}_i^{\mathrm{phys}}(p_A)) > 2\delta$, the true physical FEM observations satisfy $\|y^{\mathrm{phys}}(p_A) - y^{\mathrm{phys}}(p_B)\|_\infty > 2\delta$.

### Proof
By hypothesis, $s_i^{\mathrm{ana}}(p) - \Delta s_i(p) \le s_i^{\mathrm{phys}}(p) \le s_i^{\mathrm{ana}}(p) + \Delta s_i(p)$. Since $u \mapsto \operatorname{clip}(u/T_i, 0, 1)$ is monotone nondecreasing for $T_i > 0$, applying it to all three terms gives (1). If $s_i^{\mathrm{ana}} - \Delta s_i \ge T_i$, both endpoints clip to $1$; if $s_i^{\mathrm{ana}} + \Delta s_i \le 0$, both endpoints clip to $0$, proving (2). Finally, if $\underline{y}_i^{\mathrm{phys}}(p_A) - \overline{y}_i^{\mathrm{phys}}(p_B) > 2\delta$, then by (1), $y_i^{\mathrm{phys}}(p_A) - y_i^{\mathrm{phys}}(p_B) \ge \underline{y}_i^{\mathrm{phys}}(p_A) - \overline{y}_i^{\mathrm{phys}}(p_B) > 2\delta$ (and symmetrically for $A \leftrightarrow B$), proving (3). $\square$
- **Verifier**: `runs/09_v3_fem_physics/verify_run09.py` (`_clip01`, `main`).

---

## 5. Theorem 4: Critical Load-Span Inequality for Necessary Threshold Heterogeneity

### Statement
Consider any 2D $N$-channel array on $\Omega$ with peak kernel gain $k_{\max} = \max_{i,c} K_i(c) > 0$ that must simultaneously:
1. Resolve a low-load two-point discrimination task at total load $F_{\min}$ whose maximum per-channel kernel contrast is $\Delta K_{\mathrm{TP}} = \max_i |K_i(c_0) - \frac{1}{2}(K_i(c_1) + K_i(c_2))| > 0$; and
2. Avoid complete simultaneous saturation on a separated high-load contact pair $(c_A, c_B)$ at load $F_{\max}$ where every channel experiences minimum kernel coupling $\min_{i, c \in \{c_A, c_B\}} K_i(c) \ge \alpha_{\mathrm{sat}} k_{\max}$ ($\alpha_{\mathrm{sat}} \in (0, 1]$).

Then **no uniform-threshold array ($T_1 = \dots = T_N = \bar{T}$) can satisfy both requirements** whenever the dynamic load-span ratio satisfies
$$\frac{F_{\max}}{F_{\min}} \;>\; \frac{\Delta K_{\mathrm{TP}}}{2\delta\,\alpha_{\mathrm{sat}}\,k_{\max}}.$$
Above this critical threshold, heterogeneous threshold allocation ($T_{\max} > \bar{T} > T_{\min}$) is mathematically necessary.

### Proof
Suppose a uniform-threshold array $T_i \equiv \bar{T}$ satisfies both requirements.
- From (1), because $\operatorname{clip}(\cdot, 0, 1)$ is $1$-Lipschitz, the TPD observation difference satisfies
  $$2\delta < \|y^{\mathrm{SP}}(F_{\min}) - y^{\mathrm{TP}}(F_{\min})\|_\infty \le \frac{F_{\min}\,\Delta K_{\mathrm{TP}}}{\bar{T}} \implies \bar{T} < \frac{F_{\min}\,\Delta K_{\mathrm{TP}}}{2\delta}.$$
- From (2), avoiding complete simultaneous saturation ($y(F_{\max}, c_A) = y(F_{\max}, c_B) = \mathbf{1}_N$) requires at least one channel $i^*$ and contact $c \in \{c_A, c_B\}$ to remain unsaturated:
  $$\frac{F_{\max}\,K_{i^*}(c)}{\bar{T}} < 1 \implies \bar{T} > F_{\max}\,K_{i^*}(c) \ge F_{\max}\,\alpha_{\mathrm{sat}}\,k_{\max}.$$
Combining the upper and lower bounds on $\bar{T}$ gives
$$F_{\max}\,\alpha_{\mathrm{sat}}\,k_{\max} < \bar{T} < \frac{F_{\min}\,\Delta K_{\mathrm{TP}}}{2\delta} \implies \frac{F_{\max}}{F_{\min}} < \frac{\Delta K_{\mathrm{TP}}}{2\delta\,\alpha_{\mathrm{sat}}\,k_{\max}}.$$
Hence whenever $\frac{F_{\max}}{F_{\min}} > \frac{\Delta K_{\mathrm{TP}}}{2\delta\,\alpha_{\mathrm{sat}}\,k_{\max}}$, no uniform threshold $\bar{T}$ exists, proving that threshold heterogeneity is strictly necessary. $\square$
