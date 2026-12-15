# THEORY_FREEZE_v4.2 — Project P59 v4.2 Mathematical Contract & Complete Proofs

**Status**: FROZEN (v4.2 Mathematical & Semantic Rigor Upgrade; v1.0/v2.0 and v3.0 frozen files remain strictly read-only untouched)  
**Single-Source-of-Truth Implementation**: `src/p59_core/` (`forward_model.py`, `fault_metrics.py`, `bnb_certifier.py`, `nfe_tracker.py`)  
**Arithmetic Standard**: All formal certificates, interval bounds, full split-tree partitions, and verification witnesses use exact rational arithmetic (`fractions.Fraction`) with zero floating-point tolerances and zero leaf truncation.  
**Framing Standard**: Emergent architectures are rigorously framed as *task- and physics-driven foveation and multi-tier dynamic-range allocation*, anchored on the two-lever physical hierarchy (**`Opt-T` is the primary physical lever breaking saturation non-identifiability; `Opt-X` is the secondary lever adapting to non-uniform spatial task demand**).

---

## 1. Unified Rectified Observation Model, Superpose-Then-Clip TPD & Dual Noise Models

For any single-point contact state $p = (F, c, a)$ with total normal force $F > 0$, center of pressure $c \in \Omega = [-1,1]^2$, and contact radius $a \ge 0$, the finite-area pre-saturation signal at sensor $i \in \{1, \dots, N\}$ is $s_i(p) = F \cdot K_i^{\mathrm{area}}(c, a)$ with $r_{\mathrm{sens}} = 1/20$ (9-pt rational disk quadrature).

- **Unified Non-Negative Rectified Hard Saturation**:
  $$y_i^{\mathrm{hard}}(p) = \operatorname{clip}\!\left(\frac{s_i(p)}{T_i},\; 0,\; 1\right) := \min\!\left(1,\; \max\!\left(0,\; \frac{s_i(p)}{T_i}\right)\right) \in [0, 1].$$
- **Smooth Concave Soft Saturation**:
  $$y_i^{\mathrm{soft}}(p) = \psi\!\left(\max\!\left(0, \frac{s_i(p)}{T_i}\right)\right), \qquad \psi(u) = \frac{u}{1 + u} \in [0, 1).$$
- **Two-Point TPD Observation (Strict Mechanical Linear Superposition BEFORE Clipping, N06)**:
  For equal-total-load two-point contact $p_{\mathrm{TP}} = \frac{F_{\mathrm{total}}}{2}\delta_{c_1} + \frac{F_{\mathrm{total}}}{2}\delta_{c_2}$ ($F_{\mathrm{total}} \in \{1/2, 1\}$), linear elastic superposition occurs mechanically in the elastomer prior to transducer/ADC clipping:
  $$s_i^{\mathrm{TP}} = \frac{F_{\mathrm{total}}}{2}\bigl(K_i^{\mathrm{area}}(c_1) + K_i^{\mathrm{area}}(c_2)\bigr), \qquad y_i^{\mathrm{TP}} = \operatorname{clip}\!\left(\frac{s_i^{\mathrm{TP}}}{T_i},\; 0,\; 1\right).$$
  Implemented in `src/p59_core/forward_model.py` (`observe_two_point`, `observe_two_point_exact`).
- **Dual Noise Models**:
  1. **Constant Output Noise**: $\delta_i \equiv \delta = 1/50 = 0.02$ ($2\delta = 1/25 = 0.04$).
  2. **Input-Equivalent Gain Noise**: $\delta_i(T_i) = \delta_0 + \frac{\delta_1}{T_i}$ with $\delta_0 = \delta_1 = 1/100 = 0.01$.

---

## 2. Theorem 1 (Constant-Rank Fiber Indistinguishability & Non-Constant Target Premise, N05)

### Statement
Let $\mathcal{P} \subset \mathbb{R}_{>0} \times \Omega$ be an open set of contact states $(F, c)$ with $\dim(\mathcal{P}) = d$, let $y:\mathcal{P} \to [0,1]^N$ be the rectified hard-saturation map under bounded noise $\|\eta\|_\infty \le \delta$, and let $g:\mathcal{P} \to \mathbb{R}^m$ be the target estimand (e.g., force–position state).
1. **Constant-Rank Fiber Condition + Non-Constant Target Premise**: Suppose $p_0 \in \mathcal{P}$ lies in an open neighborhood $U \subset \mathcal{P}$ on which the unsaturated active set $\mathcal{A} = \{i : 0 < s_i(p) < T_i\}$ is constant and the active Jacobian $J_{\mathcal{A}}(p) = D y_{\mathcal{A}}(p)$ has constant rank $r < d$. Then by the Constant-Rank Theorem, the equal-observation fiber $\mathcal{F}_{p_0} = \{p \in U : y(p) = y(p_0)\}$ is a smooth embedded submanifold of dimension $d - r \ge 1$ passing through $p_0$. **Provided additionally that the estimand $g(p)$ is non-constant on $\mathcal{F}_{p_0}$** (i.e., $\exists p_1, p_2 \in \mathcal{F}_{p_0}$ with $g(p_1) \neq g(p_2)$; active Jacobian rank deficiency alone is insufficient if $g$ happens to be invariant along $\mathcal{F}_{p_0}$), every decoder $\hat{g}$ incurs strictly positive minimax risk even at zero noise ($\delta = 0$):
   $$R(\hat{g}) \;\ge\; \frac{1}{2}\sup_{p_1, p_2 \in \mathcal{F}_{p_0}} \|g(p_1) - g(p_2)\| \;>\; 0.$$
2. **Explicit Lorentzian Fiber Witness**: For a single unsaturated channel $x_1 = (-1, 0)$ with $T_1 = 1$, $K(x_1, c) = (1 + \|x_1 - c\|_2^2)^{-1}$, the explicit curve
   $$p(t) = \bigl(F(t),\; c(t)\bigr) = \left(\frac{1}{5}\bigl(1 + (t+1)^2\bigr),\;\; (t, 0)\right), \qquad t \in \left[0, \frac{1}{2}\right],$$
   lies inside $\mathcal{F}_{p(0)}$ ($y_1(p(t)) \equiv 1/5$) while $g(p(t)) = (F(t), c_x(t))$ varies strictly ($\Delta F = 1/4$, $\Delta c_x = 1/2$).

### Proof
On $U$, channels $i \notin \mathcal{A}$ are locally constant ($0$ or $1$), so the Constant-Rank Theorem applied to $y_{\mathcal{A}}$ produces a smooth $(d-r)$-dimensional equal-observation fiber $\mathcal{F}_{p_0} \subset U$ on which $y(p) \equiv y(p_0)$. Because $g$ is non-constant on $\mathcal{F}_{p_0}$, there exist $p_1, p_2 \in \mathcal{F}_{p_0}$ with $\|g(p_1) - g(p_2)\| > 0$ yet identical noiseless observations $y(p_1) = y(p_2)$. By Le Cam's two-point inequality, any decoder $\hat{g}$ incurs worst-case error $\ge \frac{1}{2}\|g(p_1) - g(p_2)\| > 0$ at $\delta = 0$. Direct substitution verifies $s_1(p(t)) \equiv 1/5 \in (0, 1)$ on $[0, 1/2]$. $\square$

---

## 3. Theorem 2 (6D Joint $(F, c)$ Interval BnB Soundness, Ordered Symmetric Volume 256 & Honest Witness-Leaf Semantics, N01–N03)

### Statement
Consider the joint force–position domain $\mathcal{P}_{\mathrm{joint}} = [1, 5] \times [-1, 1]^2$ ($\mathrm{vol}_3(\mathcal{P}_{\mathrm{joint}}) = 16$) and ordered state-pair domain $\mathcal{P}_{\mathrm{joint}} \times \mathcal{P}_{\mathrm{joint}}$ (exact ordered 6D hypervolume $V_{\mathrm{ord}} = 16^2 = 256$), with separated task domain
$$\mathcal{D}_{\mathrm{joint}} = \left\{(p, q) \in \mathcal{P}_{\mathrm{joint}}^2 : d_g(p, q) := \max\!\left(\frac{|F_p - F_q|}{1/2},\; \frac{\|c_p - c_q\|_2}{1/2}\right) \ge 2\right\}.$$
Starting from the 36 unordered base box pairs generated by the $2\times 2\times 2$ partition of $\mathcal{P}_{\mathrm{joint}}$ (assigning symmetry multiplicity weight $w = 1$ to the 8 diagonal same-box pairs and $w = 2$ to the 28 off-diagonal cross-box pairs; unordered covered volume $V_{\mathrm{unord}} = 144$, ordered symmetric covered volume $V_{\mathrm{ord}} = (8\cdot 1 + 28\cdot 2)\cdot 4 = 256$), let $\mathcal{L} = \mathcal{L}_{\mathrm{OUT}} \sqcup \mathcal{L}_{\mathrm{SEP}} \sqcup \mathcal{L}_{\mathrm{COL}} \sqcup \mathcal{L}_{\mathrm{UNRES}}$ be the terminal leaf partition generated by binary axis-aligned bisection (`split_tree`). Define the **covered task-intersecting leaf volume**
$$V_{\mathrm{cov}} := V_{\mathrm{ord}} - V_{\mathrm{OUT}} = V_{\mathrm{SEP}} + V_{\mathrm{COL}} + V_{\mathrm{UNRES}}$$
(noting that $V_{\mathrm{cov}}$ is a covering-leaf volume statistic, not the exact measure of $\mathcal{D}_{\mathrm{joint}}$, because boundary leaves intersect both $\mathcal{D}_{\mathrm{joint}}$ and $\mathcal{P}_{\mathrm{joint}}^2 \setminus \mathcal{D}_{\mathrm{joint}}$). Define the three disjoint leaf fractions summing to $1$:
$$\text{CertifiedSepRate} := \frac{V_{\mathrm{SEP}}}{V_{\mathrm{cov}}}, \qquad \text{UnresolvedRate} := \frac{V_{\mathrm{UNRES}}}{V_{\mathrm{cov}}}, \qquad \text{CollisionWitnessedLeafFraction} := \frac{V_{\mathrm{COL}}}{V_{\mathrm{cov}}}.$$
Then:
1. **Exact $O(N)$ Tree Disjointness & Volume Conservation**: If the 36 roots are pairwise interior-disjoint with ordered volume $256$ and every internal split in `split_tree` bisects its parent box into exact complementary half-boxes with inherited weight $w$, then all leaves in $\mathcal{L}$ are pairwise interior-disjoint and satisfy $\sum_{\ell \in \mathcal{L}} w_\ell\,\mathrm{vol}_6(\ell) = 256$.
2. **Honest Certified Bounds (No False Lower Bound on Collision Measure)**:
   - Every point pair $(p, q) \in \ell \cap \mathcal{D}_{\mathrm{joint}}$ for $\ell \in \mathcal{L}_{\mathrm{SEP}}$ is strictly separated ($\max_i(|y_i(p) - y_i(q)| - 2\delta_i) > 0$), so **`CertifiedSepRate` is a rigorous lower bound on the identifiable fraction over the covered task-intersecting leaf union**, and **`1 - CertifiedSepRate = UnresolvedRate + CollisionWitnessedLeafFraction` is a rigorous upper bound on the uncertified / potentially colliding fraction**.
   - Every leaf $\ell \in \mathcal{L}_{\mathrm{COL}}$ contains at least one verified collision witness $(p^*, q^*) \in \ell \cap \mathcal{D}_{\mathrm{joint}}$; however, because a collision leaf may also contain separated points, **`CollisionWitnessedLeafFraction` represents strictly the volume fraction of leaves containing a collision witness and is NOT claimed as a rigorous lower bound on true collision measure**.

### Proof
Exact inclusion $\underline{y}_i(B) \le y_i(p) \le \overline{y}_i(B)$ follows from monotonicity of $r^2 \mapsto (1+r^2)^{-1}$, positivity of $F_0$ and $w_q$, and monotonicity of $\operatorname{clip}$ and $\psi$. Pairwise interior disjointness and ordered volume conservation ($256$) follow by structural induction over `split_tree` (verified in $O(N)$ without truncation by `verify_split_tree_exact`). On every `SEP` leaf, $\exists i: \max(\underline{y}_i(B_A) - \overline{y}_i(B_B), \underline{y}_i(B_B) - \overline{y}_i(B_A)) > 2\delta_i$ certifies all pairs in that leaf; hence the uncertified/colliding measure within the covered leaf union is bounded above by $V_{\mathrm{cov}} - V_{\mathrm{SEP}}$, yielding $1 - \text{CertifiedSepRate}$. On a `COL` leaf, a single point-pair witness $(p^*, q^*)$ proves non-empty collision intersection with $\ell \cap \mathcal{D}_{\mathrm{joint}}$ without implying that all points of $\ell$ collide. $\square$
- **Verifier**: `src/p59_core/bnb_certifier.py` (`verify_split_tree_exact`, `replay_all_leaves_exact`), `runs/13_v4_joint_fc_cert/verify_run13.py` (zero truncation).

---

## 4. Theorem 3 (Dual-Mode Fault Order-Statistic Characterization Under Constant & Heterogeneous Noise, N04)

### Statement
Let $y(p), y(q) \in [0,1]^N$ be noiseless observations under per-channel noise bounds $\delta_i > 0$ (constant $\delta_i \equiv \delta$ or heterogeneous gain noise $\delta_i(T_i) = \delta_0 + \delta_1/T_i$). Define each channel's **noise-adjusted excess margin**
$$e_i(p, q) := |y_i(p) - y_i(q)| - 2\delta_i,$$
and sort these excess margins in descending order $e_{(1)} \ge e_{(2)} \ge \dots \ge e_{(N)}$ (when $\delta_i \equiv \delta$ is constant, sorting $e_i$ is equivalent to sorting $\Delta_i = |y_i(p) - y_i(q)|$ and comparing $d_{(r)} > 2\delta$). Under $k$ arbitrary faulty channels in $[0, 1]$:
1. **Fixed Same Unknown Faulty Subset** ($S_p = S_q = S$, $|S| \le k$): Worst-case distinguishability holds if and only if $e_{(k+1)}(p, q) > 0$.
2. **Independent Arbitrary Fault Substitution Across Hypotheses** ($|S_p|, |S_q| \le k$): Worst-case distinguishability holds if and only if $e_{(2k+1)}(p, q) > 0$.

### Proof
Channel $i$ is individually distinguishable across noise realizations $|\eta_i| \le \delta_i$ iff $|y_i(p) - y_i(q)| > 2\delta_i \iff e_i(p, q) > 0$. Under a fixed faulty subset $S$ of size $\le k$, an adversary can erase at most $k$ channels, leaving at least one distinguishable channel iff at least $k+1$ channels satisfy $e_i > 0 \iff e_{(k+1)} > 0$. Under independent subsets $S_p, S_q$, $|S_p \cup S_q| \le 2k$, leaving at least one uncorrupted distinguishable channel iff at least $2k+1$ channels satisfy $e_i > 0 \iff e_{(2k+1)} > 0$. $\square$
- **Scope Note (N04)**: Exact witnesses `J16`, `J36`, and `J36-F` demonstrate existence of joint $(F, c)$ failures on v3.0 fixed-load models and their resolution on v4.2 models; they are existence witnesses, not an exhaustive enumeration of all possible counterexamples.

---

## 5. Theorem 4 (Per-State Clamped-Contraction Local Cross-Model Certificate & Upper-Bound Width, N05)

### Statement
Let $|s_i^{\mathrm{phys}}(p) - s_i^{\mathrm{ana}}(p)| \le \Delta s_i(p)$ and define
$$[\underline{y}_i^{\mathrm{phys}}(p),\; \overline{y}_i^{\mathrm{phys}}(p)] := \left[\operatorname{clip}\!\left(\frac{s_i^{\mathrm{ana}}(p) - \Delta s_i(p)}{T_i}, 0, 1\right),\;\; \operatorname{clip}\!\left(\frac{s_i^{\mathrm{ana}}(p) + \Delta s_i(p)}{T_i}, 0, 1\right)\right].$$
Then: (1) $y_i^{\mathrm{phys}}(p) \in [\underline{y}_i^{\mathrm{phys}}(p), \overline{y}_i^{\mathrm{phys}}(p)]$; (2) the interval width vanishes identically in deep saturation ($s_i^{\mathrm{ana}} - \Delta s_i \ge T_i$) and dead zones ($s_i^{\mathrm{ana}} + \Delta s_i \le 0$); and (3) across all regimes, the propagated output interval width satisfies the **upper bound**
$$|\overline{y}_i^{\mathrm{phys}}(p) - \underline{y}_i^{\mathrm{phys}}(p)| \;\le\; \min\!\left(1,\; \frac{2\Delta s_i(p)}{T_i}\right)$$
(with strict inequality possible whenever one endpoint clips against $0$ or $1$). Furthermore, worst-case certificate interval width bounds surrogate-to-FEM conservatism only and does **not** directly determine empirical FEM confusion rate.

### Proof
Since $\operatorname{clip}(\cdot, 0, 1)$ is $1$-Lipschitz and bounded in $[0, 1]$, $|\operatorname{clip}(u_+) - \operatorname{clip}(u_-)| \le \min(1, |u_+ - u_-|) = \min(1, 2\Delta s_i / T_i)$. Monotonicity gives (1), and clamping both endpoints to $1$ or $0$ gives (2). $\square$

---

## 6. Theorem 5 (Necessary Condition for Threshold Heterogeneity Under Gain Noise $\delta_i(T_i) = \delta_0 + \delta_1 / T_i$, N05)

### Statement
Under input-equivalent gain noise $\delta_i(T_i) = \delta_0 + \delta_1 / T_i$ ($\delta_0, \delta_1 > 0$), suppose a uniform-threshold array $T_i \equiv \bar{T}$ must simultaneously:
1. Resolve a low-load TPD task at $F_{\min}$ with maximum kernel contrast $\Delta K_{\mathrm{TP}} > 0$; and
2. Avoid complete simultaneous saturation at $F_{\max}$ where $\min_{i, c \in \{c_A, c_B\}} K_i(c) \ge \alpha_{\mathrm{sat}} k_{\max}$.

Then **no uniform threshold $\bar{T}$ is feasible** whenever either $F_{\min}\Delta K_{\mathrm{TP}} \le 2\delta_1$ or
$$\frac{F_{\max}}{F_{\min}} \;>\; \frac{\Delta K_{\mathrm{TP}} - 2\delta_1 / F_{\min}}{2\delta_0\,\alpha_{\mathrm{sat}}\,k_{\max}}.$$
**Scope Clarification (N05)**: This inequality establishes a **necessary condition** requiring heterogeneous thresholds (it proves uniform-threshold infeasibility), and does **not** automatically guarantee that a heterogeneous threshold allocation is feasible for arbitrary task parameters; feasibility of a specific heterogeneous design must be verified explicitly (e.g., via exact rational witnesses in `Run14`).

### Proof
If a uniform $\bar{T} > 0$ satisfied both (1) and (2), then (1) forces $F_{\min}\Delta K_{\mathrm{TP}} / \bar{T} > 2(\delta_0 + \delta_1/\bar{T}) \iff F_{\min}\Delta K_{\mathrm{TP}} - 2\delta_1 > 2\delta_0 \bar{T}$, which is impossible if $F_{\min}\Delta K_{\mathrm{TP}} \le 2\delta_1$ and otherwise implies $\bar{T} < (F_{\min}\Delta K_{\mathrm{TP}} - 2\delta_1)/(2\delta_0)$. Combining with (2), $\bar{T} > F_{\max}\alpha_{\mathrm{sat}}k_{\max}$, yields a contradiction whenever the stated ratio holds. $\square$


---

## 7. Scope & Resource-Constraint Disclosure (P0-04, P1-01–P1-05)

- **Pure Theoretical & Computational Study (P0-04)**: This work is a theoretical, 3D linear-elasticity FEM (small-strain regime $\varepsilon_{\max} = 0.0279 \le 0.05$ at {\mathrm{ref}}/E = 5\times 10^{-7}\,\mathrm{m}^2$), and exact interval-arithmetic certification study. The budget constraint $\sum_{i=1}^N T_i = N$ is a **normalized mathematical resource constraint**, not an empirically validated hardware power or fabrication-cost law; physical multi-threshold hardware calibration is independent follow-up experimental work.
- **Semantic Discipline (P1-01–P1-05)**: 6D BnB fractions are covering-leaf volume statistics over covered_task_intersecting_leaf_volume (P1-01); Run14 comparisons operate under a matched NFE budget cap (opt_nfe <= 80,000, P1-02); CGR vs. Grid+Opt-T represents a Pareto trade-off rather than universal dominance (P1-03); per-channel /T_i$ vs. interval-width correlations ({24}=0.673, r_{\mathrm{CGR}}=0.899$) establish statistical association rather than standalone causal proof (P1-04); uncertified/unresolved regions are NOT certified separated (P1-05).
