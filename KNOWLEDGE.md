# P59 KNOWLEDGE

Verified engineering conclusions, numerical conventions, and pitfalls for Project P59.

---

## 1. Local Hardware & Python Toolchain
- **GPU**: `NVIDIA GeForce RTX 4080`, `16376 MiB` (`15.992 GiB`), Driver `527.56`, max driver CUDA `12.0`.
  - **Driver Compatibility Pitfall**: Driver `527.56` supports up to CUDA `12.0`. When installing PyTorch in Python 3.12, select a CUDA `11.8` (`cu118`) wheel unless the NVIDIA driver is updated to >= 530/550 for CUDA 12.1+/12.4+.
- **Interpreter Split**:
  - Primary (`python` on PATH): Python `3.12.10` with `numpy 2.5.4`, `scipy 1.18.1` (HiGHS verified), `scikit-fem 12.0.2`. No `torch` yet.
  - Secondary (`Python39\python.exe`): Python `3.9.11` with `torch 2.0.1+cu117` (RTX 4080 CUDA verified), `numpy 1.24.3`, `scipy 1.9.1`. No `scikit-fem`.

---

## 2. 3D FEM Elastic Kernel (`src/elastic_kernel.py`, `scikit-fem 12.0.2`)
- **`scikit-fem` API Pitfalls**:
  - `mesh.nnodes` is the number of nodes **per element** (8 for `MeshHex`), NOT total mesh vertices! Always use `mesh.p.shape[1]` (or `mesh.nvertices`) for total node count.
  - `basis.probes(pts)` returns a `scipy.sparse.coo_matrix` (not subscriptable directly). Convert with `.tocsr()` before row slicing.
  - For `ElementVector(ElementHex1())` on $m$ points, `basis.probes(pts)` stacks rows by vector component: `[0:m]` for $u_x$, `[m:2m]` for $u_y$, `[2m:3m]` for $u_z$.
- **Exact Force & Moment Conservation**:
  - Constructing point normal loads via `F = fz * P_load[2*n:3*n, :].T` (work-equivalent consistent nodal forces from FE shape function probing) plus direct sparse LU (`scipy.sparse.linalg.splu`) achieves `~5.3e-15` relative error in both global force balance and global moment balance on an `8x8x4` Hex1 slab.
- **Sign Convention & Continuum Mechanics Behavior**:
  - Default `compressive_positive=True`: downward normal contact load $F_z = -p_j$ ($p_j \ge 0$) maps to positive inward deflection $-u_z$ and positive compressive stress $-\sigma_{zz}$.
  - On a finite-thickness clamped slab with $\nu = 0.45$, `fem_3d (uz, z=H)` exhibits small negative off-diagonal entries (`min = -1.80e-4` vs `max = +1.08e-3`) corresponding to physical Poisson upward rim bulging around the indentation site — a genuine 3D continuum effect absent in Gaussian/half-space Boussinesq models.

---

## 3. Compute-vs-Verify Separation & Exact Rational Certification
- **Zero Third-Party Dependency Verification**:
  - Both `src/schemas.py` and `src/verify_cert.py` use strictly Python stdlib (`fractions.Fraction`, `dataclasses`, `enum`, `json`), verified via isolated subprocess import check (`Test 0` in `smoke_cert_test.py`).
- **Active-Boundary Rounding Pitfall (Fixed in Stage 0)**:
  - A floating-point LP that only minimizes observation discrepancy `||K(p1 - p2)||_inf` pushes task-risk inequalities (e.g., `c^T p2 >= 3/5`) right onto their active boundary, where `~1e-18` rounding during rational conversion causes exact `Fraction` verification to reject a genuinely feasible collision.
  - **Solution**: Solve a normalized Chebyshev interior-margin LP (`max eta in [0, 1]`) in `src/collision_cert.py` so both observation and task-risk constraints gain simultaneous strict interior slack whenever an interior witness exists. Never relax `verify_cert.py` tolerances.
- **T01 Dual Hook**:
  - Since SciPy's HiGHS wrapper may omit dual rays on primal-infeasible LPs (`status == 2`), `extract_farkas_dual_hook()` solves an always-feasible Phase-I slack LP (`min s s.t. A_ub x - s*1 <= b_ub, x >= 0, s >= 0`) to recover candidate Farkas multipliers `y = max(0, -ineqlin.marginals)`. In Stage 0, infeasible instances remain `CertStatus.UNRESOLVED` (`exact_verified=False`) pending T01's exact dual verifier.


---

## 4. Exact Farkas / Branch-Tree Certification (Run01)
- **Farkas leaf (with equalities and free variables)**: for `A_ub x <= b_ub, A_eq x = b_eq, x_j >= 0 (j not free)`, a certificate is `y_ub >= 0`, `y_eq` free, `g = A_ub^T y_ub + A_eq^T y_eq` with `g_j >= 0` on nonneg columns, `g_j == 0` on free columns, and `b^T y < 0` **strictly**. `b^T y == 0` must be rejected (self-test T2).
- **Never trust certificate-supplied matrices**: `verify_separated_certificate` rebuilds every leaf system from the spec plus the root-to-leaf path. A certificate that is valid for some other system proves nothing.
- **Cover completeness by construction**: each sensor branch is defined by a single `split_row (a, t)`; the verifier generates `a·x <= t` (below) and `-a·x <= -t` (above) itself, so the two children are exact complements (closed cover; the shared boundary `a·x = t` belongs to both, which is sound).
- **Partial leaves are sound**: a leaf that leaves some sensors unsplit is a relaxation (fewer constraints) of all its completions, so its Farkas certificate covers them. This allows pruned trees; no need for full `2^m` enumeration.
- **Structural rejections**: missing child, duplicate split on a path, unknown sensor id, node with neither `split` nor `leaf`, missing tree — all return `UNRESOLVED` (self-test T5).
- **Minimax sandwich**: lower bound = exactly feasible witness with `c·x == R*` (feasibility includes per-sensor existence of a satisfied branch state); upper bound = complete tree with each leaf `farkas` or `dual_bound` (`y_ub >= 0`, `A^T y >= c` / `== c` on free cols, `b^T y <= R*`).
- **Float rejection**: `_F()` in `verify_cert.py` and `spatial_topology.py` raises `TypeError` on `float` (and `bool`) inputs, so tolerance cannot leak in through accidental float arguments.
- **Running modules as scripts**: `python src/<module>.py` needs a stdlib `sys.path` bootstrap guarded by `if __package__ in (None, "")` because modules import `src.schemas`.

## 5. Theory Handoff Discipline
- As of 2026-11-30 22:43, `theory/` contains only `README.md`. `T01_handoff.md` / `T02_handoff.md` have been referenced in directives but never delivered. Always check the file before acting on a directive's claim that it "has landed".
- T02 anchors (UG-6 `c_A=(0,0)`, `c_B=(0,6/5)`, center `(1/5,0)`, corner `(7/4,7/4)`) are taken verbatim from the directive text; only model-independent facts are asserted (`|c_A c_B| = 6/5`, CoP identities, `|center-corner|^2 = 1093/200`).
- 2026-11-30 22:47: third directive referencing the handoffs as present; still absent. Directive fragments seen so far (NOT usable as parameters): HEX-6 thresholds quoted only as `T = (3/2, 9/10, …)` (truncated); `49/25` witness vs. earlier quoted UG-6 pair distance `36/25` — unresolved until T02 is archived.
- 2026-11-30 22:50: Run03 directive adds `T03_handoff.md` (two-point resolution; `tp_obs_q`, `sp_obs_q`, `verify_t03`, `check_t03_spec_completeness()`). Also absent. The required T03 field list is undefined until the file exists, so no completeness checker was pre-written (would require guessing its schema).
- 2026-12-01 11:26: 5th check, still absent; no file anywhere under `D:\Antigravity` matches `T0[123]_handoff*`. New directive fragment (not a parameter source): T02 core region criterion quoted as `c_x^2 + c_y^2 <= 1/16`. T03 anisotropic degeneracy boundary referenced but undefined.


---

## 6. Run04 Scaffolding, 3D FEM Sensor Closure & RTX 4080 `cu118` Feasibility
- **Fast 3D FEM layout optimization (`src/elastic_kernel.py::make_sensor_response_fn`)**:
  - For a fixed elastic slab thickness $H$ and fixed load grid, the 3D FEM stiffness matrix $A_{II}$ is assembled, LU-factorized, and solved for all load columns **once** (`~7.5 s` for `12×12×2` at $H/p=0.5$, `~15.8 s` for `12×12×4` at $H/p=2$). Subsequent sensor coordinate evaluations `f(X)` only perform a sparse FE probe (`basis.probes`), making multistart L-BFGS-B D-optimal layout optimization fast (`~20 s` per thickness).
- **2×2 Factorial & Strong Baseline B1 (`src/baselines.py`, `runs/04_ablation_and_baselines/study_run04_proto.py`)**:
  - `UG-U`, `UG-H`, `HEX-U`, `HEX-H` enforce identical sensor count $N$ and exact rational budget equality $\sum T_i = N \bar{T}$ (checked with `Fraction`). Default geometries/weights are tagged `provisional=True` until replaced by canonical T02 layouts/thresholds.
  - Strong baseline `B1-Dopt` maximizes $\log\det(K(X)^\top K(X) + \lambda I)$ under the no-saturation linear assumption and rationalizes output coordinates (`limit_denominator(10**6)`). On the `6 × 64` 3D FEM scaffold (`--quick`), B1 improves linear `logdet` and condition number over `UG`/`HEX` (`H/p=1/2`: `-1464.67, cond=1.029` vs `UG -1470.29, cond=4.574`; `H/p=2`: `-1393.61, cond=1.600` vs `UG -1397.92, cond=2.300`), while `U` and `H` are identical under the linear model (verified by assertion). Hard-saturation adversarial failure audit of B1 stays `PENDING_T01_T02_SATURATION_MODEL` until T01/T02 land.
- **RTX 4080 PyTorch `cu118` Feasibility (2026-12-01)**:
  - Queried `https://download.pytorch.org/whl/cu118` from Python `3.12.10`: wheels `torch 2.2.0+cu118` through `2.7.1+cu118` are available for Windows Python 3.12 and compatible with NVIDIA Driver `527.56` (max CUDA `12.0`). Not installed yet to keep the verified `SciPy 1.18.1 + scikit-fem 12.0.2` environment untouched; use an isolated `.venv_gpu` when approved.


---

## 7. Verified Theorems & Exact Rational Results (`THEORY_FREEZE_v1.0`, Batch 1)
- **T01 Exact Single-Split Saturation Reduction**:
  - For $y_i(F) = \min(1, F / S_i)$ ($S_i = T_i / K_i = 3 T_i$), $F_1 \le F_2$, and $\delta \ge 0$, the observation constraint $|y_i(F_2) - y_i(F_1)| \le 2\delta$ reduces without loss of generality to a **single binary split** on $F_2$ at $S_i$:
    - $F_2 \le S_i \implies F_2 - F_1 \le 2\delta S_i$;
    - $F_2 \ge S_i \implies 1 - \min(1, F_1/S_i) \le 2\delta \iff F_1 \ge S_i(1 - 2\delta)$ (since $1 \ge 1 - 2\delta$ always holds for $\delta \ge 0$).
  - This eliminates redundant dependent `F1`-splits and allows 2-leaf (`U-U`) and 4-leaf (`H-S`) exact `verify_minimax_optimality` and `verify_separated_certificate` proofs across all 6 T01 benchmarks with `diff == Fraction(0)`.
  - Verified T01 mid-range negative trade-off: on $[1, 2]$, `H-S` saturates its 3 low-threshold channels and degrades to $R^* = 39/200$ (`NEG_FAIL` vs `U-U`'s $R^* = 3/50$), while still remaining `SEPARATED` below $\tau = 1/2$ (3 Farkas leaves).
- **T02 / T-R1.1 High-Load Separation & Corner Boundary**:
  - At $F = 5$, $c_A = (-3/5, 0)$, $c_B = (3/5, 0)$ ($d^2 = 36/25 > 1$): `UG-U` fully saturates all 6 channels (`linf = 0`, `COLLISION`), whereas `BIO-H` (`[4/5, 2, 4/5, 4/5, 4/5, 4/5]`) keeps node 1 `(4/5, 0)` unsaturated at $c_A$ (`125/148` vs `1`), yielding `linf = 23/148 > 1/25` (`SEPARATED`).
  - Hard corner negative boundary: at $F = 1/2, c = (7/4, 7/4)$, `UG-6` corner `(1, 1)` receives `4/17 ≈ 0.2353`, whereas `BIO-6`'s maximum channel signal is `20/149 ≈ 0.1342` (preserved as hard coverage trade-off).
  - T-R2 kernel perturbation propagation: $\delta_{\text{eff}} = \delta + \frac{F_{\max}\varepsilon_K}{T_{\min}} = 1/50 + 6 \cdot (1/100) / (9/10) = 13/150$, $2\delta_{\text{eff}} = 13/75$.
- **T03 Sparse-Sector TPD Degeneracy Counterexample**:
  - Exact `Fraction` grid search inside $[-1, 1]^2$ found **16** counterexamples strictly satisfying `linf(BIO-H-orig) <= 1/25 < linf(UG-U)`.
  - Strongest clean counterexample: $F_0 = 1/2$, $c_1 = (-1, -3/5)$, $c_2 = (-3/5, -1)$, $c_0 = (-4/5, -4/5)$ ($d^2 = 8/25$) in `BIO-6`'s sparse bottom-left corner sector: `BIO-H-orig` collapses to `linf = 100/10089 ≈ 0.00991 <= 1/25` (`TPD_COLLISION`) while `UG-U` resolves it via corner node `(-1, -1)` with `linf = 50/783 ≈ 0.06386 > 1/25` (`TPD_SEPARATED`).


---

## 8. Batch 2 (Run04): Strong Baseline Breakdown & 3D FEM $H/\text{pitch}$ Scaling Law
- **Local Fisher/CRLB Optimality ≠ Global Saturation Safety**:
  - Under strict three-same constraints ($N=6$, $B=6$, aperture $[-1,1]^2$), linear no-saturation Fisher D-optimal `B1-Dopt` clusters all 6 sensors into a tight ring of radius $r \approx 0.525$ around the core disk, achieving core Fisher $\log\det = +1.5431$ (vs `BIO-H` $+0.6517$, `UG-U` $-2.0001$).
  - Because tight core clustering maximizes peak sensitivity while using uniform thresholds $T=[1]^6$, `B1-Dopt` suffers 100% simultaneous saturation (`linf == 0`, `COLLISION`) already at **$F = 5/2$** (and at $F = 5$) on $c_A=(-3/5,0), c_B=(3/5,0)$ ($d^2=36/25 > 1$), whereas `BIO-H` remains strongly `SEPARATED` (`linf = 171/296` at $F=5/2$; `23/148` at $F=5$).
- **3D Continuum Elasticity Mechanical Low-Pass Scaling Law ($H/\text{pitch} \in \{1/4, 1/2, 1, 3/2, 2\}$)**:
  - All 5 3D `scikit-fem` Hex1 meshes maintain global force-balance relative error between `2.22e-16` and `4.44e-15` ($< 10^{-10}$).
  - Effective smoothing width $\sigma_{\text{eff}}(H)$ increases monotonically from `0.309` ($H/p \le 1/2$) → `0.365` ($H/p = 1$) → `0.407` ($H/p \ge 3/2$).
  - Thin layers ($H/p \le 1/2$) suffer under-coupling blind spots (`UG-U` collision rate `17.6%–30.9%`, origin force error `2.875`), where `BIO-H` achieves `100%` TPD resolution and lowest collision rate (`5.1%–5.8%`, beating `B1-Dopt` `6.2%–6.9%` with exact verified 3D FEM breakdown witnesses at $H/p \in \{1/4, 1/2, 1\}$).
  - Thicker layers ($H/p = 1 \to 2$) reduce origin force error (`BIO-H`: `2.616 → 0.385`) and spatial collisions (`→ 0%`) at the expected low-pass cost of reduced TPD resolution (`BIO-H`: `1.000 → 0.875`; `UG-U`: `0.250 → 0.083`).
- **T-R2 $\delta_{\text{eff}}$ Robustness Bound in 3D FEM**:
  - Verified in exact `Fraction` arithmetic at all 5/5 thickness levels: empirical worst-case observation discrepancy $\Delta y_{\max} \le \frac{F_{\max}\varepsilon_K}{T_{\min}} = \delta_{\text{eff}} - \delta$ holds with strict margin everywhere.


---

## 9. Batch 3 (Run05): `CGR-TopoDesign` & Frozen Paper Assets
- **Emergent Bimodal Threshold Heterogeneity via Counterexample-Guided Co-Design**:
  - Starting from uniform-threshold `B1-Dopt` (`506/940` oracle collisions, `35.5%` analytical collision rate), `CGR-TopoDesign` automatically accumulated `48` hard-saturation counterexample cuts and evolved a bimodal heterogeneous threshold distribution (two high-threshold channels `~1.84` + four low-threshold channels `~0.48–0.86`, exact rational `sum(T_i) == 6`).
  - Analytical collision rate dropped to **`0.0%`** (clearing `48/48` cuts with `min_cut_linf = 106/581 > 1/25`), while beating `BIO-H` on $F=5$ separation (`97674557/241183307 ≈ 0.405` vs `23/148 ≈ 0.155`).
  - Generalization to 3D `scikit-fem` thin-layer elasticity ($H/\text{pitch} = 1/2$): `CGR-TopoDesign` achieved **`1.3%`** spatial collision rate (4.5× lower than `BIO-H`'s `5.8%`, 4.8× lower than `B1-Dopt`'s `6.2%`, 24× lower than `UG-U`'s `30.9%`) with **`100.0%`** TPD resolution.
- **Paper Asset Freeze**:
  - `export_paper_assets.py` ran cleanly via local Python `3.9.11` (`matplotlib 3.7.1`) without modifying the verified Python `3.12.10` FEM/SciPy environment, exporting `fig1..fig3` (PDF + 300 DPI PNG) and `artifacts/FREEZE_MANIFEST.json` (18 files with SHA-256 checksums).


---

## 10. P59 v2.0 Top-Journal Extensions (Run06–Run08)
- **Run06 — Smooth Soft-Saturation Rational Envelope ($\psi(u) = u/(1+u)$)**:
  - On each knot interval $[u_k, u_{k+1}]$, the exact maximum width of the secant lower envelope vs capped-tangent upper envelope occurs at the exact rational point $u_k^* = \min(2u_k + 1, u_{k+1})$.
  - Canonical knots $[0, 1/4, 1/2, 1, 2, 4, 8, 16]$ give $\varepsilon_{\text{env}} = 2/45 \approx 0.04444$ ($\delta_{\text{soft}} = 29/450$), tightening to $\varepsilon_{\text{env}} = 1/72 \approx 0.01389$ ($\delta_{\text{soft}} = 61/1800$) on the 17-interval refined grid.
  - Under $\psi(u) = u/(1+u)$ across $F \in \{5, 10, 20, 30, 60\}$, `B1-Dopt` collapses to `21.5%` overall (`94.7%` at $F=60$) and `BIO-H` to `8.5%`, while `CGR-TopoDesign` maintains **`0.0%` (`0/940`)** exact soft collisions (`1.9%` refined-envelope unseparated) and strictly separates the $F=60$ witness (`0.0606 > 1/25`) where both `UG-U` (`0.0359`) and `B1-Dopt` (`0.0185`) collide.
- **Run07 — Hertzian Finite Contact Area & $k=1$ Fault Tolerance**:
  - Exact 9-point rational Hertz disk quadrature (center $11/60$, 4 axial at $\pm a/2$ with $1/10$, 4 diagonal at $\pm 3a/5$ with $5/48$) satisfies $\sum w = 1$, exact CoP $= c$, and exact 2D Hertz second radial moment $\mathbb{E}[r^2] = (2/5)a^2$ in pure `Fraction`.
  - Both cross-scale Hertzian witnesses (`W1` large-area lighter press vs small-area heavier press at separated centers; `W2` same-center large vs small) produce exact `0.0000` (`COLLISION`) on `UG-U` and `B1-Dopt`, while `BIO-H` and `CGR-TopoDesign` stay strictly `SEPARATED` (`0.3937` and `0.3527` for `CGR-TopoDesign`). In 3D `scikit-fem` ($H/p=1/2$, balance `1.11e-15`), `CGR-TopoDesign` drops from `1.3%` ($a=0$) to `0.4%` ($a=3/5$).
  - Under $k=1$ single-channel dropout ($y_j \equiv 0$) or stuck-at-1 ($y_j \equiv 1$) — verified identically equivalent for pairwise separation — `BIO-H` suffers a single-point-of-failure catastrophe when its sole high-threshold channel (`ch 1`, $T_1=2$) fails (`13.1% -> 37.2%` collision, $F=5$ witness collapses to `0`), whereas `CGR-TopoDesign`'s dual high-threshold channels cap worst-case $k=1$ collisions at `4.6%` and keep $F=5$ strictly `SEPARATED` (`0.4048`) under all 6 single-channel faults.
- **Run08 — Large-Scale ($N=16, 36$) Zero-Prior Spontaneous Bionic Emergence**:
  - Purely task-driven co-design (Fisher + core/multi-sector TPD hinge at $h \in \{0.25, 0.4, 0.6\}$ + adversarial high-load saturation cuts + desaturation gradient escape) initialized from uniform square grids + $T_i = 1$ with **zero bionic prior** spontaneously produces:
    - **`CGR-16`**: `0.0%` collision (`1.4%` $k=1$), `100.0%` TPD (`95.8%` $k=1$), core density ratio $\rho_{\text{core}}/\rho_{\text{periph}} = 6.82$ (`10/16` in core), `SA1=3, RA1=3`, $T_{\max}/T_{\min} = 152/67 \approx 2.27$.
    - **`CGR-36`**: `0.0%` collision (**`0.0%` $k=1$**), `100.0%` TPD (**`100.0%` $k=1$**), core density ratio $\rho_{\text{core}}/\rho_{\text{periph}} = 2.92$ (`15/36` in core vs `UG-36`'s `0.51`), `SA1=4, RA1=13`, $T_{\max}/T_{\min} = 51/11 \approx 4.64$.
  - Key optimization insight: keeping `T_MIN_FLOOR = 0.55 > F_0 = 0.5` prevents low-threshold RA1 channels from clipping during low-load TPD at $r = 0$, allowing them to migrate into the core and unlock $h=0.25$ TPD resolution (mathematically impossible for uniform $T=1$ arrays since $0.5(1 - 1/1.0625) = 0.0294 \le 0.04$).
  - Updated `artifacts/FREEZE_MANIFEST.json` now tracks **28 frozen files** (Run01–Run08 + `fig1..fig5` PDF/PNG) with SHA-256 checksums.
