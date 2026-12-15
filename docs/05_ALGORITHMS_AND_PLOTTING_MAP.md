# Algorithms, Solver Specifications, and Figure-to-JSON Plotting Map (P59 v4.2)

This guide maps every mathematical component to its exact implementation file/function, discretization and solver tolerances, and every publication figure (`fig1_v4`–`fig3_v4` and supporting `fig2_v3`–`fig4_v3`) to its plotting script and input JSON keys so collaborators and their AI assistants can directly redraw or restyle figures without altering frozen assets.

---

## 1. Core Library (`src/p59_core/`, `src/elastic_kernel.py`) & Active Studies (`Run09`–`11`, `Run13`–`15`)

| Module / Study | Entrypoint / Key Functions | Inputs → Outputs | Discretization, Solver & Tolerance |
| :--- | :--- | :--- | :--- |
| **`src/p59_core/forward_model.py`** | `area_kernel_np/q`, `observe_np/q`, `observe_two_point`, `observe_two_point_exact`, `noise_bound_const_np/q`, `noise_bound_gain_np/q` | $(X, T, F, c)$ → exact `Fraction` or NumPy readouts in $[0, 1]$ | Rectified hard/soft saturation; strict superpose-then-clip two-point TPD; 9-pt disk quadrature ($r_{\mathrm{sens}}=1/20$); constant ($\delta=0.02$) & gain-noise ($\delta_i=0.01+0.01/T_i$). |
| **`src/p59_core/fault_metrics.py`** | `nominal_sep_np/q`, `fixed_channel_fault_sep_np/q`, `arbitrary_substitution_sep_np/q` | Channel excess margins → $e_{(1)}, e_{(k+1)}, e_{(2k+1)}$ | Exact order-statistic separation for fixed subset vs. independent substitution. |
| **`src/p59_core/bnb_certifier.py`** | `run_joint_fc_bnb`, `verify_split_tree_exact`, `replay_all_leaves_exact` | $(X, T, F\in[1,5])$ → `JointBnBResult` (`certified_sep_rate`, `unresolved_rate`, `collision_witnessed_leaf_fraction`) | 6D joint $(F, c)$ interval BnB ($d_g \ge 2$); ordered symmetric vol `256 == 256` (unordered `144`); $O(N)$ zero-truncation full-tree disjointness & full leaf/witness rational replay. |
| **`src/p59_core/nfe_tracker.py`** | `NFETracker`, `BudgetExhaustedError` | Forward evals → `opt_nfe <= budget` & `post_eval_nfe` | Pre-evaluation hard NFE cap; strict separation of optimization vs. post-eval NFE. |
| **`src/elastic_kernel.py`** | `_assemble_fem_3d_system`, `_consistent_point_forces_z`, `_project_sigma_zz_nodal`, `check_fem_force_balance` | `KernelSpec` ($E=10^5$ Pa, $\nu=0.45$, $\mathrm{pitch}=0.01$ m) → stiffness LU, Green's matrix $K$ | `scikit-fem` 3D `ElementVector(ElementHex1())` on $[0, 0.04]^2 \times [0, H]$; clamped bottom $z=0$; sparse LU (`splu`); force balance $\le 8.22 \times 10^{-15}$. |
| **Run13 Joint $(F,c)$ ALM Co-Design** | `runs/13_v4_joint_fc_cert/study_run13.py` (`_train_cgr_v4_alm`, `_evaluate_joint_model`) | $N\in\{16,36\}$, $d_{\min}=1/4$ → `run13_results.json` | 3-stage homotopy smoothing ($\beta \in \{12,25,45\}$) + ALM ($\rho \in \{20,80,240\}$); verified in `verify_run13.py` (full $O(N)$ tree replay, `J16/J36/J36-F`). |
| **Run14 Equal-NFE, Hotspot & Gain Noise** | `runs/14_v4_fair_baselines_and_noise/study_run14.py` (`_run_method_seed`, `main`) | 7 methods × 5 seeds (`1401..1405`), `opt_nfe <= 80,000` + paired `Off-Center-Hotspot` → `run14_results.json` | Hard pre-eval NFE cap; NFE-vs-margin curves; excess-margin gain-noise witness verified in `verify_run14.py`. |
| **Run15 FEM 5-Metric & Hertzian Audit** | `runs/15_v4_fem_audit_and_hertz/study_run15.py` (`_build_hertz_64pt`, `main`) | 3 meshes (`8×8×2`, `12×12×3`, `16×16×4`), 64-pt vs 9-pt Hertz → `run15_results.json` | Monotonic refinement trend, cross-mesh ranking robustness, empirical Hertz comparison, local proof-rate audit verified in `verify_run15.py`. |
| **Run09 Multi-Physics FEM Sweep** | `runs/09_v3_fem_physics/study_run09.py` (`_project_eps_zz_nodal`, `_solve_slab_observables`) | 5 thicknesses ($H/p \in \{1/4..2\}$), $a_{\mathrm{reg}}=0.30$ → `run09_results.json` | Unified $H/p=0.25$ reference calibration across $u_z, \varepsilon_{zz}, \sigma_{zz}$; reads `src/p59_core/reference_configs.json`; verified in `verify_run09.py`. |
| **Run10 $d_{\min}$ & Fixed-Load BnB** | `runs/10_v3_continuous_bnb/study_run10.py` (`run_continuous_bnb`, `run_ultradense_grid_check`) | $N \in \{16, 36\}$, $d_{\min} \in \{0.15, 0.25, 0.35\}$, $r_{\mathrm{sens}}=0.05$ → `run10_results.json` | Dyadic quadtree BnB ($h_{\min}=1/128$, 4D vol `17/2`) + 1,412,040-pair dense grid; verified in `verify_run10.py`. |
| **Run11 4-Task Emergence Ablation** | `runs/11_v3_emergence_ablation/study_run11.py` (`_run_condition_seed`, `_eval_dual_tpd`) | 4 task conditions × 5 seeds (`1101..1105`) × $N \in \{16, 36\}$ → `run11_results.json` | `L-BFGS-B`, $d_{\min}=0.25$, $r_{\mathrm{sens}}=0.05$, dual-load TPD; verified in `verify_run11.py`. |

---

## 2. Exact Figure-to-Script-to-JSON Provenance Map (For Direct Redrawing)

> **Safe Redrawing Rule**: Never overwrite frozen figures in `artifacts/figures_v4/` or `artifacts/figures_v3/` directly (doing so invalidates `artifacts/FREEZE_MANIFEST_v4.2.json`). Write custom journal-formatted figures to a new directory (e.g., `artifacts/figures_custom/`).

### 2.1 Core v4.2 Figures (`artifacts/figures_v4/`)
Generated by **`runs/15_v4_fem_audit_and_hertz/export_v4_assets.py`** (`matplotlib >= 3.7`).

| Figure File (`artifacts/figures_v4/`) | Generator Function | Input JSON Path(s) | Exact JSON Fields Consumed |
| :--- | :--- | :--- | :--- |
| `fig1_v4_joint_fc_bnb_three_state.{pdf,png}` | `plot_fig1_joint_bnb(r13)` | `runs/13_v4_joint_fc_cert/run13_results.json`, `runs/13_v4_joint_fc_cert/run13_verify_report.txt` | `models[*].bnb_joint_hard.{certified_sep_rate, unresolved_rate, collision_witnessed_leaf_fraction}`, `models[*].joint_grid_fault_col_rates`, exact witness margins `J16/J36/J36-F` |
| `fig2_v4_equal_nfe_and_gain_noise.{pdf,png}` | `plot_fig2_equal_nfe(r14)` | `runs/14_v4_fair_baselines_and_noise/run14_results.json` | `equal_nfe_baselines[*].{nfe_margin_curve_mean, certified_sep_rate, collision_witnessed_leaf_fraction, tpd_F10_rate}`, `gain_noise_audit[*].{const_noise, gain_noise}` |
| `fig3_v4_fem_5metric_hertz_regime.{pdf,png}` | `plot_fig3_fem_regime(r15)` | `runs/15_v4_fem_audit_and_hertz/run15_results.json` | `mesh_convergence_5metrics[*].rel_diff_vs_fine_pct`, `hertz_64pt_vs_9pt_audit[*]`, `clamped_contraction_regime_audit[*].{deep_saturation_frac, linear_transition_frac, local_clamped_proof_rate, fem_actual_confusion_rate}` |

### 2.2 Supporting Figures (`artifacts/figures_v3/`)

| Figure File (`artifacts/figures_v3/`) | Input JSON Path | Exact JSON Fields Consumed |
| :--- | :--- | :--- |
| `fig2_v3_fem_multiphysics_convergence.{pdf,png}` | `runs/09_v3_fem_physics/run09_results.json` | `mesh_convergence_hp05`, `unified_ref_thickness_sweep` |
| `fig3_v3_bnb_continuous_cert.{pdf,png}` | `runs/10_v3_continuous_bnb/run10_results.json` | `d_min_ablation_N16`, `certified_models` |
| `fig4_v3_emergence_deprioritized.{pdf,png}` | `runs/11_v3_emergence_ablation/run11_results.json` | `scales["N=16"|"N=36"][cond].summary_mean_std` |
