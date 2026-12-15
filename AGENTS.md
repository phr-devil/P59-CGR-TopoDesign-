# AGENTS.md — Self-Contained Operating Guide for Collaborators & AI Assistants (P59 v4.2)

> 收到本项目 URL 后，先读 README、manifest 和 AGENTS，再按索引阅读核心理论、代码、原始结果及接续材料，固定实际 Git 版本。报告研究问题、理论与边界、算法、真实成果及证据、失败与未完成事项、复现条件和后续建议。注明来源及不可读内容；无需额外 Prompt 或 Skill。默认只读，除非用户要求继续开发。

---

## 1. Repository Structure & Read-Only Freeze Guard (Single-Version v4.2)

This repository is a clean, single-version scientific delivery package for **Manuscript P59 (v4.2)** (`CGR-TopoDesign: Physical Saturation Limits, Joint (F, c) Interval BnB Certification & Matched-NFE-Cap Tactile Co-Design`).

- **Single Authoritative Version (`v4.2`)**:
  - Single-Source Core Library & Unit Tests: `src/p59_core/` (`forward_model.py`, `fault_metrics.py`, `bnb_certifier.py`, `nfe_tracker.py`, `reference_configs.json`), `src/elastic_kernel.py`, `tests/test_p59_core.py`
  - Mathematical Contract: `theory/THEORY_FREEZE_v4.2.md`
  - Core & Supporting Studies: `runs/13_v4_joint_fc_cert/`, `runs/14_v4_fair_baselines_and_noise/`, `runs/15_v4_fem_audit_and_hertz/`, plus supporting studies `runs/09_v3_fem_physics/`, `runs/10_v3_continuous_bnb/`, `runs/11_v3_emergence_ablation/`
  - Publication Figures: `artifacts/figures_v4/fig1_v4..fig3_v4.{pdf,png}` and `artifacts/figures_v3/fig2_v3..fig4_v3.{pdf,png}`
  - Single Freeze Manifest & Verifier: `artifacts/FREEZE_MANIFEST_v4.2.json` (48 files), `verify_all.py`
- **Hard Read-Only Rule**: **NEVER** modify any of the 48 frozen files in `artifacts/FREEZE_MANIFEST_v4.2.json`. Run `python verify_all.py` and `python -m unittest discover -s tests -v` to verify integrity at any time.

---

## 2. On-Demand Document Reading Order (`docs/` & `manifest.json`)

1. Start with `README.md`, `manifest.json`, and this `AGENTS.md`.
2. Read only the `docs/` file needed for your task:
   - `docs/01_PAPER_OUTLINE_AND_FIGURES.md`: Target journal titles, abstract blueprint, full section outline (Main + SI), and panel-by-panel guide to `fig1_v4`–`fig3_v4` and supporting `fig2_v3`–`fig4_v3`.
   - `docs/02_THEORY_AND_BOUNDARIES.md`: Unified LaTeX symbol table, complete step-by-step LaTeX `Theorem + Proof` blocks (Theorems 1–5), 3 hardware realizations of $T_i$, CGR local proof-rate attribution, and reviewer-defense **Limitations & Boundaries** checklist.
   - `docs/03_VERIFIED_DATA_MASTER.md`: Single source of truth for all quantitative numbers (`Run13`–`Run15` + supporting `Run09`–`Run11`, exact rational fractions + 3–4 decimal values).
   - `docs/04_COLLABORATION_CHECKPOINTS.md`: Collaborator autonomy boundaries and the 3 mandatory PI sign-off checkpoints.
   - `docs/05_ALGORITHMS_AND_PLOTTING_MAP.md`: Formula-to-code mapping, solver/discretization tolerances, and exact figure-to-script-to-JSON field provenance for direct figure redrawing.
   - `docs/00_AI_WRITING_PROMPT.md`: Standalone copy-paste prompt summary for external writing sessions.

---

## 3. Four Mandatory Reviewer-Defense Red Lines

1. **Honest BnB Witness-Leaf Semantics & Ordered Volume `256` (N01–N03)**: Report `certified_sep_rate` (identifiable lower bound over `covered_task_intersecting_leaf_volume`), `1 - certified_sep_rate` (uncertified upper bound), and `collision_witnessed_leaf_fraction` (volume fraction of leaves containing a collision witness — **NEVER** claim as a lower bound on true collision measure or conflate `unresolved_rate` with collision rate). Ordered symmetric total cover volume is `256` (`unordered_covered_volume = 144`), verified via $O(N)$ zero-truncation full-tree replay (`Run13`: `4,754` / `4,218` leaves).
2. **Dual-Mode Fault Scope ($e_{(k+1)}$ vs $e_{(2k+1)}$, N04)**: Always distinguish fixed same unknown faulty channel ($e_{(k+1)} > 0$) from independent two-hypothesis arbitrary substitution ($e_{(2k+1)} > 0$), sorted by noise-adjusted excess margin $e_i = |y_i(p) - y_i(q)| - 2\delta_i(T_i)$.
3. **Non-Anthropomorphic Framing**: Describe emergent architectures strictly as **"task- and physics-driven foveation (fovea-like spatial concentration) and multi-tier dynamic-range allocation driven by physical saturation, mechanical coupling, and task spatial demand."** Never make causal evolutionary claims about biological temporal-adaptation cell classes (`SA1/RA1`); mention biological fingertips only as a qualitative structural analogy in Discussion.
4. **Primary vs. Secondary Physical Levers, Matched NFE Budget Cap & Honest Pareto Positioning (`P0-03`, `P0-04`, `P1-02`–`P1-05`)**:
   - Frame this strictly as a **pure theoretical and computational sensor co-design study** where $\sum T_i = N$ is a normalized mathematical resource constraint (not a validated hardware power/cost law; physical hardware calibration is future experimental work).
   - Always describe Run14 comparisons as operating under a **matched NFE budget cap (`opt_nfe <= 80,000`)**, NOT "equal compute".
   - Anchor the central finding on the two-lever hierarchy: **heterogeneous dynamic-range allocation (`Opt-T`) is the primary physical lever breaking saturation non-identifiability** (`Grid+Opt-T` `77.37% ± 0.32%` and `Direct-Maximin` `75.67% ± 0.79%` lead `CGR-16-v4` `73.01% ± 0.92%` on uniform `CertifiedSepRate`, while `Opt-X+Uniform-T` lags at `67.52%`); **`Opt-X` expands the uniform Pareto frontier (`F=1.0` TPD `85.56%` vs `63.33%` for `Grid+Opt-T`, `+22.2 pp`)** and induces **layout adaptation** (`rho_hot = 0.69` vs `0.35`) in the 2×2 hotspot factorial (where `HotTPD(1.0)` ties at `65.33%`). **NEVER** overclaim `CGR` as universally best, **NEVER** treat uncertified regions as separated, and **NEVER** conflate per-channel correlation ($r_{24}=0.673, r_{\mathrm{CGR}}=0.899$) with standalone causal proof.

---

## 4. Manuscript Writing & Figure Redrawing Rules

- **Zero Fabrication**: Cite only numbers verified in `docs/03_VERIFIED_DATA_MASTER.md` or directly read from frozen `run*_results.json` files. Always preserve negative/trade-off results (`Grid+Opt-T` / `Direct-Maximin` strengths on uniform `CertifiedSepRate`; thick-elastomer attenuation `7.3×` in $\varepsilon_{zz}$ and `27.8×` in $\sigma_{zz}$; localized bottom $\sigma_{zz}$ `7.55%` L4→L5 change at small-strain $\varepsilon_{\max} = 0.0279 \le 0.05$; pure theoretical & computational scope with normalized resource constraint $\sum T_i = N$).
- **Prose Style**: Concise, active-voice scientific English suitable for *Nature Communications* / *Science Advances* / *PNAS*. Avoid em-dashes and nested parentheticals; keep sentences crisp (< 28 words); avoid hype words. Use only LaTeX symbols defined in `docs/02_THEORY_AND_BOUNDARIES.md`.
- **Direct Figure Redrawing / Restyling**:
  - Read `docs/05_ALGORITHMS_AND_PLOTTING_MAP.md` and `manifest.json -> plotting_scripts` to locate `runs/15_v4_fem_audit_and_hertz/export_v4_assets.py` and input JSON keys.
  - **Never overwrite** frozen files in `artifacts/figures_v4/` or `artifacts/figures_v3/`. Write custom journal-formatted figures to a new directory (e.g., `artifacts/figures_custom/`).

---

## 5. Collaboration Governance (Full Autonomy + 3 Mandatory PI Checkpoints)

- **Collaborator Full Autonomy**: Prose drafting, literature review, LaTeX formatting, figure restyling (into non-frozen output paths), and running `python verify_all.py`.
- **Three Mandatory PI Checkpoints** (see `docs/04_COLLABORATION_CHECKPOINTS.md`):
  1. **Checkpoint 1**: Title, Abstract (~190 words), and section outline + figure placement lock.
  2. **Checkpoint 2**: Complete First Draft (Main Text + SI) audit against `docs/03_VERIFIED_DATA_MASTER.md` and all physical boundaries.
  3. **Checkpoint 3**: Pre-submission final sign-off and post-review revision triage (routing any new simulation/theorem requests to PI as `Run16+`).
