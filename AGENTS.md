# AGENTS.md — Self-Contained Operating Guide for Collaborators & AI Assistants (P59 v3.0)

> 收到本项目 URL 后，先读 README、manifest 和 AGENTS，再按索引阅读核心理论、代码、原始结果及接续材料，固定实际 Git 版本。报告研究问题、理论与边界、算法、真实成果及证据、失败与未完成事项、复现条件和后续建议。注明来源及不可读内容；无需额外 Prompt 或 Skill。默认只读，除非用户要求继续开发。

---

## 1. Repository Version Structure & Read-Only Freeze Guard

This repository is a self-contained scientific delivery package for **Manuscript P59** (`CGR-TopoDesign: Physical Saturation Limits, Continuous BnB Certification & Task-Driven Tactile Co-Design`).

- **Current Main Version (`v3.0`)**:
  - Theory: `theory/THEORY_FREEZE_v3.0.md`
  - Studies & Verifiers: `runs/09_v3_fem_physics/` through `runs/12_v3_strong_baselines/`
  - Figures: `artifacts/figures_v3/fig1_v3..fig5_v3.{pdf,png}`
  - Freeze Manifest & Verifier: `artifacts/FREEZE_MANIFEST_v3.json` (27 files), `verify_all_v3.py`
- **Historical Frozen Baseline (`v2.0`, read-only reference)**:
  - Theory: `theory/THEORY_FREEZE_v1.0.md`, `theory/T01_handoff.md`–`T03_handoff.md`
  - Studies & Verifiers: `runs/01_t01_regression/` through `runs/08_scale_bio_emergence/`
  - Figures: `artifacts/figures/fig1..fig5.{pdf,png}`
  - Freeze Manifest & Verifier: `artifacts/FREEZE_MANIFEST.json` (28 files), `verify_all.py`
- **Hard Read-Only Rule**: **NEVER** modify any of the 27 files in `artifacts/FREEZE_MANIFEST_v3.json` or 28 files in `artifacts/FREEZE_MANIFEST.json`. Run `python verify_all_v3.py` and `python verify_all.py` (pure Python stdlib, < 1.5s total) to verify integrity at any time.

---

## 2. On-Demand Document Reading Order (`docs/` & `manifest.json`)

1. Start with `README.md`, `manifest.json`, and this `AGENTS.md`.
2. Read only the `docs/` file needed for your task:
   - `docs/01_PAPER_OUTLINE_AND_FIGURES.md`: Target journal titles, abstract blueprint, full section outline (Main + SI), and panel-by-panel guide to `fig1_v3`–`fig5_v3` (plus v2.0 SI `fig1`–`fig5`).
   - `docs/02_THEORY_AND_BOUNDARIES.md`: Unified LaTeX symbol table, complete step-by-step LaTeX `Theorem + Proof` blocks (Theorems 1–4), verifier function cross-references, and 6-item reviewer-defense **Limitations & Boundaries** checklist.
   - `docs/03_VERIFIED_DATA_MASTER.md`: Single source of truth for all quantitative numbers (`Run09`–`Run12` + `Run01`–`Run08` quick-reference, exact rational fractions + 3–4 decimal values).
   - `docs/04_COLLABORATION_CHECKPOINTS.md`: Collaborator autonomy boundaries and the 3 mandatory PI sign-off checkpoints.
   - `docs/05_ALGORITHMS_AND_PLOTTING_MAP.md`: Formula-to-code mapping, solver/discretization tolerances, and exact figure-to-script-to-JSON field provenance for direct figure redrawing.
   - `docs/00_AI_WRITING_PROMPT.md`: Standalone copy-paste prompt summary for external writing sessions.

---

## 3. Three Mandatory Reviewer-Defense Red Lines

1. **Fixed-Load Continuous Certification Scope**: Always state explicitly that `0.00%` continuous quadtree BnB zero-collision certification applies to the continuous 2D spatial domain $\mathcal{D}_{\mathrm{sep}} = \{(c_A, c_B) \in [-1,1]^4 : \|c_A - c_B\|_2 \ge 1\}$ **at each fixed/known load level $F$** (Hard $F \in \{1, 2.5, 5\}$; Soft $F \in \{5, 10, 20, 30\}$). Never claim zero collision across the joint unknown-$(F, c)$ cross-load space.
2. **Fixed-Channel $k=1$ Fault Scope**: Always define $k=1$ fault tolerance strictly as a **fixed same unknown faulty channel** across both hypotheses (order-statistic criterion $d_{(k+1)} > 2\delta$). Never conflate this with adversarial independent two-hypothesis substitution ($d_{(2k+1)} > 2\delta$).
3. **Non-Anthropomorphic Framing**: Describe emergent architectures strictly as **"task- and physics-driven foveation (fovea-like spatial concentration) and multi-tier dynamic-range allocation driven by physical saturation, mechanical coupling, and task spatial demand."** Never make causal evolutionary claims about biological temporal-adaptation cell classes (`SA1/RA1`); mention biological fingertips only as a qualitative structural analogy in Discussion.

---

## 4. Manuscript Writing & Figure Redrawing Rules

- **Zero Fabrication**: Cite only numbers verified in `docs/03_VERIFIED_DATA_MASTER.md` or directly read from frozen `run*_results.json` files. Always preserve negative/trade-off results (`Direct-Maximin`, `Sat-Aware-Dopt`, `Grid+Opt-T` strengths; thick-elastomer attenuation `7.3×` in $\varepsilon_{zz}$ and `27.8×` in $\sigma_{zz}$; edge blind spots; pure simulation scope).
- **Prose Style**: Concise, active-voice scientific English suitable for *Nature Communications* / *Science Advances* / *PNAS*. Avoid em-dashes and nested parentheticals; keep sentences crisp (< 28 words); avoid hype words. Use only LaTeX symbols defined in `docs/02_THEORY_AND_BOUNDARIES.md`.
- **Direct Figure Redrawing / Restyling**:
  - Read `docs/05_ALGORITHMS_AND_PLOTTING_MAP.md` and `manifest.json -> plotting_scripts` to locate the exact generator script (`runs/12_v3_strong_baselines/export_v3_assets.py` for `fig1_v3`–`fig5_v3`) and input JSON keys.
  - **Never overwrite** frozen files in `artifacts/figures_v3/` or `artifacts/figures/`. Write custom journal-formatted figures to a new directory (e.g., `artifacts/figures_custom/`).

---

## 5. Collaboration Governance (Full Autonomy + 3 Mandatory PI Checkpoints)

- **Collaborator Full Autonomy**: Prose drafting, literature review, LaTeX formatting, figure restyling (into non-frozen output paths), and running `verify_all_v3.py` / `verify_all.py`.
- **Three Mandatory PI Checkpoints** (see `docs/04_COLLABORATION_CHECKPOINTS.md`):
  1. **Checkpoint 1**: Title, Abstract (~190 words), and section outline + figure placement lock.
  2. **Checkpoint 2**: Complete First Draft (Main Text + SI) audit against `docs/03_VERIFIED_DATA_MASTER.md` and all 6 physical boundaries.
  3. **Checkpoint 3**: Pre-submission final sign-off and post-review revision triage (routing any new simulation/theorem requests to PI as `Run13+`).
