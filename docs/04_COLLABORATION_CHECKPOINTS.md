# Collaboration Governance: Full Writing Autonomy & Three-Checkpoint Sign-Off (P59 v4.2)

This protocol lets the writing collaborator (and their AI assistant) draft the complete **v4.2** manuscript independently while preserving exact numerical, theoretical, and reviewer-defense rigor at **three mandatory PI checkpoints**. Physical hardware testing and external literature verification are handled separately according to the target journal's requirements.

## 1. Collaborator Full Autonomy (No PI Approval Needed)
- Prose drafting, active-voice polishing, literature review, LaTeX formatting, figure caption wording, custom figure restyling (into non-frozen directories such as `artifacts/figures_custom/`), and Supplementary Information packaging.
- Running `python verify_all.py` and `python -m unittest discover -s tests -v` at any time to confirm all 6 exact rational verifiers (`Run09`–`11`, `Run13`–`15`), 48 frozen SHA-256 checksums (`artifacts/FREEZE_MANIFEST_v4.2.json`), and 7 `p59_core` unit tests remain intact.

## 2. Strict Red Lines (Never Cross Without PI Escalation)
1. **Zero Data Tampering**: Never alter any file listed in `artifacts/FREEZE_MANIFEST_v4.2.json`, and never fabricate or extrapolate numbers outside `docs/03_VERIFIED_DATA_MASTER.md`.
2. **Four Reviewer-Defense Red Lines**:
   - **Honest BnB Leaf Semantics (N01–N03)**: Report `CertifiedSepRate` (identifiable lower bound over `covered_task_intersecting_leaf_volume`, ordered symmetric vol `256`), `1 - CertifiedSepRate` (uncertified upper bound), and `Collision-Witnessed Leaf Fraction` (`ColLeaf`, volume fraction of leaves containing a witness — NEVER claim as a lower bound on true collision measure or conflate `unresolved_rate` with collision rate).
   - **Dual-Mode Fault Scope ($e_{(k+1)}$ vs $e_{(2k+1)}$, N04)**: Distinguish fixed same unknown faulty channel from independent two-hypothesis arbitrary substitution, sorted by noise-adjusted excess margin $e_i = |y_i(p) - y_i(q)| - 2\delta_i(T_i)$.
   - **Non-Anthropomorphic Framing**: Use *task- and physics-driven foveation and multi-tier dynamic-range allocation*; never make causal biological `SA1/RA1` temporal-evolution claims.
   - **Primary vs. Secondary Physical Levers**: Frame heterogeneous dynamic-range allocation (`Opt-T`) as the primary lever breaking saturation non-identifiability and spatial topology (`Opt-X`) as the secondary lever adapting to non-uniform spatial task demand; never overclaim `CGR` as universally best across every metric.
3. **Honest Boundaries**: Preserve all physical boundaries (linear-elasticity extrapolation at `max |eps_zz| = 0.0279 <= 0.05 (small-strain linear elasticity)`, empirical Hertz quadrature scope, thick-elastomer attenuation, pure simulation scope) in `docs/02_THEORY_AND_BOUNDARIES.md`.

## 3. Three Mandatory PI Checkpoints
| Checkpoint | Deliverable Submitted to PI | PI Audit Focus |
| :--- | :--- | :--- |
| **1. Title, Abstract & Outline Lock** | Target journal choice, title, ~190-word Abstract, section outline, and `fig1_v4`–`fig3_v4` + supporting `fig2_v3`–`fig4_v3` placement. | Two-lever physical positioning, framing discipline, and journal format compliance. |
| **2. Complete First Draft (Main + SI)** | Full compiled PDF/LaTeX of Main Text + SI (`THEORY_FREEZE_v4.2` Theorems 1–5 + `Run13`–`Run15` & `Run09`–`Run12` tables + SI v2.0 reference). | Exact numerical match vs. `docs/03_VERIFIED_DATA_MASTER.md`, symbol consistency, and all boundary disclosures. |
| **3. Pre-Submission Sign-Off & Revision Triage** | Camera-ready manuscript, cover letter, and post-review triage separating text edits (handled directly by collaborator) from any new simulations/proofs (escalated to PI as `Run16+`). | Final submission approval and clean separation of writing vs. engineering revisions (hardware experiments & external literature audits handled per target journal). |
