# Collaboration Governance: Full Writing Autonomy & Three-Checkpoint Sign-Off (P59 v3.0)

This protocol lets the writing collaborator (and their AI assistant) draft the complete v3.0 manuscript independently while preserving exact numerical, theoretical, and reviewer-defense rigor at **three mandatory PI checkpoints**.

## 1. Collaborator Full Autonomy (No PI Approval Needed)
- Prose drafting, active-voice polishing, literature review, LaTeX formatting, figure caption wording, and Supplementary Information packaging.
- Running `python verify_all_v3.py` and `python verify_all.py` at any time to confirm all 12 exact rational verifiers (`Run01`–`Run12`) and 55 frozen SHA-256 checksums (`28` v2.0 + `27` v3.0) remain intact.

## 2. Strict Red Lines (Never Cross Without PI Escalation)
1. **Zero Data Tampering**: Never alter any file listed in `artifacts/FREEZE_MANIFEST.json` or `artifacts/FREEZE_MANIFEST_v3.json`, and never fabricate or extrapolate numbers outside `03_VERIFIED_DATA_MASTER.md`.
2. **Three Reviewer-Defense Red Lines**:
   - Fixed-load continuous BnB certification scope (never claim joint unknown-$(F, c)$ zero collision);
   - Fixed-channel $k=1$ fault scope ($d_{(k+1)}$ order statistic, never conflate with $d_{(2k+1)}$ independent substitution);
   - Unified non-anthropomorphic framing (*task- and physics-driven foveation and multi-tier dynamic-range allocation*; no causal SA1/RA1 temporal-evolution claims).
3. **Honest Boundaries**: Preserve all 6 mandatory physical boundaries and baseline trade-offs in `02_THEORY_AND_BOUNDARIES.md`.

## 3. Three Mandatory PI Checkpoints
| Checkpoint | Deliverable Submitted to PI | PI Audit Focus |
| :--- | :--- | :--- |
| **1. Title, Abstract & Outline Lock** | Target journal choice, title, ~190-word Abstract, section outline, and `fig1_v3`–`fig5_v3` placement. | Multidisciplinary positioning, framing discipline, and journal format compliance. |
| **2. Complete First Draft (Main + SI)** | Full compiled PDF/LaTeX of Main Text + SI (Theorems 1–4 proofs + Run09–Run12 tables + SI v2.0 reference). | Exact numerical match vs. `03_VERIFIED_DATA_MASTER.md`, symbol consistency, and all 6 boundary disclosures. |
| **3. Pre-Submission Sign-Off & Revision Triage** | Camera-ready manuscript, cover letter, and post-review triage separating text edits (handled directly by collaborator) from any new simulations/proofs (escalated to PI as `Run13+`). | Final submission approval and clean separation of writing vs. engineering revisions. |
