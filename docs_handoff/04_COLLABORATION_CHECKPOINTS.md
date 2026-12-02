# Collaboration Governance: Full Writing Autonomy & Three-Checkpoint Sign-Off (P59 v2.0)

This protocol enables the manuscript-writing collaborator (and their AI assistant) to execute end-to-end drafting without repeated interruptions to the project lead (PI), while safeguarding scientific accuracy, mathematical rigor, and journal positioning at exactly **three mandatory checkpoints**.

---

## 1. Collaborator Full Autonomy (No PI Approval Needed)

Within the frozen data (`03_VERIFIED_DATA_MASTER.md`) and theoretical contracts (`02_THEORY_AND_BOUNDARIES.md`), the collaborator has full authority to decide and iterate on:

- **Prose & Narrative Flow**: Paragraph transitions, active-voice phrasing, section length balancing, and figure caption wording (following the style rules in `00_AI_WRITING_PROMPT.md`).
- **Literature Review & Citations**: Selecting, organizing, and citing prior works in tactile e-skins, human mechanoreceptor physiology (Merkel SA1 / Meissner RA1), optimal experimental design (Fisher/CRLB), and compressed/saturated sensing.
- **LaTeX Formatting & Packaging**: Journal template selection (*Science Advances*, *PNAS*, or *Nature Communications*), table layout, equation numbering, and Supplementary Information formatting.
- **Minor Visual Polish (Non-Data)**: Adjusting figure placement (`[t]`, `[htbp]`), panel callout formatting, or adding schematic conceptual diagrams that do not alter any frozen data or existing figures `fig1`–`fig5`.
- **Self-Verification**: Running `python verify_all.py` at any time to confirm all 8 exact rational suites and 28 SHA-256 checksums remain intact.

---

## 2. Strict Red Lines (Never Cross Without PI Escalation)

1. **No Data or Asset Tampering**: Never modify any of the 28 frozen files listed in `artifacts/FREEZE_MANIFEST.json`, and never alter, interpolate, or invent any quantitative metric not present in `03_VERIFIED_DATA_MASTER.md`.
2. **No Scope Overclaiming**: Never claim physical hardware fabrication, human-subject trials, viscoelastic/dynamic slip validation, or universality beyond the documented continuum-elasticity and rational-kernel models.
3. **No Omission of Honest Trade-Offs**: Never delete the 5 mandatory negative/boundary findings listed in `02_THEORY_AND_BOUNDARIES.md` (Section 3).

---

## 3. The Three Mandatory PI Checkpoints

Submit materials to the PI **only** at these three gates:

| Checkpoint | Deliverable Submitted to PI | PI Audit Focus (Pass Criteria) | Expected Turnaround |
| :--- | :--- | :--- | :--- |
| **Checkpoint 1: Title, Abstract & Outline Lock** | Final target journal choice, candidate title, ~190-word Abstract, and section-by-section outline with figure placement. | Confirms multidisciplinary framing, 4-storyline coherence, and alignment with journal word/figure limits before full drafting begins. | 1 short review pass |
| **Checkpoint 2: Complete First Draft (Main Text + SI)** | Full compiled PDF/LaTeX draft of Main Text + Supplementary Information (including Proofs of Theorems 1–5 and all tables/captions). | Audits mathematical notation consistency, exact numerical match against `03_VERIFIED_DATA_MASTER.md`, preservation of all 5 physical boundaries, and zero overclaiming. | 1 thorough review pass |
| **Checkpoint 3: Pre-Submission Final Sign-Off & Revision Triage** | Camera-ready manuscript, cover letter, and (post-review) reviewer comment triage matrix separating **writing/clarification revisions** (handled directly by collaborator) from **new numerical/theory requests** (routed back to PI/engineering). | Final submission approval; during peer review, ensures any new simulation or theorem requests are cleanly scoped before modifying the frozen v2.0 codebase. | Final sign-off |

---

## 4. Quick Escalation Rule

If a journal reviewer or co-author requests a **new simulation, new baseline, or new theorem** not covered by `Run01`–`Run08`, **do not improvise approximations in prose**. Log the exact requirement and escalate to the PI so a new verified run (`Run09+`) can be executed and audited under the same zero-dependency `fractions.Fraction` standard.
