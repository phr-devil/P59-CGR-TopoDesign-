"""Run01: T01 handoff consistency audit (stdlib only, exact `Fraction` parsing).

Purpose: before any T01 regression is attempted, determine whether
`theory/T01_handoff.md` actually contains the forward-model parameters
(Sections 1-2) and rational ground truths needed for zero-error alignment.
Missing items are REGISTERED as gaps and the audit status becomes `PENDING`.
This script never invents or defaults any parameter.

Exit codes: 0 = COMPLETE (all required items present and rational-parseable),
            2 = PENDING (handoff missing or incomplete), 1 = internal error.
"""

from __future__ import annotations

import datetime
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
T01_PATH = ROOT / "theory" / "T01_handoff.md"
REPORT_PATH = Path(__file__).resolve().parent / "audit_report.txt"

# Case IDs named in the Run01 directive. Only the first and last are named
# explicitly ("T01_FULL_UU 至 T01_MID_NEG_HS"); the 4 intermediate IDs are unknown.
KNOWN_CASE_IDS = ["T01_FULL_UU", "T01_MID_NEG_HS"]
EXPECTED_CASE_COUNT = 6

# Required per-case items (Run01 directive, Task 1). key -> (label, regex keywords)
REQUIRED_FORWARD_ITEMS = {
    "sensor_coords": ("Sensor coordinates", r"sensor|传感器|坐标|coord"),
    "kappa": ("Heterogeneous thresholds kappa_i", r"kappa|κ|阈值"),
    "kernel_K": ("Kernel matrix K (or exact kernel definition)", r"\bK\b|kernel|核"),
    "epsilon": ("Noise bound epsilon", r"epsilon|ε|噪声"),
    "load_bounds": ("Total load bounds [F_min, F_max]", r"F_?\{?min|F_?\{?max|载荷"),
    "tau_risk": ("Risk threshold tau_risk", r"tau|τ|风险"),
    "observation_model": ("Exact saturating observation model (how kappa enters)", r"饱和|saturat|max\(0|ReLU|clip"),
}
REQUIRED_TRUTH_ITEMS = {
    "R_star": ("Minimax force error R*_force (exact rational)", r"R\^?\*|R_?\{?force|R_star|Minimax"),
    "status": ("Decision status COLLISION / SEPARATED", r"COLLISION|SEPARATED"),
    "certificate": ("Witness pair (p1, p2) or dual/Farkas certificate", r"witness|见证|Farkas|dual|对偶|p_?1"),
}

RATIONAL_TOKEN = re.compile(r"(?<![\w.])-?\d+/\d+(?![\w.])")
DECIMAL_TOKEN = re.compile(r"(?<![\w./])-?\d+\.\d+(?![\w./])")
CASE_ID_TOKEN = re.compile(r"\bT01_[A-Z0-9_]+\b")


def _split_sections(text: str) -> dict[str, str]:
    """Split markdown by level-1/2 headings into {heading: body}."""
    sections: dict[str, str] = {}
    current = "<preamble>"
    buf: list[str] = []
    for line in text.splitlines():
        if re.match(r"^#{1,2}\s", line):
            sections[current] = "\n".join(buf)
            current = line.strip("# ").strip()
            buf = []
        else:
            buf.append(line)
    sections[current] = "\n".join(buf)
    return sections


def audit_missing_file() -> dict:
    return {
        "status": "PENDING",
        "reason": f"File not found: {T01_PATH.relative_to(ROOT)}",
        "case_ids_found": [],
        "case_ids_known_from_directive": KNOWN_CASE_IDS,
        "case_ids_unknown_count": EXPECTED_CASE_COUNT - len(KNOWN_CASE_IDS),
        "missing_forward_params_sec1_2": [label for label, _ in REQUIRED_FORWARD_ITEMS.values()],
        "missing_truth_items": [label for label, _ in REQUIRED_TRUTH_ITEMS.values()],
        "rational_algebra": {"checked_tokens": 0, "parse_failures": 0,
                             "note": "Not executable: no source document."},
    }


def audit_existing_file(text: str) -> dict:
    sections = _split_sections(text)
    sec_names = list(sections.keys())
    # Sections 1-2: headings starting with "1"/"2" or containing 一/二
    sec12_text = "\n".join(
        body for name, body in sections.items()
        if re.match(r"^(1|2)[\s.、]|^第?[一二][节、.\s]", name)
    )
    missing_forward = [label for label, pat in REQUIRED_FORWARD_ITEMS.values()
                       if not re.search(pat, sec12_text, re.IGNORECASE)]
    missing_truth = [label for label, pat in REQUIRED_TRUTH_ITEMS.values()
                     if not re.search(pat, text, re.IGNORECASE)]

    case_ids = sorted(set(CASE_ID_TOKEN.findall(text)))
    missing_known = [c for c in KNOWN_CASE_IDS if c not in case_ids]

    # Exact rational algebra: every p/q token must parse with nonzero denominator.
    tokens = RATIONAL_TOKEN.findall(text)
    failures = []
    for tok in tokens:
        try:
            Fraction(tok)
        except (ValueError, ZeroDivisionError):
            failures.append(tok)
    decimals = DECIMAL_TOKEN.findall(sec12_text)

    # Optional machine-readable block: ```json {"cases": [...]} ```
    json_cases = None
    json_errors: list[str] = []
    m = re.search(r"```json\s*(\{.*?\})\s*```", text, re.DOTALL)
    if m:
        try:
            payload = json.loads(m.group(1))
            json_cases = payload.get("cases")
            for case in json_cases or []:
                for key, val in case.items():
                    if isinstance(val, float):
                        json_errors.append(f"{case.get('id')}.{key}: float literal (lossy)")
        except json.JSONDecodeError as exc:
            json_errors.append(f"JSON block parse error: {exc}")

    complete = (not missing_forward and not missing_truth and not missing_known
                and len(case_ids) >= EXPECTED_CASE_COUNT and not failures and not json_errors)
    return {
        "status": "COMPLETE" if complete else "PENDING",
        "sections": sec_names,
        "case_ids_found": case_ids,
        "case_ids_missing_known": missing_known,
        "missing_forward_params_sec1_2": missing_forward,
        "missing_truth_items": missing_truth,
        "rational_algebra": {
            "checked_tokens": len(tokens),
            "parse_failures": len(failures),
            "failed_tokens": failures,
            "decimal_literals_in_sec1_2": decimals,
        },
        "json_block_cases": None if json_cases is None else len(json_cases),
        "json_block_errors": json_errors,
        "note": ("Keyword presence audit only; exact numeric regression requires "
                 "machine-readable parameters in Sections 1-2."),
    }


def main() -> int:
    now = datetime.datetime.now().isoformat(timespec="seconds")
    if T01_PATH.exists():
        result = audit_existing_file(T01_PATH.read_text(encoding="utf-8"))
    else:
        result = audit_missing_file()

    theory_listing = sorted(p.name for p in (ROOT / "theory").iterdir())
    t02_present = (ROOT / "theory" / "T02_handoff.md").exists()

    lines = [
        "=" * 72,
        "P59 Run01 — T01 Handoff Consistency Audit",
        f"Timestamp: {now}",
        "=" * 72,
        f"theory/ contents          : {theory_listing}",
        f"theory/T01_handoff.md     : {'PRESENT' if T01_PATH.exists() else 'MISSING'}",
        f"theory/T02_handoff.md     : {'PRESENT' if t02_present else 'MISSING'}",
        "",
        f"AUDIT STATUS              : {result['status']}",
    ]
    if "reason" in result:
        lines.append(f"Reason                    : {result['reason']}")
    lines.append(f"Case IDs found            : {result['case_ids_found']}")
    if "case_ids_known_from_directive" in result:
        lines.append(f"Case IDs named in directive: {result['case_ids_known_from_directive']} "
                     f"(+{result['case_ids_unknown_count']} unnamed)")
    lines.append("")
    lines.append("Missing forward parameters (Sections 1-2):")
    for item in result["missing_forward_params_sec1_2"] or ["(none)"]:
        lines.append(f"  - {item}")
    lines.append("Missing ground-truth items:")
    for item in result["missing_truth_items"] or ["(none)"]:
        lines.append(f"  - {item}")
    lines.append("")
    lines.append(f"Rational algebra check    : {json.dumps(result['rational_algebra'], ensure_ascii=False)}")
    lines.append("")
    lines.append("Policy: no parameter is inferred or defaulted. T01 regression stays PENDING")
    lines.append("until the handoff supplies every item above in exact rational form.")
    lines.append("=" * 72)

    report = "\n".join(lines) + "\n"
    REPORT_PATH.write_text(report, encoding="utf-8")
    print(report)
    print(f"Saved report to: {REPORT_PATH}")
    return 0 if result["status"] == "COMPLETE" else 2


if __name__ == "__main__":
    sys.exit(main())
