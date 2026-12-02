"""Old terminology stays out of the live files (terminology rename, 2026-12-01).

The thesis laws are LQ, LQ_eff and CC (formerly B2, B3 and h405), and the two
stages are calibration and production (formerly Tier 0 and Tier 2). An old name
survives only inside a historical name (a document at a tag, a stored run
directory, a script of an earlier era) or in the record of the rename itself.

Goal numbers of ``THESIS_FINAL_GOALS.md`` (tag thesis-final; g6, g13, ...) are gone from
live names too (goal-number rename, 2026-12-01). They survive only in a citation
that names that document at its tag, and in the provenance strings of
``data/reference/`` (stored with the data).

The work items of historical plans (Slice L, Phase B, T6, C5.3, §I.10,
Addendum C, ...) are gone from comments as well (plan-id rename, 2026-12-01),
except in a citation that names its document at the tag.

"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

from i2_helium_md import presets

ROOT = Path(__file__).resolve().parents[1]
SELF = "tests/test_terminology.py"

#: An old name between non-alphanumerics; "_" separates, so the "B2" in a
#: historical run name such as ``..._g11m21B2`` never matches.
OLD_NAME = re.compile(
    r"(?<![A-Za-z0-9])(B2|B3|b2|b3|h405|H405|tier0|tier1a|tier1|tier2|tier3"
    r"|TIER0|TIER1A|TIER2|TIER3)(?![A-Za-z0-9])|\bTier[- ]?(0|1a|1|2|3)\b")

#: A goal number (G1-G13, optionally .k); "g11m21" and "g412" inside historical
#: run and directory names never match.
GOAL = re.compile(r"(?<![A-Za-z0-9])[Gg](1[0-3]|[1-9])(\.[0-9]+)?(?![A-Za-z0-9])")

#: A work-item id of a historical plan: slice, phase, plan step, cleanup item,
#: plan section or addendum; design decision (D2), findings entry (I77, §4j),
#: lettered plan section (§3.5b), open question (OQ-J), wave, plan item (H.3b,
#: F3, SI.11, V0-2). RQn is not one: it names the live register of
#: docs/limits_and_open_questions.md.
PLAN_ID = re.compile(r"\bSlices?\b|\bPhase[- ][A-F]\b|\bT[1-9]\b|\bC[56]\.[0-9]\b"
                     r"|§I\.[0-9]+|\bAddendum [A-I]\b"
                     r"|\bD[1-9]\b|\bS2-D[0-9]+|\bWave[- ][0-9]+|§[0-9]+(?:\.[0-9]+)*[a-z]+\b"
                     r"|\bOQ-[A-Z][0-9]*\b|\bH\.[0-9]+[a-z]?\b|\bF[1-9]\b|\bI[0-9]{2}\b"
                     r"|\bSI\.[0-9]+|\bV0-[0-9]\b")

#: Whole tokens that are historical names and keep the old wording.
HISTORICAL = re.compile(
    r"TIER0_FINDINGS|TIER0_COMPARISON_spec|TIER1A_[A-Z_]+|TIER2_[A-Za-z0-9_]+"
    r"|drag_migration_log_tier[0-9a-z]+|gen_tier2_[A-Za-z0-9_]+"
    r"|test_tier0_drag_comparison|[0-9]+A_drag_tier[0-9a-z]+_N[0-9]+\w*|\w*_tier1a_\w*")

#: Lines that record the rename or point at a stored run made before it:
#: (file, text the line contains).
RECORD = (
    ("docs/calibration.md", "(B2 → LQ, B3 → LQ_eff, h405 → CC; the"),
    ("docs/calibration.md", "stages Tier 0 → calibration, Tier 2 → production)"),
    ("scripts/common/method_b_ridge.py", "made under its old name B2"),
    ("scripts/common/method_b_ridge.py", "renamed B2 -> LQ on 2026-12-01"),
    ("scripts/common/method_b_ridge.py", 'BOUND_RUN_LABELS = {"LQ": "B2"}'),
    ("data/reference/drag/LQ_eff/fit_parameters.json", "gen_tier2_detfix_postpickup.py B3_A"),
    ("docs/limits_and_open_questions.md", "deleted `g5_postpickup_chord.csv`"),
)


def live_files() -> list[str]:
    out = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, check=True,
                         capture_output=True, text=True).stdout
    return [f for f in out.split("\0")
            if f and f != SELF]


def token_at(line: str, start: int, end: int) -> str:
    """The identifier-like token (letters, digits, ``_``) around ``line[start:end]``."""
    while start > 0 and (line[start - 1].isalnum() or line[start - 1] == "_"):
        start -= 1
    while end < len(line) and (line[end].isalnum() or line[end] == "_"):
        end += 1
    return line[start:end]


def old_names(path: str, text: str) -> list[str]:
    """``path:line: token`` for every old name that is neither historical nor a record."""
    found = []
    for n, line in enumerate(text.splitlines(), 1):
        if any(path == f and part in line for f, part in RECORD):
            continue
        for m in OLD_NAME.finditer(line):
            token = token_at(line, m.start(), m.end())
            if not HISTORICAL.fullmatch(token):
                found.append(f"{path}:{n}: {token or m.group(0)}")
        if "tag thesis-final" in line or path.startswith("data/reference/"):
            continue                       # named citation at the tag; stored provenance
        found += [f"{path}:{n}: {m.group(0)}" for m in GOAL.finditer(line)]
        found += [f"{path}:{n}: {m.group(0)}" for m in PLAN_ID.finditer(line)]
    return found


def test_no_old_terminology_in_live_files():
    found = []
    for path in live_files():
        try:
            text = (ROOT / path).read_text(encoding="utf-8")
        except (UnicodeDecodeError, FileNotFoundError):    # images; staged deletions
            continue
        found += old_names(path, text)
    assert found == []


#: An old name of the smoothed TDDFT speed trace (now ``<case>_smoothed_speed.csv``).
OLD_TRACE = re.compile(r"cleaned_data(?:_long)?\.csv|velocity_smoothed")
#: The stored drag bundles that name the old trace in ``reference_file``, and the
#: line of docs/reference_data.md that records the rename.
OLD_TRACE_RECORDS = (
    "data/reference/drag/CC/fit_parameters.json",
    "data/reference/drag/LQ/fit_parameters.json",
    "data/reference/drag/LQ/fit_summary.json",
    "data/reference/drag/LQ_eff/fit_parameters.json",
)
OLD_TRACE_DOC_LINE = ("docs/reference_data.md", "Earlier names: the trace was")


def old_trace_names(path: str, text: str) -> list[str]:
    """``path:line: name`` for every old trace name outside the records."""
    if path in OLD_TRACE_RECORDS:
        return []
    return [f"{path}:{n}: {m.group(0)}" for n, line in enumerate(text.splitlines(), 1)
            if not (path == OLD_TRACE_DOC_LINE[0] and OLD_TRACE_DOC_LINE[1] in line)
            for m in OLD_TRACE.finditer(line)]


def test_old_trace_names_only_in_the_records():
    found = []
    for path in live_files():
        try:
            text = (ROOT / path).read_text(encoding="utf-8")
        except (UnicodeDecodeError, FileNotFoundError):
            continue
        found += old_trace_names(path, text)
    assert found == []


def test_the_trace_check_finds_old_names_and_spares_records():
    text = 'ref = "TDDFT/9A/cleaned_data_long.csv"\nshort = cleaned_data.csv\n'
    assert old_trace_names("x.py", text) == ["x.py:1: cleaned_data_long.csv",
                                             "x.py:2: cleaned_data.csv"]
    assert old_trace_names(OLD_TRACE_RECORDS[0], text) == []
    for path in OLD_TRACE_RECORDS:
        assert OLD_TRACE.search((ROOT / path).read_text(encoding="utf-8")), path
    doc = (ROOT / OLD_TRACE_DOC_LINE[0]).read_text(encoding="utf-8")
    assert OLD_TRACE_DOC_LINE[1] in doc


def test_every_record_line_still_exists():
    """A record no line needs any more is stale and goes."""
    for path, part in RECORD:
        assert part in (ROOT / path).read_text(encoding="utf-8"), (path, part)


def test_the_presets_carry_the_thesis_names():
    assert list(presets.THESIS_PRESETS) == ["LQ", "LQ_eff", "CC"]
    assert presets.THESIS_PRESETS["LQ"] is presets.drag_LQ
    assert presets.THESIS_PRESETS["LQ_eff"] is presets.drag_LQ_eff
    assert presets.THESIS_PRESETS["CC"] is presets.drag_CC


def test_the_check_finds_old_names_and_spares_historical_ones():
    text = ("law B2 and the Tier-0 ridge\n"
            "TIER0_FINDINGS, 9A_drag_tier0_N50, 9A_x_N50_tier1a_fixed\n"
            "run ..._g11m21B2 and h405pp35 stay\n")
    assert old_names("x.txt", text) == ["x.txt:1: B2", "x.txt:1: Tier-0"]


def test_the_check_finds_goal_numbers_and_spares_named_citations():
    text = ("the g13 pages (G11.2)\n"
            "THESIS_FINAL_GOALS.md G8 (tag thesis-final)\n"
            "run ..._g11m21c1p600, g412_ridge/c1p600.json\n")
    assert old_names("x.txt", text) == ["x.txt:1: g13", "x.txt:1: G11.2"]
    assert old_names("data/reference/x.json", '"goal": "G4.11"') == []


def test_the_check_finds_plan_ids_and_spares_named_citations():
    text = ("the Slice-G driver (Phase B, T6, C5.3, §I.10)\n"
            "PLAN.md §I.11 Addendum C (tag thesis-final)\n")
    assert old_names("x.txt", text) == ["x.txt:1: Slice", "x.txt:1: Phase B", "x.txt:1: T6",
                                        "x.txt:1: C5.3", "x.txt:1: §I.10"]


def test_the_check_finds_decision_and_findings_ids_and_spares_live_names():
    text = ("the D2 ledger (findings §4j, I77; plan §3.5b; OQ-J, H.3b, F3, Wave-7, V0-2)\n"
            "the RQ8 register, the E2 relaxation stage, D_0(n), docs/physics.md §5\n")
    assert old_names("x.txt", text) == [
        "x.txt:1: D2", "x.txt:1: §4j", "x.txt:1: I77", "x.txt:1: §3.5b", "x.txt:1: OQ-J",
        "x.txt:1: H.3b", "x.txt:1: F3", "x.txt:1: Wave-7", "x.txt:1: V0-2"]
