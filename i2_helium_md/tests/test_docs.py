"""The kept documentation is true and checkable (handover P6).

Every kept doc is checked for:

- relative links that resolve;
- code spans that name a repo path, an ``i2_helium_md`` symbol or a
  ``SimConfig`` field that exists;
- ``sh`` command blocks that run unchanged in PowerShell and bash;
- no retired option described as live.

``docs/calibration.md`` explains the historical bundle ids, and its score
table equals the committed CSV. Any ``*.md`` named in a tracked file exists,
or the line names the git tag that holds it.

While P6 is in progress, a case over a doc not yet written, or over a doc
not yet updated, is a strict xfail: it must fail until its task fixes it, and
then the task removes it from the set.
"""

from __future__ import annotations

import csv
import dataclasses
import importlib
import re
import subprocess
from functools import cache
from pathlib import Path, PurePosixPath
from urllib.parse import unquote

import pytest

from i2_helium_md.config import HISTORICAL_DRAG_BUNDLE_IDS, SimConfig

ROOT = Path(__file__).resolve().parents[1]

#: The documents a successor reads: the seven of spec §7, the project
#: overview (restored after P6 Task 10), the module walkthroughs (P6 E4), the
#: figure table and the reference-data READMEs.
KEPT_DOCS: tuple[str, ...] = (
    "README.md",
    "PROJECT_OVERVIEW.md",
    "CLAUDE.md",
    "docs/physics.md",
    "docs/config_and_presets.md",
    "docs/calibration.md",
    "docs/reproduce.md",
    "docs/custom_run.md",
    "docs/limits_and_open_questions.md",
    "docs/reference_data.md",
    "docs/physics/How the potentials work.md",
    "docs/physics/baoab.md",
    "docs/physics/collisions_module.md",
    "docs/physics/constants_module.md",
    "docs/physics/drag_module.md",
    "docs/physics/interactions_module.md",
    "docs/physics/leapfrog_module.md",
    "docs/physics/physics_background.md",
    "docs/physics/coulomb_closure_module.md",
    "docs/physics/dissociation_ladder_module.md",
    "docs/physics/evaporation_module.md",
    "docs/physics/helium_density_module.md",
    "docs/physics/internal_energy_budget_module.md",
    "docs/physics/mass_jump_module.md",
    "docs/physics/pickup_module.md",
    "docs/physics/shell_schedule_module.md",
    "docs/physics/solvation_cooling_module.md",
    "docs/simulation/battery_module.md",
    "docs/simulation/checkpoint_module.md",
    "docs/simulation/detection_stage_module.md",
    "docs/simulation/initial_state_module.md",
    "docs/simulation/ion_initial_state_module.md",
    "docs/simulation/ion_module.md",
    "docs/simulation/ion_propagation_step_module.md",
    "docs/simulation/neutral_module.md",
    "docs/simulation/propagation_step_module.md",
    "docs/simulation/run_directory_module.md",
    "docs/simulation/stage1_events_module.md",
    "docs/sampling/droplet_sizes_module.md",
    "docs/sampling/orientations_module.md",
    "docs/sampling/radial_positions_module.md",
    "docs/postprocess/README.md",
    "scripts/README.md",
    "scripts/post_processing/README.md",
    "data/figures/README.md",
    "data/reference/ihe_ked/COLUMNS.md",
    "data/reference/ihe_ked/README.md",
    "data/reference/paper_cov/README.md",
    "data/reference/paper_v2/README.md",
    "data/reference/paper_v3/README.md",
    "data/reference/paper_v4/README.md",
    "data/reference/vmi_summary/README.md",
)

#: Written in Tasks 2-6; each task removes its file.
NOT_YET_WRITTEN: frozenset[str] = frozenset()

#: ``test::doc`` cases that fail on the current CLAUDE.md; Task 6 rewrites it
#: and empties the set.
STALE_UNTIL_TASK_6: frozenset[str] = frozenset()

#: ``test::doc`` cases that fail on a module walkthrough not yet checked
#: against the code at HEAD; Task 7 empties the set.
STALE_UNTIL_TASK_7: frozenset[str] = frozenset()

#: Sections that list retired options on purpose: (doc, heading text).
RETIRED_OPTIONS_LISTED_IN = (("README.md", "History"), ("docs/physics.md", "Removed options"))
#: Git tags that hold the deleted documents (P6 E1, E2).
HISTORY_TAGS = ("thesis-final", "pre-docs-cleanup")
#: Paths a code span may name although no tracked file backs them: run
#: directories and regenerated figures are git-ignored outputs of the scripts;
#: the MATLAB source is outside the repo (spec D5).
UNTRACKED_PREFIXES = ("data/runs/", "data/figures_regenerated/", "legacy_matlab_repository/")
SCORES_CSV = "data/tables/decoupled_release_scores.csv"
SCORE_COLUMNS = ("n1_solv", "w1_solv", "KE1_mean", "chi2_med", "S")
SCORE_LAWS = ("LQ", "LQ_eff", "CC")


# --- the repository ---------------------------------------------------------

@cache
def repo_files() -> frozenset[str]:
    """Tracked and untracked-but-not-ignored files under ``ROOT``, as posix paths."""
    out = subprocess.run(["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
                         cwd=ROOT, check=True, capture_output=True).stdout.decode("utf-8")
    return frozenset(p for p in out.split("\0") if p and (ROOT / p).is_file())


@cache
def repo_dirs() -> frozenset[str]:
    return frozenset(str(parent) for f in repo_files() for parent in PurePosixPath(f).parents
                     if str(parent) != ".")


def in_repo(path: str) -> bool:
    path = path.rstrip("/")
    return path in repo_files() or path in repo_dirs()


# --- Markdown ---------------------------------------------------------------

FENCE = re.compile(r"^\s*(```+|~~~+)\s*([\w+-]*)")
HEADING = re.compile(r"^(#{1,6})\s+(.*?)\s*#*\s*$")
SPAN = re.compile(r"(`+)(.+?)\1")
LINK = re.compile(r"\[[^\]]*\]\(\s*(<[^>]+>|[^)]+?)\s*\)")


@dataclasses.dataclass(frozen=True)
class Doc:
    """One parsed Markdown file. Line numbers are 1-based."""

    path: str
    prose: tuple[tuple[int, str], ...]            # lines outside fenced blocks
    blocks: tuple[tuple[str, tuple[tuple[int, str], ...]], ...]   # (language, lines)

    def spans(self):
        """(line number, inline code span) outside fenced blocks."""
        return [(n, m[2].strip()) for n, line in self.prose for m in SPAN.finditer(line)]

    def headings(self):
        return [(n, len(m[1]), m[2]) for n, line in self.prose if (m := HEADING.match(line))]

    def section_lines(self, title: str) -> set[int]:
        """Line numbers under every heading that contains ``title``, up to the next
        heading of the same or a higher level."""
        heads = self.headings()
        last = max((n for n, _ in self.prose), default=0) + 1
        out = set()
        for i, (start, level, text) in enumerate(heads):
            if title in text:
                end = next((n for n, lv, _ in heads[i + 1:] if lv <= level), last)
                out |= set(range(start, end))
        return out


def parse_text(text: str, path: str) -> Doc:
    """Split Markdown ``text`` into prose and fenced blocks."""
    prose, blocks, fence, lang, body = [], [], None, "", []
    for n, line in enumerate(text.splitlines(), 1):
        m = FENCE.match(line)
        if fence is None and m:
            fence, lang, body = m[1], m[2].lower(), []
        elif fence is not None and line.strip() == fence:
            blocks.append((lang, tuple(body)))
            fence = None
        elif fence is not None:
            body.append((n, line))
        else:
            prose.append((n, line))
    return Doc(path, tuple(prose), tuple(blocks))


def parse(path: str) -> Doc:
    """A kept doc, parsed. A missing file raises."""
    return parse_text((ROOT / path).read_text(encoding="utf-8"), path)


def cases(test: str, paths=KEPT_DOCS):
    """``paths`` as pytest params, each with its strict xfail while P6 is in progress."""
    out = []
    for path in paths:
        if path in NOT_YET_WRITTEN:
            reason = "written in P6 Tasks 2-6"
        elif f"{test}::{path}" in STALE_UNTIL_TASK_6:
            reason = "CLAUDE.md is rewritten in P6 Task 6"
        elif f"{test}::{path}" in STALE_UNTIL_TASK_7:
            reason = "walkthrough is updated in P6 Task 7"
        else:
            reason = None
        marks = [pytest.mark.xfail(strict=True, reason=reason)] if reason else []
        out.append(pytest.param(path, marks=marks, id=path))
    return out


def xfail_unless_written(path: str):
    return pytest.mark.xfail(path in NOT_YET_WRITTEN, strict=True, reason="written in P6 Task 3")


# --- the checks (each returns the problems it finds) ------------------------

def normalized(base: PurePosixPath, target: str) -> str | None:
    """``base / target`` with ``.`` and ``..`` folded; None if it leaves ``ROOT``."""
    parts = []
    for part in (base / target).parts:
        if part == "..":
            if not parts:
                return None
            parts.pop()
        elif part != ".":
            parts.append(part)
    return "/".join(parts)


def link_problems(doc: Doc) -> list[str]:
    here = PurePosixPath(doc.path).parent
    found = []
    for n, line in doc.prose:
        for m in LINK.finditer(SPAN.sub("", line)):
            target = m[1].strip("<>")
            if re.match(r"^[a-z][a-z0-9+.-]*:", target, re.I) or target.startswith("#"):
                continue
            target = re.sub(r"\s+\"[^\"]*\"$", "", target)       # a link title
            path = normalized(here, unquote(target.split("#", 1)[0]))
            if path is None or not in_repo(path):
                found.append(f"{doc.path}:{n}: link target {m[1]!r} does not exist")
    return found


PATH_LIKE = re.compile(r"^[^*{}<>$|\[\]()=,;'\"…]+(?:/|\.[A-Za-z][A-Za-z0-9]{0,5})$")


def path_of_span(span: str) -> str | None:
    """The repo path a code span names, or None if it does not look like one."""
    span = re.sub(r"::[\w\[\]-]+$", "", span)            # pytest node id
    span = re.sub(r":\d+(?:-\d+)?$", "", span)           # file:line
    if "/" not in span or "://" in span or "\\" in span or not PATH_LIKE.match(span):
        return None
    if span.startswith(("~", "/")) or re.match(r"^[A-Za-z]:", span):
        return None                                      # outside the repo
    return span.removeprefix("./")


def span_resolutions(doc_path: str, path: str) -> set[str]:
    """Where a path span may point: relative to the doc's folder, any folder
    above it (``ROOT`` included) or the package (``physics/drag.py``); a
    leading ``…/i2_helium_md/`` is the project root."""
    bases = (*PurePosixPath(doc_path).parents, PurePosixPath("i2_helium_md"))
    out = {normalized(base, path) for base in bases}
    if "i2_helium_md/" in path:
        out.add(normalized(PurePosixPath("."), path.split("i2_helium_md/", 1)[1]))
    return out - {None}


def span_path_problems(doc: Doc) -> list[str]:
    """Path spans that name no repo file or folder. Exempt: git-ignored outputs
    (:data:`UNTRACKED_PREFIXES`), a span on a line that names the history tag
    holding the path (P6 E1), and ``<…>/`` paths, which name a place outside
    the repo."""
    lines = dict(doc.prose)
    found = []
    for n, span in doc.spans():
        path = path_of_span(span)
        if path is None or any(tag in lines[n] for tag in HISTORY_TAGS):
            continue
        candidates = span_resolutions(doc.path, path)
        if any((c + "/").startswith(UNTRACKED_PREFIXES) for c in candidates):
            continue
        if not any(in_repo(c) for c in candidates):
            found.append(f"{doc.path}:{n}: path `{span}` does not exist")
    return found


DOTTED = re.compile(r"^i2_helium_md(?:\.\w+)+(?:\(\))?$")
FIELD = re.compile(r"^SimConfig\.(\w+)(?:\(\))?$")
SIM_FIELDS = frozenset(f.name for f in dataclasses.fields(SimConfig))


def resolves(dotted: str) -> bool:
    """``dotted`` names an importable module, or an attribute chain of one."""
    parts = dotted.removesuffix("()").split(".")
    for i in range(len(parts), 0, -1):
        try:
            obj = importlib.import_module(".".join(parts[:i]))
        except ModuleNotFoundError:
            continue
        for name in parts[i:]:
            if not hasattr(obj, name):
                return False
            obj = getattr(obj, name)
        return True
    return False


def symbol_problems(doc: Doc) -> list[str]:
    found = []
    for n, span in doc.spans():
        if DOTTED.match(span) and not resolves(span):
            found.append(f"{doc.path}:{n}: `{span}` does not resolve")
        elif (m := FIELD.match(span)) and m[1] not in SIM_FIELDS and not hasattr(SimConfig, m[1]):
            found.append(f"{doc.path}:{n}: `{span}` is not a SimConfig field")
    return found


COMMAND_STARTS = ("python ", "pip ", "git ")
NOT_PORTABLE = re.compile(r"&&|\bexport\b|\$\w|\$\{|\$\(|%\w+%|\\")


def command_problems(doc: Doc) -> list[str]:
    """Every line of an ``sh`` block is one portable command (comments and blank
    lines run in both shells, so they are allowed)."""
    found = []
    for lang, body in doc.blocks:
        if lang != "sh":
            continue
        for n, line in body:
            text = line.strip()
            if not text or text.startswith("#"):
                continue
            if not text.startswith(COMMAND_STARTS):
                found.append(f"{doc.path}:{n}: {text!r} does not start with python, pip or git")
            if NOT_PORTABLE.search(text):
                found.append(f"{doc.path}:{n}: {text!r} does not run in both PowerShell and bash")
    return found


#: The options handover P5 removed: its retired fields and values, frozen when P7
#: deleted the migration tables (``config.migration`` at tag ``pre-docs-cleanup``).
RETIRED_NAMES = frozenset({
    "additional_droplet_charges", "allow_gate_onset_override", "anchor_mode",
    "anchor_n_final", "anchored_discrete", "birth_position_law", "capped_linear_quadratic",
    "ce_channel_mode", "ce_channel_sigma_eV", "ce_channel_weights", "ce_fraction_f",
    "ce_internal_energy_partition_fractions", "ce_q3_partner_mask", "ce_single_ker_eV",
    "custom_DFT_start", "drag_low_v_floor", "drag_state_coupling", "droplet_prior_delta",
    "droplet_prior_mean_N", "droplet_size_prior", "droplet_size_sampler_mode",
    "effusive_dynamics", "exit_strip_carry_eV", "exit_strip_exponent", "exit_strip_mode",
    "exit_strip_protect_j0", "exit_strip_v_ref", "exit_strip_width_rungs",
    "gate_onset_override_eV", "hard_sphere_collision_mode", "he_capture_velocity",
    "helium_density_profile", "highly_charged_iodine", "initial_position_margin_angstrom",
    "ladder_electronic_picture", "noise_calibration", "noise_form", "noise_geometry",
    "noise_low_v_behavior", "pickup_occupancy_cap", "pickup_rate_form", "power_law",
    "pure_linear", "relaxation_dissipation", "relaxation_dt_ps", "relaxation_forces",
    "relaxation_stage_enabled", "relaxation_time_ps", "scattering_probability",
    "single_charge_ionization_allowed", "state_coupling_R_core_angstrom",
    "state_coupling_rho_shell_per_A3", "t_star_ps", "threshold",
    "validation_histogram_metric",
})


def retired_problems(doc: Doc) -> list[str]:
    allowed = set()
    for path, title in RETIRED_OPTIONS_LISTED_IN:
        if path == doc.path:
            allowed |= doc.section_lines(title)
    return [f"{doc.path}:{n}: `{span}` is a retired option" for n, span in doc.spans()
            if span in RETIRED_NAMES and n not in allowed]


#: This file names made-up docs in its self-tests; the scan skips it.
SELF = "tests/test_docs.py"
#: Made-up file names that tests create in temporary projects; not docs.
FIXTURE_FILES = frozenset({"notes.md"})
#: Notes outside the repo and every tag: the MATLAB source folder of the
#: ``data/reference/ihe_ked`` export holds ``POWER_COMPARISON.md``.
EXTERNAL_DOCS = frozenset({"POWER_COMPARISON.md"})
#: The P6 plan and the handover spec are records of the deletion itself and
#: cite the deleted docs throughout; P7 removes them (P6 E3), and this entry.
HANDOVER_RECORDS = frozenset({"docs/superpowers/plans/2026-11-26-handover-p6.md",
                              "docs/superpowers/specs/2026-11-25-handover-cleanup-design.md"})
MD_NAME = re.compile(r"(?<![\w.-])[\w.-]+\.md(?!\w)")


def missing_doc_problems() -> list[str]:
    """Each ``*.md`` named in a tracked ``.py`` / ``.md`` file is a tracked file
    (matched by its basename, or the end of one with spaces in it), or the line
    names the tag that holds it (P6 E1)."""
    names = {PurePosixPath(f).name for f in repo_files() if f.endswith(".md")}
    def known(token):
        return (token in names or token in FIXTURE_FILES | EXTERNAL_DOCS
                or any(name.endswith(" " + token) for name in names))
    found = []
    for path in sorted(f for f in repo_files() if f.endswith((".py", ".md"))
                       and f != SELF and f not in HANDOVER_RECORDS):
        for n, line in enumerate((ROOT / path).read_text(encoding="utf-8").splitlines(), 1):
            line = unquote(line)
            if any(tag in line for tag in HISTORY_TAGS):
                continue
            found += [f"{path}:{n}: {token} does not exist" for token in MD_NAME.findall(line)
                      if not known(token)]
    return found


def table_under(doc: Doc, heading: str) -> list[list[str]]:
    """The first Markdown table under ``heading``: header row first, separator dropped."""
    lines = doc.section_lines(heading)
    rows = [line for n, line in doc.prose if n in lines and line.lstrip().startswith("|")]
    cells = [[c.strip().strip("`*").strip() for c in r.strip().strip("|").split("|")] for r in rows]
    return [r for r in cells if not all(re.fullmatch(r":?-{3,}:?", c) for c in r)]


def score_problems(doc: Doc) -> list[str]:
    with open(ROOT / SCORES_CSV, newline="", encoding="utf-8") as fh:
        stored = {r["label"]: r for r in csv.DictReader(fh)}
    table = table_under(doc, "Scores")
    if not table:
        return [f"{doc.path}: no table under '## Scores'"]
    header, body = table[0], {row[0]: row for row in table[1:]}
    found = [f"{doc.path}: Scores has no column {c}" for c in SCORE_COLUMNS if c not in header]
    found += [f"{doc.path}: Scores has no row {law}" for law in SCORE_LAWS if law not in body]
    for law in SCORE_LAWS:
        for j, column in enumerate(header):
            if law not in body or column not in stored[law] or j == 0:
                continue
            cell = body[law][j]
            decimals = len(cell.partition(".")[2])
            expected = f"{float(stored[law][column]):.{decimals}f}"
            if cell != expected:
                found.append(f"{doc.path}: Scores {law} {column} = {cell}, CSV gives {expected}")
    return found


# --- tests ------------------------------------------------------------------

@pytest.mark.parametrize("path", cases("test_kept_doc_exists"))
def test_kept_doc_exists(path):
    assert path in repo_files()


@pytest.mark.parametrize("path", cases("test_relative_links_resolve"))
def test_relative_links_resolve(path):
    assert link_problems(parse(path)) == []


@pytest.mark.parametrize("path", cases("test_code_span_paths_exist"))
def test_code_span_paths_exist(path):
    assert span_path_problems(parse(path)) == []


@pytest.mark.parametrize("path", cases("test_dotted_symbols_import"))
def test_dotted_symbols_import(path):
    assert symbol_problems(parse(path)) == []


@pytest.mark.parametrize("path", cases("test_commands_are_portable"))
def test_commands_are_portable(path):
    assert command_problems(parse(path)) == []


@pytest.mark.parametrize("path", cases("test_no_retired_option_is_described_as_live"))
def test_no_retired_option_is_described_as_live(path):
    assert retired_problems(parse(path)) == []


@xfail_unless_written("docs/calibration.md")
def test_historical_bundle_ids_are_explained():
    """Stored cfg.json files and run directories carry the old ids; the doc
    names each next to its current id on one line."""
    doc = parse("docs/calibration.md")
    for current, historical in HISTORICAL_DRAG_BUNDLE_IDS.items():
        assert any(f"`{current}`" in line and f"`{historical}`" in line for _, line in doc.prose), \
            f"docs/calibration.md does not name `{historical}` with `{current}`"


@xfail_unless_written("docs/calibration.md")
def test_score_table_matches_the_csv():
    assert score_problems(parse("docs/calibration.md")) == []


def test_no_reference_to_a_missing_doc():
    assert missing_doc_problems() == []


def test_every_reference_readme_is_kept():
    """A README or column sheet added under data/reference is checked too."""
    sheets = {f for f in repo_files() if f.startswith("data/reference/")
              and PurePosixPath(f).name in ("README.md", "COLUMNS.md")}
    assert sheets <= set(KEPT_DOCS)


def test_the_xfail_sets_name_kept_docs():
    stale = [case.split("::") for case in STALE_UNTIL_TASK_6 | STALE_UNTIL_TASK_7]
    assert all(test in globals() for test, _ in stale)
    assert NOT_YET_WRITTEN | {doc for _, doc in stale} <= set(KEPT_DOCS)
    assert all(case.split("::")[1] == "CLAUDE.md" for case in STALE_UNTIL_TASK_6)


# --- the checks catch what they should --------------------------------------

def doc_of(text: str, path: str = "docs/x.md") -> Doc:
    return parse_text(text, path)


def test_links_are_resolved_relative_to_the_doc():
    doc = doc_of("[a](physics/baoab.md#x) [b](<physics/How the potentials work.md>) "
                 "[c](physics/How%20the%20potentials%20work.md) [d](https://x.org) [e](#top)\n"
                 "[f](physics/nothing.md)")
    assert link_problems(doc) == ["docs/x.md:2: link target 'physics/nothing.md' does not exist"]


def test_span_paths_and_their_exemptions():
    doc = doc_of("`tests/test_docs.py:12` `tests/test_docs.py::test_x` `amu·Å/ps²` "
                 "`data/runs/LQ_N1000_s1/cfg.json` `data/reference/*/README.md` `nowhere/x.py` "
                 "`physics/baoab.md`")
    assert span_path_problems(doc) == ["docs/x.md:1: path `nowhere/x.py` does not exist"]


def test_symbols_must_resolve():
    doc = doc_of("`i2_helium_md.config.SimConfig` `i2_helium_md.physics.drag` "
                 "`SimConfig.drag_form` `i2_helium_md.config.state_ids` `SimConfig.noise_form`")
    assert len(symbol_problems(doc)) == 2


def test_commands_must_be_portable():
    doc = doc_of("```sh\n# comment\npython -m pytest -q\ncd x && python a.py\n"
                 "python scripts\\a.py\npip install $PKG\nexport X=1\n```\n"
                 "```powershell\n& 'C:\\x\\python.exe'\n```")
    assert len(command_problems(doc)) == 6


def test_retired_options_only_in_the_listed_section():
    text = "## Model\n`noise_form` `anchored_discrete`\n## History\n### Old\n`noise_form`\n## Next\n`threshold`"
    assert len(retired_problems(doc_of(text, "README.md"))) == 3
    assert len(retired_problems(doc_of(text, "docs/other.md"))) == 4


def test_score_cells_are_compared_at_their_precision():
    with open(ROOT / SCORES_CSV, newline="", encoding="utf-8") as fh:
        lq = next(r for r in csv.DictReader(fh) if r["label"] == "LQ")
    good = " | ".join(f"{float(lq[c]):.3f}" for c in SCORE_COLUMNS)
    rows = [f"| `{law}` | {good} |" for law in SCORE_LAWS]
    text = "## Scores\n\n| law | " + " | ".join(SCORE_COLUMNS) + " |\n|---|" + "---|" * 5 + "\n"
    text += "\n".join(rows)
    problems = score_problems(doc_of(text))
    assert problems and all(" LQ " not in p for p in problems)   # LQ_eff, CC carry LQ's numbers
    assert score_problems(doc_of("## Scores\n\nnone")) == ["docs/x.md: no table under '## Scores'"]
