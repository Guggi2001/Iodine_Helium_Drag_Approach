"""Every run directory a script, a kept doc or the figure table names is made by a driver."""

from __future__ import annotations

import re
import subprocess
from itertools import product
from pathlib import Path

import pytest

from i2_helium_md.presets import (
    LEGACY_THESIS_RUNS,
    THESIS_MEMBER_SEEDS,
    THESIS_PRESETS,
    TABLES_ROOT,
    member_dir,
    pool_dir,
)
from scripts.common.calibration_runs import CALIBRATION_ROOT, calibration_runs

ROOT = Path(__file__).resolve().parents[1]
README = ROOT / "data" / "figures" / "README.md"
# RUN_DIR of gen_legacy_runs is the output of a manual run.
EXEMPT = ("scripts/gen_legacy_runs.py",)
#: The seven documents of spec §7: their run names are checked too.
SECTION7_DOCS = ("README.md", "CLAUDE.md", "docs/physics.md", "docs/calibration.md",
                 "docs/reproduce.md", "docs/limits_and_open_questions.md",
                 "docs/reference_data.md")
RETIRED = re.compile(r"(?:9A|18A|\})_hedft_comparison\b|\bsingle_pulse_droplet(?:_long)?\b")
NAMED = re.compile(r"data/runs/([^\s`\"'|)/,]+(?:,[^\s`\"'|)/,]+)*[^\s`\"'|)/]*)"
                   r"|\"runs\"\s*/\s*\"([^\"]+)\"")


def kept_scripts():
    """Every tracked ``scripts/**/*.py`` except :data:`EXEMPT`, as posix paths."""
    out = subprocess.run(["git", "ls-files", "-z", "scripts"], cwd=ROOT, check=True,
                         capture_output=True).stdout.decode("utf-8")
    return sorted(p for p in out.split("\0") if p.endswith(".py") and (ROOT / p).is_file()
                  and not p.startswith(EXEMPT))


def expand(name):
    """``{a,b}_s1…s3`` -> every name it stands for; ``<law>`` and ``{law}`` -> each law."""
    parts = re.split(r"(\{[^}]*\})", name.replace("<law>", "law"))
    choices = [p[1:-1].split(",") if p.startswith("{") else [p] for p in parts]
    out = []
    for combo in product(*choices):
        text = "".join(combo)
        span = re.search(r"s(\d)…s(\d)", text)
        numbers = range(int(span[1]), int(span[2]) + 1) if span else [None]
        out += [text if n is None else text.replace(span[0], f"s{n}") for n in numbers]
    return [t.replace("law", law) for t in out
            for law in (THESIS_PRESETS if "law" in t else ("",))]


def made_by_a_driver():
    from scripts import gen_custom_run, gen_thesis_laws

    names = {pool_dir(law).name for law in THESIS_PRESETS}
    names |= {member_dir(law, m).name for law in THESIS_PRESETS for m in THESIS_MEMBER_SEEDS}
    # gen_thesis_laws also writes the score table, the members' work folder
    # and, at RUN_SIZE = "smoke", the smoke folder.
    names |= {gen_thesis_laws.scores_csv().name, ".members", "smoke"}
    # gen_custom_run writes every run of its own under this folder.
    names.add(gen_custom_run.run_dir_for("x", smoke=False).parent.name)
    # gen_calibration_runs writes every law folder under data/runs/calibration.
    return names | set(LEGACY_THESIS_RUNS) | {CALIBRATION_ROOT.name, TABLES_ROOT.name}


def named_runs(path):
    text = path.read_text(encoding="utf-8")
    return {n for m in NAMED.finditer(text) for n in expand(m[1] or m[2])}


def test_expand():
    assert expand("{LQ,CC}_x") == ["LQ_x", "CC_x"]
    assert expand("LQ_N1000_s1…s3") == ["LQ_N1000_s1", "LQ_N1000_s2", "LQ_N1000_s3"]
    assert "CC_N1000_s6" in expand("{law}_N1000_s1…s6")
    assert expand("<law>_N6000") == [f"{law}_N6000" for law in THESIS_PRESETS]


def test_readme_names_are_found():
    # the README names pools, not members (s1…s6 expansion: test_expand)
    assert {"LQ_N6000", "CC_N6000", "legacy_droplet_N20000"} <= named_runs(README)


@pytest.mark.parametrize("item", ["data/figures/README.md", *SECTION7_DOCS, *kept_scripts()])
def test_named_runs_are_made_by_a_driver(item):
    path = ROOT / item
    assert named_runs(path) - made_by_a_driver() == set()
    assert not RETIRED.findall(path.read_text(encoding="utf-8"))


def test_run_tables_built_in_code_name_runs_a_driver_makes():
    """Names a script builds from its own LAWS / CASES / RUNS table, which the
    text scan above cannot see."""
    from scripts import gen_thesis_laws
    from scripts.post_processing.thesis import (
        legacy_continuum_drag_figure,
        calibration_run_figures,
        production_shed_timing,
        production_law_comparison_figure,
        production_thesis_observable_table,
    )

    for module in (gen_thesis_laws, production_shed_timing, production_thesis_observable_table):
        assert set(module.LAWS) <= set(THESIS_PRESETS), module.__name__
    for law, (pool, *_) in production_law_comparison_figure.LAWS.items():
        assert pool == pool_dir(law).name
    for _, name, _, _ in legacy_continuum_drag_figure.CASES.values():
        assert name in LEGACY_THESIS_RUNS
    for run in calibration_run_figures.RUNS:
        assert run.sim.name in calibration_runs()


def test_continuum_drag_compares_with_the_seeded_presets():
    from scripts.post_processing.thesis.legacy_continuum_drag_figure import CASES

    for preset, name, _, _ in CASES.values():
        assert preset == LEGACY_THESIS_RUNS[name]()
