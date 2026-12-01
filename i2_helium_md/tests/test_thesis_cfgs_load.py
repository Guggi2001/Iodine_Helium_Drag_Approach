"""P5 load check: every stored thesis cfg.json loads with the current code.

The 29 thesis runs (18 members, 3 pools, 3 legacy runs, 5 calibration runs) are
skipped when not on disk; the three committed fixtures always load.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from i2_helium_md.presets import THESIS_MEMBER_SEEDS, RUNS_ROOT, member_dir, pool_dir
from i2_helium_md.simulation.run_directory import RunDirectory

LAWS = ("LQ", "LQ_eff", "CC")
FIXTURES = Path(__file__).resolve().parent / "fixtures" / "thesis_laws"
LEGACY = ("legacy_9A_N2000", "legacy_18A_N2000", "legacy_droplet_N20000")
CALIBRATION = ("calibration_18A_LQ_stuck", "calibration_18A_LQ", "calibration_9A_LQ", "calibration_9A_LQ_eff", "calibration_9A_CC")

RUNS = ([member_dir(law, m) for law in LAWS for m in THESIS_MEMBER_SEEDS]
        + [pool_dir(law) for law in LAWS]
        + [RUNS_ROOT / name for name in LEGACY + CALIBRATION])


def test_the_thesis_runs_are_29():
    assert len(set(RUNS)) == 29


@pytest.mark.parametrize("path", RUNS, ids=lambda p: p.name)
def test_stored_thesis_cfg_loads(path):
    if not (path / "cfg.json").is_file():
        pytest.skip(f"{path.name} not on disk")
    RunDirectory(path).load_cfg()


@pytest.mark.parametrize("law", LAWS)
def test_fixture_cfg_loads(law):
    RunDirectory(FIXTURES / law).load_cfg()
