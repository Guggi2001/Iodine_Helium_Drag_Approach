"""Every stored thesis cfg.json loads with the current code; an older one is refused.

The 13 thesis runs (3 pools, 3 legacy runs, 7 calibration runs) are skipped when
not on disk; the three committed fixtures (copies of the pools' cfg.json) always
load. A cfg.json written before handover P5 holds fields that no longer exist and
is refused as a version skew: the code keeps no migration for it (handover P7).
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from i2_helium_md.presets import RUNS_ROOT, pool_dir
from i2_helium_md.simulation.run_directory import RunDirectory

LAWS = ("LQ", "LQ_eff", "CC")
FIXTURES = Path(__file__).resolve().parent / "fixtures" / "thesis_laws"
LEGACY = ("legacy_9A_N2000", "legacy_18A_N2000", "legacy_droplet_N20000")
CALIBRATION = ("LQ/18A", "LQ/9A", "LQ_eff/18A", "LQ_eff/9A", "CC/18A", "CC/9A", "LQ_stuck/18A")

RUNS = ([pool_dir(law) for law in LAWS]
        + [RUNS_ROOT / name for name in LEGACY]
        + [RUNS_ROOT / "calibration" / name for name in CALIBRATION])


def test_the_thesis_runs_are_13():
    assert len(set(RUNS)) == 13


@pytest.mark.parametrize("path", RUNS, ids=lambda p: p.relative_to(RUNS_ROOT).as_posix())
def test_stored_thesis_cfg_loads(path):
    if not (path / "cfg.json").is_file():
        pytest.skip(f"{path.name} not on disk")
    RunDirectory(path).load_cfg()


@pytest.mark.parametrize("law", LAWS)
def test_fixture_cfg_loads(law):
    RunDirectory(FIXTURES / law).load_cfg()


@pytest.mark.parametrize("old", [{"anchor_mode": "time"},
                                 {"droplet_size_sampler_mode": "post_pickup"}])
def test_a_cfg_from_before_p5_is_refused(tmp_path, old):
    """Fields removed in P5, even at the value that took no effect, are unknown."""
    payload = {**json.loads((FIXTURES / "LQ" / "cfg.json").read_text()), **old}
    (tmp_path / "cfg.json").write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="unknown fields"):
        RunDirectory(tmp_path).load_cfg()
