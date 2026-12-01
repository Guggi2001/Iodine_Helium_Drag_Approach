"""Names of the thesis run directories and the missing-run message."""

from __future__ import annotations

import pytest

from i2_helium_md.presets import (
    RUNS_ROOT,
    TABLES_ROOT,
    member_dir,
    pool_dir,
    require_run,
    thesis_law_of,
)


def test_names_of_members_and_pools(tmp_path):
    assert member_dir("LQ", "s6").name == "LQ_N1000_s6"
    assert pool_dir("CC", tag="_x").name == "CC_x_N6000"
    assert member_dir("LQ_eff", "s1", root=tmp_path, tag="_x") == tmp_path / "LQ_eff_x_N1000_s1"
    assert pool_dir("LQ").parent == RUNS_ROOT


def test_law_of_members_and_pools_by_name(tmp_path):
    assert thesis_law_of(tmp_path / "LQ_N1000_s3") == "LQ"
    assert thesis_law_of(tmp_path / "CC_N6000") == "CC"
    assert thesis_law_of(tmp_path / "LQ_x_N6000") is None      # tagged: not a thesis run
    assert thesis_law_of(tmp_path / "9A_drag_pooled_th500") is None


def test_runs_root_is_the_project_one():
    assert RUNS_ROOT.parts[-3:] == ("i2_helium_md", "data", "runs")
    assert (TABLES_ROOT / "decoupled_release_scores.csv").is_file()


@pytest.mark.parametrize("call", [lambda: member_dir("B9", "s1"), lambda: pool_dir("B9")])
def test_unknown_law_lists_the_choices(call):
    with pytest.raises(KeyError, match="CC"):
        call()


def test_unknown_member_lists_the_choices():
    with pytest.raises(KeyError, match="s6"):
        member_dir("LQ", "r6")


def test_missing_run_names_the_path_and_the_driver(tmp_path):
    with pytest.raises(FileNotFoundError, match="gone") as err:
        require_run(tmp_path / "gone", "gen_thesis_laws.py")
    assert "scripts/gen_thesis_laws.py" in str(err.value)
    assert require_run(tmp_path, "gen_thesis_laws.py") == tmp_path
