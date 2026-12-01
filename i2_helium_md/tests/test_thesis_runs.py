"""Names of the thesis run directories and the missing-run message."""

from __future__ import annotations

import pytest

from i2_helium_md.presets import (
    RUNS_ROOT,
    TABLES_ROOT,
    THESIS_MEMBER_SEEDS,
    member_dir,
    pool_dir,
    require_run,
    thesis_law_of,
    thesis_pool_members,
)


def test_names_of_members_and_pools(tmp_path):
    assert member_dir("B2", "s6").name == "B2_N1000_s6"
    assert pool_dir("h405", tag="_x").name == "h405_x_N6000_pooled"
    assert member_dir("B3", "s1", root=tmp_path, tag="_x") == tmp_path / "B3_x_N1000_s1"
    assert pool_dir("B2").parent == RUNS_ROOT


def test_law_of_members_and_pools_by_name(tmp_path):
    assert thesis_law_of(tmp_path / "B2_N1000_s3") == "B2"
    assert thesis_law_of(tmp_path / "h405_N6000_pooled") == "h405"
    assert thesis_law_of(tmp_path / "B2_x_N6000_pooled") is None      # tagged: not a thesis run
    assert thesis_law_of(tmp_path / "9A_drag_pooled_th500") is None


def test_pool_members_sit_beside_the_pool_in_seed_order(tmp_path):
    members = thesis_pool_members(tmp_path / "B3_N6000_pooled")
    assert members == [member_dir("B3", m, root=tmp_path) for m in THESIS_MEMBER_SEEDS]
    assert thesis_pool_members(tmp_path / "B3_N1000_s1") is None       # a member is no pool
    assert thesis_pool_members(tmp_path / "other_pooled") is None


def test_runs_root_is_the_project_one():
    assert RUNS_ROOT.parts[-3:] == ("i2_helium_md", "data", "runs")
    assert (TABLES_ROOT / "g13_decoupled_table.csv").is_file()


@pytest.mark.parametrize("call", [lambda: member_dir("B9", "s1"), lambda: pool_dir("B9")])
def test_unknown_law_lists_the_choices(call):
    with pytest.raises(KeyError, match="h405"):
        call()


def test_unknown_member_lists_the_choices():
    with pytest.raises(KeyError, match="s6"):
        member_dir("B2", "r6")


def test_missing_run_names_the_path_and_the_driver(tmp_path):
    with pytest.raises(FileNotFoundError, match="gone") as err:
        require_run(tmp_path / "gone", "gen_thesis_laws.py")
    assert "scripts/gen_thesis_laws.py" in str(err.value)
    assert require_run(tmp_path, "gen_thesis_laws.py") == tmp_path
