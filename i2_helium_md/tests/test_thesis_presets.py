"""Thesis presets LQ / LQ_eff / CC: equal to the stored thesis runs, field by field."""

from __future__ import annotations

import dataclasses
from pathlib import Path

import pytest

from i2_helium_md.presets import (
    THESIS_MEMBER_SEEDS,
    THESIS_PRESETS,
    drag_LQ_eff,
    drag_LQ,
    same_model,
)
from i2_helium_md.simulation.run_directory import RunDirectory

RUNS = Path(__file__).resolve().parents[1] / "data" / "runs"
FIXTURES = Path(__file__).resolve().parent / "fixtures" / "thesis_laws"
MEMBERS = ["s1", "s2", "s3", "s4", "s5", "s6"]


def _pooled_preset(law):
    """The pool's model: the s1 preset with the six members' molecules
    (``scripts/gen_thesis_laws.py``; the seed is the s1 seed)."""
    cfg = THESIS_PRESETS[law]("s1")
    return dataclasses.replace(cfg, num_molecules=cfg.num_molecules * len(THESIS_MEMBER_SEEDS))


@pytest.mark.parametrize("law", ["LQ", "LQ_eff", "CC"])
def test_preset_equals_the_stored_pool(law):
    run = RUNS / f"{law}_N6000"
    if not (run / "cfg.json").is_file():
        pytest.skip("thesis pool not on disk")
    assert same_model(_pooled_preset(law), RunDirectory(run).load_cfg()) == []


@pytest.mark.parametrize("law", ["LQ", "LQ_eff", "CC"])
def test_preset_equals_the_committed_law(law):
    """Needs no run on disk: ``fixtures/thesis_laws`` holds copies of the pools' cfg.json."""
    assert same_model(_pooled_preset(law), RunDirectory(FIXTURES / law).load_cfg()) == []


def test_member_seeds_are_the_thesis_seeds():
    assert list(THESIS_MEMBER_SEEDS.values()) == [
        20260730, 20260731, 20260732, 20260733, 20260734, 20260729]


def test_lq_and_lq_eff_differ_only_in_their_law():
    assert set(same_model(drag_LQ(), drag_LQ_eff())) == {
        "binding_energy_I_ion_eV", "drag_coefficients", "internal_energy_partition_fraction"}


def test_members_differ_only_in_seed():
    assert same_model(drag_LQ("s1"), drag_LQ("s6")) == ["seed"]


def test_six_distinct_member_seeds():
    assert list(THESIS_MEMBER_SEEDS) == MEMBERS
    assert len(set(THESIS_MEMBER_SEEDS.values())) == 6


def test_unknown_member_lists_the_choices():
    with pytest.raises(KeyError, match="s6"):
        drag_LQ("r6")


def test_overrides_apply_and_every_preset_validates():
    assert drag_LQ(evap_rrk_dof=10.0).evap_rrk_dof == 10.0
    for build in THESIS_PRESETS.values():
        build().validate()


def test_same_model_sees_a_changed_coefficient():
    lq = drag_LQ()
    c = dataclasses.replace(lq.drag_coefficients, coefficients={"a": 18.0, "c": 1.6})
    assert "drag_coefficients" in same_model(lq, dataclasses.replace(lq, drag_coefficients=c))


def test_same_model_ignores_the_bundle_label():
    lq_eff = drag_LQ_eff()
    relabelled = dataclasses.replace(
        lq_eff, drag_bundle="LQ",
        drag_coefficients=dataclasses.replace(lq_eff.drag_coefficients, bundle_id="LQ"))
    assert same_model(lq_eff, relabelled) == []


def test_same_model_handles_a_run_without_drag_coefficients():
    lq = drag_LQ()
    bare = dataclasses.replace(lq, drag_coefficients=None)
    assert same_model(bare, bare) == []
    assert same_model(lq, bare) == ["drag_coefficients"]
