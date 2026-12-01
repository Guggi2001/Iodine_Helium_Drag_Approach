"""RETIRED_FIELDS: stored cfg.json fields of removed options load only where they took no effect.

Every case uses a synthetic table (monkeypatch), so these tests hold whatever
the real table holds at a given commit.
"""

from __future__ import annotations

import dataclasses
import itertools
import json

import pytest

from i2_helium_md import config, single_pulse_N2000
from i2_helium_md.config import Retired, SimConfig, migration
from i2_helium_md.simulation.run_directory import RunDirectory

_names = itertools.count()


def _stored(tmp_path, **fields):
    """A run directory whose cfg.json is a valid config with ``fields`` set or added."""
    payload = dataclasses.asdict(single_pulse_N2000(num_molecules=2))
    payload.update(fields)
    path = tmp_path / f"run{next(_names)}"
    path.mkdir()
    (path / "cfg.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return RunDirectory(path)


@pytest.fixture
def table(monkeypatch):
    """A plain field; a retired switch and a field ignored when it is off; a
    field ignored under a live switch."""
    monkeypatch.setattr(migration, "RETIRED_FIELDS", {
        "old_mode": Retired(inert="off"),
        "old_switch": Retired(inert=False),
        "old_rate": Retired(inert=1.0, ignored_when=("old_switch", False)),
        "old_gate": Retired(inert=0.0, ignored_when=("mass_scenario", "fixed")),
    })


def test_inert_value_loads_and_the_field_is_gone(tmp_path, table):
    cfg = _stored(tmp_path, old_mode="off").load_cfg()
    assert cfg == single_pulse_N2000(num_molecules=2)
    assert not hasattr(cfg, "old_mode")


def test_other_value_is_refused_naming_field_and_value(tmp_path, table):
    with pytest.raises(ValueError, match=r"old_mode = 'on'"):
        _stored(tmp_path, old_mode="on").load_cfg()


def test_predicate_that_holds_loads_any_value(tmp_path, table):
    _stored(tmp_path, old_switch=False, old_rate=8000.0).load_cfg()
    _stored(tmp_path, old_gate=3.0, mass_scenario="fixed").load_cfg()


def test_predicate_that_fails_is_refused_naming_the_switch(tmp_path, table):
    with pytest.raises(ValueError, match=r"old_gate = 3\.0.*mass_scenario"):
        _stored(tmp_path, old_gate=3.0, mass_scenario="biphasic").load_cfg()


def test_every_offending_field_is_named(tmp_path, table):
    with pytest.raises(ValueError, match=r"old_switch = True.*old_rate = 8000\.0"):
        _stored(tmp_path, old_switch=True, old_rate=8000.0).load_cfg()


def test_a_missing_retired_switch_counts_at_its_inert_value(tmp_path, table):
    _stored(tmp_path, old_rate=8000.0).load_cfg()


def test_unknown_field_is_still_refused(tmp_path, table):
    with pytest.raises(ValueError, match="unknown fields"):
        _stored(tmp_path, never_was_a_field=1).load_cfg()


def test_loading_leaves_the_file_unchanged(tmp_path, table):
    run = _stored(tmp_path, old_mode="off", old_switch=False, old_rate=8000.0)
    before = run.cfg_path.read_bytes()
    run.load_cfg()
    assert run.cfg_path.read_bytes() == before


def test_retired_names_are_not_config_fields():
    live = {f.name for f in dataclasses.fields(SimConfig)}
    assert not live & set(config.RETIRED_FIELDS)


def test_every_switch_is_a_config_field_or_retired():
    live = {f.name for f in dataclasses.fields(SimConfig)}
    for name, entry in config.RETIRED_FIELDS.items():
        if entry.ignored_when is not None:
            assert entry.ignored_when[0] in live | set(config.RETIRED_FIELDS), name


# --- the real table: each removed option refuses the value that switched it on ---

#: (retired field, stored value that took effect, extra stored fields).
SWITCHED_ON = [
    ("exit_strip_mode", "depth_graded", {}),
    ("exit_strip_carry_eV", 0.05, {"exit_strip_mode": "depth_graded"}),
    ("ce_channel_mode", "sampled", {}),
    ("ce_internal_energy_partition_fractions", [0.15, 0.15, 0.1],
     {"ce_channel_mode": "sampled"}),
    ("drag_state_coupling", "shell_area", {}),
    ("state_coupling_R_core_angstrom", 3.4, {"drag_state_coupling": "shell_area"}),
    ("relaxation_stage_enabled", True, {}),
    ("relaxation_dissipation", "landau_gated_drag", {"relaxation_stage_enabled": True}),
    ("noise_form", "multiplicative_local_fdt", {}),
    ("noise_geometry", "isotropic", {"noise_form": "multiplicative_local_fdt"}),
    ("validation_histogram_metric", "chi2", {}),
    ("gate_onset_override_eV", 0.3, {}),
    ("allow_gate_onset_override", True, {}),
    ("t_star_ps", 0.5, {}),
    ("anchor_mode", "onset_strip", {}),
    ("drag_low_v_floor", 0.5, {}),
    ("effusive_dynamics", True, {}),
    ("hard_sphere_collision_mode", 1, {}),
    ("birth_position_law", "uniform_volume", {}),
    ("droplet_size_sampler_mode", "raw", {}),
    ("droplet_prior_delta", 0.8, {"droplet_size_prior": "kornilov_lognormal"}),
    ("ladder_electronic_picture", "x2_only", {}),
    ("pickup_occupancy_cap", "none", {}),
]


def test_scattering_probability_is_ignored_under_collision_mode_3(tmp_path):
    """Only collision mode 1 read it, so any value loads while the mode is 3."""
    _stored(tmp_path, scattering_probability=0.01).load_cfg()
    _stored(tmp_path, scattering_probability=0.01, hard_sphere_collision_mode=3).load_cfg()
    with pytest.raises(ValueError, match="scattering_probability"):
        _stored(tmp_path, scattering_probability=0.01, hard_sphere_collision_mode=1).load_cfg()


def test_the_thesis_relaxation_values_load(tmp_path):
    """The 24 production thesis cfgs store 8000 ps and landau_gated_drag with E2 off."""
    _stored(tmp_path, relaxation_stage_enabled=False, relaxation_time_ps=8000.0,
            relaxation_dissipation="landau_gated_drag").load_cfg()


@pytest.mark.parametrize("name,value,extra", SWITCHED_ON, ids=lambda x: str(x))
def test_removed_option_refuses_its_on_value(tmp_path, name, value, extra):
    assert name in config.RETIRED_FIELDS
    with pytest.raises(ValueError, match=name):
        _stored(tmp_path, **{name: value, **extra}).load_cfg()


@pytest.mark.parametrize("name", sorted({n for n, _, _ in SWITCHED_ON}))
def test_removed_option_loads_at_its_inert_value(tmp_path, name):
    _stored(tmp_path, **{name: config.RETIRED_FIELDS[name].inert}).load_cfg()


# --- removed values of fields that stay ---

def test_a_removed_value_of_a_live_field_is_refused(tmp_path, monkeypatch):
    monkeypatch.setattr(migration, "RETIRED_VALUES", {"mass_scenario": ("old_scenario",)})
    with pytest.raises(ValueError, match=r"mass_scenario = 'old_scenario'"):
        _stored(tmp_path, mass_scenario="old_scenario").load_cfg()
    _stored(tmp_path, mass_scenario="fixed").load_cfg()


def test_anchored_discrete_no_longer_loads(tmp_path):
    with pytest.raises(ValueError, match="anchored_discrete"):
        _stored(tmp_path, mass_scenario="anchored_discrete").load_cfg()


def test_retired_values_belong_to_live_fields():
    live = {f.name for f in dataclasses.fields(SimConfig)}
    assert set(config.RETIRED_VALUES) <= live


@pytest.mark.parametrize("form", ["power_law", "pure_linear", "capped_linear_quadratic",
                                  "threshold"])
def test_removed_drag_forms_no_longer_load(tmp_path, form):
    with pytest.raises(ValueError, match=form):
        _stored(tmp_path, drag_form=form).load_cfg()
