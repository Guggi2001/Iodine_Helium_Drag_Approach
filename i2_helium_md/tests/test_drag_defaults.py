"""The config defaults: no default implies a drag law; the drag surface is set all or nothing.

``drag_form``, ``drag_bundle``, ``drag_spatial_gate`` and ``drag_gate_steepness``
default to ``None``. A stored ``cfg.json`` without coefficients that holds the
four old defaults loads as ``None``; a drag run that lacks one of the keys reads
the old default (a missing ``drag_bundle`` is ``CC``, the drag-reference-tree cleanup).
"""

from __future__ import annotations

import dataclasses
import itertools
import json

import pytest

from i2_helium_md import (
    SimConfig,
    single_pulse_N2000,
    single_pulse_N2000_18Angst,
    single_pulse_N2000_drag,
    single_pulse_N2000_18Angst_drag,
)
from i2_helium_md.config import DRAG_SURFACE_FIELDS, LEGACY_DRAG_DEFAULTS
from i2_helium_md.simulation.run_directory import RunDirectory

FOUR = ("drag_form", "drag_bundle", "drag_spatial_gate", "drag_gate_steepness")


def drag_cfg(**fields) -> SimConfig:
    """A ``SimConfig`` with the four drag fields at their old defaults, then ``fields``.

    For tests that build a drag config by hand (a ``CC``-style linear_cubic law at
    the legacy 14.2 A gate unless overridden); the other test files import it.
    """
    return SimConfig(**{**LEGACY_DRAG_DEFAULTS, **fields})


_names = itertools.count()


def _stored(tmp_path, payload):
    path = tmp_path / f"run{next(_names)}"
    path.mkdir()
    (path / "cfg.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return RunDirectory(path)


def _payload(cfg, **fields):
    payload = dataclasses.asdict(cfg)
    payload.update(fields)
    return payload


def test_the_four_fields_and_their_old_defaults():
    assert DRAG_SURFACE_FIELDS == FOUR
    assert LEGACY_DRAG_DEFAULTS == {"drag_form": "linear_cubic", "drag_bundle": "CC",
                                    "drag_spatial_gate": "density_proportional",
                                    "drag_gate_steepness": 14.2}


def test_default_config_has_no_drag_law():
    cfg = SimConfig()
    assert all(getattr(cfg, f) is None for f in FOUR)
    cfg.validate()


@pytest.mark.parametrize("preset", [single_pulse_N2000, single_pulse_N2000_18Angst])
def test_hard_sphere_presets_have_no_drag_law(preset):
    cfg = preset(num_molecules=2)
    assert cfg.drag_coefficients is None
    assert all(getattr(cfg, f) is None for f in FOUR)


@pytest.mark.parametrize("preset", [single_pulse_N2000_drag, single_pulse_N2000_18Angst_drag])
def test_drag_presets_set_all_four(preset):
    cfg = preset(num_molecules=2)
    assert all(getattr(cfg, f) is not None for f in FOUR)
    assert cfg.drag_bundle == "CC"
    cfg.validate()


@pytest.mark.parametrize("field", FOUR)
def test_a_drag_field_without_coefficients_is_refused(field):
    with pytest.raises(ValueError, match=field):
        dataclasses.replace(SimConfig(), **{field: LEGACY_DRAG_DEFAULTS[field]}).validate()


@pytest.mark.parametrize("field", FOUR)
def test_coefficients_without_a_drag_field_are_refused(field):
    cfg = single_pulse_N2000_drag(num_molecules=2)
    with pytest.raises(ValueError, match=field):
        dataclasses.replace(cfg, **{field: None}).validate()


def test_stored_legacy_cfg_with_the_old_defaults_loads_without_a_drag_law(tmp_path):
    payload = _payload(single_pulse_N2000(num_molecules=2), **LEGACY_DRAG_DEFAULTS)
    cfg = _stored(tmp_path, payload).load_cfg()
    assert all(getattr(cfg, f) is None for f in FOUR)
    assert cfg == single_pulse_N2000(num_molecules=2)


def test_stored_cfg_with_another_drag_value_but_no_coefficients_is_refused(tmp_path):
    payload = _payload(single_pulse_N2000(num_molecules=2), **LEGACY_DRAG_DEFAULTS)
    payload["drag_gate_steepness"] = 3.5
    with pytest.raises(ValueError, match="drag_gate_steepness"):
        _stored(tmp_path, payload).load_cfg()


def test_stored_drag_run_without_the_bundle_key_reads_as_cc(tmp_path):
    cfg = single_pulse_N2000_drag(num_molecules=2)
    payload = _payload(cfg)
    del payload["drag_bundle"]
    loaded = _stored(tmp_path, payload).load_cfg()
    assert loaded.drag_bundle == "CC"
    assert loaded == cfg


def test_gate_steepness_without_a_drag_law_names_the_cause():
    from i2_helium_md.config import drag_gate_steepness

    with pytest.raises(NotImplementedError, match="no drag law"):
        drag_gate_steepness(SimConfig())


def test_stored_drag_cfg_loads_unchanged(tmp_path):
    cfg = single_pulse_N2000_drag(num_molecules=2)
    assert _stored(tmp_path, _payload(cfg)).load_cfg() == cfg
