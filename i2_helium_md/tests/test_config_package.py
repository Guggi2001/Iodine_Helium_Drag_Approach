"""``i2_helium_md.config`` is a package split by concern (handover P5 Task 9).

The split moves code only. Every name the single-file ``config.py`` defined at
module level (HEAD ``bd900ad``) stays importable from ``i2_helium_md.config`` as
the same object its home module holds, so ``from i2_helium_md.config import …``
keeps working for every caller. Private names are re-exported only where code
outside the package reads them: ``_MASS_COEFFICIENT_CONSISTENCY_TOL_AMU`` in
``simulation.ion_propagation_step``, and the others in tests.
"""

from __future__ import annotations

import importlib

import pytest

import i2_helium_md.config as config

#: Home module -> the public names it holds (the module-level names of the old file).
HOMES = {
    "sim_config": ("SimConfig",),
    "drag": (
        "DragForm", "DragSpatialGate", "MassScenario", "HISTORICAL_DRAG_BUNDLE_IDS",
        "CUSTOM_DRAG_BUNDLE",
        "current_drag_bundle_id", "DRAG_SURFACE_FIELDS", "drag_gate_steepness",
        "check_drag_config", "with_current_bundle_ids",
    ),
    "biphasic": (
        "CoolingSpatialGate", "LadderForm", "DetectionDropletRetainedPolicy",
        "DetectionCoulombClosure", "SelfBoundGateRelease", "EvaporationShedConvention",
        "InitialShellModel", "InternalEnergyPartitionLaw", "check_ladder_config",
        "check_cooling_spatial_gate_config", "check_evaporation_config",
        "check_initial_shell_config", "check_internal_energy_partition_config",
        "check_solvation_cooling_config", "check_internal_energy_budget_config",
        "check_biphasic_config", "check_detection_config",
        "check_self_bound_gate_release",
    ),
    "migration": (
        "Retired", "RETIRED_FIELDS", "LEGACY_DRAG_DEFAULTS", "migrate_drag_surface",
        "RETIRED_VALUES", "drop_retired_fields",
    ),
}

#: Private names read from outside the package.
PRIVATE_EXPORTS = {
    "drag": ("_MASS_COEFFICIENT_CONSISTENCY_TOL_AMU", "_DRAG_BUNDLES",
             "_UNSTAMPED_LEGACY_DRAG_BUNDLES"),
    "biphasic": ("_KNOWN_COOLING_SPATIAL_GATES",),
}

CASES = [(home, name) for table in (HOMES, PRIVATE_EXPORTS)
         for home, names in table.items() for name in names]


def test_config_is_a_package():
    assert config.__file__.endswith("__init__.py")


@pytest.mark.parametrize("home, name", CASES)
def test_old_name_is_reexported_from_its_home(home, name):
    module = importlib.import_module(f"i2_helium_md.config.{home}")
    assert getattr(config, name) is getattr(module, name)


def test_private_helpers_live_in_validation():
    validation = importlib.import_module("i2_helium_md.config._validation")
    assert callable(validation._reject_unknown_enum)
    assert callable(validation._require_pairing)


def test_all_lists_exactly_the_public_names():
    public = {name for names in HOMES.values() for name in names}
    assert set(config.__all__) == public


def test_default_config_still_validates():
    config.SimConfig().validate()
