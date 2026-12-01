"""Simulation configuration.

This replaces the ~36 MATLAB ``global`` variables scattered across
``run_simulation.m``, ``physical_constants.m`` and the various ``inputfiles_*/*.m``
preset scripts with a single strongly-typed dataclass.

Rule of thumb: every physical parameter lives here. Nothing else in the
code should have a tunable magic number.

The package is split by concern (handover P5 Task 9); every name stays
importable from ``i2_helium_md.config``:

- ``sim_config``: the ``SimConfig`` dataclass and its ``validate``;
- ``drag``: drag forms, bundle ids, the gate-steepness resolver, the drag guard;
- ``biphasic``: the production mass-mechanism and detection-stage enums and guards;
- ``migration``: the ``cfg.json`` migration of removed options;
- ``_validation``: the shared reject arms of the guards.
"""

# The four private names below are read from outside the package (the ion step
# and tests), so they are re-exported, but they stay out of ``__all__``.
from .biphasic import (
    _KNOWN_COOLING_SPATIAL_GATES,
    CoolingSpatialGate,
    DetectionCoulombClosure,
    DetectionDropletRetainedPolicy,
    EvaporationShedConvention,
    InitialShellModel,
    InternalEnergyPartitionLaw,
    LadderForm,
    SelfBoundGateRelease,
    check_biphasic_config,
    check_cooling_spatial_gate_config,
    check_detection_config,
    check_evaporation_config,
    check_initial_shell_config,
    check_internal_energy_budget_config,
    check_internal_energy_partition_config,
    check_ladder_config,
    check_self_bound_gate_release,
    check_solvation_cooling_config,
)
from .drag import (
    _DRAG_BUNDLES,
    _MASS_COEFFICIENT_CONSISTENCY_TOL_AMU,
    _UNSTAMPED_LEGACY_DRAG_BUNDLES,
    CUSTOM_DRAG_BUNDLE,
    DRAG_SURFACE_FIELDS,
    HISTORICAL_DRAG_BUNDLE_IDS,
    DragForm,
    DragSpatialGate,
    MassScenario,
    check_drag_config,
    current_drag_bundle_id,
    drag_gate_steepness,
    with_current_bundle_ids,
)
from .migration import (
    LEGACY_DRAG_DEFAULTS,
    RETIRED_FIELDS,
    RETIRED_VALUES,
    Retired,
    drop_retired_fields,
    migrate_drag_surface,
)
from .sim_config import SimConfig

__all__ = [
    # sim_config
    "SimConfig",
    # drag
    "DragForm", "DragSpatialGate", "MassScenario", "HISTORICAL_DRAG_BUNDLE_IDS",
    "CUSTOM_DRAG_BUNDLE",
    "current_drag_bundle_id", "DRAG_SURFACE_FIELDS", "drag_gate_steepness",
    "check_drag_config", "with_current_bundle_ids",
    # biphasic
    "CoolingSpatialGate", "LadderForm", "DetectionDropletRetainedPolicy",
    "DetectionCoulombClosure", "SelfBoundGateRelease", "EvaporationShedConvention",
    "InitialShellModel", "InternalEnergyPartitionLaw", "check_ladder_config",
    "check_cooling_spatial_gate_config", "check_evaporation_config",
    "check_initial_shell_config", "check_internal_energy_partition_config",
    "check_solvation_cooling_config", "check_internal_energy_budget_config",
    "check_biphasic_config", "check_detection_config", "check_self_bound_gate_release",
    # migration
    "Retired", "RETIRED_FIELDS", "LEGACY_DRAG_DEFAULTS", "migrate_drag_surface",
    "RETIRED_VALUES", "drop_retired_fields",
]
