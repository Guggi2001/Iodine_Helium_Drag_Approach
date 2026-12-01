# Configuration and presets

This page explains how a run is described. `SimConfig` (package
`i2_helium_md/config/`) holds every parameter of one run; `i2_helium_md/presets.py`
builds the named configs of the thesis and the legacy MATLAB inputs from it.
What each option means physically is in [physics.md](physics.md) §6, and where
each thesis value comes from is in [calibration.md](calibration.md).

## The two in one picture

```
SimConfig()            defaults: the legacy 9 Å MATLAB inputs, no drag, fixed mass
   ↓ preset(**overrides)
single_pulse_N2000 …   legacy MATLAB inputs
drag_LQ …   thesis laws (load a drag bundle, set the mass model)
   ↓ cfg.validate()     every guard; the battery calls it before each run
stage drivers          read cfg, never globals
   ↓ RunDirectory.save_cfg
cfg.json               stored with the run, never rewritten
```

Three rules hold throughout:

- **No globals.** Every function that needs a parameter takes `cfg: SimConfig`.
- **Inert defaults.** A `SimConfig()` with its defaults does no drag and no
  mass dynamics. Every thesis value is set by its preset.
- **Units in the names.** `dt_ion` [ps], `R0_GS_angstrom`, `binding_energy_I_ion_eV`,
  `T_particles_K`, `v_limit_m_per_s`, `detection_time_ps`.

## `SimConfig`

A plain (not frozen) dataclass with 72 fields. Change a copy with
`dataclasses.replace(cfg, field=value)`; a preset does the same with its
`**overrides`. The fields are grouped in this order:

| group | examples |
|---|---|
| reproducibility, mode | `seed`, `single_pulse`, `partner_interaction` |
| time grid | `dt_neutral`, `t_max_neutral`, `dt_ion`, `ion_simulation_time` |
| ensemble, droplet | `num_molecules`, `R0_GS_angstrom`, `single_initial_position`, `use_single_droplet_size`, `potential_steepness`, `binding_energy_I_atom_K` |
| collisions (neutral stage, legacy ion runs) | `v_limit_m_per_s`, `geometric_scattering_crosssection_I`, `mass_attach_probability` |
| ion | `E_coulomb_scale`, `binding_energy_I_ion_eV` |
| drag | `drag_form`, `drag_coefficients`, `drag_spatial_gate`, `drag_gate_steepness`, `drag_bundle`, `allow_inconsistent_*_pairing` |
| mass model | `mass_scenario`, `mass_initial_amu`, `dissociation_ladder`, `tabulated_ladder_rungs_eV`, `pickup_rate_coefficient`, `evap_rrk_dof`, `evaporation_shed_convention`, `initial_shell_model` |
| internal energy | `coulomb_available_eV`, `internal_energy_partition_fraction`, `internal_energy_cooling_tau_ps`, `cooling_spatial_gate` |
| detection stage | `detection_stage_enabled`, `detection_time_ps`, `detection_droplet_retained_policy`, `detection_coulomb_closure`, `self_bound_gate_release` |

`drag_bundle` names the catalog bundle the law comes from (`LQ`, `LQ_eff`,
`CC`), or is `"custom"` (`config.CUSTOM_DRAG_BUNDLE`) for a hand-made law,
whose coefficients carry no bundle stamp (`scripts/gen_custom_run.py`).

Every enum field is a named `Literal` type (`DragForm`, `MassScenario`,
`SelfBoundGateRelease`, …), exported from `i2_helium_md.config`. Derived
quantities are read-only properties, never set by hand:
`num_timesteps_neutral`, `v_limit_angstrom_per_ps`, `binding_energy_I_atom_eV`,
`binding_energy_molecule_meV`, `E_min_eV` and `electrostriction_binding_eV`.

### `validate()`

`cfg.validate()` fails fast on a config that cannot run, before any MD. The
battery (`run_member`, `run_neutral_and_ion`) calls it before each run;
presets and the stage functions do not, so call it yourself before running a
stage directly. After the basic checks (positive
`num_molecules` and time steps; a warning if every neutral would escape) it
runs the guards in this order:

| guard | module | refuses, for example |
|---|---|---|
| `check_drag_config` | `config/drag.py` | a partial drag surface, a non-dissipative law, an unvalidated mass, binding or gate pairing ([calibration.md](calibration.md) §Guards) |
| `check_ladder_config` | `config/biphasic.py` | `tabulated` without a rung table, a table under `form_u`, κ ≤ 0 |
| `check_solvation_cooling_config`, `check_cooling_spatial_gate_config` | `config/biphasic.py` | τ ≤ 0, an unknown cooling gate |
| `check_internal_energy_budget_config`, `check_internal_energy_partition_config` | `config/biphasic.py` | fractions outside [0, 1], an unknown partition law |
| `check_evaporation_config`, `check_initial_shell_config` | `config/biphasic.py` | s < 1, an unknown shed convention or shell model |
| `check_biphasic_config` | `config/biphasic.py` | biphasic mass without a drag bundle or without f_int / f_ret; λ₀ < 0 or ν < 0 |
| `check_detection_config` | `config/biphasic.py` | an enabled stage without a detection time, or one inside the ion window; `partner_aware` without `co_moving` |


### Package layout

| module | holds |
|---|---|
| `config/sim_config.py` | `SimConfig` and `validate` |
| `config/drag.py` | drag enums, bundle ids, `drag_gate_steepness(cfg)`, `check_drag_config` |
| `config/biphasic.py` | mass-model and detection enums and their guards |
| `config/migration.py` | reading stored `cfg.json` files of older code |
| `config/_validation.py` | the shared refusal helpers of the guards |

Every public name is importable from `i2_helium_md.config` directly.

### Stored configs

`RunDirectory.save_cfg` writes `cfg.json` (`dataclasses.asdict`), and
`load_cfg` reads it back. A stored `cfg.json` is never rewritten, so loading
has to accept files written by older code:

- **Retired fields.** Handover P5 removed options no thesis number used.
  `config.migration.RETIRED_FIELDS` lists them; each loads only at its inert
  value, and any other value raises, naming the field
  ([physics.md](physics.md) §6, "Removed options"). `RETIRED_VALUES` does the
  same for removed enum values.
- **Old drag surface.** `migrate_drag_surface` fills a missing drag field of an
  old run with its old default (`LEGACY_DRAG_DEFAULTS`).
- **Old bundle ids.** `HISTORICAL_DRAG_BUNDLE_IDS` maps each current id to the
  one stored runs carry; `validate` accepts both
  ([calibration.md](calibration.md) §Bundles).
- **Unknown fields** raise: they mean a run written by different code.

## Presets

A preset is a function that returns a `SimConfig`; every preset takes
`**overrides` for any field.

| preset | what it is |
|---|---|
| `single_pulse_N2000` | the MATLAB input `single_pulse_N2000.m`: R₀ = 9 Å, the HeDFT comparison |
| `single_pulse_N2000_18Angst` | the 18 Å HeDFT input |
| `single_pulse_droplet_distribution` | `single_pulse_droplet_distribution.m`: source-condition droplet sizes, R₀ = 2.666 Å (the I₂ ground state), N = 8000 |
| `single_pulse_N2000_drag`, `single_pulse_N2000_18Angst_drag` | the two HeDFT inputs with the uncapped `CC` drag at fixed mass and the 14.2 Å gate |
| `drag_LQ` | **LQ**, the thesis production law |
| `drag_LQ_eff` | **LQ_eff**, the effective high-tail variant |
| `drag_CC` | **CC**, the capped-cubic contrast law |

The three thesis presets take a `member` (`"s1"` … `"s6"`), which sets the seed.
They share one base (`_thesis_battery_base`): N = 1000, Stage I to 500 ps,
post-pickup droplets, the 3.5 Å gate, the biphasic mass model with the
tabulated ladder, and the detection stage at 8.53 µs. They differ only in the
drag bundle, E₀ and τ ([calibration.md](calibration.md) §The three laws). The
preset wires the bundle's effective binding into `binding_energy_I_ion_eV`, so
the binding pairing holds by construction.

### Catalogues and helpers in `presets.py`

| name | content |
|---|---|
| `THESIS_PRESETS` | law name → preset: `"LQ"`, `"LQ_eff"`, `"CC"` |
| `THESIS_MEMBER_SEEDS` | member → seed, shared by the three laws |
| `LEGACY_THESIS_RUNS` | run name → seeded legacy builder (the legacy figures) |
| `member_dir`, `pool_dir`, `RUNS_ROOT`, `PRODUCTION_N` | the thesis run-directory names under `data/runs/` |
| `TABLES_ROOT` | `data/tables/`, the committed tables of the thesis numbers |
| `thesis_law_of` | the inverse: the law of a member or pool directory, by name |
| `require_run(path, driver)` | the path, or an error naming the script that makes it |
| `load_drag_bundle(bundle_id, *, expected_m_eff_amu)`, `load_capped_cc()` | a `DragCoefficients` from `data/reference/drag/<id>/` |
| `tddft_reference_path(case, filename=None)` | a TDDFT reference file (`"9A"`, `"18A"`) |
| `same_model(a, b)` | the fields in which two configs differ, bundle labels ignored |
| `PROJECT_ROOT`, `REFERENCE_DRAG_ROOT`, `REFERENCE_TDDFT_ROOT`, `CALIBRATION_RIDGE_ROOT` | data paths, all from the one `PROJECT_ROOT` |

## Using them

```python
from i2_helium_md.presets import drag_LQ, member_dir
from i2_helium_md.simulation.battery import run_member

cfg = drag_LQ("s1")                       # the thesis member
run_member(cfg, member_dir("LQ", "s1"))              # skips it if already there

test = drag_LQ("s1", num_molecules=20, ion_simulation_time=1.0)
test.validate()                                      # a variant fails here, not mid-run
```

For a variant of a thesis law, override fields and write it to its own
directory (`member_dir(..., tag="_mytag")`): the battery refuses a directory
that holds a different model ([simulation/battery_module.md](simulation/battery_module.md)).
The scripts set these through their USER SETTINGS blocks
([reproduce.md](reproduce.md)).

## Regression tests

| what | test file |
|---|---|
| every guard, field by field | `tests/test_drag_config.py`, `tests/test_biphasic_config.py` and the other `tests/test_*_config.py` |
| presets reproduce the MATLAB inputs and the stored thesis cfgs | `tests/test_foundations.py`, `tests/test_thesis_presets.py`, `tests/test_thesis_cfgs_load.py`, `tests/test_drag_defaults.py` |
| the package split and the migration of stored cfgs | `tests/test_config_package.py`, `tests/test_retired_fields.py` |
| run-directory names | `tests/test_thesis_runs.py` |
