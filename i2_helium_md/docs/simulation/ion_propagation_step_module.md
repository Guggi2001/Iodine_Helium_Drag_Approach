# The `ion_propagation_step.py` module

> Module `i2_helium_md/simulation/ion_propagation_step.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

This module implements the **per-step physics body** of the ion
propagation. It has three pure step functions, one per path:

- `ion_propagation_step`: the hard-sphere (legacy) path, described first;
- `baoab_propagation_step`: the drag path (below);
- `biphasic_step` / `biphasic_step_fired`: the pre-step of the biphasic mass
  model (below).

One call of `ion_propagation_step` advances the entire system by one `dt_ion`,
including:

- Leapfrog integration over Coulomb partner force + ion-droplet potential
- Mode-3 hard-sphere collision sampling with **velocity-dependent**
  cross section
- Elastic-scattering kinematics for collisions
- Mass attachment (helium atoms occasionally stick to ions)
- Energy bookkeeping (E_kin, E_pot, cumulative E_dissip,
  cumulative collision count)
- Per-step temperature diagnostic
  ``[<T'/T>_actual, <T'/T>_from_mass_ratio, <theta_lab>_rad]``
  averaged over the colliding atoms (legacy MATLAB
  ``diagnostic_array``, ``vmi_sim_3d_ion_propa.m:683``)

It is the analogue of `propagation_step.py` for the ion stage. Both
share the design principle that the step function is **pure** — no
mutation of inputs, no side effects, no I/O. The driver
(`simulation/ion.py`) handles orchestration.

## Position in the dependency chain

```
IonStepState (input)  ──────────────► IonStepState (output)
                                      ▲
   ion_propagation_step               │
   ├── make_ion_step (leapfrog)       │
   │   └── partner_interaction_ion    │ pure function
   │       ion-droplet potential      │
   ├── velocity_dependent_cross_section
   ├── sample_collision_events (Mode 3)
   ├── apply_collision (elastic kinematics)
   └── mass attachment (rng.uniform < p)
```

## Public API

```python
from i2_helium_md.simulation.ion_propagation_step import (
    IonStepState,
    ion_propagation_step,
    baoab_propagation_step,   # drag path
    biphasic_step,            # biphasic pre-step (state only)
    biphasic_step_fired,      # the same, plus the per-ion shed / pickup flags
)

new_state = ion_propagation_step(
    state,                                      # IonStepState
    cfg=cfg,                                    # SimConfig
    droplet_radii=droplet_radii_angstrom,       # (2N,)
    charge=charge,                              # (2N,) -- all 1.0 in our scope
    prev_distance_angstrom=prev_distance,       # (2N,) or None for first step
    rng=rng,                                    # np.random.Generator
)
```

`IonStepState` is a frozen dataclass holding the per-atom dynamic
quantities: positions, velocities, `mass_kg`, the energy terms `E_kin_eV`,
`E_pot_eV`, `E_dissip_eV`, `E_mass_transfer_eV`, `E_int_eV`,
`number_of_collisions`, `time_ps`, the shell count `n_shell` and the
temperature diagnostic. The big difference from `NeutralStepState` is that
**`mass_kg` is part of the state**: helium attachment, pickup and
evaporation change it during the run. `droplet_radii` and `charge` stay constant and are
passed to the function as separate arguments.

## Step sequence

1. **Leapfrog**: build `make_ion_step` closure with current mass,
   integrate one dt → new positions, new velocities, per-pair
   Coulomb potential.
2. **Depth**: `r_new − droplet_radius` per atom.
3. **Cross section**: per-atom `σ = σ_0 · v^exponent` if
   `cfg.sigma_dependent_on_v`, else constant `σ_0`.
4. **Collision sampling**: Mode 3, using the **previous step's**
   distance traveled (passed by the driver). On the first step,
   `prev_distance=None` and no collisions can occur.
5. **Collision kinematics**: `apply_collision(..., return_diagnostics=True)`
   updates velocities for colliding atoms, returns ΔE per atom, and
   exposes the COM-frame and lab-frame (post-smearing) cosines, mass
   ratio, and pre/post-collision energies needed to build the legacy
   temperature diagnostic. The recipe
   ``temperature_diagnostic_from_collision`` uses the lab-frame cosine
   for the angle column (matches MATLAB
   ``vmi_sim_3d_ion_propa.m:561`` where ``theta = acos(COStheta(b))``
   is built from the lab cosine, not the COM cosine) and reduces to a
   3-element row written into the new ``IonStepState`` field
   ``temperature_diagnostic`` (and later into
   ``IonCheckpoint.temperature_diagnostic``).
6. **Mass attachment**: `mass_attach_trial < p_attach` AND
   `b_collision` → mass += 4 amu (one He atom).  Random number
   drawn for ALL atoms (matches MATLAB rng pattern).
7. **Energy diagnostics**: `E_kin` uses **NEW** mass (matches MATLAB
   line 761). `E_pot` = ion-droplet + half-pair Coulomb. `E_dissip`
   accumulates ΔE. Collision count accumulates.
8. **Return** new `IonStepState` with `time_ps += dt_ion`.

## Mass-as-state design (Option C)

In the design discussion, three options were considered for handling
the changing mass:

- **A** rebuild step closure every iteration (simple but slow)
- **B** make `make_ion_step` accept mass as a runtime argument (clean
  but requires changing leapfrog API)
- **C** carry mass in `IonStepState`, rebuild closure inside the pure
  step function

We chose **C**. The closure overhead is small (a single function
construction per step, no per-atom Python loops) and it keeps the
leapfrog API unchanged.

## Energy conservation

A regression test in `test_ion_propagation_step.py
::TestEnergyConservation::test_drift_small_without_attachment` runs
30 steps with **mass attachment disabled** and asserts that

```
|ΔE_total| / |E_total_init| < 0.5%
```

Without attachment we observe ~0.002% drift over 50 steps — at the
leapfrog symplectic-error limit (~ppm per step).

**With** mass attachment, recomputing
``E_kin = ½ m_new v²`` after a 4-amu helium atom attaches at the
atom's current velocity overstates the true kinetic energy of the
ion+helium system by ``½ Δm v²``: the helium contribution to mass
is added but the corresponding kinetic-energy bookkeeping isn't
provided by the model. Mirroring the legacy MATLAB diagnostic at
``vmi_sim_3d_ion_propa.m:762``, the step function now accumulates a
correction term per atom

```
E_mass_transfer[t+1] = E_mass_transfer[t]
                     - ½ (m_new − m_old) · v_post² · 100²/eV
```

(``v_post`` in Å/ps, mass in kg, factor ``100²/eV`` for the unit
conversion). Adding this term to the per-side total gives the
conservation invariant

```
E_kin + E_pot + E_dissip + E_mass_transfer ≈ const
```

modulo Verlet symplectic drift. The diagnostic is exposed as
``IonStepState.E_mass_transfer_eV`` (shape ``(2N,)``) and persisted in
``IonCheckpoint.E_mass_transfer_eV`` (shape ``(2N, T)``). It was called
``E_mass_attach_defect_eV`` before the mass model of the drag runs used the
same term for sheds and pickups.

## Temperature-diagnostic capture

``IonStepState`` carries an optional field
``temperature_diagnostic: np.ndarray | None`` of shape ``(3,)``:

```
[<T'/T>_actual, <T'/T>_from_mass_ratio, <theta_lab>_rad]
```

It is set from the ``CollisionDiagnostics`` returned by
``apply_collision`` via ``temperature_diagnostic_from_collision``.
On steps where no atom collided, the value is an all-NaN ``(3,)``
array. On states reconstructed from a checkpoint column (e.g. via
``ion_state_from_checkpoint_column``), the field is ``None`` because
the per-step measurement is not stored per atom.

The driver (``simulation/ion.py``) writes the row into
``IonCheckpoint.temperature_diagnostic[stored_step_idx, :]`` only when
that step is stored, so the array shape matches ``(num_stored_steps, 3)``
-- the same downsampling as MATLAB's
``diagnostic_array(1:reduction_timesteps:end, :)`` in
``vmi_sim_3d_ion_propa.m:883``.

## Drag branch: `baoab_propagation_step` + `_check_drag_scope`

The drag path is a sibling per-step function. The driver (`simulation/ion.py`)
dispatches once per run on `cfg.drag_coefficients is not None`: present → drag
path; absent → the collision path above, unchanged. The collision step is not
rewritten in place, so the hard-sphere regression surface is preserved.

### Shared scaffolding

Three physics-free helpers are shared by both paths (principle 1):

- `_depth(x, y, z, droplet_radii)` — per-atom `r − r_droplet`.
- `_E_kin_eV(mass_kg, vx, vy, vz)` — `½ m v²` in eV.
- `_E_pot_per_atom(depth, E_pot_per_pair, cfg)` — ion-droplet binding + half
  partner Coulomb.

### `baoab_propagation_step(state, *, step, cfg, droplet_radii)`

The drag analog of `ion_propagation_step`, with the middle replaced: **no**
collision sampling, **no** `apply_collision`, **no** hard-sphere attachment.
The conservative B/A kicks and the dissipative O-step both live inside the
BAOAB closure `step`, which the driver builds at the current mass with
`make_ion_baoab_step` ([../physics/baoab.md](../physics/baoab.md)). This
function does the per-step accounting only:

1. `(pos', vel', E_pot_per_pair, ΔE_dissip) = step(pos, vel, cfg.dt_ion)`.
2. `depth = _depth(...)`; `E_kin = _E_kin_eV(...)`;
   `E_pot = _E_pot_per_atom(...)`.
3. **Dissipation eV conversion.** `ΔE_dissip` arrives in `amu·Å²/ps²` and is
   converted with the baseline idiom (amu → kg via `U`, Å/ps → m/s via `100`,
   J → eV via `EV`):

   ```
   dE_dissip_eV = ΔE_dissip * U * 100**2 / EV
   ```

   It accumulates into the carried `E_dissip_eV`.
4. `mass_kg`, `n_shell`, `E_int_eV`, `E_mass_transfer_eV` and
   `number_of_collisions` are carried unchanged (the mass jumps happen in the
   biphasic pre-step), and `temperature_diagnostic` is an all-NaN `(3,)`
   sentinel (no collisions to diagnose).

With `mass_scenario="fixed"` the energy invariant reduces to
`E_kin + E_pot + E_dissip ≈ const`. The closure is tight: the O-step books the
dissipation exactly, so the only drift is the conservative Verlet drift.

### `_check_drag_scope(cfg, initial_mass_kg)`

This asserts the runnability envelope of the drag path, which is distinct from
`config.drag.check_drag_config` (internal consistency of the config). It raises
`NotImplementedError` when:

```
mass_scenario not in ("fixed", "biphasic")
drag_form not in REALIZED_FORMS          (linear_cubic, linear_quadratic, capped_cubic)
```

**Realized-mass trip-wire (§6.5).** For `fixed` runs, the final check reads the
**realized** initial ion mass `initial_mass_kg` (the array the stepper will
integrate, passed by the driver as `ckpt.mass_kg` after the
`build_initial_ion_state` `m_eff` override) and raises if

```
max| initial_mass_kg / U − cfg.m_eff_amu |  >  _MASS_COEFFICIENT_CONSISTENCY_TOL_AMU  (8 amu)
```

It reads the realized array, not the config field: reading the config would
only echo what the override set. A bare-I⁺ mass of about 127 amu trips it. The
check is skipped for `biphasic`, whose mass departs from `m_eff` by design.

## Biphasic pre-step: `biphasic_step` / `biphasic_step_fired`

Under `mass_scenario="biphasic"` the driver calls this before the BAOAB step of
every internal step. It does no position or time advance. Per ion, in a fixed
order:

1. **Cooling** (K2). `E_int → E_int·exp(−dt·ρ̂/τ)` through
   `solvation_cooling.newton_cool_step`, where ρ̂ is the local density under
   `cooling_spatial_gate="density_scaled"` and 1 under `"none"`. The drain
   goes to `E_dissip`.
2. **Evaporation draw.** It uses the post-cooling `E_int`, the energy-gated RRK
   rate and the self-bound gate, lifted outside the droplet under
   `self_bound_gate_release="decoupled"`. A fire sets `n → n−1` and
   `m → m − m_He`, applies the shed velocity convention
   (`evaporation_shed_convention`), drains `E_int` by D₀(n), and books the
   mechanical term in `E_mass_transfer`.
3. **Pickup draw.** It uses the post-shed `(n, m, v)`. A fire sets `n → n+1`,
   applies the momentum-conserving capture, adds `f_ret·D₀(n+1)` to `E_int`
   and the rest of the bond energy to `E_dissip`, and books the capture defect
   in `E_mass_transfer`.

It draws exactly one `rng.random(size=2N)` for evaporation, then one for pickup
(the frozen draw order). `biphasic_step_fired` returns the same state plus the
boolean fire flags, read off the same draws, for the Stage-I event log. The
pair-binding fold −Σ(n) into `E_pot` is applied by the driver after the BAOAB
step. The equations are in [../physics.md](../physics.md) §4.

## Out-of-scope branches

The MATLAB scope flags that `ion_propagation_step` used to refuse (collision
modes 1 and 2, effusive dynamics, single ionisation, extra droplet charges)
were removed from `SimConfig` in handover P5. A stored `cfg.json` loads only
with their inert values, so the step no longer needs a scope check of its own.

The legacy MATLAB also has a `relative_energy_loss_ion` flag (an alternative
energy-loss model). It is not in `SimConfig`, because both production input
scripts leave it disabled.

## Testing

- `tests/test_ion_propagation_step.py`: the hard-sphere step (TestApi,
  TestFirstStep, TestReproducibility, TestEnergyBookkeeping,
  TestMassAttachment, TestEnergyConservation, TestVelocityDependentSigma)
  and the checkpoint-column seams for `E_int`.
- `tests/test_baoab_propagation_step.py`: the drag step.
- `tests/test_biphasic_step.py`: the biphasic pre-step (draw order, bookings,
  5-term closure).
- `tests/test_ion_drag_smoke.py`: drag-path driver smoke runs.
