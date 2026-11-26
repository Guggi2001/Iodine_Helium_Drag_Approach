# The `simulation/ion.py` module

> Module `i2_helium_md/simulation/ion.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

This is the top-level driver for ion propagation. Given a `SimConfig`
and a finished `NeutralCheckpoint`, it runs a complete ion-stage
simulation and produces an `IonCheckpoint`. It orchestrates these pieces:

1. **`build_initial_ion_state`** — sets up the ion-stage t=0 column
   from the last column of the neutral checkpoint and pre-allocates
   the ion trajectory arrays.
2. **One step function per path**, chosen once per run:
   - hard-sphere runs: `ion_propagation_step` (pure; leapfrog + collisions +
     mass attachment + energy bookkeeping);
   - drag runs: `baoab_propagation_step` (BAOAB with the drag), preceded for
     `mass_scenario="biphasic"` by the biphasic pre-step `biphasic_step`
     (cooling, evaporation, pickup).
3. **`RunDirectory`** — optional checkpoint serialization.
4. **The Stage-I event log** — with `record_events=True`, every shed, pickup
   and surface crossing goes to `stage1_events.npz`
   ([stage1_events_module.md](stage1_events_module.md)). The battery driver
   ([battery_module.md](battery_module.md)) sets it for every thesis member.

It also handles three run-time concerns the lower-level pieces don't:

- **Auto-stride** for memory-bounded checkpoints: if the full-resolution
  trajectory would exceed ~1 GB, only every K-th internal step is
  stored. Internal stepping still happens at `cfg.dt_ion` so the
  physics (collision rate, leapfrog stability) is unchanged.
- **Final-state population**: the post-loop `positions_final_*`,
  `velocities_final_*`, `mass_final_kg`, and `b_ion_outside` fields are
  filled from the *actual last internal step*, not from the last stored
  column (under stride > 1 these can differ).
- **Driver-level scope check**: refuses `cfg.single_pulse=False` up
  front, since that branch needs the MATLAB dt-switching scheme
  (pump-probe, out of scope for this stage).

## Public API

```python
from i2_helium_md.simulation.ion import run_ion_propagation
from i2_helium_md.simulation.run_directory import RunDirectory

# Simple call: returns an IonCheckpoint
ion_ckpt = run_ion_propagation(cfg, neutral_ckpt, rng=np.random.default_rng(42))

# With saving:
rd = RunDirectory("runs/my-run-1")
ion_ckpt = run_ion_propagation(cfg, neutral_ckpt, run_dir=rd, verbose=True)

# Custom memory budget (default 1 GB):
ion_ckpt = run_ion_propagation(cfg, neutral_ckpt, max_bytes=100_000_000)
```

The `neutral_ckpt` argument is required (positional). The driver always
starts from its last column (matches the production single-pulse use
case where ionization happens at the end of the neutral stage).

### Two-process pipeline

The expected end-to-end pipeline is two scripts sharing a `RunDirectory`:

```python
# Script A: run_neutral.py
from i2_helium_md.presets import single_pulse_N2000
from i2_helium_md.simulation.neutral import run_neutral_propagation
from i2_helium_md.simulation.run_directory import RunDirectory

cfg = single_pulse_N2000(num_molecules=500, seed=42)
rd = RunDirectory("data/runs/test01")
run_neutral_propagation(cfg, run_dir=rd)
```

```python
# Script B: run_ion.py (later)
from i2_helium_md.simulation.ion import run_ion_propagation
from i2_helium_md.simulation.run_directory import RunDirectory

rd = RunDirectory("data/runs/test01")
cfg = rd.load_cfg()
neutral = rd.load_neutral(cfg=cfg)
run_ion_propagation(cfg, neutral, run_dir=rd)
# data/runs/test01/ion.npz now exists alongside cfg.json and neutral.npz
```

## Single-pulse vs non-single-pulse

The `cfg.single_pulse` flag controls how the ion stage runs — but the
semantics are the **opposite** of the neutral stage:

- **`single_pulse=True`** (default and the only supported mode here):
  the ion stage runs the full
  `num_internal = ceil(cfg.ion_simulation_time / cfg.dt_ion)`
  internal steps at fixed `dt_ion`. For the production preset
  (20 ps / 0.01 ps) this is 2000 steps; the thesis members run 500.005 ps
  (50 001 steps, the last at the 500 ps handover).
- **`single_pulse=False`**: the driver raises `NotImplementedError`.
  The MATLAB non-single-pulse branch uses a dt-switching scheme
  (`dt_fine`/`dt_coarse` + `switchtime`) to handle the long-time
  evolution after a pump-probe sequence. That scheme is out of scope
  for this stage of the project.

This matches the MATLAB:

```matlab
if single_pulse
    ion_simulation_time = 20;
    dt = 0.01;
    ion_timesteps = ceil(ion_simulation_time/dt);
else
    % dt_fine / dt_coarse / switchtime branch -- not ported
end
```

## Drag dispatch

When the config carries a drag-coefficient bundle, the driver runs the
TDDFT-calibrated **drag** path instead of the hard-sphere collision path. The
choice is made **once per run**, before the step loop:

```python
use_drag = cfg.drag_coefficients is not None
```

This predicate is both necessary (BAOAB cannot run without coefficients) and
already validated (a bundle passed `config.drag.check_drag_config` at config
load). There is no separate flag that could disagree with the coefficients'
presence: "drag run" means "has coefficients".

On the drag branch the driver:

1. calls `_check_drag_scope(cfg, ckpt.mass_kg)` (in
   `ion_propagation_step.py`), fed the **realized** initial ion mass, so its
   mass trip-wire checks what the stepper will actually integrate;
2. resolves the gate width with `drag_gate_steepness(cfg)`:
   `density_proportional` and `erf_tied` use `cfg.potential_steepness`,
   `erf_independent` (the thesis laws, 3.5 Å) uses `cfg.drag_gate_steepness`,
   and `sharp` is rejected;
3. builds `gamma_fn = partial(drag_gamma, coeffs=…, steepness=…)`;
4. for `biphasic`, resolves the dissociation ladder once
   (`dissociation_ladder.resolve_ladder`);
5. in the loop, per internal step:
   - `biphasic` only: runs the biphasic pre-step at the step seam (cooling,
     then ≤ 1 shed, then ≤ 1 pickup), which sets the post-jump mass `m⁺`;
   - **rebuilds the BAOAB closure** from the current mass (kg → amu) and
     runs `baoab_propagation_step`;
   - `biphasic` only: folds the pair binding `e_bind_pair_eV(n)` = −Σ(n)
     into `E_pot`, so the ±D₀ bookings close the 5-term invariant.

   ```python
   acc_fn = make_ion_accel_fn(cfg, state.mass_kg, droplet_radii, charge)
   step   = make_ion_baoab_step(state.mass_kg / U, droplet_radii, acc_fn, gamma_fn, T_eff=0.0)
   new    = baoab_propagation_step(state, step=step, cfg=cfg, droplet_radii=droplet_radii)
   ```

The collision branch (`ion_propagation_step` + `prev_distance` tracking) runs
whenever `drag_coefficients is None`. The drag branch needs no
`prev_distance`. It draws random numbers only in the biphasic pre-step: one
uniform per ion for evaporation, then one for pickup, in a frozen order. With
`mass_scenario="fixed"` it is deterministic.

## Auto-stride for memory budget

If the full-resolution checkpoint would exceed `max_bytes`, the driver
chooses an integer storage stride `K` such that storing every K-th
internal step keeps the checkpoint within the budget:

```
stride = ceil(num_internal_steps / max_storable_steps)
num_stored_steps = ceil(num_internal_steps / stride)
```

The internal loop **always** runs at full resolution (`dt_ion`).
Two reasons this matters more for ion than neutral:

1. The Mode-3 collision sampler relies on the previous internal step's
   per-atom displacement; skipping internal steps would corrupt the
   collision rate.
2. The mass-attachment RNG draw happens **every** internal step. With
   stride > 1 the stored `mass_history_kg` columns skip intermediate
   attachments, but the underlying step state still accumulates them
   correctly — so the mass at the last stored column is the true mass
   at that time, not "the mass after K MATLAB steps assuming none of
   the skipped attachments fired".

The state itself is carried as an `IonStepState` dataclass between
internal calls; only every K-th state is copied into the checkpoint
arrays.

### Memory estimates

Per-step bytes are higher than neutral because `IonCheckpoint` carries
more `(2N, T)` arrays than the neutral checkpoint (`mass_history_kg`,
`relative_loss_per_ps`, `number_of_collisions`, `E_mass_transfer_eV` and
the biphasic `n_shell` / `E_int_eV` histories are ion-only), plus a
`(T, 3)` `temperature_diagnostic` row per stored step that does not scale
with `N`. The table below dates from the hard-sphere port; the driver
computes the exact size.

| Run | N | t_ion | Internal steps | Full size | Stride | Stored | Saved size |
|---|---|---|---|---|---|---|---|
| Single-pulse demo | 4 | 0.1 ps | 10 | <0.1 MB | 1 | 10 | <0.1 MB |
| HeDFT 9 Å | 500 | 20 ps | 2000 | ~206 MB | 1 | 2000 | ~206 MB |
| HeDFT 9 Å | 2000 | 20 ps | 2000 | ~833 MB | 3 | 667 | ~277 MB |
| Long single-pulse | 2000 | 50 ps | 5000 | ~2080 MB | 7 | 715 | ~298 MB |

## Final-state fields

After the inner loop, the driver populates the post-loop fields of
`IonCheckpoint` from the *actual last internal step*:

```python
ckpt.positions_final_x[:] = state.x
ckpt.positions_final_y[:] = state.y
ckpt.positions_final_z[:] = state.z
ckpt.velocities_final_x[:] = state.vx
ckpt.velocities_final_y[:] = state.vy
ckpt.velocities_final_z[:] = state.vz
ckpt.mass_final_kg[:]      = state.mass_kg

# Per-molecule "did either ion of this pair end up outside the droplet?"
depth_final = sqrt(x^2 + y^2 + z^2) - droplet_radii_angstrom
ckpt.b_ion_outside[i] = (depth_final[atom1_i] > 0) | (depth_final[atom2_i] > 0)
```

When `stride == 1` the last stored column equals these final fields.
Under `stride > 1` they can differ: `positions_final_*` is from the
true end of the run, while `positions_x[:, -1]` is the most recent
strided snapshot.

`relative_loss_per_ps` is **not** populated by the driver; it stays as
zeros from `build_initial_ion_state`. Its physical meaning under our
hard-sphere mode-3 scope is undefined (the legacy MATLAB only uses it
in a different energy-loss model that we don't implement). It is
reserved for postprocessing.

## RunDirectory integration

If `run_dir` is provided:

1. The cfg is saved to `cfg.json` if not already present.
2. The checkpoint is saved to `ion.npz`.

This is the same auto-saving cfg behavior the neutral driver has, so
the two-process pipeline above works without manual cfg duplication.
The driver does NOT re-validate the cfg before saving — that's the
job of `load_ion_checkpoint(path, cfg=...)` on read.

## Scope checks

The driver fails fast if cfg requests an unsupported combination:

| Condition | Where it raises | Exception |
|---|---|---|
| `single_pulse=False` | `_check_scope_ion_driver` (driver) | `NotImplementedError` |
| `mass_scenario="biphasic"` without drag coefficients | `_check_scope_ion_driver` | `NotImplementedError` |
| `mass_scenario` not `fixed` or `biphasic`, or `drag_form` not in `REALIZED_FORMS`, on the drag branch | `_check_drag_scope` | `NotImplementedError` |
| `fixed` drag run whose realized mass is not within ≈ 8 amu of `m_eff_amu` | `_check_drag_scope` | `NotImplementedError` |

All of them fire before any expensive stepping. `SimConfig.validate` refuses
most inconsistent configs earlier, at load. The MATLAB scope flags that used to
be checked here (effusive dynamics, single ionisation, extra droplet charges,
highly charged iodine, collision modes 1 and 2) were removed in handover P5. A
stored `cfg.json` loads only with their inert value
(`config.migration.RETIRED_FIELDS`).

## What's inside

```
run_ion_propagation(cfg, neutral_ckpt, *, rng, run_dir, max_bytes, verbose, record_events)
├─ default_rng(cfg.seed) if rng is None
├─ _check_scope_ion_driver(cfg)           -- single_pulse=False / biphasic w/o drag -> raise
├─ _internal_step_count_ion(cfg)          -- ceil(ion_sim_time / dt_ion)
├─ _decide_stride_ion(N, internal_steps, cap)
├─ build_initial_ion_state(cfg, neutral_ckpt, num_steps_ion=stored, start_id=-1)
│    -- drag `fixed`: ion mass set to m_eff; biphasic: mass_initial_amu, n_shell, E_int(0)
├─ use_drag = cfg.drag_coefficients is not None
│    if use_drag: resolve_ladder (biphasic); _check_drag_scope(cfg, ckpt.mass_kg); gamma_fn + gate
├─ inner loop:
│    state  = ion_state_from_checkpoint_column(ckpt, 0)
│    charge = ones(2N)                    -- allocated once
│    for internal_id in 1..num_internal_steps-1:
│        if use_drag:                      -- BAOAB drag path
│            if cfg.mass_scenario == "biphasic":       -- biphasic pre-step (cooling, shed, pickup)
│                state = biphasic_step(state, rng=rng, cfg=cfg, droplet_radii=..., gate_steepness=...)
│                    (biphasic_step_fired + Stage1EventRecorder when record_events)
│            acc_fn = make_ion_accel_fn(cfg, state.mass_kg, droplet_radii, charge)
│            step   = make_ion_baoab_step(state.mass_kg/U, droplet_radii, acc_fn, gamma_fn, T_eff=0)
│            new    = baoab_propagation_step(state, step=step, cfg=cfg, droplet_radii=...)
│            if cfg.mass_scenario == "biphasic":       -- E_pot binding fold (5-term closure)
│                new.E_pot_eV += e_bind_pair_eV(new.n_shell, ..., ladder=ladder)
│        else:                             -- hard-sphere collision path
│            new = ion_propagation_step(state, ..., prev_distance, rng)
│            prev_distance = |new - state|
│        if internal_id % stride == 0:
│            write_ion_state_to_checkpoint_column(new, ckpt, next_storage_idx,
│                                                 mass_scenario=cfg.mass_scenario)
│            ckpt.temperature_diagnostic[next_storage_idx] = new.temperature_diagnostic
│            next_storage_idx += 1
│        state = new
│    if next_storage_idx < num_stored_steps:    -- defensive; unreachable
│        write_ion_state_to_checkpoint_column(state, ckpt, next_storage_idx,
│                                             mass_scenario=cfg.mass_scenario)
│        ckpt.temperature_diagnostic[next_storage_idx] = state.temperature_diagnostic
├─ _write_final_state(state, ckpt, cfg)
│    ├─ positions_final_*, velocities_final_*, mass_final_kg <- state
│    └─ b_ion_outside <- (atom1_outside | atom2_outside)
├─ _save_with_cfg_ion(ckpt, cfg, run_dir)  if run_dir is not None
└─ return ckpt
```

The two `ion_state_from_checkpoint_column` /
`write_ion_state_to_checkpoint_column` helpers live in
`simulation/ion_propagation_step.py` next to `IonStepState`, mirroring
the neutral helpers' placement next to `NeutralStepState` in
`simulation/propagation_step.py`.

## Tests

`tests/test_ion.py` covers:

- API contract (returns `IonCheckpoint`, output shapes match schema,
  time axis consistency, final state stored when `stride=1`)
- Mass history (column 0 equals neutral mass, monotonic non-decreasing
  under hard-sphere attachment, `mass_final_kg == mass_history_kg[:, -1]`
  for `stride=1`)
- Reproducibility (same explicit RNG seed → bit-identical checkpoint)
- Stride math and an end-to-end strided run under a tight `max_bytes`
- RunDirectory round trip and "do not overwrite existing cfg"
- Scope check (`single_pulse=False`)
- Energy bookkeeping (dissipation non-decreasing; with
  `mass_attach_probability=0.0`, total energy `E_kin + E_pot + E_dissip`
  is conserved to <1% over a short run)

The drag and biphasic paths are covered by `tests/test_baoab_propagation_step.py`,
`tests/test_biphasic_step.py` and the driver-level biphasic tests (5-term
invariant, event log, handover alignment).

The most informative regression guard is **energy bookkeeping with
attachment disabled**: with `mass_attach_probability=0.0` the only
energy sink is collisional dissipation captured in `E_dissip_eV`, so
the sum should be conserved up to leapfrog symplectic error
(~ppm/step). The 1% tolerance leaves headroom for the driver test's
short run length.

## Departures from MATLAB

1. **Auto-stride is new.** MATLAB stores every internal ion step and
   only downsamples after the loop with `reduction_timesteps`. The
   Python driver decides the stride up front, allocates the
   appropriately sized checkpoint, and never holds the full-resolution
   trajectory in memory.
2. **`single_pulse=False` raises rather than running pump-probe.** The
   MATLAB dt-switching branch is intentionally unimplemented; raising
   loudly is preferable to silently using a single `dt_ion` for a
   different physics scenario.
3. **t=0 energy bookkeeping fixes are preserved.** `build_initial_ion_state`
   already corrects two MATLAB t=0 bugs (E_kin missing v_z and squared,
   E_pot using 2D radius and missing partner Coulomb). The driver does
   not touch these — it just runs `ion_propagation_step` from t=0
   onward, where the MATLAB code already used the correct formulas.
4. **`b_ion_outside` shape change.** MATLAB stores per-atom `(2N,)`;
   the Python `IonCheckpoint` schema declares per-molecule `(N,)`. The
   driver reduces with a per-molecule **OR** rule: the molecule counts
   as having an ion outside if either of its two atoms has
   `depth > 0` at the final state.
5. **`relative_loss_per_ps` left as zeros.** MATLAB only ever saves a
   scalar `relative_ion_energy_loss_per_ps` config value, but the
   Python schema declares `(2N, T)`. Under our hard-sphere mode-3
   scope this field has no defined per-step semantics, so the driver
   leaves it zero and defers any meaningful population to postprocess.
6. **Final state always stored.** Same guarantee as the neutral driver:
   `positions_final_*` etc. are populated from the actual last internal
   step, even if it's not aligned with the storage stride.