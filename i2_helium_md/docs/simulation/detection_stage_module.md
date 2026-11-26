# The `detection_stage.py` module

> Module `i2_helium_md/simulation/detection_stage.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

Stage I (the ion MD with drag and the biphasic channels) ends at the handover,
`t_h` = 500 ps. The detector records the ions 8.53 µs later, and the
evaporation cascade keeps running all that time. Integrating 8.5 µs with a
0.01 ps step would cost 10⁹ steps per run, and most of it is nothing but
waiting for the next shed.

This module is **Stage 3**: it continues the cascade from the handover to
`cfg.detection_time_ps` with an **event-driven (Gillespie) solver**. Each ion
draws exponential waiting times between sheds, so there is no timestep and no
discretisation bias. It is an exact solver of the same mechanism, not new
physics, under conditions it checks for every ion (the handover guard below).
It also classifies the ions still in the droplet and applies the residual
Coulomb closure.

## Position in the dependency chain

```
simulation/ion.py, ion_propagation_step.py   the seed: final column of ion.npz
simulation/checkpoint.py                     seed guards, stage-private RNG stream
physics/evaporation.py                       rrk_rate, verbatim
physics/mass_jump.py, internal_energy_budget.py   shed operator, K1 drain
physics/coulomb_closure.py                   asymptotic Coulomb velocities
physics/helium_density.py                    ρ̂ for the handover guard
   ↓
simulation/detection_stage.py   ← THIS MODULE
   ↓
simulation/battery.py           run_member writes <run_dir>/detection.npz
postprocess/                    detected_view, size_distribution, battery_score, tier2_confirmation
scripts/post_processing/        the detection-based thesis figures and tables
```

## The stage, step by step

`run_detection_stage(seed_ckpt, cfg, *, rng=None, save_path=None)`:

1. **Checks.** `detection_stage_enabled` must be True and
   `check_detection_config` must pass. The seed must be a biphasic
   checkpoint whose last stored column is the final state (stride guard), and
   `detection_time_ps` must lie after the realised `t_h`.
2. **Handover guard (P1–P3).** The stage never calls pickup, drag or cooling,
   so it must verify, ion by ion, that they are physically dead over the
   remaining flight `Δt = t_detect − t_h`:
   - exposure, for every ion: `ρ̂ · max(λ₀, 1/τ) · Δt ≤ EPS_DRAIN`;
   - cooling, for every ion not at its energetic floor:
     `ρ̂_cool · Δt / τ ≤ EPS_DRAIN`, with `ρ̂_cool = ρ̂` under
     `density_scaled` and 1 under `none`.

   `EPS_DRAIN` = 10⁻⁶ is a defensive bound, not a knob: the erf density
   underflows to exactly 0 for an ejected ion, so the guard passes by a huge
   margin or fails loudly on an ion still in the bubble.
3. **Retained classes.** The violators are handled by
   `detection_droplet_retained_policy`:

   | policy | bound violator | unbound violator |
   |---|---|---|
   | `refuse` (default) | raises | raises |
   | `exclude` | `droplet_retained` | raises |
   | `exclude_all_coupled` (thesis) | `droplet_retained` | `droplet_retained_marginal` |

   "Bound" is the conservative escape criterion `escape_energetics`: total
   energy below the effective-potential barrier, angular momentum and the
   partner's Coulomb push included, so the ion cannot escape at any relaxation
   length. That class is physics. The marginal class is a **modelling
   exclusion**: free in energy but still coupled to the helium at the
   handover. Both stay in the result with their handover state and are never
   scored.
4. **Marginal-partner safeguard.** A marginal ion whose partner escaped raises:
   marginal ions have only been seen as trapped pairs, so this signals an
   escaper cut off by too early a handover. Raise `ion_simulation_time` then.
5. **Coulomb closure.** Under `detection_coulomb_closure = "partner_aware"`
   (thesis), each free ion first gets its exact asymptotic Coulomb velocity
   ([../physics/coulomb_closure_module.md](../physics/coulomb_closure_module.md)):
   two-body if both fragments are free, fixed-centre if the partner is
   retained. The ion books `ΔE_pot = −ΔE_kin`, so its ledger stays exact. A
   closed ion must sit on the flat well plateau,
   `|U(depth) − E_bind| ≤ CLOSURE_WELL_TOL_EV` = 10⁻⁶ eV, or the stage raises.
6. **Event loop**, per ion in ion-major order:
   - `k = rrk_rate(E_int, n)` with the configured ladder, s, ν and the gate
     release ([../physics/evaporation_module.md](../physics/evaporation_module.md));
   - `k = 0` ends the ion in a permanent state;
   - otherwise draw `Δt = −ln(u)/k`; past `t_detect` the ion is
     `time_exhausted`;
   - otherwise fire: `n → n − 1`, the shed operator of
     `evaporation_shed_convention`, the drain `E_int −= D₀(n)` and the fold
     `E_pot += D₀(n)`.

   `n` falls with every fire, so the loop always ends. Positions are not
   propagated; velocities change only at a fire.

### Why the event loop is exact

Under the verified guard, `E_int` is constant between sheds, so the mechanism
reduces to a Markov jump chain at the rate `k(E_int, n)`. The self-bound margin
`E_int − Σ(n)` does not change across a shed, so under
`self_bound_gate_release = "never"` a suppressed ion stays suppressed forever.
Under `"decoupled"` (thesis) the gate is lifted outside the droplet, as in
Stage I, and a net-unbound complex boils off to bare I⁺; no `suppressed` state
arises. The Stage-I per-step Bernoulli draw `P = 1 − exp(−k·dt)` is the
approximation of this process, which it approaches as dt → 0.

### Ledger

Per fire the drain `−D₀` cancels the fold `+D₀`, and the shed operator's
`ΔE_mass_transfer` cancels its change of `E_kin`. `E_dissip` never moves (no
cooling). The five-term invariant of [../physics.md](../physics.md) §4
therefore closes across the stage boundary, checkable from `detection.npz`
alone.

## Terminal states (`STATE_REASONS`)

| reason | meaning | scored |
|---|---|---|
| `frozen` | at the energetic floor, `k = 0` for good (includes bare I⁺) | yes |
| `time_exhausted` | the cascade is still live at `t_detect`: the in-flight snapshot | yes |
| `suppressed` | net self-unbound complex at its handover n; only under `"never"` | yes |
| `droplet_retained` | provably bound in the droplet (physics) | no |
| `droplet_retained_marginal` | still helium-coupled, not bound (modelling exclusion) | no |

`RETAINED_REASONS` holds the two retained classes, and every consumer reads
that one constant. `DetectionResult.detected_mask` excludes them; every
numeric read over the detected ensemble must use it.

## The artifact: `detection.npz`

`DetectionResult` is a frozen dataclass, written by `save_detection_result`
and read by `load_detection_result` (`allow_pickle=False`; schema version 1,
independent of the `IonCheckpoint` schema; fields, offsets and reasons are
validated on load).

| field | shape | content |
|---|---|---|
| `num_molecules`, `t_handover_ps`, `detection_time_ps` | scalars | N, `t_h`, `t_detect` [ps] |
| `n_detected`, `E_int_detected_eV`, `mass_detected_kg` | (2N,) | terminal n, E_int [eV], mass [kg] |
| `vx/vy/vz_detected` | (2N,) | terminal velocity [Å/ps] |
| `E_kin/E_pot/E_dissip/E_mass_transfer_detected_eV` | (2N,) | terminal ledger [eV] |
| `state_reason` | (2N,) str | one of `STATE_REASONS` |
| `event_offsets` | (2N+1,) | ion i's events are `slice(offsets[i], offsets[i+1])` |
| `event_time_ps`, `event_pre_shed_n`, `event_dE_int_eV`, `event_dE_bind_fold_eV`, `event_dE_mass_transfer_eV` | (num_events,) | one row per shed |

`terminal_n` is an alias of `n_detected` for the size-distribution readers.
The event times allow a later re-read at an earlier detection time, but not at
a later one: events beyond `t_detect` were never drawn.

## RNG contract

The stage uses its own stream, `SeedSequence((cfg.seed, DETECTION_STREAM_KEY))`
(`stage_stream_rng`), so no Stage-I stream is touched. Draws are per ion, in
ion-major order, one uniform per waiting time. The number of draws depends on
the data, which is allowed because the stream belongs to this stage alone.

## Configuration

| field | thesis value | default |
|---|---|---|
| `detection_stage_enabled` | True | False |
| `detection_time_ps` | 8.53 × 10⁶ | None (required when enabled) |
| `detection_droplet_retained_policy` | `exclude_all_coupled` | `refuse` |
| `detection_coulomb_closure` | `partner_aware` | `none` |
| `self_bound_gate_release` | `decoupled` | `never` |
| `evaporation_shed_convention` | `co_moving` | `cold` |

`partner_aware` requires `co_moving` and an enabled stage (`check_detection_config`).

## Regression tests

These are locked in by `tests/test_detection_stage.py`,
`tests/test_detection_coulomb_closure.py`, `tests/test_self_bound_gate_release.py`
and `tests/test_evaporation_shed_convention.py`:

| Quantity | Expected |
|---|---|
| First event time against the hand formula; default stream derivation pinned; zero draws on a permanent seed | match / exact |
| Permanent lanes: frozen, suppressed, bare, RRK underflow → frozen, time_exhausted | as stated |
| Guards: disabled stage, non-biphasic seed, stale column, detection before handover, live in-bubble ion, live ungated ion | raise |
| Policies: `refuse` keeps the guard; `exclude` classifies bound ions (also the centrifugal resonance and the partner's Coulomb push); `exclude_all_coupled` makes unbound coupled ions marginal | as stated |
| Bound and marginal classes stay decomposed, round-trip, and are excluded everywhere | as stated |
| Multi-event occupancy matches the hypoexponential distribution | Monte-Carlo band |
| Shed kick and mass in lockstep; five-term closure across the stage boundary | exact / approx |
| Artifact round trip; wrong schema, missing field, corrupt offsets rejected | exact |
| A Form-U table fed back through `tabulated` | byte-identical |
| Coulomb closure, gate release and shed convention inside the stage | see the physics pages |
