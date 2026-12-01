# The `stage1_events.py` module

> Module `i2_helium_md/simulation/stage1_events.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

The ion checkpoint `ion.npz` stores the state only every K-th step (the
memory stride of [ion_module.md](ion_module.md)). Between two stored columns
an ion can shed, pick up, or cross the droplet surface, and the checkpoint
cannot say when. The shed-timing analysis of the thesis
(`THESIS_DISCUSSION.md` §16, tag thesis-final) needs exactly that.

This module records **every discrete event of Stage I at the internal step
`dt_ion`**, independent of the stride, into a sidecar file `stage1_events.npz`
next to `ion.npz`:

- **events**: one row per shed or pickup;
- **crossings**: one row per sign change of the depth `r − R`.

It is a sidecar on purpose: the `IonCheckpoint` schema stays unchanged.

## Position in the dependency chain

```
(numpy only)
   ↓
simulation/stage1_events.py      ← THIS MODULE
   ↓
simulation/ion.py                Stage1EventRecorder inside the step loop (record_events=True)
simulation/battery.py            every thesis member runs with record_events=True
scripts/post_processing/thesis/production_g13_shed_timing.py   load_stage1_events, replay_n_shell
```

## Layout of `stage1_events.npz`

| field | dtype, shape | meaning |
|---|---|---|
| `num_atoms` | int | 2N, the number of ions |
| `dt_ps` | float | the internal step `dt_ion` [ps] |
| `event_ion`, `event_step` | int64, (E,) | ion index; internal step k |
| `event_time_ps` | float64, (E,) | `t_{k−1}`, the pre-step time at which the event is applied |
| `event_kind` | int8, (E,) | `KIND_SHED` = 0, `KIND_PICKUP` = 1 |
| `event_n_before`, `event_n_after` | int16, (E,) | occupancy before and after; they differ by exactly 1 |
| `event_x/y/z_angstrom`, `event_depth_angstrom` | float64, (E,) | the pre-step position the channels read [Å] |
| `crossing_ion`, `crossing_step` | int64, (C,) | ion index; internal step k |
| `crossing_time_ps` | float64, (C,) | interpolated time of `depth = 0` inside the step |
| `crossing_direction` | int8, (C,) | +1 outward, −1 inward |
| `stage1_events_schema_version` | int | 1, independent of the checkpoint schema |

## Conventions

- **Steps.** Internal step k (1-based, the driver's `internal_id`) advances
  `t_{k−1} → t_k`. The biphasic channels act at its pre-step seam, at time
  `t_{k−1}` and positions `x(t_{k−1})`. The stored column of step k holds the
  state after the events and after BAOAB, at `t_k`.
- **Same-step shed and pickup.** One ion can do both in one step. It gets two
  rows, shed first (the frozen draw order of
  [ion_propagation_step_module.md](ion_propagation_step_module.md)), so the
  shed's `n_after` is the pickup's `n_before`.
- **Outside.** An ion is outside where `depth > 0`, the same rule as the
  `decoupled` gate release ([../physics.md](../physics.md) §4). A crossing in
  step k lies in `(t_{k−1}, t_k]`; its time is the linear interpolation
  `t_{k−1} + dt·d₀/(d₀ − d₁)` of the depths before and after.
- **RNG-free.** The recorder reads only flags and positions the step already
  computed and draws no random numbers, so a run with the log is
  byte-identical to one without.

## Public API

```python
from i2_helium_md.simulation.stage1_events import (
    STAGE1_EVENTS_FILENAME,   # "stage1_events.npz"
    Stage1EventLog,           # frozen dataclass of the arrays above, validated
    Stage1EventRecorder,      # record_step(...), record_crossings(...), finish()
    replay_n_shell,           # (log, n_initial, steps) -> n at those steps, (2N, S)
    save_stage1_events, load_stage1_events,
)
```

- **`Stage1EventLog`** checks on construction that each group has equal-length
  1-D arrays, that ion indices are in `[0, 2N)`, that `n_after − n_before` is −1
  for a shed and +1 for a pickup, and that directions are ±1.
- **`replay_n_shell`** rebuilds the occupancy at any internal step from the
  initial column plus the net events, which is how a test checks the log
  against the stored `n_shell` columns.
- **`load_stage1_events`** loads with `allow_pickle=False` and fails on a
  missing file, a wrong schema version, or missing or unknown fields.
- `run_ion_propagation(..., record_events=True)` needs a `run_dir` and the
  biphasic drag path; it raises otherwise.

## Regression tests

These are locked in by `tests/test_stage1_events.py`:

| Quantity | Expected | Tolerance |
|---|---|---|
| Same-step shed then pickup chains the occupancy | as stated | exact |
| Crossing time is the interpolated zero of the depth | match | approx |
| Recording is RNG-free: the checkpoint is bit-identical with and without | identical | exact |
| The log replays every stored `n_shell` column; crossings match the stored depth signs | match | exact |
| Event rows carry the pre-step time | as stated | exact |
| Save / load round trip | identical | exact |
| `record_events` without `run_dir`, or with fixed mass | raises | exact |
