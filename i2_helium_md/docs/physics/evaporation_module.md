# The `evaporation.py` module

> Module `i2_helium_md/physics/evaporation.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

A hot I⁺Heₙ complex **loses** helium by evaporation. This module is that loss
channel of the biphasic mass model: an energy-gated RRK rate for shedding the
top rung, one Bernoulli draw per ion and step, and on a fire the shed with its
energy bookkeeping.

Like [pickup_module.md](pickup_module.md) it is a storage-free primitive: it
takes `(E_int, n, v, m)` and an injected RNG and returns the state after the
event and the two energy increments. It does not integrate, store `E_int` or
close the ledger.

The same rate `k(E_int, n)` drives Stage I (one Bernoulli draw per step) and
the detection stage (exact Gillespie waiting times).

## Position in the dependency chain

```
physics/dissociation_ladder.py     D₀(n), Σ(n)
physics/mass_jump.py               cold_shed / continuous_velocity_shed
physics/internal_energy_budget.py  dE_int_shed_eV: the drain −D₀(n)
   ↓
physics/evaporation.py             ← THIS MODULE
   ↓
simulation/ion_propagation_step.py channel 2 of the biphasic step (after cooling)
simulation/detection_stage.py      rrk_rate in the event loop to 8.53 µs
```

## Governing equations

```
n ≥ 2:   k = ν · (1 − D₀(n)/E_int)^(s−1)     for D₀(n) < E_int < Σ(n)
         k = 0                                 otherwise
n = 1:   k = ν   for E_int > D₀(1),  else 0    (direct dissociation)
n ≤ 0:   k = 0
P_shed = 1 − exp(−k·dt)
on fire: n → n − 1,  m → m − m_He,  ΔE_int = −D₀(n)
```

- **Lower bound.** Below the top rung the complex cannot afford the bond, and
  the bracket is exactly zero.
- **Upper bound: the self-bound gate.** While `E_int > Σ(n)` the complex is net
  unbound and only the droplet holds it, so shedding is suppressed. The gate
  has no parameter. `gate_lifted=True` removes it, ion by ion; the driver sets
  it outside the droplet under `self_bound_gate_release = "decoupled"` (the
  thesis runs, [../physics.md](../physics.md) §4).
- **No avalanche.** `k ≤ ν` always, so at most about ν·dt sheds per step.
- **n = 1.** The diatomic has one mode (`3n − 3 = 0`), so the statistical
  picture ends there. The last atom leaves at rate ν once the complex is hotter
  than its one remaining bond.
- **Mode count s.** The classical count is `s = 4` at n = 2 and `3n − 3` above
  (60 at n = 21), from `effective_dof`. It freezes the cascade near n ≈ 20, so
  the thesis runs override it with `evap_rrk_dof` = 8 for every n ≥ 2 (RQ6).
- **ν = 2.42 ps⁻¹** (`constants.NU_EVAP_PER_PS`), from the I⁺–He stretch
  frequency ([../calibration.md](../calibration.md) §Parameter provenance).

**Shed convention.** `shed_convention = "co_moving"` (the thesis value) keeps
the velocity and books the kinetic energy the leaving He carries,
`+½·m_He·‖v‖²`, to `E_mass_transfer`. `"cold"` (the default) uses the
momentum-conserving reset with the He left at rest, which kicks the velocity up
by `m/(m − m_He)`. The jump chain in `(E_int, n)` does not read v or m, so a
fixed seed gives the same fires under both.

### Dimensional check

| quantity | units | check |
|---|---|---|
| `ν`, `k` | ps⁻¹ | `(1 − D₀/E_int)` dimensionless ✓ |
| `k·dt` | dimensionless | ps⁻¹ · ps ✓ |
| `D₀`, `Σ`, `E_int`, `ΔE_int` | eV | ✓ |
| `ΔE_mass_transfer` | amu·Å²/ps² | mass · velocity² ✓ |

## Public API

| function / type | returns | note |
|---|---|---|
| `rrk_rate(E_int_eV, n, *, nu, kappa, evap_rrk_dof=None, ladder=None, gate_lifted=False, ...)` | k [ps⁻¹] | encodes every gate; a draw needs only `u < P_shed` |
| `shed_probability(k_per_ps, dt_ps)` | P_shed in [0, 1] | |
| `effective_dof(n)` | s | n ≥ 2 only; n = 1 raises (it uses the direct branch) |
| `gate_margin_eV(E_int_eV, n, ...)` | `E_int − Σ(n)` [eV] | a diagnostic; < 0 is self-bound |
| `is_self_bound(E_int_eV, n, ...)` | bool | the n ≥ 2 diagnostic, not the fire predictor at n = 1 |
| `evaporation_step(*, rng, E_int_eV, n, v, m_amu, nu, kappa, dt_ps, ...)` | `EvaporationResult` | one ion, one scalar draw |
| `evaporation_step_components(*, rng, E_int_eV, n, vx, vy, vz, m_amu, ...)` | tuple of `(M,)` arrays | the ensemble form |

`EvaporationResult` and the ensemble tuple have the same fields as the pickup
ones: `n_plus`, `m_plus_amu`, the velocity, `dE_int_eV`, `dE_mass_transfer`,
`fired`.

## Design points

- **Unconditional draw.** Both step forms draw their uniform every step, even
  for a suppressed ion (P = 0). The scalar form therefore stays the ion-by-ion
  oracle for the ensemble form, and lifting the gate does not shift the stream.
- **Guarded arithmetic.** The bracket never forms `0/0`, `0⁰` or a negative
  power; NaN `E_int` gives k = 0. A bare ion (n = 0) rides the k = 0 path, and
  the tabulated lookups are clamped to n ≥ 1 so they do not raise there.
- **Fail loud.** ν < 0, an override s < 1, fractional or negative n and an
  unknown shed convention raise `ValueError`.

## Regression tests

These are locked in by `tests/test_evaporation.py`,
`tests/test_evaporation_shed_convention.py` and `tests/test_self_bound_gate_release.py`:

| Quantity | Expected | Tolerance |
|---|---|---|
| `effective_dof`: 4 at n = 2, 6 at n = 3, 60 at n* = 21; n ≤ 1 and fractional n raise | as stated | exact |
| `rrk_rate`: zero below D₀(n), positive and < ν in band, monotone in E_int, zero above Σ(n) | as stated | exact / approx |
| n = 1 direct branch: ν when hot, 0 when cold; the s override leaves it unchanged | as stated | exact |
| Gate margin and `is_self_bound` flip at Σ(n) | as stated | exact |
| Fire path equals the shed operator plus the K1 drain; two separate ledger channels | match | approx |
| One unconditional draw per step; scalar and ensemble consume the same stream | identical | exact |
| Fire fraction against P_shed | match | Monte-Carlo band from the sample size |
| `co_moving` keeps v and books a positive ledger; `cold` kicks v up; same seed, same fires | as stated | approx / exact |
| Lifted gate: the RRK bracket for a self-unbound ion, no change in band or at n ≤ 1, per-ion mask | as stated | exact |
| Form-U table fed back through `tabulated`: rates and margins | bit-identical | exact |
