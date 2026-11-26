# The `mass_jump.py` module

> Module `i2_helium_md/physics/mass_jump.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

When the complex sheds or captures one He atom, its mass jumps by `m_He`. The
velocity and the energy ledger must jump consistently, or the five-term
invariant of [../physics.md](../physics.md) §4 breaks. This module holds the
three jump operators, and nothing else: no integration, no rates, no drag.

| operator | event | velocity | ledger term `ΔE_mass_transfer` |
|---|---|---|---|
| `continuous_velocity_shed` | shed, He leaves co-moving (thesis) | unchanged | `+½·m_He·‖v⁻‖²` |
| `cold_shed` | shed, He left at rest | `v⁺ = m/(m − m_He)·v⁻` | `−½·m·m_He/(m − m_He)·‖v⁻‖²` |
| `capture` | pickup, He captured at rest | `v⁺ = m·v⁻/(m + m_He)` | `+½·m·m_He/(m + m_He)·‖v⁻‖²` |

## Position in the dependency chain

```
physics/constants.py        MASS_HE_AMU
   ↓
physics/mass_jump.py        ← THIS MODULE
   ↓
physics/evaporation.py      the shed operator of the selected convention
physics/pickup.py           capture
simulation/detection_stage.py  shed operator in the event loop
```

After a jump the driver rebuilds the BAOAB step at the new mass `m⁺`, so the
next O-step damps with `exp(−γ·dt/m⁺)` ([baoab.md](baoab.md)).

## Governing equations

Each operator conserves momentum of the complex plus the He atom, and books the
kinetic energy that leaves the tracked complex:

- **Co-moving shed.** The He leaves at the complex velocity, so `v⁺ = v⁻` and
  the complex loses exactly the lab-frame kinetic energy the He carries,
  `½·m_He·‖v⁻‖²`. There is no reduced-mass term, because the He leaves at
  exactly `v⁻`. This is `evaporation_shed_convention = "co_moving"`.
- **Cold shed.** A He at rest carries no momentum, so the remaining complex
  speeds up by the factor `m/(m − m_He)`. The ledger term is the negative of the
  kinetic-energy rise, in the exact reduced-mass form.
- **Capture.** The He merges with the complex at rest, and the centre of mass
  moves at `m·v⁻/(m + m_He)`. The kinetic energy lost to the merge is the
  positive reduced-mass defect. A capture velocity `u_He ≠ 0` is accepted by
  the signature but never used.

The one reduced-mass coefficient `½·m·m_He/m⁺` serves cold shed and capture
(`m⁺ = m ∓ m_He`); each call site applies the sign. At n = 1 the exact form
differs from the heavy-ion limit `½·m_He·v²` by about 3 %.

### Dimensional check

| quantity | units | check |
|---|---|---|
| `m`, `m_He`, `m⁺` | amu | ✓ |
| `m/(m − m_He)` | dimensionless | ✓ |
| `v`, `v⁺` | Å/ps | ✓ |
| `ΔE_mass_transfer` | amu·Å²/ps² | amu · (Å/ps)² ✓; the driver converts to eV |

## Public API

| function / type | form |
|---|---|
| `continuous_velocity_shed(v_minus, m_minus_amu, *, m_he_amu, n_removed=1)` | → `ShedResult` |
| `continuous_velocity_shed_components(vx, vy, vz, m_minus_amu, ...)` | → `(vx⁺, vy⁺, vz⁺, m⁺, ΔE)` |
| `cold_shed(v_minus, m_minus_amu, *, m_he_amu)` | → `ShedResult` |
| `cold_shed_velocity_components(vx, vy, vz, m_minus_amu, ...)` | → `(vx⁺, vy⁺, vz⁺, m⁺, ΔE)` |
| `capture(v_minus, m_minus_amu, *, m_he_amu, u_he=0.0)` | → `CaptureResult` |
| `capture_velocity_components(vx, vy, vz, m_minus_amu, ...)` | → `(vx⁺, vy⁺, vz⁺, m⁺, ΔE)` |
| `kick_factor(m_minus_amu, m_he_amu)` | `m/(m − m_He)`; used only by the tests |

`ShedResult` and `CaptureResult` are frozen records with `v_plus`,
`m_plus_amu` and `dE_mass_transfer`. The component forms accept a uniform
scalar mass or a per-ion array, because the channels fire per ion and the
masses diverge.

## Design points

- **Mechanical units only.** amu, Å/ps and amu·Å²/ps², as in `baoab.py`; the eV
  conversion belongs to the driver.
- **Fail loud.** A shed needs `m − n_removed·m_He > 0` for every ion; a capture
  needs `m > 0`. Non-finite masses or velocities, `m_He ≤ 0` and a non-integer
  or non-positive `n_removed` raise `ValueError`. Every result is a new array.
- **Mass-agnostic in the drag sense.** The module never sees γ; mass enters only
  as the shed or captured quantity.

## Regression tests

These are locked in by `tests/test_mass_jump.py`:

| Quantity | Expected | Tolerance |
|---|---|---|
| Co-moving shed: v unchanged, m − m_He; momentum and kinetic energy of complex + He conserved | as stated | exact / machine precision |
| Cold shed: momentum conserved, one He lighter, direction preserved | as stated | machine precision |
| Kick factor against the tabulated values (4 figures); telescoping product = endpoint mass ratio | match | rel 1e-12; abs 5·10⁻⁴ against the table |
| Cold-shed ledger: negative of the exact KE rise, ≤ 0; ~3 % from the heavy-ion form at n = 1; heavy-ion limit for large m | as stated | approx |
| Capture: exact reset, mass gain, positive defect equal to the reduced-mass form and to the mechanical KE loss | as stated | approx |
| Capture then cold shed restores the mass; components match the scalar form per ion | as stated | exact / approx |
| Guards: masses, non-finite inputs, removed count | `ValueError` | exact |
