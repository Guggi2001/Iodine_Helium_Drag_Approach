# The `pickup.py` module

> Module `i2_helium_md/physics/pickup.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

Inside the droplet the I⁺Heₙ complex **gains** helium. This module is that
gain channel of the biphasic mass model: one Poisson draw per ion and step and,
when it fires, the capture of one He atom with its momentum and energy
bookkeeping.

It is a storage-free primitive. It takes the current `(n, v, m)` and an
injected RNG, and returns the state after the event and the two energy
increments. It does no integration, keeps no `E_int`, and does not close the
energy ledger; the driver does that.

## Position in the dependency chain

```
physics/helium_density.py        ρ̂, the density gate
physics/mass_jump.py             capture: the momentum-conserving reset
physics/internal_energy_budget.py  dE_int_pickup_eV: the heat kept by the complex
   ↓
physics/pickup.py                ← THIS MODULE
   ↓
simulation/ion_propagation_step.py   channel 3 of the biphasic step (after cooling and evaporation)
```

## Governing equations

```
λ        = λ₀ · ρ̂(depth) · (1 − n/n*)₊^p         [ps⁻¹]   Langmuir-capped rate
P_attach = 1 − exp(−λ·dt)                        Poisson → one Bernoulli draw per step
on fire:   n → n + 1,   m → m + m_He
           v⁺ = m·v⁻ / (m + m_He)                (He captured at rest)
           ΔE_int = f_ret · D₀(n+1)              [eV]
           ΔE_mass_transfer = ½ · m·m_He/(m + m_He) · ‖v⁻‖²
```

- **Rate.** Density only: a resting ion still picks up helium, which rules out
  a pure sweeping (∝ v) or dwell-time (∝ 1/v) form. The cap stops the gain at
  the full first shell n* = 21.
- **Thesis values.** λ₀ = 0.9 ps⁻¹, p = 1, f_ret = 0.1
  ([../calibration.md](../calibration.md) §Parameter provenance).
- **Two separate injections.** The capture defect goes to `E_mass_transfer`,
  the retained heat to `E_int`. The rest of `D₀(n+1)` goes to the bath
  (`E_dissip`), booked by the driver. Nothing is counted twice.

### Dimensional check

| quantity | units | check |
|---|---|---|
| `λ₀`, `λ` | ps⁻¹ | `ρ̂` and the occupancy factor are dimensionless ✓ |
| `λ·dt` | dimensionless | ps⁻¹ · ps ✓ |
| `v⁺` | Å/ps | amu · Å/ps / amu ✓ |
| `ΔE_mass_transfer` | amu·Å²/ps² | reduced mass · velocity² (the `mass_jump` convention) ✓ |
| `ΔE_int` | eV | dimensionless · eV ✓ |

## Public API

| function / type | returns | note |
|---|---|---|
| `lambda_attach(rho_ratio, n, *, lambda0, n_star=21, p=1.0, cap="langmuir")` | λ [ps⁻¹] | `cap="none"` is the density-only limit |
| `attach_probability(lambda_attach_per_ps, dt_ps)` | P_attach in [0, 1] | saturates to exactly 1.0 |
| `pickup_step(*, rng, n, v, m_amu, rho_ratio, lambda0, f_ret, kappa, dt_ps, ...)` | `PickupResult` | one ion, one scalar draw |
| `pickup_step_components(*, rng, n, vx, vy, vz, m_amu, rho_ratio, ...)` | tuple of `(M,)` arrays | the ensemble form, one vectorised draw |
| `PickupResult` | frozen record | `n_plus`, `m_plus_amu`, `v_plus`, `dE_int_eV`, `dE_mass_transfer`, `fired` |

The ensemble tuple is `(n_plus, m_plus_amu, vx_plus, vy_plus, vz_plus,
dE_int_eV, dE_mass_transfer, fired)`. A non-fired ion keeps its state and gets
zero increments. `ladder` threads a tabulated ladder to the heat term.

## Design points

- **Fail loud on a silent shut-off.** λ₀ < 0, ρ̂ < 0, p < 0 or n* ≤ 0 raise
  `ValueError`: each would make the channel never fire (P < 0) or fire every
  step (inf or NaN), without any error. p = 0 makes the cap inert, the same as
  `cap="none"`.
- **RNG contract.** The RNG is injected. `pickup_step` draws one
  `rng.random()`, `pickup_step_components` one `rng.random(size=M)`, and the
  two consume the same stream. The draw order across channels is fixed by the
  driver, not here.
- **One capture formula.** The reset is delegated to `mass_jump.capture`
  (Principle 1); the heat to `internal_energy_budget.dE_int_pickup_eV`.
- **Removed options.** The sweeping and dwell-time rates and a thermal capture
  velocity were never used and were removed in handover P5.

## Regression tests

These are locked in by `tests/test_pickup.py`:

| Quantity | Expected | Tolerance |
|---|---|---|
| `attach_probability`: closed form, rare-event limit λ·dt, monotone, in [0, 1], dt = 0 never fires | as stated | approx / exact |
| `lambda_attach`: linear Langmuir at p = 1, zero at and above n*, sharper for p > 1, monotone in n, zero at ρ̂ = 0 | as stated | approx |
| Bad cap, p < 0, n* ≤ 0, ρ̂ < 0 rejected; p = 0 inert | as stated | exact |
| On fire: n + 1, m + m_He, reset equal to `mass_jump.capture`, heat equal to `dE_int_pickup_eV` | match | approx |
| No fire: identity with an independent velocity copy; closed gate and full shell never fire | as stated | exact |
| Poisson moments: fire count against λ·t; ensemble fire fraction against P | match | Monte-Carlo bands from the sample size |
| Scalar and ensemble forms consume the same RNG stream and agree ion by ion | identical | exact |
