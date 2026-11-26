# The `internal_energy_budget.py` module

> Module `i2_helium_md/physics/internal_energy_budget.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

The internal energy `E_int` of the I⁺Heₙ complex is what drives evaporation.
It changes through four channels: the deposit at the Coulomb onset, heating by
pickup, the drain of each shed and Newton cooling. This module supplies the
per-event arithmetic of the first three. Cooling is in
[solvation_cooling_module.md](solvation_cooling_module.md).

No reservoir state lives here; the driver keeps `E_int` per ion. The module is
pure energetics: no RNG, no mass, no velocity.

## Position in the dependency chain

```
physics/dissociation_ladder.py   D₀(n), Σ(n)
physics/solvation_cooling.py     the binding split (for the reconstruction)
   ↓
physics/internal_energy_budget.py ← THIS MODULE
   ↓
physics/pickup.py                dE_int_pickup_eV
physics/evaporation.py           dE_int_shed_eV
simulation/ion_initial_state.py  e_int_onset_eV, sigma_partition_factor
simulation/ion_propagation_step.py  pickup_bath_release_eV
simulation/detection_stage.py    dE_int_shed_eV
```

## Governing equations

```
S2 onset:   E_int(0) = f_int · E_avail · (Σ(n₀)/Σ(n*))^p        p = 0 or 1
S1 pickup:  ΔE_int   = +f_ret · D₀(n+1)        bath: (1 − f_ret) · D₀(n+1)
K1 shed:    ΔE_int   = −D₀(n)
floor:      f_int^floor = Σ(n*) / E_avail       (advisory)
```

- **Index convention.** A pickup forms the bond at rung n+1, so it releases
  `D₀(n+1)` with n the occupancy before the pickup. A shed breaks rung n, with
  n the occupancy before the shed. The pickup split
  `f_ret·D₀ + (1 − f_ret)·D₀ = D₀` closes exactly.
- **Onset law.** `internal_energy_partition_law = "sigma_proportional"`
  (thesis, p = 1) scales the onset by the birth shell; `"constant"` (p = 0)
  returns exactly 1. In the thesis runs every ion is born at n₀ = 21, so the
  factor is 1 and the law is inert.
- **Thesis values.** E_avail = 2.7 eV, E₀ = f_int·E_avail = 0.3297 eV for B2,
  f_ret = 0.1 ([../calibration.md](../calibration.md) §Parameter provenance).
- **The floor is advisory.** At `f_int^floor` the onset equals Σ(n*). Above
  it a full-shell ion is born net unbound (`E_int > Σ`), and the self-bound
  gate suppresses shedding until cooling brings `E_int` below Σ. Every thesis
  law is above it (E₀ > Σ(21) = 0.206 eV). The onset function does not check
  it.

### Dimensional check

| quantity | units | check |
|---|---|---|
| `E_avail`, `D₀`, `Σ`, `ΔE_int`, `E_int(0)` | eV | ✓ |
| `f_int`, `f_ret`, `Σ(n₀)/Σ(n*)`, `f_int^floor` | dimensionless | eV / eV ✓ |

## Public API

| function | returns | used by |
|---|---|---|
| `e_int_onset_eV(*, f_int, e_avail_eV)` | `f_int·E_avail` [eV] | birth |
| `sigma_partition_factor(n0, *, law, kappa, ladder=None, ...)` | `(Σ(n₀)/Σ(n*))^p` | birth |
| `dE_int_pickup_eV(n, *, f_ret, kappa, ladder=None, ...)` | `+f_ret·D₀(n+1)` [eV] | pickup |
| `pickup_bath_release_eV(n, *, f_ret, kappa, ladder=None, ...)` | `(1 − f_ret)·D₀(n+1)` [eV] | the biphasic step, to `E_dissip` |
| `dE_int_shed_eV(n, *, kappa, ladder=None, ...)` | `−D₀(n)` [eV] | evaporation, detection stage |
| `reconstruct_e_int_eV(E_solv_struct_eV, N, *, kappa, post_crossing, ...)` | `E_solv.struct − E_bind^pair − E_elec` [eV] | diagnostic; no production caller |
| `f_int_floor(*, e_avail_eV, kappa, ...)` | `Σ(n*)/E_avail` | diagnostic; no production caller |

All are scalar in, `float` out and array in, `ndarray` out.

## Design points

- **Reconstruction only after the gate crossing.** Recovering `E_int` from
  `E_solv.struct` through the static split is valid only after the self-bound
  crossing. `post_crossing` is a required keyword, and `False` raises.
- **Fail loud.** An unknown partition law and a non-positive `e_avail_eV`
  raise `ValueError`. Fractional or negative n propagate the ladder's errors.

## Regression tests

These are locked in by `tests/test_internal_energy_budget.py`,
`tests/test_internal_energy_budget_config.py` and
`tests/test_internal_energy_partition_law.py`:

| Quantity | Expected | Tolerance |
|---|---|---|
| Onset `f_int·E_avail`, including 0 and 1; no floor enforced | as stated | approx |
| Pickup heat `f_ret·D₀(n+1)` > 0; bath release is the remainder; the split closes to D₀(n+1) | as stated | abs 1e-15 eV |
| Shed drain `−D₀(n)` < 0; neutral on the pair + E_int sub-sum | as stated | approx |
| Reconstruction raises before the crossing, matches the split after, gives 0 at equilibrium | as stated | approx / exact |
| `f_int_floor = Σ(n*)/E_avail`, in its band; E_avail ≤ 0 rejected | as stated | approx / exact |
| Partition law: `constant` gives 1 exactly; `sigma_proportional` gives Σ(n₀)/Σ(n*), 1 at n₀ = n* | as stated | exact / approx |
| Vectorised shape parity, scalar returns float | as stated | exact |
