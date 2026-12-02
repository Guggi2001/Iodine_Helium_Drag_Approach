# The `solvation_cooling.py` module

> Module `i2_helium_md/physics/solvation_cooling.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

A hot complex inside the droplet loses internal energy to the helium bath. The
model takes this as **Newton cooling**: an exponential relaxation, as the
alkali TDDFT shows over the first ~5 ps (*J. Chem. Phys.* 160, 164308 (2024)).
This module provides that step and the binding split it relaxes toward.

The cooled variable is the solvation-structure energy
`E_solv.struct = E_bind + E_int`, not `E_int` alone, and the module is named
for it. It is pure energetics: no state, no RNG, no mass, no velocity.

## Position in the dependency chain

```
physics/constants.py            S_ABS_EV = |S| = 0.308 eV, N_STAR
physics/dissociation_ladder.py  Σ(N)
   ↓
physics/solvation_cooling.py    ← THIS MODULE
   ↓
physics/internal_energy_budget.py   reconstruction (binding split)
simulation/ion_propagation_step.py  channel 1 of the biphasic step: K2 cooling
simulation/ion.py, simulation/ion_initial_state.py   E_pot fold −Σ(n)
config/sim_config.py            the derived electrostriction property
```

## Governing equations

The first-shell solvation magnitude |S| = 0.308 eV (DFT, I⁺) is resolved by
occupancy through the ladder, and the binding splits into a pair part and an
electrostriction part:

```
|S(N)|          = |S| · Σ(N) / Σ(n*)
E_∞(N)          = −|S(N)|                          cooling asymptote
E_bind^pair(N)  = −Σ(N)
E_elec(N)       = −(|S(N)| − Σ(N))  ≤ 0
E_solv.struct   = E_bind^pair + E_elec + E_int
```

The cooling step is the exact solution of `dE/dt = −ρ̂·(E − E_∞)/τ` over one
step:

```
E(t + dt) = E_∞ + (E(t) − E_∞) · exp(−dt·ρ̂/τ)
```

- **Occupancy-resolved asymptote.** `E_∞(N) → 0` as N → 0, so a full strip
  stays reachable; a fixed full-shell asymptote would stop the shedding.
- **At fixed N the asymptote cancels.** The driver passes
  `E_solv.struct = E_∞(n) + E_int`, so the step reduces to
  `E_int ← E_int·exp(−dt·ρ̂/τ)`. That is why |S| is inert in the thesis runs
  ([../calibration.md](../calibration.md) §Parameter provenance). The drained
  energy goes to `E_dissip`.
- **Density gate.** Under `cooling_spatial_gate = "density_scaled"` (thesis),
  ρ̂ is the local helium density of [helium_density_module.md](helium_density_module.md):
  the bath switches off outside the droplet. `"none"` passes ρ̂ = 1.
- **Thesis value.** τ = 6.4 ps for LQ and LQ_eff, 4.4 ps for CC.
- **Sign check.** |S| = 0.308 eV exceeds Σ(n*) (0.206 eV for the thesis
  ladder), so `E_elec ≤ 0` everywhere and `|S(n*)| = |S|` exactly.

### Dimensional check

| quantity | units | check |
|---|---|---|
| `|S|`, `Σ`, `E_∞`, `E_bind^pair`, `E_elec`, `E` | eV | ✓ |
| `Σ(N)/Σ(n*)`, ρ̂ | dimensionless | ✓ |
| `dt·ρ̂/τ` | dimensionless | ps · 1 / ps ✓ |
| `dE/dt` | eV/ps | eV / ps ✓ |

## Public API

| function | returns |
|---|---|
| `s_collective_eV(N, *, kappa, s_abs_eV=S_ABS_EV, ladder=None, ...)` | `|S(N)|` [eV] |
| `e_infinity_eV(N, ...)` | `E_∞(N)` [eV] |
| `e_bind_pair_eV(N, *, kappa, ladder=None, ...)` | `−Σ(N)` [eV] |
| `e_electrostriction_eV(N, ...)` | `E_elec(N) ≤ 0` [eV] |
| `newton_cool_step(E_solv_struct_eV, N, *, tau_ps, dt_ps, kappa, rho_ratio=1.0, ladder=None, ...)` | E after one step [eV] |

All functions are scalar in, `float` out and array in, `ndarray` out. An array
`rho_ratio` broadcasts and forces an array result. `ladder` injects a
tabulated ladder, as in the other mass-model modules.

## Design points

- **dt-robust.** The step is the closed-form exponential, so one large step
  equals many small ones and no integrator state is needed.
- **Fail loud.** τ ≤ 0, dt < 0 and ρ̂ < 0 raise `ValueError`: each would invert
  the cooling into silent heating. dt = 0 and ρ̂ = 0 are valid no-ops.
- **ρ̂ = 1 is byte-identical** to the ungated step.

## Regression tests

These are locked in by `tests/test_solvation_cooling.py` and
`tests/test_solvation_cooling_config.py`:

| Quantity | Expected | Tolerance |
|---|---|---|
| `|S(n*)| = |S|`; per-atom marginal 118 cm⁻¹; zero at N = 0; monotone in N | as stated | approx |
| `E_∞ = −|S(N)|`, reaches 0 at N = 0, monotone | as stated | approx |
| Split closes: `E_bind^pair + E_elec = E_∞`; `E_elec ≤ 0` for every κ | as stated | `np.allclose` defaults |
| Cooling: exact decay factor; fixed point at E_∞ and one big step = many small | as stated | approx / abs 1e-12 eV |
| τ ≤ 0, dt < 0, ρ̂ < 0 rejected; dt = 0 and ρ̂ = 0 no-ops; ρ̂ = 1 equals ungated | as stated | exact |
| A cold shed is neutral on the pair + E_int sub-sum; E_int at equilibrium is 0 | as stated | approx |
| Form-U table fed back through `tabulated` | bit-identical | exact |
