# The `helium_density.py` and `_gates.py` modules

> Modules `i2_helium_md/physics/helium_density.py` and `i2_helium_md/physics/_gates.py`. Checked against the code on 2026-11-26.

## What problem do these files solve?

Pickup, Newton cooling and the birth shell of the biphasic mass model all need
to know **how much helium surrounds the ion**. `helium_density.py` gives that
as one dimensionless number, the local density over the bulk density,
`ρ̂ = ρ_He/ρ_bulk ∈ [0, 1]`, as a function of the ion's depth.

The drag gate of [drag_module.md](drag_module.md) has the same shape. Both use
one erf complement, which lives in `_gates.py` so that the formula exists in
one place (Principle 1) without the density module importing the drag law.

## Position in the dependency chain

```
physics/_gates.py              _erf_complement(depth, steepness)   ← leaf
   ↓                    ↓
physics/drag.py         physics/helium_density.py   ← THIS MODULE
(spatial_gate)          (rho_he_ratio)
                           ↓
simulation/ion_propagation_step.py   pickup rate and density-scaled cooling
simulation/ion_initial_state.py      density-tied birth shell n₀
simulation/detection_stage.py        validity guard at the handover
```

Neither module takes a mass, a shell count, γ or a `SimConfig`.

## Governing equation

With `depth = r_atom − R_droplet` (negative inside, positive outside):

```
ρ̂(depth) = ρ_He(depth) / ρ_bulk = ½ · (1 − erf(depth / s))
```

- 1 deep inside, ½ at the nominal surface, 0 outside. Smooth (C¹).
- The tails saturate exactly to 1.0 and 0.0 in floating point, with no epsilon.
- **Width.** The callers pass `drag_gate_steepness(cfg)`, so the density and the
  drag see the same surface. For the thesis laws this is 3.5 Å, a 10–90 %
  interface of 1.81·s = 6.3 Å, inside the 6–8 Å measured for ⁴He droplets
  (Harms, Toennies, Dalfovo, PRB 58, 3341 (1998)). The solvation potential keeps
  its own 14.2 Å width (`potential_steepness`).

### Dimensional check

| quantity | units | check |
|---|---|---|
| `depth`, `s` | Å | `depth/s` dimensionless, so the erf argument is ✓ |
| `ρ̂` | dimensionless | a ratio of two densities in Å⁻³ ✓ |

## Public API

### `rho_he_ratio(depth, *, steepness)` → dimensionless, in [0, 1]

- `steepness` has no default, as for `drag.spatial_gate`; the caller must
  name the surface it means.
- Scalar in, `float` out; array in, `ndarray` of the same shape out. A Python
  int or a 0-d array also gives a `float`.
- A non-positive or NaN `steepness` raises `ValueError`.

### `_gates._erf_complement(depth, steepness)` → dimensionless, in [0, 1]

The shared primitive, private by name. `drag.spatial_gate` and
`rho_he_ratio` both route through it. It returns `np.float64` for a scalar
depth, which `rho_he_ratio` converts to `float`.

## Design points

- **One formula, two roles.** The density gates occupancy (how many He atoms
  are there to pick up); the drag gate sets where friction acts. The roles stay
  distinct, so `helium_density` never imports `drag`, and both import the leaf.
- **Analytic profile only.** A tabulated, sourced density profile was planned
  but never filled with data; the fallback was removed in handover P5.

## Regression tests

These are locked in by `tests/test_helium_density.py`:

| Quantity | Expected | Tolerance |
|---|---|---|
| `_erf_complement(0)`, tails | ½; exactly 1.0 and 0.0 | approx / exact |
| Golden value against the inline expression | identical | exact |
| `rho_he_ratio`: limits, in [0, 1], monotone non-increasing in depth | as stated | exact |
| Parity with `drag.spatial_gate` on a depth grid; `spatial_gate` routes through `_erf_complement` | identical | machine precision |
| Non-positive or NaN `steepness` | `ValueError` | exact |
| Return types: scalar, int, 0-d array → `float`; list, array → `ndarray` | as stated | exact |
