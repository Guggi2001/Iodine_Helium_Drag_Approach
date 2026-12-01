# The `drag.py` module

> Module `i2_helium_md/physics/drag.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

The hard-sphere model (`collisions.py`) treats the helium as a gas of discrete
scatterers that kick the projectile at random. For the **ion stage** of the
thesis runs, this module replaces those collisions with a continuous **drag
force**: a smooth, velocity-dependent retarding force on I⁺, switched off
outside the droplet by a spatial gate.

The force law is calibrated on TDDFT trajectories by trajectory matching
(Method B; see [../calibration.md](../calibration.md)).

The module is pure physics:

- three functions and one data type;
- no integrator, no config, no mass, no noise.

`collisions.py` stays; it is still used by the neutral stage and by the legacy
hard-sphere ion runs.

See also: [baoab.md](baoab.md) for the integrator that consumes `γ`, and
[../physics.md](../physics.md) §1 and §3 for the conventions.

## Position in the dependency chain

```
physics/constants.py
physics/_gates.py         the erf-complement, shared with helium_density.py
   ↓
physics/drag.py           ← THIS MODULE (no SimConfig, no mass)
   ↓
physics/baoab.py          the O-step: v ← e^(−γ·dt/m)·v; mass enters here
config/drag.py            the drag config guard (form, dissipativity, pairings)
presets.py                load_drag_bundle / load_capped_cc build DragCoefficients
```

## γ is a force coefficient

There is a single friction convention across the drag model:

- **`γ(v)` has units amu/ps** and is defined `γ(v) = |F_drag(v)| / v`. The
  friction *force* is `γ(v)·v`, with **no leading mass**.
- **The friction rate** is `γ/m` [1/ps]. It appears only inside the BAOAB
  damping factor `e^(−γ·dt/m)`, never as a multiplier on the force.
- **A noise amplitude**, if one is ever built, would be `√(2·γ·k_B·T_eff)`,
  with `γ` in amu/ps.

**Consequence: the module is mass-agnostic.** It never takes `m`, and a test
enforces that.

## Governing equations

With `depth = r_atom − r_droplet` (negative inside the droplet, positive
outside, as in `potentials.droplet_potential`):

```
g(depth) = ½ · (1 − erf(depth / steepness))           gate, dimensionless, in [0, 1]

linear_quadratic  {a, c}:
    F = g · (a·v + c·v²)            γ = g · (a + c·v)
capped_cubic      {b, v_c, p_tail}:
    v ≤ v_c:  F = g · b·v³          γ = g · b·v²
    v > v_c:  F = g · b·v_c²·v·(v/v_c)^p_tail
                                    γ = g · b·v_c²·(v/v_c)^p_tail
linear_cubic      {a, b}:
    F = g · (a·v + b·v³)            γ = g · (a + b·v²)
```

The functions return the **positive magnitude**. The integrator applies the
force against the velocity.

- `linear_quadratic` is the form of the production laws LQ and LQ_eff.
- `capped_cubic` is CC, with p = −1 giving a constant-force tail.
- `linear_cubic` is the uncapped `CC` bundle. It stays loadable because
  `load_capped_cc` caps it and stored legacy cfgs carry it.

### Dimensional check

| quantity | units | check |
|---|---|---|
| `v` | Å/ps | — |
| `a` | amu/ps | `a·v` → amu·Å/ps² ✓ |
| `c` | amu/Å | `c·v²` → amu·Å/ps² ✓; `c·v` → amu/ps ✓ |
| `b` | amu·ps/Å² | `b·v³` → amu·Å/ps² ✓; `b·v²` → amu/ps ✓ |
| `v_c` | Å/ps | `b·v_c²` → amu/ps; `(v/v_c)^p` dimensionless ✓ |
| `g`, `depth/steepness` | dimensionless | erf argument dimensionless ✓ |
| `F` | amu·Å/ps² | a force; same units as the Coulomb force ✓ |

`capped_cubic` is continuous at `v_c`, where both branches give
`γ = g·b·v_c²`. Below the cap it is exactly the pure cubic, byte for byte.

## Public API

```python
from i2_helium_md.physics.drag import (
    DragCoefficients,     # the coefficient-bundle type (frozen dataclass)
    spatial_gate,         # g(depth)
    drag_force,           # F(v, depth)
    drag_gamma,           # γ(v, depth), closed form
    LINEAR_CUBIC, LINEAR_QUADRATIC, CAPPED_CUBIC, REALIZED_FORMS,
)
```

### `spatial_gate(depth, steepness)` → dimensionless, in [0, 1]

- **Shape.** `g(depth) = ½(1 − erf(depth/steepness))` is **1** deep inside,
  **½** at the nominal surface and **0** outside. It is smooth (C¹).
- **Single source.** It is the same erf complement as the helium density of
  `helium_density.rho_he_ratio`, through `physics/_gates.py`.
- **Width.** The thesis laws use a 3.5 Å width (`drag_gate_steepness`). The
  legacy gates `density_proportional` / `erf_tied` use the 14.2 Å width of
  the solvation potential (`config.drag.drag_gate_steepness` resolves this).
- **Errors.** A non-positive `steepness` raises `ValueError`.

### `drag_force(v, depth, coeffs, steepness)` → amu·Å/ps²

The gated force magnitude of the bundle's form, as in the equations above.

### `drag_gamma(v, depth, coeffs, steepness)` → amu/ps

The gated friction coefficient in closed form. It carries the same `g(depth)`
as `drag_force`, so `F = γ·v` holds exactly. Any later noise would then be
gated wherever the friction is.

### `DragCoefficients`: the coefficient bundle

A frozen dataclass, validated on construction. The module consumes a bundle
and never builds one from config. The bundles are built by
`presets.load_drag_bundle(bundle_id, expected_m_eff_amu=…)` and
`presets.load_capped_cc()`.

| field | meaning |
|---|---|
| `form` | one of `REALIZED_FORMS` |
| `coefficients` | per form: `{a, c}`, `{b, v_c, p_tail}` or `{a, b}` |
| `extraction_mass_model` | `"constant"` (every bundle) or `"time_resolved"` |
| `extraction_mass_amu` | the mass the law was extracted at. Provenance only: 202.954 amu = I⁺ + 19 He for every bundle. |
| `extraction_method` | `"trajectory_matching"` (Method B, the thesis laws), `"force_balance"` (the default, for old bundles) or `"free_form"` |
| `effective_binding_energy_I_ion_eV` | the droplet binding the drag was calibrated with; the config guard requires `binding_energy_I_ion_eV` to equal it |
| `extraction_gate_steepness_angstrom` | the gate width of the extraction (3.5 Å for `LQ` / `LQ_eff`); `None` for the unstamped `CC` (14.2 Å) |
| `bundle_id` | the catalog id the bundle was loaded as |

Construction raises `ValueError` for any of these:

- an unknown form, or a missing coefficient;
- a bad mass model, or a non-positive mass, binding or gate width;
- a `free_form` bundle that carries a binding stamp.

## The closed-form γ (a physics point)

`γ` is computed in **closed form**, never as `|F|/v`. The two are analytically
equal, but the division creates a `0/0` at `v → 0` that the laws do not have.

- **`linear_quadratic` and `linear_cubic`.** Here `γ(0⁺) = g·a`, which is
  finite.
- **`capped_cubic`.** Here `γ(0) = 0`.

The O-step needs `γ` near rest, so the closed form avoids an artificial
singularity.

## Dissipativity

The config guard (`config.drag.check_drag_config`) refuses any coefficients
that could add energy:

- `linear_cubic` needs a ≥ 0 and b > 0, so there is no turnover speed
  `√(−a/b)`.
- `capped_cubic` needs b > 0, v_c > 0 and −4 ≤ p_tail ≤ 0, so the tail force
  never grows with v.

Together with `g ≥ 0`, this gives `γ ≥ 0` everywhere.

## Calibration data

The thesis bundles are in `data/reference/drag/{LQ,LQ_eff,CC}/fit_parameters.json`:

| bundle | law | form | coefficients | E_bind [eV] |
|---|---|---|---|---|
| `LQ` | LQ | `linear_quadratic` | a 18.007 amu/ps, c 1.6 amu/Å | 0.11727 |
| `LQ_eff` | LQ_eff | `linear_quadratic` | a 19.8, c 1.6 | 0.0482 |
| `CC` | CC (base) | `linear_cubic`, a = 0 | b 2.515 amu·ps/Å² (capped by `load_capped_cc`: v_c 5.40 Å/ps, p_tail −1) | 0.1168 |

How they were fitted, the calibration ridge and the mass and gate stamps are
described in [../calibration.md](../calibration.md).

The original Method-A force-balance coefficients (a direct F-versus-v
regression) are no longer in the tree; they are in git tag `pre-drag-cleanup`.
The two literal sets in `tests/test_drag.py` serve only as test data for the
`linear_cubic` form.

## Why no SimConfig dependency

`coeffs` and `steepness` arrive as plain arguments, the same pattern as
`collisions.py`. The driver (`simulation/ion.py`) takes them from `cfg`. This
keeps the physics testable in isolation and the signature a statement of what
the law depends on.

## Regression tests

These are locked in by `tests/test_drag.py`:

| Quantity | Expected | Tolerance |
|---|---|---|
| Dissipativity: `F·v ≥ 0` over the operating range, for each form | drag never adds energy | exact |
| Gate limits `g(−∞), g(0), g(+∞)`; monotone, in [0, 1], C¹ | `1, ½, 0` | approx / atol 1e-7 |
| Gate single source: `spatial_gate` equals `_gates._erf_complement` | identical | exact |
| `F = γ·v`: `drag_force` and `drag_gamma` share the same `g(depth)` | identical gate factor | rtol 1e-12 |
| Low-v regularity: `γ(0⁺) = g·a` (linear forms), `γ(0) = 0` (capped) | finite, no division | approx |
| Mass-agnosticism: no function takes a mass argument | enforced | exact |
| `linear_quadratic` explicit values and `γ = F/v` | match | rtol 1e-12 |
| `capped_cubic`: in-band values, tails p = 0, −1, −2, continuity at `v_c`, byte identity with the pure cubic below the cap and for `v_c ≥ v_max`, no floating-point warnings across the cap | match | exact / rtol 1e-12 |
| `DragCoefficients` validation and provenance fields | raise / carry | exact |
