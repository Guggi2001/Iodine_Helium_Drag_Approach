# The `baoab.py` module

> Module `i2_helium_md/physics/baoab.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

The neutral stage integrates with `velocity_verlet_step` (`leapfrog.py`). That
integrator is kick-drift-kick and assumes a **position-only** force `F = F(x)`.

The drag force of the ion stage depends on velocity, `F_drag(v)`. An explicit
Verlet treatment of a velocity-dependent force is only conditionally stable.
It also has no correct place for a later Langevin noise term.

This module is the **BAOAB operator-split ion-stage stepper**, used whenever
the ion stage runs with drag. It splits one timestep into two kinds of sub-step:

- **B and A**: a conservative Verlet kick and drift for Coulomb plus droplet,
  through the existing acceleration callable;
- **O**: an Ornstein–Uhlenbeck sub-step for the drag.

They are composed symmetrically as **B–A–O–A–B**. Its only physics input is
the friction coefficient `γ(v)` of `drag.py`.

The neutral stage keeps `velocity_verlet_step`. It has no drag, so BAOAB buys
nothing there. The legacy hard-sphere ion stage keeps velocity-Verlet too.

See also: [drag_module.md](drag_module.md) for the `γ(v)` this module consumes,
[leapfrog_module.md](leapfrog_module.md) for the baseline integrator and the
shared `_kick` / `_drift` primitives, and [../physics.md](../physics.md) §1 and
§3 for the conventions.

## Position in the dependency chain

```
physics/constants.py
   ↓
physics/drag.py          γ(v), mass-free
   ↓
physics/baoab.py         ← THIS MODULE: B–A–O–A–B; mass enters here
   ↑  (reuses)
physics/leapfrog.py      _kick / _drift primitives, make_ion_accel_fn
   ↓
simulation/ion.py        builds the step closure every internal step
simulation/ion_propagation_step.py   baoab_propagation_step (eV accounting)
```

## The BAOAB scheme

This is one symmetric (Strang) step over `dt`, in the ion stage only. Let
`acc_fn(x) → (a_cons, E_pot)` be the conservative ion acceleration (Coulomb
plus droplet, `leapfrog.make_ion_accel_fn`).

```
state (x0, v0)
  B   v ← v + (dt/2)·a_cons(x)         half-kick, conservative force only
  A   x ← x + (dt/2)·v                 half-drift
  O   v ← e^(−γ·dt/m)·v                drag damping
  A   x ← x + (dt/2)·v                 half-drift
  B   v ← v + (dt/2)·a_cons(x)         half-kick, conservative force only
return (x1, v1, E_pot, ΔE_dissip)
```

- **B and A** are exactly velocity-Verlet's kick and drift. The anchor test
  relies on this.
- **O** is the only new physics. Conservative forces never enter O, and drag
  never enters B.
- **Force evaluations.** `acc_fn` runs **exactly twice per step**: once at the
  entry position (first B) and once at the post-step position (last B). This
  matches the two evaluations of `velocity_verlet_step`, and the anchor test
  asserts the count. Forces are not cached across steps.

## Mass enters here, in amu

`drag.py` is mass-agnostic. `γ(v)` is a force coefficient in amu/ps, defined
`γ(v) = |F_drag(v)|/v`, with no leading mass. This module is the single place
where mass enters the drag model, and it does so in **amu**:

- **`m` arrives in amu**, not kg, so the damping exponent `γ·dt/m` is
  dimensionless directly: `(amu/ps)·(ps)/amu = 1`.
- **Mass appears in exactly two places:** the O-step exponent `e^(−γ·dt/m)`
  and the bookkeeping `½·m·(…)` of the dissipated energy. The conservative
  inertia is already inside `acc_fn`.
- **The module is mechanical.** It returns `ΔE_dissip` in **amu·Å²/ps²**, not
  eV. The driver owns the kg ↔ amu conversion and the eV conversion of the
  accumulator (`simulation.ion_propagation_step.baoab_propagation_step`).

**Variable mass.** `simulation/ion.py` rebuilds the step closure on every
internal step from the current `state.mass_kg`. Under `mass_scenario = "fixed"`
the mass is constant. Under `"biphasic"` it is the post-jump mass `m⁺` of that
step's shed or pickup, which is applied before the BAOAB step. So the O-step
always damps with the mass the complex has during the step.

## Governing O-step

```
v_out = e^(−γ(v_in, depth)·dt/m) · v_in
ΔE_dissip = ½·m·(‖v_in‖² − ‖v_out‖²)  =  ½·m·‖v_in‖²·(1 − e^(−2γ·dt/m))   ≥ 0
```

This is applied per atom. The drag config guard makes every implemented form
dissipative (`γ ≥ 0`), so the damping factor `e^(−γ·dt/m)` lies in `(0, 1]`.
Hence `‖v_out‖ ≤ ‖v_in‖`: **the O-step can never add kinetic energy**, and
`ΔE_dissip ≥ 0` by construction.

### Dimensional check

| expression | units | balance |
|---|---|---|
| damping exponent `γ·dt/m` | `(amu/ps)(ps)/amu` | dimensionless ✓ |
| damped velocity `e^(−γ·dt/m)·v` | (dimensionless)·Å/ps | Å/ps ✓ |
| half-kick `(dt/2)·a_cons` | (ps)(Å/ps²) | Å/ps ✓ |
| half-drift `(dt/2)·v` | (ps)(Å/ps) | Å ✓ |
| `ΔE_dissip = ½·m·(v_in² − v_out²)` | (amu)(Å/ps)² | amu·Å²/ps², an energy; ≥ 0 ✓ |

## The asymmetric γ-freeze (intentional — do not "fix" it)

The nonlinear O-step is frozen to an `O(dt)` approximation by evaluating `γ`
**once**, at a deliberately mixed point:

- **Velocity is frozen at the O-step input** `v_in^O`. This is the velocity
  after the first B; the first A does not change velocity. It is the only
  choice available without an implicit solve, and it makes the returned
  `ΔE_dissip` exact for the frozen γ: the energy removed is computed with the
  same `γ` that damped the velocity.
- **Depth (the gate) is evaluated at the current O-step position**, after
  the first half-drift. In B–A–O–A–B the position is already updated when O
  runs, so `depth = r_atom − r_droplet` is known.

`γ` is therefore evaluated at a mixed `(v_old, depth_new)` point. This is
correct, because the two are independent arguments to a pure function.
Freezing the depth at step entry instead would let an ion that crosses the
surface fast carry a stale gate value from the wrong side, and would lose the
never-adds-energy property for no gain.

## Public API

```python
from i2_helium_md.physics.baoab import make_ion_baoab_step
```

### `make_ion_baoab_step(m, droplet_radii, acc_fn, gamma_fn, *, T_eff=0.0, rng=None)` → `step`

This builds one BAOAB ion-stage step closure, with the same call convention as
`leapfrog.make_ion_step`: `dt` is not bound in the factory, but passed to
`step` on each call (`SimConfig.dt_ion`).

| parameter | meaning |
|---|---|
| `m` | per-atom mass **in amu**, shape `(2N,)`. Enters only the O-step exponent and the energy bookkeeping. |
| `droplet_radii` | per-atom droplet radius in Å, shape `(2N,)`. Forms `depth = r_atom − droplet_radii` for the gate. |
| `acc_fn` | conservative ion acceleration `(x, y, z) → ((ax, ay, az), E_pot)`, from `leapfrog.make_ion_accel_fn`. Evaluated twice per step. |
| `gamma_fn` | friction coefficient `(speed, depth) → γ` in amu/ps, shape `(2N,)`. The driver closes `drag.drag_gamma` over the run's coefficients and gate width. |
| `T_eff` | noise temperature. Only `0.0` is implemented. `> 0` raises `NotImplementedError` and `< 0` raises `ValueError`. |
| `rng` | accepted but never consumed: there is no noise draw. |

It returns the closure

```python
step(pos, vel, dt) -> (new_pos, new_vel, E_pot_per_pair, dE_dissip)
```

- `dt`: the timestep in ps (`SimConfig.dt_ion`, 0.01 ps in every thesis run).
- `E_pot_per_pair`: shape `(N,)`, in eV, from the final B's evaluation of
  `acc_fn` at the new position, matching `velocity_verlet_step`.
- `dE_dissip`: shape **`(2N,)`**, in **amu·Å²/ps²**, per atom, `≥ 0`.

## The shared `_kick` / `_drift` primitives

BAOAB's B and A *are* velocity-Verlet's kick and drift. To avoid a duplicate
integrator (principle 1), both integrators call the same primitives in
`leapfrog.py`:

```
_kick(vel, acc, c)  →  v + c·a      (component-wise)
_drift(pos, vel, c) →  x + c·v      (component-wise)
```

`velocity_verlet_step` is written as half-kick, full drift, half-kick through
these primitives, which is analytically the same KDK update. The anchor test
proves that the extraction did not change its behaviour.

## Noise

There is no noise in the model. The O-step has a single site where a Langevin
term would go,

```
v_out = e^(−γ·dt/m)·v_in + √((k_B·T_eff/m)·(1 − e^(−2γ·dt/m)))·ξ ,   ξ ~ N(0, 1)
```

but only `T_eff = 0` is implemented and no random number is drawn. To build a
noise model you would need four things:

- the FDT amplitude;
- a fixed draw order for the RNG;
- a separate accumulator for the energy the noise injects;
- an enum that selects it.

The gate `g(depth)` sits inside `γ`, so it would scale the damping and the
noise amplitude together. What an ensemble-width noise model would need physically is
in [../limits_and_open_questions.md](../limits_and_open_questions.md).

## Regression tests

These are locked in by `tests/test_baoab.py`:

| Quantity | Expected | Tolerance |
|---|---|---|
| **Anchor test**: at `γ = 0`, a BAOAB step equals the baseline `velocity_verlet_step` on the same state and `acc_fn`, over many steps (positions, velocities, `E_pot`). | exact agreement; this also proves the kick/drift extraction preserved behaviour | rtol 1e-12 |
| **Evaluation count** (asserted inside the anchor test): `acc_fn` is called exactly twice per step. | `calls == 2·n == verlet_calls` | exact |
| **Analytic decay**: constant linear `γ`, no conservative force, so `v(t) = v₀·e^(−γt/m)`. | matches the closed form | rtol 1e-12 |
| **Mass only through `γ/m`**: doubling `m` only halves the damping rate. | `v = e^(−γ·dt/m)·v₀` | rtol 1e-12 |
| **Dissipation identity**: `ΔE_dissip = ½·m·(‖v_in‖² − ‖v_out‖²)`, shape `(2N,)`, in amu·Å²/ps². | exact | rtol 1e-12 |
| **Dissipativity**: the O-step never raises `‖v‖` for `γ ≥ 0`. | `‖v_out‖ ≤ ‖v_in‖` | exact |
| **Vacuum**: the real `drag_gamma`, atoms far outside the droplet (`g → 0`). | O-step is the identity, `ΔE_dissip = 0` | rtol 1e-12 |
| **No RNG draw** at `T_eff = 0`: the generator state is unchanged. | no draw consumed | exact |
| **Noise refused**: `T_eff > 0`. | `NotImplementedError` | exact |

`tests/test_baoab_propagation_step.py` covers the driver side:

- the eV conversion and the accumulation of the dissipated energy;
- the gate variants;
- the per-step rebuild, which equals a single build at fixed mass.
