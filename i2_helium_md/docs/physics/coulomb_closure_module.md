# The `coulomb_closure.py` module

> Module `i2_helium_md/physics/coulomb_closure.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

Stage I ends at the handover, `t_h` = 500 ps. At that moment the two I⁺
fragments of a molecule still repel each other, and part of the pair Coulomb
energy has not yet turned into kinetic energy. Outside the helium the rest of
the flight is conservative (flat droplet well, no drag), so the final
velocities are fixed by the handover state alone.

This module computes those **asymptotic velocities in closed form**, instead
of integrating the remaining microseconds. The detection stage applies it once
per free fragment under `detection_coulomb_closure = "partner_aware"` (the
thesis value), before the evaporation event loop ([../physics.md](../physics.md) §5).

## Position in the dependency chain

```
(numpy only)
   ↓
physics/coulomb_closure.py      ← THIS MODULE (no config, no RNG, MD units)
   ↓
simulation/detection_stage.py   both fragments free → two-body
                                partner retained    → fixed centre
                                both retained       → untouched
```

## Governing equations

The pair potential is `U = k/r`, with `k = E_c·r` converted from eV·Å to
amu·Å³/ps². For the relative coordinate of the two-body problem, with reduced
mass `μ = m₁m₂/M` and `α = k/μ`:

```
w∞²  = ‖v_rel‖² + 2α/r                    energy: asymptotic relative speed
h    = r × v_rel                          angular momentum per μ
e    = −(v_rel × h)/α − r̂                 Laplace–Runge–Lenz vector, ‖e‖² = 1 + c²
c    = w∞·‖h‖/α
û    = (−e + (w∞/α)·(e × h)) / (1 + c²)   asymptotic direction
```

- **Two-body** (both free). The centre of mass `V` moves uniformly, and each
  fragment takes its momentum share:
  `v₁∞ = V + (m₂/M)·w∞·û`, `v₂∞ = V − (m₁/M)·w∞·û`.
  Momentum is conserved, and the kinetic-energy gain is exactly `k/r`.
- **Fixed centre** (partner retained by the droplet). The limit
  `m_partner → ∞`: `μ = m`, the centre at rest, and the free ion takes the whole
  pair energy. The droplet absorbs the partner's recoil.
- **Radial orbits.** The direction is written with `e × h` instead of
  `c·(e × ĥ)`, so `h = 0` needs no division by `‖h‖`: then `e = −r̂` and
  `û = r̂`. Near-radial orbits are continuous with that limit.
- **Masses** are held at their handover values over the closure.

### Dimensional check

| quantity | units | check |
|---|---|---|
| `k` | amu·Å³/ps² | `k/r` is amu·Å²/ps², an energy ✓ |
| `α = k/μ` | Å³/ps² | ✓ |
| `2α/r` | Å²/ps² | adds to `‖v_rel‖²` ✓ |
| `h` | Å²/ps | ✓ |
| `(v × h)/α`, `c`, `e`, `û` | dimensionless | (Å/ps · Å²/ps) / (Å³/ps²) ✓ |

## Public API

```python
from i2_helium_md.physics.coulomb_closure import (
    two_body_coulomb_asymptote,       # (r1, v1, m1_amu, r2, v2, m2_amu, k) -> (v1_inf, v2_inf)
    fixed_centre_coulomb_asymptote,   # (r, v, m_amu, centre, k) -> v_inf
)
```

Vectors have shape `(P, 3)`, masses and `k` shape `(P,)`. Pairs with `k = 0`
are returned verbatim, with no round-off.

`ValueError` is raised for mismatched shapes, non-positive masses, a negative
`k` (only repulsion is defined) and coincident fragments.

## Regression tests

These are locked in by `tests/test_detection_coulomb_closure.py`:

| Quantity | Expected | Tolerance |
|---|---|---|
| Two-body asymptote is a constant of the motion along a DOP853 trajectory (rtol 1e-12) | as stated | atol 1e-9 Å/ps |
| An integrated trajectory approaches the asymptote | as stated | atol 1e-3 Å/ps (finite integration time) |
| Momentum conserved; KE gain equals `k/r` | as stated | rtol 1e-12 / rtol 1e-9 |
| Radial orbit needs no angular momentum; near-radial is continuous with it | as stated | approx |
| `k = 0` rows are the identity, also in a mixed batch | verbatim | exact |
| Fixed centre: speed carries the full pair energy; it is the infinite-partner-mass limit of two-body | as stated | approx |
| Invalid inputs | `ValueError` | exact |
| Stage closure: both free → two-body, retained partner → fixed centre, both retained untouched; the ledger stays exact after the closure | as stated | approx |
| Config: default `none`; `partner_aware` requires `co_moving` and the detection stage | as stated | exact |
