# The `dissociation_ladder.py` module

> Module `i2_helium_md/physics/dissociation_ladder.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

Every helium atom bound to I⁺ costs energy to remove. The **dissociation
ladder** `D₀(n)` is the cost of removing the n-th atom, and its running sum
`Σ(n)` is the total binding of the shell. The mass model needs both:

- **evaporation** sheds an atom only if `E_int > D₀(n)`, and drains `D₀(n)`;
- **pickup** releases `D₀(n+1)` as heat;
- **the self-bound gate** suppresses shedding while `E_int > Σ(n)`, that is
  while the complex is net unbound;
- **cooling** uses Σ for its occupancy-resolved asymptote.

The module is pure energetics: no state, no RNG, no mass, no velocity.

## Position in the dependency chain

```
physics/constants.py           D₀(1) anchors, D_floor, N_STAR, cm⁻¹ → eV
   ↓
physics/dissociation_ladder.py ← THIS MODULE
   ↓
physics/evaporation.py         rate bracket D₀(n) < E_int < Σ(n)
physics/internal_energy_budget.py, physics/solvation_cooling.py
simulation/ion_propagation_step.py, simulation/detection_stage.py
config/biphasic.py             check_ladder_config → resolve_ladder
presets.py                     the thesis table rq4graded_rungs_eV()
```

## Governing equations

**Form U**, a sigmoid cliff from the first rung down to the bulk floor at the
edge of the first shell (n* = 21):

```
D₀(n) = D_floor + (D₀(1) − D_floor) · (1 − σ(n)) / (1 − σ(1))
σ(n)  = 1 / (1 + exp(−κ·(n − n* − ½)))
Σ(n)  = Σᵢ₌₁ⁿ D₀(i),   Σ(0) = 0
```

- The normalisation by `1 − σ(1)` pins `D₀(1)` exactly for every κ; κ only
  shapes the cliff.
- `D₀(1)` = 74.4 cm⁻¹ (9.22 meV), the spin–orbit statistical mixture
  (X2 + I1 + I0)/3 of the I⁺–He potentials (Buchachenko et al., JCP 122,
  194311 (2005), EPAPS). `D_floor` = 4.97 cm⁻¹ (0.616 meV), the bulk He
  chemical potential.
- σ is evaluated as `½(1 + tanh(x/2))`, algebraically identical, so a sharp
  cliff (large κ) stays finite without overflow warnings.

**The thesis ladder** is `tabulated`: the Form-U rungs at κ = 1 with rungs 1–3
multiplied by (2.2, 1.5, 1.3) (`rq4graded_rungs_eV`, RQ4). It gives
D₀(1) = 20.29 meV (163.7 cm⁻¹) and Σ(21) = 0.206 eV, against 0.188 eV for plain
Form U. The taper is empirical; the literature found no cation whose ladder
falls from n = 1 ([../limits_and_open_questions.md](../limits_and_open_questions.md), RQ4).

### Dimensional check

| quantity | units | check |
|---|---|---|
| `D₀`, `D_floor`, `Σ` | eV | sums and differences of energies ✓ |
| `n`, `n*`, κ | dimensionless (κ per unit n) | `κ·(n − n* − ½)` dimensionless ✓ |
| `(1 − σ(n))/(1 − σ(1))` | dimensionless | ratio ✓ |
| cm⁻¹ → eV | `EV_PER_WAVENUMBER` = 1/8065.543937 | CODATA 2022 ✓ |

## Public API

| function / type | returns | note |
|---|---|---|
| `d0_of_n(n, *, picture, kappa, ladder=None)` | `D₀(n)` [eV] | with `ladder` set, picture and κ are ignored |
| `ladder_cumsum(n, *, picture, kappa, ladder=None)` | `Σ(n)` [eV] | integer n ≥ 0; served from a cached prefix table |
| `gate_threshold(...)` | `Σ(n)` [eV] | readable alias of `ladder_cumsum` |
| `sigma(n, *, kappa)` | σ(n), dimensionless | ½ at n* + ½ for every κ |
| `first_rung_d0_eV(picture)` | `D₀(1)` [eV] | `statistical_mixture` (thesis), `x2_only` 106.9 cm⁻¹, `cooling_relaxed` their mean |
| `TabulatedLadder`, `tabulated_ladder(rungs_eV)` | a 1-indexed rung table | positive finite rungs only |
| `resolve_ladder(dissociation_ladder, rungs_eV)` | `None` (Form U) or a `TabulatedLadder` | the one bridge from the config fields |
| `form_u_rungs_eV()`, `rq4graded_rungs_eV()` | rung tables, 32 rungs | the base table and the thesis table |

All lookups are scalar in, `float` out and array in, `ndarray` out.

## Design points

- **Fail loud on occupancy.** A fractional n raises `ValueError`
  (integer-valued floats are cast). A table lookup past its height raises; a
  table needs at least n* rungs, because Σ(n*) must be covered.
- **No silent fallback.** `resolve_ladder` refuses `"tabulated"` without a
  table and a table under `"form_u"`. Every stage resolves the ladder at the
  point of use, so an unvalidated config still fails here.
- **Caching.** The Σ prefix table and the resolved ladder are cached, because
  the driver evaluates Σ several times per step over about 10⁵ steps. The
  cached values are bit-identical to a fresh computation, and the arrays are
  read-only. Monkeypatching this module's globals after a table is cached
  serves stale values; patch the consumer instead, or clear the cache.
- **The picture is inert in the thesis runs.** Under a table, `picture` and κ
  do not enter. The picture field was removed in handover P5;
  `LADDER_PICTURE = "statistical_mixture"` is the only stored value.

## Regression tests

These are locked in by `tests/test_dissociation_ladder.py`,
`tests/test_ladder_rung_tables.py` and `tests/test_ladder_config.py`:

| Quantity | Expected | Tolerance |
|---|---|---|
| First rungs of the three pictures | the sourced values; mix < cooling_relaxed < X2 | 4 figures |
| Σ(21) for mix and X2 | inside its band; nearly κ-independent | band |
| σ(n* + ½) | ½ for every κ | exact |
| `D₀(n)` monotone non-increasing, in [D_floor, D₀(1)]; Σ strictly increasing; Σ(n) − Σ(n−1) = D₀(n) | as stated | exact / atol 1e-12 eV |
| Large κ: full depth inside the shell, floor just past n*, no overflow warning | as stated | exact |
| Tabulated: round trip of rungs and Σ; range, fractional n, empty and non-positive rungs rejected | as stated | exact |
| A Form-U table fed back through `tabulated` | bit-identical to Form U | exact |
| `rq4graded_rungs_eV`: rungs 1–3 × (2.2, 1.5, 1.3), the rest unchanged | as stated | exact |
| Cached Σ table: bit-identical across call orders, not writable | as stated | exact |
| `resolve_ladder`: pairings refused, n*-rung minimum, memoised | as stated | exact |
