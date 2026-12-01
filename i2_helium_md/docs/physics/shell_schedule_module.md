# The `shell_schedule.py` module

> Module `i2_helium_md/physics/shell_schedule.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

The biphasic mass model tracks the complex I⁺Heₙ by its shell count n. This
module holds the two things every user of n needs: the size of the full first
shell and the mass of the complex at a given n. It is the **one definition**
of that mass; a test refuses a hand-written `MASS_I_ION_AMU + n·MASS_HE_AMU`
anywhere else in the package or the scripts.

The name is historical. The module once held the anchored shell
schedule (a read-in n(t)); that schedule was removed with anchored-schedule in handover
P5.

## Position in the dependency chain

```
physics/constants.py         MASS_I_ION_AMU, MASS_HE_AMU
   ↓
physics/shell_schedule.py    ← THIS MODULE
   ↓
simulation/ion_initial_state.py     birth mass m(n₀)
simulation/ion_propagation_step.py  m ↔ n lockstep guard
simulation/detection_stage.py       m ↔ n lockstep guard
postprocess/                        masses of detected fragments
scripts/extraction/method_b_g412_ridge.py   the calibration fit mass m(21)
```

## Governing equation

```
m(n) = m_I⁺ + n · m_He        [amu]
```

with `m_I⁺ = MASS_I_ION_AMU` = 126.90 amu and `m_He = MASS_HE_AMU` = 4.0026 amu.
`MASS_I_ION_AMU` is the shell-model iodine-ion reference. It is deliberately
distinct from the MD atom mass `MASS_I_AMU` = 127.0 amu
(see [constants_module.md](constants_module.md)).

Reference values: m(1) = 130.90 amu, m(19) = 202.95 amu (the drag bundles
carry a 202.954 amu stamp from an earlier mass convention), m(21) = 210.95 amu
(the birth mass and the calibration extraction mass).

## Public API

### `ANCHOR_N_START: int = 21`

The full first shell n*, from the 9 Å TDDFT reference. Every ion starts with it
under `initial_shell_model = "full"`, and the density-tied birth shell is
`round(n*·ρ̂)`. The ladder and the config guards use `constants.N_STAR`, a
second constant with the same value 21.

### `complex_mass_amu(n)` → amu

`m(n)` for an integer shell count. Scalar in, `float` out; array in, `ndarray`
of the same shape out.

## Regression tests

| Quantity | Expected | Tolerance | Test file |
|---|---|---|---|
| `ANCHOR_N_START` | 21 | exact | `tests/test_shell_schedule.py` |
| `complex_mass_amu(n)` equals `m_I⁺ + n·m_He` | match | approx | `tests/test_shell_schedule.py` |
| Masses against the tabulated pre-shed values | match | atol 5·10⁻³ amu (table rounding) | `tests/test_shell_schedule.py` |
| Scalar in, float out; array keeps its shape | as stated | exact | `tests/test_shell_schedule.py` |
| Calibration mass and LQ birth mass equal `complex_mass_amu(21)` | identical | exact | `tests/test_shell_mass.py` |
| No hand-written m(n) outside this module | none found | exact | `tests/test_shell_mass.py` |
