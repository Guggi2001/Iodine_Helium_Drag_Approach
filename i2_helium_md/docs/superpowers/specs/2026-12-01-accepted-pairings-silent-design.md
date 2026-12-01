# An accepted pairing is silent

Date: 2026-12-01. Handover P6, Task 11 (user-directed item).

## Problem

`config.drag.check_drag_config` has three pairing checks (§6.5 mass, §6.5.1
binding, §6.5.2 gate). Each refuses an uncalibrated pairing with a
`ValueError`, unless its flag (`allow_inconsistent_mass_pairing`,
`allow_unvalidated_binding_pairing`, `allow_inconsistent_gate_pairing`) is set;
then it emits a `RuntimeWarning` on every `validate()`.

- The thesis presets set the mass flag on purpose (biphasic runs with
  constant-mass coefficients; the defence is in docs/calibration.md § Mass
  pairing), and CC sets the gate flag. So every production member prints the
  warning, and `gen_thesis_laws` shows it once per member process.
- The mass message says biphasic "requires time_resolved coefficients". No
  such coefficients exist anywhere in the repo, so the check can never pass
  for an evolving-mass run: the warning carries no news.
- The scripts already work around it: `scripts/common/custom_law.py` holds
  `PAIRING_WARNINGS` and `hidden_pairing_warnings`, used by `gen_custom_run`,
  `gen_calibration_runs`, `calibration_runs.build_custom_calibration_cfg` and
  `plot_hedft_comparison` to hide the accepted warnings again.

## Design

The flag is the acknowledgement. With the flag set, an uncalibrated pairing
passes **silently**; without it, the check still raises. What a run computes
does not change; only what is printed.

### `i2_helium_md/config/drag.py`

- Mass, binding and gate arms: `if not flag: raise ValueError(msg + " (set
  <flag>=True to accept)")`; no `warnings.warn`. The `warnings` import goes if
  unused.
- Mass arm, evolving scenarios: the message names the actual assumption
  instead of the non-existent `time_resolved` coefficients:
  `inconsistent mass<->coefficient pairing: mass_scenario='biphasic' evolves
  the ion mass, but the coefficients were calibrated at constant mass
  (extraction_mass_amu=...); running them assumes a mass-free force law
  (docs/calibration.md, Mass pairing)`. The rule itself is unchanged
  (`time_resolved` coefficients still pass; constant ones need the flag).
- Docstring of `check_drag_config`: "downgrades to a warning" becomes "the flag
  accepts it silently".

### `i2_helium_md/config/sim_config.py`

The three field comments: `refuse -> accept (silent)`.

### Scripts

- `scripts/common/custom_law.py`: `PAIRING_WARNINGS` and
  `hidden_pairing_warnings` removed (dead); `accepted_pairings` stays (the
  one-line report).
- `gen_custom_run.py`, `gen_calibration_runs.py`: the `hidden_pairing_warnings`
  wrappers go; the one line stays, reworded to `[custom] mass, binding, gate
  pairing not calibrated for this run and accepted (docs/custom_run.md)`
  (no "warnings are hidden").
- `calibration_runs.build_custom_calibration_cfg`,
  `plot_hedft_comparison.write_law_figures`: the wrappers go.

### Docs

- `docs/calibration.md` § Mass pairing and § Gate pairing: the flag accepts the
  pairing silently; without it the run is refused.
- `docs/custom_run.md` ("One line instead of warnings"): the checks accept
  silently; the script prints the one line.
- `docs/reproduce.md`: "the binding and gate pairing checks warn rather than
  refuse" becomes "accept the binding and gate pairing instead of refusing".
- Kept docs only; historical specs untouched.

## Tests

- `tests/test_drag_config.py`, `tests/test_drag_bundle_ids.py`,
  `tests/test_srho_refit.py`: the cases that expected a `RuntimeWarning` under a
  flag now assert no warning (`warnings.catch_warnings` +
  `simplefilter("error")`), and the refusal without the flag still raises with
  the flag named. New: the evolving-mass refusal names the mass-free force law
  and no longer says `time_resolved`.
- `tests/test_gen_custom_run.py`: tests that expected pairing warnings or
  checked `PAIRING_WARNINGS` / `hidden_pairing_warnings` now check that the
  config validates silently and that `accepted_pairings` still lists them.
- Smoke: `drag_LQ("s1").validate()` and `drag_CC("s1").validate()` emit no
  warning.
- Full suite; fingerprint gate not needed (no numeric path touched), figure
  gate not needed (no figure code touched) beyond the suite.

## Not changed

Which pairings pass or are refused, every flag's value in every preset, the
fixed-mass rule and its 8 amu tolerance, the loader's exact stamp check,
stored runs and their `cfg.json`, numbers.
