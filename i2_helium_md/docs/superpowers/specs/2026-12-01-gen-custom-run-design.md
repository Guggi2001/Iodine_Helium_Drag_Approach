# gen_custom_run: one custom drag run from a single settings block

Date: 2026-12-01. Handover P6 Task 11 item. Size: small project (one script,
one test file, a README line).

## Intent

A new script `scripts/gen_custom_run.py` that a successor opens, edits in one
`USER SETTINGS` block and runs. It makes one drag simulation and its detection
summary, so they can see which parts of the model can be varied and what a
change does. The point is discovery: the settings block is the
documentation of what is variable.

## Goals

- Start from a thesis law (`LQ`, `LQ_eff`, `CC`) and change things on top of it.
- Or define a drag law by hand: form plus coefficients, keeping the rest of the
  thesis physics (source, mass model, cooling, detection) as the comparison base.
- Every named setting defaults to the thesis value with a one-line explanation;
  with all defaults the model is `drag_LQ("s1")` except `num_molecules = 500`.
- One run, then the detection summary of that run, without a second script.

## Non-goals

- Pooled six-member production runs: `gen_thesis_laws.py` (`OVERRIDES` + `TAG`)
  covers those.
- New physics, new config fields, new plots. The script is a thin wrapper.
- Changing the existing custom modes of `gen_calibration_runs.py` and
  `gen_thesis_laws.py`.

## Anti-goals

- A setting whose name or default silently drifts from `SimConfig`.
- A custom run that can overwrite or be mistaken for a thesis run.
- A custom law that passes the config guards by stamping fake provenance.

## Approaches considered

- **A. One named setting for every field (~50).** Most discoverable, but
  long, every new field needs a hand edit, explanations drift.
- **B. Base law + free `OVERRIDES` only.** Short and drift-free, but the user
  must already know the field names, which defeats the purpose.
- **C. ~25 grouped named settings + `OVERRIDES` for the rest (chosen by the
  user).** Discoverable for the parameters that matter, an escape hatch for the
  rest, and a test keeps the names honest.

## Design (as decided)

### Settings block (groups, in this order)

1. **Run**: `RUN_NAME`, `RUN_SIZE` (`"quick"` default, `"smoke"` = N 20, 1 ps,
   pipeline check only), `NUM_MOLECULES = 500`, `SEED` (default: the `s1` seed),
   `ION_TIME_PS`. With the detection stage on, the ion window must end at the
   500 ps handover (`battery.verify_handover_alignment` refuses otherwise);
   with detection off the run is neutral + ion only (`run_neutral_and_ion`)
   and has no detection summary.
2. **Drag law**: `LAW_SOURCE = "thesis" | "custom"`.
   - `"thesis"`: `BASE_LAW = "LQ" | "LQ_eff" | "CC"`, optional
     `COEFF_OVERRIDES` (keys of that law's form only).
   - `"custom"`: `DRAG_FORM = "linear_quadratic" | "linear_cubic" |
     "capped_cubic"` and `DRAG_COEFFS` (`{a, c}`, `{a, b}`, `{b, v_c, p_tail}`
     with units in the comment). The rest of the model comes from the
     `BASE_LAW` preset.
3. **Drag gate**: spatial gate kind and steepness [Å].
4. **Ion binding / birth energy**: `binding_energy_I_ion_eV` (default: the
   law's own), birth energy `E0_eV` (default: the law's own).
5. **Mass model**: `mass_scenario` (`fixed` / `biphasic`), initial mass,
   shell model, pickup rate, RRK dof, shed convention.
6. **Ion internal energy**: partition law, retained fraction, cooling τ,
   cooling gate.
7. **Detection**: stage on/off, detection time, retained policy, Coulomb
   closure, self-bound gate release.
8. **Source / geometry**: R0, single vs sampled position, droplet size
   (single / distribution), molecule binding energy.
9. **`OVERRIDES`**: any other `SimConfig` field, applied last.

Each named setting is a module-level constant whose default is `None`,
meaning "the base law's value". The script maps the non-`None` ones to `SimConfig`
fields through one explicit name → field table.

### Flow

1. Build the base with `presets.drag_LQ / drag_LQ_eff / drag_CC("s1")`.
2. Custom law: build a `DragCoefficients` with the chosen form and
   coefficients and empty provenance stamps (`bundle_id`, binding and gate
   stamps `None`), set `drag_bundle="custom"`, and set
   `allow_unvalidated_binding_pairing` and `allow_inconsistent_gate_pairing`
   to `True`, so the guards warn instead of refusing. No fake stamps.
   `COEFF_OVERRIDES` on a thesis law also makes a custom law (base form,
   base coefficients updated), because changed coefficients no longer come
   from the bundle.
   A thesis law whose binding or gate width is changed by a setting keeps its
   bundle and gets the matching allow flag, so the guard warns.

### Guard change (decided 2026-12-01, user choice "change the guard")

The bundle-id arm of `check_drag_config` accepted an unstamped law only
under the legacy CC id, and `drag_bundle` is part of the all-or-nothing drag
surface, so `None` cannot mark a hand-made law. New reserved id
`CUSTOM_DRAG_BUNDLE = "custom"` in `config/drag.py`:

- it is a known `drag_bundle` value but not a catalog id (no bundle directory,
  `_DRAG_BUNDLES` and `DRAG_BUNDLE_CATALOG` unchanged);
- it requires `drag_coefficients.bundle_id is None` (a stamped bundle can
  never be labelled custom; a law with no stamp may be labelled `"custom"` or,
  as before, the legacy CC ids);
- no other guard arm changes: the mass, binding and gate arms still refuse or
  warn exactly as before.
- Before the change a `drag_bundle="custom"` config raised; no stored run
  carries it, so no migration is needed.
3. Apply the named settings, then `OVERRIDES`; validate the `SimConfig`.
4. Print a table of every field that differs from the base preset (field,
   base value, run value).
5. Run with `battery.run_member` into `data/runs/custom/<RUN_NAME>`
   (`smoke` under `data/runs/smoke/custom/`). A finished run of the same model
   is skipped. Another model or a partial run is refused (existing
   `RunDirectoryMismatch`).
6. Render the detection summary: call
   `plot_detection_summary.main(run_dir)`. The calibration page calibrates the
   run's own law from `cfg.json`. Skipped for `smoke`.

### Test (`tests/test_gen_custom_run.py`)

- Every name in the name → field table is a `SimConfig` field.
- With all defaults, the built cfg equals `drag_LQ("s1", num_molecules=500)`.
- A custom-law cfg validates, carries the given coefficients and the two allow
  flags, and has `drag_bundle is None`.
- An unknown coefficient key, an unknown form or an `OVERRIDES` key that is not
  a field raises a clear error.
- No MD is run in the tests (cfg building only).

## Constraints

- CLAUDE.md: no physics in the script, no change to defaults, presets,
  constants or draw order; `SimConfig` passed explicitly; no commit without
  request.
- Figure scripts must not import run writers. This script imports the
  summary script, which is the allowed direction (the runner imports the
  plotter, not the other way round).
- `tests/test_terminology.py` and `tests/test_docs.py` must stay green.

## Left to the builder (my calls, open to correction)

- Exact variable names and the order inside each group.
- `RUN_NAME` default `"my_run"`; the run root `data/runs/custom/`.
- Wording of the one-line explanations (taken from the `SimConfig` / preset
  comments, not invented).
- A one-line mention in `README.md` next to the other generator scripts, and a
  section in `docs/reproduce.md`.
- Under `mass_scenario = "fixed"` the run mass `m_eff_amu` is
  `mass_initial_amu`, and the fields the config allows only with `biphasic`
  (`initial_shell_model`, `internal_energy_partition_law`,
  `self_bound_gate_release`, `detection_stage_enabled`) go back to their
  `SimConfig` defaults; with the detection stage off, so does
  `detection_coulomb_closure`. A field the user set is never reset, so a
  contradiction still fails at validation. A fixed-mass run therefore has no
  detection stage and no summary.
