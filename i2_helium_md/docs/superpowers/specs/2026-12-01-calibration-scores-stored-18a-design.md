# calibration_scores reads the stored 18 Å runs

Date: 2026-12-01. Handover P6, Task 11 (follow-up of the calibration figure
scripts item).

## Problem

`scripts/post_processing/thesis/calibration_scores.py` reads the stored 9 Å
runs but integrates 18 Å again in memory (`run_18a`: `build_case_setup` runs the
neutral stage, `scored_run` the ion stage per law, 20 ps). Since the law
folders exist, `data/runs/calibration/{LQ,LQ_eff,CC}/18A` hold the same runs
(made by `gen_calibration_runs.py`, 30 ps). Every other figure script only
reads runs.

## Check done before this spec (scratch script, not committed)

Stored 18 Å runs against `run_18a()`, per law LQ, LQ_eff, CC:

- ensemble-mean |v2| (`ensemble_mean_series`): the first 2000 steps (0 to
  19.99 ps) are bit-identical (`np.array_equal`, time and speed); the stored
  run continues to 29.99 ps;
- in-window RMSE (`compare_speed_to_reference`, window = the smoothed
  reference's span, 4.54 to 14.768 ps): bit-identical
  (LQ 0.11823246486094262, LQ_eff 0.579768508029946, CC 0.12740067612738395);
- escape fraction: 1.0 both, but the in-memory one is taken at 20 ps and a
  stored one at its last step, 30 ps.

## Design

`run_18a()` keeps its name; its return value changes (see "Return value"
below). Per law:

1. `run = finished_calibration_run(f"{law}/18A")`: refuses a missing,
   partial or other-model run and names `gen_calibration_runs.py`.
2. `ion = run.load_ion()`.
3. RMSE: `compare_speed_to_reference(ion, atom="I2", t_ref_ps, ref_speed_Aps,
   window)` with the smoothed 18 Å reference (`REFERENCE_FILENAME`) and
   `window = (t_ref[0], t_ref[-1])`, exactly as `build_case_setup` builds them.
4. The scoring length stays the ridge's `ION_TIME_PS` = 20 ps
   (`SCORE_STEPS = round(ION_TIME_PS / DT_ION_PS)` = 2000):
   - the series written to the CSV is the first `SCORE_STEPS` steps;
   - the escape fraction is taken at step `SCORE_STEPS - 1` (20 ps), as the
     objective takes it. `_escape_fraction` in
     `i2_helium_md/extraction/trajectory_matching.py` gets an optional
     keyword `step: int = -1` (default = the final stored step, today's
     behaviour for every caller); its docstring says so.
   A stored run shorter than `SCORE_STEPS` raises `ValueError`.
5. The law string, binding, mass and gate stay as today (from
   `LINEAR_QUADRATIC_LAWS` and the CC bundle; `finished_calibration_run`
   already checks that the stored run holds exactly that model).

Return value: `run_18a()` returns the `runs18` dict only (its `ion` entry the
stored checkpoint, plus `rmse`, `escape`, `t`, `v` of the first 20 ps); `main`
and `test_thesis_anchors.test_calibration_thesis` adjust (they discard the
second element today).

Removed from `calibration_scores.py`: `build_case_setup`, `scored_run`,
`LINEAR_QUADRATIC` / `CAPPED_CUBIC` imports if unused. `scored_run` stays in
`calibration_runs.py` (used by `calibrate_drag_law`, the detection summary's
calibrate-on-the-spot page, unchanged).

### Why 20 ps and not the stored 30 ps

The committed series CSV holds 2000 18 Å rows per law and the scores CSV an
escape taken at 20 ps; the ridge, its committed JSONs and the objective all
use 20 ps. Keeping 20 ps leaves both CSVs byte-identical by construction.
Writing 30 ps would change the series CSV (pixels unchanged: panel (a) shows
0 to 16 ps) and redefine `escape_18A` to 30 ps; not done.

## Docs

- `calibration_scores.py` docstring: reads the stored 18 Å and 9 Å runs.
- `data/figures/README.md`, the two CSV rows: inputs
  `data/runs/calibration/{LQ,LQ_eff,CC}/{18A,9A}`, no "integrated in memory".
- `calibration_runs.calibrate_drag_law` docstring keeps "18 A integrated in
  memory" (still true there) but no longer calls it the recipe of
  `calibration_scores`; it says the recipe of the calibration runs.

## Tests

- `tests/test_trajectory_matching*` (wherever `_escape_fraction` is tested,
  else `test_calibration_runs.py`): `step` picks the step; default is the
  last step.
- `tests/test_thesis_anchors.py`: `test_calibration_thesis` unchanged in
  intent; new test (same skip condition): `run_18a()` series and scores equal
  the committed CSV rows exactly (18 Å rows of
  `calibration_LQ_LQ_eff_CC_series.csv`, `rmse_18A_Aps` / `escape_18A` of the
  scores CSV, compared as written).
- `run_18a` raises when a run is shorter than 20 ps (tmp run not needed: a
  monkeypatched `SCORE_STEPS` larger than the stored length).
- Figure gate: the two CSVs and the two comparison PNGs identical; full suite.

## Not changed

Physics, configs, stored runs, RNG, the objective, the 9 Å path, the figures,
`calibrate_drag_law`.
