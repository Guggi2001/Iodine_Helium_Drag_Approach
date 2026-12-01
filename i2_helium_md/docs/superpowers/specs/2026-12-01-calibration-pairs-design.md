# Calibration runs as law folders, a custom calibration mode, saved diagnostics

Date: 2026-12-01. Handover P6 Task 11 item. Size: project.

## Intent

A drag law is calibrated on two droplet cases: the 18 Å trace against TDDFT
and the 9 Å exit bound against HeDFT. Today the stored calibration runs are
five flat, unpaired folders. The diagnostic that shows a run against HeDFT
(velocity, force, energy and score, `plot_hedft_comparison.py`, formerly
`tier0_drag_comparison.py`) only shows its figures on screen. It finds a
custom run only if four settings are repeated by hand.

The user wants a successor to see, for the thesis laws and for any law of
their own, both cases of one law in one place, with the diagnostic figures
written next to the runs. They also want to set coefficients for a custom
calibration run. The thesis set should be complete: both cases for every law.

## Goals

- **One folder per law.** Under `data/runs/calibration/`, each law gets one
  folder with a run folder per case and a `figures/` folder.
- **A complete thesis set.** LQ, LQ_eff and CC get both cases. The stuck
  demonstration keeps its single 18 Å run.
- **A custom calibration mode.** It writes one pair for a law of your own:
  base law, coefficient overrides, or your own form and coefficients, plus
  binding, gate width, fixed mass, N, seed and ion time.
- **Saved diagnostics.** The diagnostic figures and scores are written to
  `<law>/figures/` after the runs, for thesis and custom laws alike. The
  diagnostic can also be run on its own for any law folder.
- **Nothing breaks.** Every thesis figure and table keeps its numbers, and
  every stored array of the moved runs stays byte-identical.

## Non-goals

- No change to the calibration recipe: N, times, seed, mass and gate are as
  in the thesis.
- No change to `calibration_thesis_figure.py`'s in-memory 18 Å calculation,
  nor to the committed series and score CSVs.
- No change to the extraction ridge runs (`scripts/extraction/method_b_ridge.py`,
  including its stored `..._g11m21B2` run) or to any other folder under
  `data/runs`.
- No production runs here; those stay in `gen_custom_run.py`.

## Anti-goals

- A moved run that is recomputed, or whose `cfg.json` is rewritten.
- A thesis figure whose numbers change.
- The law-building logic (form, coefficients, the `"custom"` id, the allow
  flags) existing twice.

## Approaches considered

- **A. Extend the existing scripts (chosen by the user).**
  `gen_calibration_runs` gets the custom mode, and `plot_hedft_comparison`
  gets a function that writes its figures. The law handling moves from
  `gen_custom_run` into one shared module.
- **B. Fold calibration into `gen_custom_run`.** One entry point, but most of
  its settings (mass model, cooling, detection) mean nothing for a
  deterministic fixed-mass run.
- **C. No stored custom runs, only on-the-spot calibration
  (`calibrate_drag_law`) with saved figures.** The cheapest option, but it
  contradicts the stored pair the user asked for.

## Decisions (user)

- The layout applies to the thesis runs too. The user waives the rule
  against renaming finished runs for this one move.
- Stuck run: kept as `LQ_stuck/18A`.
- Approach A.
- No `LAW_SOURCE` switch, in this script or in `gen_custom_run.py` (decided
  2026-12-01): what is filled in decides. `DRAG_FORM` set means a law of your
  own, otherwise `BASE_LAW` with `COEFF_OVERRIDES`. Both set, or `DRAG_COEFFS`
  without `DRAG_FORM`, is refused.

## Facts the design rests on (checked 2026-12-01)

- **Same 18 Å trace either way.** The stored `calibration_18A_LQ` (30 ps)
  and the in-memory 20 ps calculation of `calibration_thesis_figure.run_18a`
  have all 15 time-resolved ion arrays bit-identical over the first 20 ps.
  Their configs differ only in the drag fields, which the in-memory run sets
  itself.
- **The 9 Å calibration run of LQ is also its exit-bound run**
  (`calibration_runs()` docstring).
- **No run file is tracked by git.** The five folders hold 94 MB in total
  (`cfg.json`, `neutral.npz`, `ion.npz`).

## Design

### Layout

```
data/runs/calibration/
├── LQ/        18A/  9A/  figures/
├── LQ_eff/    18A/  9A/  figures/     18A is new
├── CC/        18A/  9A/  figures/     18A is new
├── LQ_stuck/  18A/       figures/
└── custom/<RUN_NAME>/  18A/  9A/  figures/
```

| old folder | new folder |
|---|---|
| `calibration_18A_LQ` | `calibration/LQ/18A` |
| `calibration_9A_LQ` | `calibration/LQ/9A` |
| `calibration_9A_LQ_eff` | `calibration/LQ_eff/9A` |
| `calibration_9A_CC` | `calibration/CC/9A` |
| `calibration_18A_LQ_stuck` | `calibration/LQ_stuck/18A` |

### Recipes

- **Moved runs keep their configs exactly.** The builders that make them stay
  as they are, so `calibration_runs()` returns the same five configs under
  new keys.
- **`LQ_eff/18A` and `CC/18A` are new runs** from `build_calibration_cfg`:
  18 Å, N = 50, 30 ps, dt 0.01 ps, seed 20260604, m = I⁺ + 21 He, gate
  `erf_independent` 3.5 Å, the law's own binding, CC capped. Over their first
  20 ps they must be bit-identical to the in-memory traces of
  `calibration_thesis_figure.run_18a`. This is checked once in the gates (it
  needs MD, so it is not a unit test).
- **A custom pair uses the thesis recipe of each case** (18 Å as above;
  9 Å as `calibration/LQ/9A`), with the custom law and the overrides on top.

### Code

1. **`scripts/calibration_runs.py`**
   - The run table is keyed by law folder and case. The new root
     `CALIBRATION_ROOT = RUNS_ROOT / "calibration"` holds `CUSTOM_ROOT =
     CALIBRATION_ROOT / "custom"`.
   - `calibration_runs()` returns the relative path (`"LQ/18A"`, …) → config,
     now with the two new runs.
   - `finished_calibration_run` and `bound_run_name` take the new names.
   - `run_dir_name` and the custom `{case}_drag_…` naming are removed, since
     custom runs now live in `custom/<RUN_NAME>`.
2. **Shared law module** (`scripts/custom_law.py`)
   - The law part of `gen_custom_run.build_custom_cfg` moves here:
     `custom_law(base_coeffs, coeff_overrides, drag_form, drag_coeffs)` and the function that applies a law to a config (the
     `"custom"` id, unstamped coefficients at the run's mass, the two allow
     flags).
   - `gen_custom_run` imports it, and its tests keep passing unchanged.
3. **`scripts/gen_calibration_runs.py`**
   - `RUN_SET = "thesis"` makes the seven thesis runs, then the figures of
     each law.
   - `RUN_SET = "custom"` makes `custom/<RUN_NAME>/{18A,9A}`, then its
     figures.
   - Custom settings: `RUN_NAME`, `BASE_LAW`, `COEFF_OVERRIDES`,
     `DRAG_FORM`, `DRAG_COEFFS`, `RIDGE_C` (kept: the m = 21 ridge point of
     LQ), `ION_BINDING_EV`, `DRAG_GATE_STEEPNESS_A`, `MASS_AMU`, `N`, `SEED`,
     `ION_TIME_PS`. `None` keeps the thesis value.
   - Settings errors end in one line, as in `gen_custom_run`. A finished pair
     of the same model is skipped; another model is refused.
4. **`scripts/post_processing/diagnostics/plot_hedft_comparison.py`**
   - New `write_law_figures(law_dir) -> Path`: for each case folder present,
     the velocity figure, the force/energy figure and the energy figure, plus
     one `scores.csv` with a row per case, all written to
     `<law_dir>/figures/`. It uses the existing builders unchanged.
   - USER SETTINGS become `LAW_DIR` (a law folder; default `calibration/LQ`)
     and `SHOW_FIGURE`. `CASE`, `RUN_NAME`, `VARIANT`, `N` and `RUN_TAG` go.
5. **Readers of the old names**
   - Code: `calibration_figures.py`, `calibration_thesis_figure.py`.
   - Tests: `test_calibration_runs`, `test_calibration_figures`,
     `test_thesis_cfgs_load`, `test_figure_inputs`, `test_thesis_anchors`.
   - Docs: `docs/reproduce.md`, `data/figures/README.md` (inputs column),
     `scripts/post_processing/README.md`, `docs/calibration.md` where it
     names runs.

### Moving the stored runs

A one-off step on the author's disk, done once after the code change:

1. Hash every file of the five folders.
2. Move each folder (`os.replace`) to its new path.
3. Hash again: the hashes must be identical, and no file may be written.
4. Run `gen_calibration_runs` in thesis mode: the five moved runs are
   skipped as finished, and the two new ones run.

A fresh clone simply generates everything in the new layout.

### Gates

- **Suite:** green.
- **Fingerprint gate:** the calibration models under their new names, 0 of
  664 arrays differ.
- **Figure gate:** `run_thesis_figures`, 0 changed numbers in the 43 figures.
- **New 18 Å runs:** first 20 ps bit-identical to the in-memory traces.
- **Moved runs:** hashes before and after are identical.
- **Custom pair smoke:** a pair with `COEFF_OVERRIDES = {"c": 2.0}` writes
  both cases and `figures/` with a score row per case.

## Builder's calls (open to correction)

- The shared module lives in `scripts/` (`scripts/custom_law.py`), next to
  its two users, not in the package.
- Figure file names in `figures/`: `<case>_velocity.png`,
  `<case>_force_energy.png`, `<case>_energy.png`, `scores.csv`.
- The thesis figures in `data/figures/` stay produced by
  `calibration_figures.py`, not by `write_law_figures`. Same builders, but the
  thesis keeps its own names, sizes and panel letters.
- `ION_TIME_PS` of a custom pair defaults to 30 ps for both cases.
