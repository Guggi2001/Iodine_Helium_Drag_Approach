# scripts/common: shared script helpers off the top level

Date: 2026-12-01. Handover P6, Task 11 (user-directed item).

## Goal

The top level of `scripts/` holds only the scripts a user runs
(`gen_thesis_laws`, `gen_legacy_runs`, `gen_calibration_runs`, `gen_custom_run`,
`run_thesis_figures`). The modules other scripts import move into one helper
folder, `scripts/common/`, following `scripts/post_processing/common/`.

## Moves (git mv, content otherwise unchanged)

| from | to |
|---|---|
| `scripts/calibration_runs.py` | `scripts/common/calibration_runs.py` |
| `scripts/custom_law.py` | `scripts/common/custom_law.py` |
| `scripts/extraction/method_b_ridge.py` | `scripts/common/method_b_ridge.py` |

`scripts/extraction/` is then empty and removed. No `__init__.py` is added
(`scripts/` and its subfolders are namespace packages today).

`method_b_ridge.py` keeps its `main()` and USER SETTINGS: it stays runnable as
`python scripts/common/method_b_ridge.py` (the calibration ridge fit). It is the
one runnable file in `common/`; it moves there because other modules import its
ridge constants and `check_point`/`point_cfg`.

## Edits that follow from the moves

- `PROJECT_ROOT`: `calibration_runs.py` changes `parents[1]` to `parents[2]`;
  `method_b_ridge.py` keeps `parents[2]` (same depth).
- Imports `scripts.calibration_runs` / `scripts.custom_law` /
  `scripts.extraction.method_b_ridge` become `scripts.common.<name>` in:
  `scripts/gen_calibration_runs.py`, `scripts/gen_custom_run.py`,
  `scripts/common/calibration_runs.py`, `scripts/common/method_b_ridge.py`,
  `scripts/post_processing/common/thesis_panels.py`,
  `scripts/post_processing/diagnostics/plot_hedft_comparison.py`,
  `scripts/post_processing/thesis/{calibration_figures,calibration_law_figure,calibration_thesis_figure}.py`,
  and tests `test_calibration_figures`, `test_calibration_runs`,
  `test_figure_inputs`, `test_gen_custom_run`, `test_method_b_ridge`,
  `test_plot_detection_summary`, `test_shell_mass`, `test_srho_refit`,
  `test_thesis_anchors`; `from scripts import calibration_runs, custom_law`
  becomes `from scripts.common import ...`.
- Path mentions updated: `README.md` (layout row: `scripts/common/` = shared
  helpers and the calibration ridge fit; drop `scripts/extraction/`),
  `docs/calibration.md`, `docs/reference_data.md`, `docs/reproduce.md`,
  `docs/physics/shell_schedule_module.md`,
  `i2_helium_md/extraction/trajectory_matching.py` (docstring),
  the module's own usage line, `tests/test_terminology.py` (allow-list paths).
- Historical specs/plans under `docs/superpowers/` are not edited.

## Not changed

No behaviour, numbers, run directories, stored `cfg.json`, reference data or
RNG. No stored file records these script paths (checked `data/reference`,
`data/runs/**/cfg.json`).

## Verification

1. `grep` finds no `scripts.calibration_runs`, `scripts.custom_law`,
   `scripts.extraction`, `scripts/extraction` outside `docs/superpowers/`.
2. Narrow tests: the test files listed above, then `tests/test_docs.py`.
3. Full suite: expect 2972 passed, 40 skipped (unchanged).
4. Import smoke from the repo root (does not run the fit):
   `python -c "import scripts.common.method_b_ridge, scripts.common.calibration_runs, scripts.common.custom_law"`.
