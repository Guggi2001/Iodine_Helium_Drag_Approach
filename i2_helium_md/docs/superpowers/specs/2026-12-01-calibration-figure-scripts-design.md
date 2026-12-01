# Calibration figure scripts: names that say what each one makes

Date: 2026-12-01. Handover P6, Task 11 (user-directed item).

## Problem

Three scripts in `scripts/post_processing/thesis/` have names that do not say
what they make:

| today | what it does |
|---|---|
| `calibration_figures.py` | the five single-run figures (`18A_Stuck_*`, `18A_LQ*`, `9A_LQ`) from the stored runs `LQ_stuck/18A`, `LQ/18A`, `LQ/9A` |
| `calibration_thesis_figure.py` | draws nothing: integrates 18 Å for LQ / LQ_eff / CC in memory, reads their stored 9 Å runs, scores both, checks the LQ anchors, writes `calibration_LQ_LQ_eff_CC_{series,scores}.csv`, then calls `calibration_law_figure.main()` |
| `calibration_law_figure.py` | two unrelated figures: the law comparison (`production_LQ_CC.png`, `production_LQ_LQ_eff.png`, from the two CSVs) and the ridge (`calibration_ridge_m21_laws.png`, from `ridge_m21.csv`); its `build_calibration` also draws the detection summary's calibration page |

## Design

### Scripts (git mv, then split)

| new | content |
|---|---|
| `calibration_run_figures.py` | `calibration_figures.py` unchanged but for its name and print prefix |
| `calibration_scores.py` | `calibration_thesis_figure.py` unchanged but for its name, docstring and the figure it calls at the end: `calibration_law_comparison_figure.main()` only (the ridge figure reads no CSV of this script) |
| `calibration_law_comparison_figure.py` | `calibration_law_figure.py` minus the ridge: settings (`CALIBRATION_DIR`, `SERIES_CSV`, `SCORES_CSV`, `OUT_DIR`, `VARIANTS`, `FORMATS`, `DPI`, `SHOW_FIGURE`, `FIG_T0`), the data layer (`read_series`, `read_scores`, `references`, `law_coefficients`, `anchor_differences`, `exit_bound_Aps`), `BULK_DEPTH_A`, `build_calibration`, `main` (anchors + the two variants) |
| `calibration_ridge_figure.py` (new file) | the ridge part moved out: settings (`RIDGE_PNG`, `DPI`, `SHOW_FIGURE`, `FIG_RIDGE`), `read_ridge`, `build_ridge`, `main`. It imports `law_coefficients`, `references`, `BULK_DEPTH_A` and `GATE_A` from `calibration_law_comparison_figure`, so no code is duplicated |

The git mv keeps `calibration_law_figure.py`'s history on
`calibration_law_comparison_figure.py`.

### Output files

`VARIANTS` keys `production_LQ_CC`, `production_LQ_LQ_eff` become
`calibration_LQ_CC`, `calibration_LQ_LQ_eff`; the committed PNGs are renamed
with git mv in their folder `data/figures/thesis_results_discussion/` (the
folder follows the thesis chapter, so it stays). Content unchanged. The thesis
LaTeX `\includegraphics` of these two files needs the new names (user).

### References that follow

- `data/figures/README.md`: rows of the two PNGs (file names, script), the
  ridge row (script `calibration_ridge_figure.py`), the CSV rows (script
  `calibration_scores.py`), the five single-run rows
  (`calibration_run_figures.py`). `make_thesis_figures.py` reads its scripts
  from this table.
- `README.md` quick start step 3: the two commands for the comparison and the
  ridge figure, and the new PNG names.
- `scripts/post_processing/README.md` (thesis table, builder note, the
  detection summary's calibration page), `scripts/make_thesis_figures.py`
  (docstring), `scripts/common/calibration_runs.py` (docstrings),
  `scripts/post_processing/common/thesis_panels.py` (import and docstrings),
  `scripts/post_processing/diagnostics/plot_detection_summary.py` (docstring),
  `i2_helium_md/extraction/trajectory_matching.py` (docstring).
- Tests: `test_calibration_figures.py` -> `test_calibration_run_figures.py`;
  `test_calibration_law_figure.py` split into
  `test_calibration_law_comparison_figure.py` and
  `test_calibration_ridge_figure.py` (the `read_ridge` / `build_ridge` /
  `FIG_RIDGE` tests); imports and names in `test_thesis_anchors.py`,
  `test_plot_detection_summary.py`, `test_calibration_runs.py`,
  `test_figure_inputs.py`. Assertions unchanged except the `VARIANTS` keys.
- Historical specs and plans under `docs/superpowers/` are not edited.

## Not changed

Numbers, pixels, CSVs, runs, the detection summary page and its section name
`calibration_law`. The in-memory 18 Å integration stays (follow-up item: read
the stored 18 Å runs instead).

## Verification

1. No old script name or `production_LQ_` output name outside
   `docs/superpowers/`.
2. Narrow tests (the files above), `tests/test_docs.py`, full suite: count
   unchanged except tests added or removed by the split, stated.
3. Figure gate (`figs_gate.py`, or `make_thesis_figures.py` into a scratch
   `OUTPUT_ROOT` if the gate copy is gone): the three calibration PNGs and the
   two CSVs identical to the committed ones; no number differs.
