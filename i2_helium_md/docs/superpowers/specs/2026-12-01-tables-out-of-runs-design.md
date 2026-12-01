# The committed thesis tables move to data/tables

Date: 2026-12-01. Handover P6, Task 11 (user-directed item).

## Problem

`data/runs/` is git-ignored: generated runs, free to move or delete. The one
exception is `data/runs/h2b_forward_model/`, ten committed CSVs with the thesis
numbers (`presets.TABLES_ROOT`), read by the figure scripts, the docs tests and
the anchors. Moving the old runs out of `data/runs/` deleted them, and
`make_thesis_figures` then refused to start. The folder name is a leftover plan
id (H2b).

## Design

- `git mv data/runs/h2b_forward_model data/tables`: the ten CSVs keep their
  names and bytes.
- `i2_helium_md/presets.py`: `TABLES_ROOT = PROJECT_ROOT / "data" / "tables"`
  (no longer under `RUNS_ROOT`; its comment says committed, not a run
  directory).
- Paths built by hand become `TABLES_ROOT` (one source):
  `production_law_comparison_figure.WINNERS_CSV` / `EXTRA_CSV`,
  `production_lq_thesis_figure.WINNERS_CSV`, `tests/test_battery_score.TABLE`.
- `scripts/make_thesis_figures.py`: `TABLES_DIR = Path("data/tables")`.
- `tests/test_make_thesis_figures.py`: its fake project uses `data/tables`.
- `tests/test_figure_inputs.made_by_a_driver`: `TABLES_ROOT.name` leaves the set
  of names allowed under `data/runs/` (nothing in `data/runs/` is committed any
  more).
- `tests/test_docs.py`: `SCORES_CSV = "data/tables/decoupled_release_scores.csv"`.
- Docs and docstrings: every `data/runs/h2b_forward_model/` becomes
  `data/tables/` (README layout table gets a `data/tables/` row and its
  `data/runs/` row loses the exception; docs/reproduce.md, calibration.md,
  limits_and_open_questions.md, config_and_presets.md; the docstrings of the
  production scripts).
- Historical specs and plans under `docs/superpowers/` are not edited.

## Not changed

The CSV contents, every number, the scripts' outputs (same files, new folder),
`.gitignore` (`data/runs/` stays ignored; `data/tables/` is tracked like
`data/figures/`). `gen_thesis_laws` writes its score table under `OUTPUT_ROOT`
as before.

## Verification

1. No `h2b_forward_model` outside `docs/superpowers/` and generated caches.
2. `git status` shows ten renames (R100).
3. Narrow tests (the files above), `tests/test_docs.py`, full suite.
4. Figure gate over all thesis figures: 0 numbers differ, the tables identical,
   only the 8 thesis_legacy files differ as before; `data/` clean afterwards.
