# Terminology rename: thesis vocabulary in code and docs

Date: 2026-12-01. Handover P6, Task 11. Status: design, awaiting approval.

## Intent

The code and docs should speak the thesis's vocabulary. The three thesis
laws are renamed B2 → **LQ**, B3 → **LQ_eff**, h405 → **CC**, and the
tier wording is retired: Tier 0 → **calibration** (the thesis's
"microscopic calibration"), Tier 2 → **production**. Pure rename: no number,
formula, draw order, schema or default changes.

## Goals, non-goals, anti-goals

- Goal: every live file (package, scripts, tests, kept docs, figure
  READMEs, committed figures and tables) uses the new names.
- Goal: the current run directories on disk carry the new names.
- Non-goal: `docs/superpowers/` (historical specs and plans) and git tags
  stay as written.
- Non-goal: historical run directories (no current driver makes them) and
  citations of historical documents at tags (`TIER0_FINDINGS` (tag thesis-final),
  `TIER2_PARAMETER_INFLUENCE_h405_finc1v725` (tag thesis-final),
  `drag_migration_log_tier2` (tag pre-docs-cleanup), `TIER2_PHASE_A_IMPLEMENTATION_PLAN`, ...)
  keep their names; the docs label them historical.
- Anti-goal: any numeric change. The fingerprint, the figure gate's
  numbers and the reference JSON values must be identical before/after.

## Decisions (user, 2026-12-01)

1. **Law names equal bundle ids.** Law LQ uses bundle `LQ`, law LQ_eff
   uses bundle `LQ_eff`, law CC uses bundle `CC` plus the cap
   (v_c = 5.40 Å/ps, `presets.load_capped_cc`). Bundle ids and
   `config/drag.py` are unchanged. `docs/calibration.md` gains one
   sentence: a *law* is a preset (bundle + gate + mass model + cooling +
   detection); a *bundle* is the fitted drag coefficients; law CC is
   bundle CC with the cap.
2. **No "CC_5.4".** Plain `CC` everywhere (identifier, dir, label).
3. **Run directories.** One-time waiver of the CLAUDE.md "never rename a
   finished run" rule for the current runs listed below; `cfg.json`
   contents untouched (they contain no law name). Historical dirs keep
   their names.
4. **Figure files are renamed.** The thesis LaTeX includes them by name;
   the user updates it from the old → new table below.
5. **Reference JSONs are renamed** (`git mv`), only their `"label"`
   string changes; every number byte-identical. The `"run"` field
   (`..._g11m21B2`) names a historical run and stays.
6. **Tier 2 → production.** Presets drop the role words:
   `drag_production_B2` → `drag_LQ` etc. The roles (reference law,
   effective high-tail variant, contrast law) live in docstrings and
   `docs/calibration.md`.

## Vocabulary

| old | new |
|---|---|
| B2 / b2 | LQ / lq |
| B3 / b3 | LQ_eff / lq_eff |
| h405 | CC / cc |
| Tier 0, Tier-0, tier0 | (microscopic) calibration, `calibration` |
| Tier 2, tier2, "confirmation" (Tier-2 sense) | production, `production` |
| Tier 3 | ensemble widths (noise) |
| Tier 1a, tier1a | anchored shell-schedule test (history only) |
| "Tier-0-consistent" and similar | rephrased ("consistent with the calibration") |

File names keep their existing case convention (`tier2_B2_B3.png` →
`production_LQ_LQ_eff.png`, `b2_1_...` → `lq_1_...`).

## Mapping: package and preset identifiers

| old | new |
|---|---|
| `presets.drag_production_B2` | `presets.drag_LQ` |
| `presets.drag_effective_B3` | `presets.drag_LQ_eff` |
| `presets.drag_contrast_h405` | `presets.drag_CC` |
| `THESIS_PRESETS` keys `"B2"`, `"B3"`, `"h405"` | `"LQ"`, `"LQ_eff"`, `"CC"` |
| `postprocess/scoring/tier2_confirmation.py` | `postprocess/scoring/production_scores.py` |
| `read_confirmation_detection`, `ConfirmationDetectionRead`, `load_confirmation_run`, `pool_confirmation_reads` | `read_production_detection`, `ProductionDetectionRead`, `load_production_run`, `pool_production_reads` |
| `TIER2_DETECTION_SUMMARY_SPEC` | `PRODUCTION_DETECTION_SUMMARY_SPEC` |

`member_dir` / `pool_dir` follow the keys automatically
(`LQ_N1000_s1`, `LQ_N6000`).

## Mapping: scripts and tests (`git mv`)

| old | new |
|---|---|
| `scripts/gen_tier0_runs.py` | `scripts/gen_calibration_runs.py` |
| `scripts/tier0_runs.py` | `scripts/calibration_runs.py` |
| `thesis/tier0_calibration_figures.py` | `thesis/calibration_figures.py` |
| `thesis/tier0_law_figure.py` | `thesis/calibration_law_figure.py` |
| `thesis/tier0_thesis_figure.py` | `thesis/calibration_thesis_figure.py` |
| `thesis/tier2_anisotropy_figure.py` | `thesis/production_anisotropy_figure.py` |
| `thesis/tier2_b2_thesis_figure.py` | `thesis/production_lq_thesis_figure.py` |
| `thesis/tier2_g13_shed_timing.py` | `thesis/production_g13_shed_timing.py` |
| `thesis/tier2_g6_chord_map.py` | `thesis/production_g6_chord_map.py` |
| `thesis/tier2_law_comparison_figure.py` | `thesis/production_law_comparison_figure.py` |
| `thesis/tier2_thesis_observable_table.py` | `thesis/production_thesis_observable_table.py` |
| `tests/test_tier0_*.py`, `tests/test_tier2_*.py` | same stem mapping (`test_calibration_figures.py`, `test_calibration_law_figure.py`, `test_calibration_runs.py`, `test_production_lq_thesis_figure.py`, `test_production_scores.py`, `test_production_g13_shed_timing.py`, `test_production_law_comparison_figure.py`) |
| `tests/fixtures/thesis_laws/{B2,B3,h405}/` | `tests/fixtures/thesis_laws/{LQ,LQ_eff,CC}/` |

(`thesis/` = `scripts/post_processing/thesis/`.) Script-local
identifiers follow the vocabulary: `tier0_runs()` → `calibration_runs()`,
`build_tier0_cfg` → `build_calibration_cfg`, `finished_tier0_run` →
`finished_calibration_run`, `TIER0_WINDOWS_PS` / `TIER0_M_EFF_AMU` /
`TIER0_DIR` → `CALIBRATION_*`, `FIG_B2_*` → `FIG_LQ_*`, `build_b2_*` →
`build_lq_*`, `c_b2`, `b2_coeffs`, `B3_COLOR`, `_B3_*`, `h405_9a_cfg`, ...
→ the `lq` / `lq_eff` / `cc` spelling. `LQ_LAWS` in `calibration_runs.py`
(the linear-quadratic family, keyed `"B3"`) becomes
`LINEAR_QUADRATIC_LAWS` keyed `"LQ_eff"`, so "LQ" never means two things
inside one module.

## Mapping: data files (`git mv`)

| old | new |
|---|---|
| `data/reference/drag/calibration_ridge/exit_bound_9A/B2.json` | `.../exit_bound_9A/LQ.json` |
| `data/reference/drag/calibration_ridge/ridge/check_B2.json` | `.../ridge/check_LQ.json` |
| `thesis_microscopic_calibration/tier0_B2_B3_h405_series.csv` | `calibration_LQ_LQ_eff_CC_series.csv` (regenerated) |
| `thesis_microscopic_calibration/tier0_B2_B3_h405_scores.csv` | `calibration_LQ_LQ_eff_CC_scores.csv` (regenerated) |
| `thesis_microscopic_calibration/tier0_ridge_m21_laws.png` | `calibration_ridge_m21_laws.png` |
| `thesis_microscopic_calibration/18A_B2.png` | `18A_LQ.png` |
| `thesis_microscopic_calibration/18A_B2_Force_Energy.png` | `18A_LQ_Force_Energy.png` |
| `thesis_microscopic_calibration/9A_B2.png` | `9A_LQ.png` |
| `thesis_results_discussion/b2_{1..5}_*.png` (6 files) | `lq_{1..5}_*.png` |
| `thesis_results_discussion/laws_{1,2,3}_*_b3.png` | `laws_{1,2,3}_*_lq_eff.png` |
| `thesis_results_discussion/laws_{1,2,3}_*_h405.png` | `laws_{1,2,3}_*_cc.png` |
| `thesis_results_discussion/g6_chord_map_b2_only.jpg` | `g6_chord_map_lq_only.jpg` |
| `thesis_results_discussion/g6_chord_map_with_h405.jpg` | `g6_chord_map_with_cc.jpg` |
| `thesis_results_discussion/tier2_B2_B3.png` | `production_LQ_LQ_eff.png` |
| `thesis_results_discussion/tier2_B2_h405.png` | `production_LQ_CC.png` |

Label/container column values in the tracked
`data/runs/h2b_forward_model/*.csv` (e.g. `g13_decoupled_table.csv`) and
in the git-ignored `data/runs/thesis_scores.csv` are rewritten to the new
names; numeric columns untouched (checked by a column-wise diff).

The implementation emits this table (plus the scripts table) as a
plain old → new list the user can apply to the thesis LaTeX.

## Mapping: run directories on disk (waiver)

| old | new |
|---|---|
| `B2_N6000`, `B3_N6000`, `h405_N6000` | `LQ_N6000`, `LQ_eff_N6000`, `CC_N6000` |
| `tier0_9A_B2`, `tier0_9A_B3`, `tier0_9A_h405` | `calibration_9A_LQ`, `calibration_9A_LQ_eff`, `calibration_9A_CC` |
| `tier0_18A_B2`, `tier0_18A_B2_stuck` | `calibration_18A_LQ`, `calibration_18A_LQ_stuck` |

The 18 old members `*_N1000_s*` are deleted by the user before this
item and are not renamed. Kept as historical (names unchanged, docs say
"historical"): `9A_drag_tier0_N*`, `18A_drag_tier0_N*`, `*_tier1a_*`,
`*pooled_th500`, the `*_th500` series and the `*B2m21*` / `*h405pp*`
extraction-era dirs.

## Constraints

- Every edit is a rename; behavior-changing edits are out of scope.
- Word-boundary matching only; every hit is reviewed (e.g. "B2" inside
  a historical run name or a cited historical file stays).
- `tests/test_figure_inputs.py` keeps run names in step across
  `data/figures/README.md`, the section-7 docs and the kept scripts.
- Code-span paths in docs must resolve (`tests/test_docs.py`); renamed
  docs/scripts update `KEPT_DOCS`.
- On-disk dir renames happen in the same stage as the code that names
  them, so the figure gate can run after every stage.

## Approaches

- **Staged scripted rename (chosen).** A scratch rewrite script applies
  the mapping tables (word-boundary, reviewed), `git mv` for files,
  staged commits each green. Mechanical, auditable, matches the tables.
- **Hand edits file by file.** Too many files (~150) to stay consistent.
- **Aliases instead of renames** (keep old names, add new ones).
  Rejected: leaves two vocabularies, which is what this item removes.

## Stages (each its own commit, each green)

a. Package and preset identifiers, `THESIS_PRESETS` keys, scoring
   module, fixtures dirs, tests; rename the three pools on disk.
b. Script and test file renames + script-local identifiers; rename the
   five calibration dirs on disk.
c. Docs: README, PROJECT_OVERVIEW, CLAUDE.md (preset names),
   `docs/*.md`, `docs/postprocess/README.md`,
   `scripts/post_processing/README.md`, `data/figures/README.md`,
   tier wording, the law-vs-bundle sentence, historical labels.
d. Data files: reference JSON renames, figure/table renames, regenerate
   via `run_thesis_figures`; CSV label columns; `thesis_scores.csv`.
e. Leftover guard: a test (`tests/test_terminology.py`) that `git grep`s
   live files for `\b(B2|B3|h405|tier0|tier1a|tier2)\b` and
   `Tier[- ]?[0-3]` and fails on any hit outside an explicit allow-list
   (historical run names, cited historical documents,
   `docs/superpowers/`).

## Gates (after each stage)

- full suite `python -m pytest -q` green;
- fingerprint identical (11 models, 664 arrays); the fingerprint and
  `gen_gate.py` scratch scripts get the new preset names first;
- `scripts/run_thesis_figures.py`: 43 figures, 0 numbers differ, only
  the 8 `thesis_legacy` files "differ". Figures whose legend/title text
  contains an old name are regenerated and their pixel differences are
  accepted only if every number differs by zero;
- reference JSONs: old vs new loaded and compared, equal except `label`.

## Left to the builder

- Exact phrasing of the rewritten tier sentences in the docs.
- Order of identifier renames inside a stage.
- Whether a legend in a figure says "LQ" already (some say
  "Simulation (LQ)"); only change what still says B2/B3/h405.

## Risks

- A missed reference to an old dir name fails only at runtime of a
  driver; the leftover guard and `test_figure_inputs.py` catch most.
- The thesis LaTeX breaks until the user applies the old → new table.
- Stored run dirs renamed: anything outside this repo that names them
  (personal notes) goes stale.
