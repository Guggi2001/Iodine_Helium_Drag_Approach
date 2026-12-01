# Goal-number rename: no THESIS_FINAL_GOALS ids in live names

Date: 2026-12-01. Handover P6, Task 11. Status: design, awaiting approval.
Follows the terminology rename (`2026-12-01-terminology-rename-design.md`).

## Intent

The goal numbers of the planning document `THESIS_FINAL_GOALS.md` (tag thesis-final),
e.g. g6, g13, G11.2, are meaningless to a reader of the code,
the docs or the thesis. They are removed from file names, identifiers and
labels, and bare citations are replaced by what they stand for. Pure rename:
no number, formula, figure pixel, draw order or schema changes.

## Decisions (user, 2026-12-01)

1. **Scope B:** every goal number, not only the g6/g7/g13 prefixes.
2. **Descriptive names:** the prefix is dropped; where the bare name is too
   vague, a descriptive word replaces it.
3. **Citations, option A:** a citation that names the document
   (`THESIS_FINAL_GOALS.md G11.4 (tag thesis-final)`, and the `goal` /
   `preregistration` / `provenance` fields of the reference JSONs) stays, as
   for the tier citations. A bare citation ("(G13)", "G4.12 step 2") is
   dropped where the sentence already says what it means, otherwise replaced
   by its meaning.
4. Historical run names (`..._g11m21...`, `..._g5lqpp...`), the historical
   directory name `g412_ridge/` inside a provenance string, and
   `docs/superpowers/` stay as written.

## Mapping: files (`git mv`)

| old | new |
|---|---|
| `data/figures/thesis_results_discussion/g13_shed_timing.png` | `shed_timing.png` |
| `data/figures/thesis_results_discussion/g13_exit_vs_detection.png` | `exit_vs_detection.png` |
| `data/figures/thesis_results_discussion/g6_chord_map_lq_only.jpg` | `chord_map_lq_only.jpg` |
| `data/figures/thesis_results_discussion/g6_chord_map_with_cc.jpg` | `chord_map_with_cc.jpg` |
| `data/runs/h2b_forward_model/g13_decoupled_table.csv` | `decoupled_release_scores.csv` |
| `data/runs/h2b_forward_model/g13_shed_timing.csv` | `shed_timing.csv` |
| `data/runs/h2b_forward_model/g13_shed_chord.csv` | `shed_chord.csv` |
| `data/runs/h2b_forward_model/g13_exit_vs_detection.csv` | `exit_vs_detection.csv` |
| `data/runs/h2b_forward_model/g13_exit_detection_hist.csv` | `exit_detection_hist.csv` |
| `data/runs/h2b_forward_model/g13_ke_readouts.csv` | `ke_readouts.csv` |
| `data/runs/h2b_forward_model/g6_chord_stats.csv` | `chord_stats.csv` |
| `data/runs/h2b_forward_model/g7_ke_width.csv` | `ke_width.csv` |
| `scripts/post_processing/thesis/production_g13_shed_timing.py` | `production_shed_timing.py` |
| `scripts/post_processing/thesis/production_g6_chord_map.py` | `production_chord_map.py` |
| `scripts/extraction/method_b_g412_ridge.py` | `method_b_ridge.py` |
| `tests/test_production_g13_shed_timing.py` | `test_production_shed_timing.py` |
| `tests/test_g412_ridge.py` | `test_method_b_ridge.py` |
| `tests/test_g4_srho_refit.py` | `test_srho_refit.py` |

## Mapping: identifiers

| old | new |
|---|---|
| `G11_N_HE`, `G11_M_EFF_AMU` | `RIDGE_N_HE`, `RIDGE_M_EFF_AMU` |
| `G11_RIDGE_DIR` | `RIDGE_DIR` |
| `G11_BOUND_DIR` | `EXIT_BOUND_DIR` |
| `G11_CHECK_POINTS` | `RIDGE_CHECK_POINTS` |
| `G11_BOUND_RUN_LABELS` | `BOUND_RUN_LABELS` |
| `_g11_point`, `_G11_STAMP` | `_ridge_point`, `_RIDGE_STAMP` |
| `G13_TABLE_CSV` | `DECOUPLED_SCORES_CSV` |
| `_g7_stats` | `_ke_width_stats` |
| `test_g13_*`, `test_g13` | `test_shed_timing_*`, `test_shed_timing` |
| module names `production_g13_shed_timing`, `production_g6_chord_map`, `method_b_g412_ridge` | as the files |

The run-directory builder keeps the literal `g11m21` (stored runs).

## Gate labels (not goal numbers)

`config/drag.py`, `physics/drag.py`, `physics/_gates.py` and `tests/test_drag.py`
name the spatial gates G1–G4. They become the gate names: G1 → `sharp`,
G2 → `erf_tied` (the erf complement), G3 → `erf_independent`,
G4 → `density_proportional`. "§5.5 G4->G2" reads "§5.5 collapse of
`density_proportional` to the erf complement". Error messages change text
only; a test matching such a text is updated with it. "pre-G4 / post-G4
bundle" means the goal G4 (the refit that introduced bundle stamps) and
becomes "unstamped / stamped bundle".

## Bare citations: meanings

| id | meaning used in the rewrite |
|---|---|
| G1 (docs/calibration.md row) | the selected post-pickup source arm |
| G4, G4.3 | the bundle refit that added the provenance stamps (`G4.3 change n` → "the stamp refit") |
| G4.9, G4.11, G4.12 | the ridge extraction (fit band, 18 Å-only fit, fixed-c ridge and its 9 Å exit bound) |
| G4.14 | the mean-n landing scan |
| G5 | c chosen by the experiment |
| G6 / G7 | chord map / KE₁ width |
| G8 | the bare-start screen |
| G10.5 | fails 18 Å (not calibration-consistent) |
| G11, G11.2, G11.4, G11.5 | the m = 21 ridge; extraction mass I⁺ + 21 He; ridge at m = 21; mass-free assumption |
| G12 | the corrected (v2) ihe_ked reference |
| G13 | decoupled release (self-bound gate lifted outside the droplet) |
| "atlas G4 Step 2 Block D/V" | sensitivity atlas, Step 2 Block D/V (tag thesis-final) |

Out of scope: other plan ids (C5.3, T6, §-numbers, Slice names) stay.

## Approach

Same as the terminology rename: a scratch script applies the file and
identifier mapping (token boundaries, `git mv`); bare citations are edited by
hand with the table above, since each needs a reading. The guard test
`tests/test_terminology.py` gains the goal ids, with the named-document
citations, historical run names and `g412_ridge/` as allowed patterns.
The thesis old → new list gains the four figures.

## Gates

- full suite green;
- fingerprint identical (11 models, 664 arrays);
- `run_thesis_figures`: 43 figures, 0 numbers differ, only the 8 legacy
  files differ; the four renamed figures identical;
- changed JSON/CSV: numbers identical to HEAD;
- generator gate: everything skipped, 0 files changed.

Commits on request, in the same split: code and tests, docs, data, guard.

## Risks

- A bare citation rewritten with the wrong meaning: the table above is the
  reference, and the diff of every hand edit is reviewed.
- A text-matching test missed when an error message changes: the suite
  catches it.
