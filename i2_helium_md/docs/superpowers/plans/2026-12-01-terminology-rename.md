# Terminology rename Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Rename the thesis laws B2/B3/h405 → LQ/LQ_eff/CC and retire the tier wording (Tier 0 → calibration, Tier 2 → production) in every live file, without changing a number.

**Architecture:** One scratch rewrite script (`rename_terms.py`, scratchpad) applies a token-level mapping to the content of tracked live files and a path mapping via `git mv`; prose is rewritten by rule and then reviewed by hand. On-disk run directories are renamed with the code that names them.

**Tech Stack:** Python 3.13, git, pytest.

**Spec:** `docs/superpowers/specs/2026-12-01-terminology-rename-design.md`

## Global Constraints

- Live files = `git ls-files` minus `docs/superpowers/`.
- Token boundary: an old marker matches only between non-alphanumerics (`_` counts as a separator), so `g11m21B2`, `h405pp35`, `B2m21` never match.
- Protected tokens (kept verbatim): historical documents (`TIER0_FINDINGS`, `TIER0_COMPARISON_spec`, `TIER1A_IMPLEMENTATION_PLAN`, every `TIER2_*` doc name incl. `TIER2_DETECTION_SUMMARY_SPEC`, `drag_migration_log_tier0/2`, `gen_tier2_*`, `test_tier0_drag_comparison`, `B3_A` of `gen_tier2_detfix_postpickup.py`), historical run names (`9A_drag_tier0_N*`, `18A_drag_tier0_N*`, `*_tier1a_*`, `*_th500`). (Spec correction: `TIER2_DETECTION_SUMMARY_SPEC` is a historical doc name, not a constant; it stays.)
- Case: in ALL-CAPS tokens B2 → LQ, B3 → LQ_EFF, H405 → CC, TIER0 → CALIBRATION, TIER2 → PRODUCTION; elsewhere B2 → LQ, B3 → LQ_eff, b2 → lq, b3 → lq_eff, h405 → CC, except all-lowercase identifiers and file names where h405 → cc.
- Explicit token overrides: `drag_production_B2` → `drag_LQ`, `drag_effective_B3` → `drag_LQ_eff`, `drag_contrast_h405` → `drag_CC`, `tier0_calibration` → `calibration`, `tier2_confirmation` → `production_scores`, `*confirmation*` scoring names → `*production*`, `tier2probe` → `probe`, `_TIER3_NOTE` → `_ENSEMBLE_WIDTH_NOTE`, `LQ_LAWS` → `LINEAR_QUADRATIC_LAWS`, `f_h405`/`count_h405` → `f_CC`/`count_CC`.
- Prose: Tier 0/Tier-0 → calibration, Tier 2/Tier-2 → production, Tier 1a/Tier-1a → anchored-schedule, Tier 1/Tier-1 → mass-dynamics, Tier 3/Tier-3 → ensemble-width; capitalised at sentence/heading start; every changed line reviewed in the diff.
- No numeric change anywhere; no commit without the user's request.

## Review Focus

- A string built at runtime (`f"tier0_9A_{law}"`, `"{law}_N6000"`) that no token rule sees → covered by the leftover-guard test and by the figure gate reading the renamed dirs.
- A protected historical name rewritten by accident → leftover-guard allow-list doubles as a check that these names are still present.
- Reference JSON numbers drifting → Task 4 numeric JSON comparison.
- Tautological test names after the rename (`test_lq_is_b2` → `test_lq_is_lq`) → hand-renamed in Task 2.
- Figures whose legends contained old names → figure gate: numbers differ 0, pixel differences only in those figures.

---

### Task 1: Rewrite script and dry run

- [ ] Write `rename_terms.py` (scratchpad) implementing the constraints above; `--dry` prints a token → replacement table and the path renames.
- [ ] Review the dry-run table against the spec mapping tables; fix rules until every row matches.

### Task 2: Code, tests, scripts, fixtures (spec stages a + b)

- [ ] Run the script on `*.py`, `tests/fixtures/**`, and `git mv` the scripts, tests, scoring module and fixture dirs.
- [ ] Rename on disk: `B2/B3/h405_N6000` → `LQ/LQ_eff/CC_N6000`, `tier0_9A_{B2,B3,h405}` → `calibration_9A_{LQ,LQ_eff,CC}`, `tier0_18A_B2[_stuck]` → `calibration_18A_LQ[_stuck]`.
- [ ] Hand-fix tautological test names; review comment prose.
- [ ] Run `python -m pytest -q`; expected: all pass.

### Task 3: Docs (spec stage c)

- [ ] Run the script on `*.md`; add the law-vs-bundle sentence to `docs/calibration.md`; label historical dirs; fix headings (`### Tier 0` → `### Calibration`).
- [ ] Run `python -m pytest -q tests/test_docs.py tests/test_figure_inputs.py`; expected: pass.

### Task 4: Data files (spec stage d)

- [ ] `git mv` reference JSONs and figures/tables per the spec; rewrite label strings in JSON/CSV.
- [ ] Check: every reference JSON (and the bundle `fit_parameters.json`) old vs new equal after removing strings; CSV numeric columns equal.
- [ ] Rewrite `data/runs/thesis_scores.csv` labels/containers.
- [ ] Run `scripts/run_thesis_figures.py`; expected: 43 figures, 0 numbers differ, only legend-bearing figures and the 8 legacy files differ; commit-ready figures regenerated.

### Task 5: Leftover guard (spec stage e)

- [ ] Add `tests/test_terminology.py`: `git grep` live files for the old markers with the token boundary; assert hits ⊆ the protected-token allow-list.
- [ ] Run full suite, fingerprint (11 models, 664 arrays identical) and the generator gate with the new preset names.
- [ ] Write the old → new table for the thesis LaTeX to the scratchpad; report; offer staged commits.
