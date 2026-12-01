# Plan-id rename: no slice, phase or plan-step ids in live comments

Date: 2026-12-01. Handover P6, Task 11. Status: design, awaiting approval.
Follows the goal-number rename (`2026-12-01-goal-number-rename-design.md`).

## Intent

Comments, docstrings and docs still name the work items of historical plans:
slices (Slice L, Slice T2, Slice-G, ...), phases (Phase A/B/C), plan steps
(T5, T6, ...), cleanup items (C5.3, C6.2) and plan sections (§I.10, §I.11,
Addendum C/I). Without the old documents they mean nothing. They are replaced
by what they stand for: in almost every case the module or the model piece the
slice built. Comment and docstring text only: no identifier, number, schema,
draw order or figure changes, except error-message text where a test matches
it (changed together).

## Rules (as for the goal numbers, option A)

1. A bare id is dropped where the sentence already says what it means, and
   otherwise replaced by its meaning from the table below.
2. A citation that names the document and its tag stays (e.g.
   `TIER2_STAIRCASE_PROBE_PLAN.md §I.10 (tag thesis-final)`). A bare plan
   section ("(§I.10)", "Addendum C.2", "probe plan Addendum C.2") whose pointer
   is worth keeping becomes such a named citation; otherwise it is dropped.
3. `§` references into live docs (`docs/physics.md §4`) stay: they resolve today.
4. Kept: handover phases P1–P7 and "handover Pn Task k" (they name plans in
   `docs/superpowers/`, and README §History explains them), research
   questions RQ1–RQ13 (defined in `docs/limits_and_open_questions.md`),
   the figure panel ids L-1…L-5 (local to their script), and the physics
   symbols that only look like ids (E₀–E₄ energies in `physics/collisions.py`,
   M1/M2 masses in `tests/test_detection_coulomb_closure.py`).
5. Out of scope: review ids (M1–M8, P1–P3 guards, E1–E4 items). They are
   few and mostly in tests; a later item if wanted.

## Meaning table (sources at tag thesis-final)

Sources, all at the tag:
- `docs/drag_port/Tier2/drag_migration_log_tier2.md` (tag thesis-final);
- `docs/drag_port/Tier2/TIER2_STAIRCASE_PROBE_PLAN.md` (tag thesis-final), Addenda C and I;
- `docs/drag_port/Tier0/drag_migration_log_tier0.md` (tag thesis-final);
- `docs/POST_THESIS_CLEANUP.md` (tag thesis-final).

| id | meaning used in the rewrite |
|---|---|
| Phase A | the internal-energy primitives (ladder, cooling, budget) |
| Phase B | the stochastic channels (helium density, pickup, evaporation) |
| Phase C | the five-term energy schema and the biphasic generative driver |
| Slice L | the dissociation ladder (`physics/dissociation_ladder.py`) |
| Slice K | solvation cooling (`physics/solvation_cooling.py`) |
| Slice U | the internal-energy budget (`physics/internal_energy_budget.py`) |
| Slice ρ / rho | the helium-density gate (`physics/helium_density.py`) |
| Slice P | pickup (`physics/pickup.py`) |
| Slice Q | evaporation (`physics/evaporation.py`) |
| Slice X | the five-term energy ledger (schema v7 + closure) |
| Slice G / Slice-G | the biphasic generative pre-step (`ion_propagation_step`) |
| Slice DS | the detection stage (`simulation/detection_stage.py`) |
| Slice B | the four-term energy ledger of the anchored schedule |
| Slice M, Slice S | the mass-jump primitive and its kick factor (anchored-schedule era) |
| Slice E3, Slice E4 | the abundance loader; the W₁ (Wasserstein) comparison |
| Slice 1–4 (calibration era) | gated drag module; BAOAB ion stepper; config and guard; ion-driver rewiring |
| Slice T1 / T1 | the `capped_cubic` drag arm |
| Slice T2 / T2 | the ladder config surface |
| Slice T3, T4 | generator and pilot runs; scoring and winner selection |
| Slice T5 / T5 | the initial-shell dressing arm |
| Slice T6 / T6 | the E₀–dressing coupling (the p-law) |
| Slice T7 / T7 | the birth-position-law arm |
| Slice T8 | the droplet prior |
| Slice T9 / T9 | the dressed confirmation re-run |
| §I.3 | the locked pure-cubic tail family |
| §I.10, §I.11 | the MD confirmation build; the geometry closure (rule 2 for the pointer) |
| Addendum C (C.2) | the detected-read re-score (Wave 7) |
| Addendum I | drag-form reachability and calibration |
| C5.3, C5.4 | config defaults and guard; cleanup and manifest (post-thesis cleanup) |
| C6.2, C6.3 | the drag reference tree follow-ups (post-thesis cleanup) |

Where a module name is the meaning and the comment sits in that module, the
id is simply dropped.

## Approach

Hand edits from a literal (file, old, new) list in a scratch script that
reports any miss, as for the goal citations: about 430 hits in about 60 files,
each needing a reading. Then the guard `tests/test_terminology.py` gains the
families (`Slice[- ]\w+`, `Phase[- ][A-F]`, `\bT[1-9]\b`, `\bC[56]\.\d`,
`§I\.\d+`, `Addendum [A-I]`), with named tagged citations allowed.

## Gates

- full suite green (comment edits plus any message text a test matches);
- fingerprint identical (11 models, 664 arrays);
- `run_thesis_figures`: 43 figures, 0 numbers differ, only the 8 legacy differ;
- generator gate: everything skipped, 0 files changed.

Commits on request: spec, code and tests, docs, guard.

## Risks

- A wrong meaning: the table cites its source; a reviewer can check a row
  against the tag with `git show thesis-final:<path>`.
- Scale: the edit list is long; it is applied file by file and the diff
  read before the gates run.
