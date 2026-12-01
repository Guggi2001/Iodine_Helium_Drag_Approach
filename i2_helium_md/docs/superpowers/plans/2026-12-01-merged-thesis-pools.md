# Merged Thesis Pools Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A thesis battery stores one self-contained pool per law (`cfg.json`, `neutral.npz`, `ion.npz`, `stage1_events.npz`, `detection.npz`, `pool.json`); members are a temporary work product; analyses read pools directly.

**Architecture:** A new `simulation/pooling.py` merges member checkpoints in the pooled ion order that `pool_members` already uses for detection, and verifies a written pool against its members. `battery.pool_battery` writes and verifies the merged artifacts, upgrades detection-only pools, and removes members only after verification and only when asked. `gen_thesis_laws.py` runs members under `data/runs/.members/` and skips laws whose pool is complete. The member plumbing added in `ea67655` is then removed from the analysis code.

**Tech Stack:** Python 3.13, numpy, pytest; existing `RunDirectory`, checkpoint and `Stage1EventLog` I/O.

**Spec:** `docs/superpowers/specs/2026-12-01-merged-thesis-pools-design.md` (approved 2026-12-01).

## Global Constraints

- No change to physics, random draws, checkpoint schemas or config schema. A member run is bit-identical to today's.
- Pooled ion order, every artifact: member `k` of `K`, member ion `i` of `2N` → `k·N + i` if `i < N`, else `K·N + k·N + (i − N)`. Per-molecule arrays: member molecule `j` → `k·N + j`.
- `temperature_diagnostic` must be all-NaN in every member; anything else refuses the merge.
- A field without a merge rule refuses the merge (no silent default).
- Never rewrite a stored `cfg.json`, never rename a finished run; load with `allow_pickle=False`.
- Members are removed only after the written pool verified, and only with `keep_members=False`.
- Interpreter: `& "$env:LOCALAPPDATA\Programs\Python\Python313\python.exe"`; suite `-m pytest -q`.
- Commits: none without the user's explicit request in the current message. Each task ends by offering one.
- No MD into `data/runs` of the working repo. Writing the merged pools there (Task 5) needs the user's go-ahead at that step.

## Review Focus

1. Members whose time axes or settings differ (one member re-run with another `dt_ion` or stride) → the merge refuses and names the field; nothing is written. Test in Task 1.
2. A crash while the pool is written (`.running` left, a truncated `ion.npz`) → the next run refuses with the existing "claimed"/"damaged" message; members are untouched. Test in Task 3.
3. `gen_thesis_laws.py` re-run after the members were removed → the complete pool is skipped, no member is re-run. Test in Task 4.
4. A detection-only pool whose stored `detection.npz` differs from the re-pooled members → refused, nothing added. Test in Task 3.
5. A pool merged from members in another order than `THESIS_MEMBER_SEEDS` → the manifest records the order used; the verification still passes (order is the pool's definition). Test in Task 3.

---

### Task 1: Merge rules (`simulation/pooling.py`)

**Files:**
- Create: `i2_helium_md/simulation/pooling.py`
- Modify: `i2_helium_md/simulation/battery.py` (`pool_members` takes its ion order from `pool_order`)
- Test: `tests/test_pooling.py`

**Interfaces:**
- Produces:
  - `pool_order(num_members: int, num_molecules: int) -> tuple[np.ndarray, np.ndarray]`: for every pooled ion (length `2·K·N`), its member index and member ion index.
  - `merge_neutral(members: list[NeutralCheckpoint]) -> NeutralCheckpoint`
  - `merge_ion(members: list[IonCheckpoint]) -> IonCheckpoint`
  - `merge_stage1_events(members: list[Stage1EventLog], num_molecules: int) -> Stage1EventLog`
  - `PoolMergeError(ValueError)`: raised for every refusal, message names the field and the member.
  - Module constants naming the field groups per dataclass (`_PER_ION`, `_PER_MOLECULE`, `_EQUAL`, `_SUMMED`, `_TIME_AXIS`, `_ALL_NAN`); a dataclass field in none of them raises `PoolMergeError("no merge rule for <field>")`.

- [ ] **Step 1: Write the failing tests** in `tests/test_pooling.py`, on two smoke members made with the `smoke_cfg`/`run_member` recipe of `tests/test_battery.py` (N = 4, `ion_simulation_time=0.5`, seeds s1/s2; module-scoped fixture):
  - `test_pool_order_matches_the_documented_map`: `pool_order(3, 2)` gives member `[0,0,1,1,2,2,0,0,1,1,2,2]`, ion `[0,1,0,1,0,1,2,3,2,3,2,3]`.
  - `test_merged_ion_reorders_every_per_ion_field`: for every `(2N, …)` field and molecule `m` of member `k`, `merged[k·4 + m] == member_k[m]` and `merged[8 + k·4 + m] == member_k[m + 4]`; `num_molecules == 8`; `time_ps` equal to member 0's.
  - `test_merged_ion_concatenates_per_molecule_fields`: `b_ion_outside`, and in `merge_neutral` `r0`, `E_initial_eV`, are member 0's then member 1's.
  - `test_merged_neutral_reorders_like_ion`: same index map on `positions_x`, `droplet_radii`.
  - `test_merged_events_map_ions_and_keep_steps`: every merged event row equals its member row except `event_ion`, `crossing_ion`, which map through `pool_order`; `num_atoms == 16`; `dt_ps` equal.
  - `test_merge_matches_pool_members_order`: with `det = pool_members(detections)` and `ion = merge_ion(...)`, for every scored ion (`det.detected_mask`) `ion.n_shell[:, -1] − np.diff(det.event_offsets) == det.n_detected` (the per-ion identity `tier2_g13_shed_timing.read_member` checks; it holds only if both artifacts use one ion order).
  - `test_merge_refuses_differing_time_axes` (Review Focus 1): shift member 1's `time_ps` by 1e-9 → `PoolMergeError` naming `time_ps`.
  - `test_merge_refuses_differing_settings`: member 1 `mass_scenario="fixed"` → names `mass_scenario`; event logs with different `dt_ps` → names `dt_ps`.
  - `test_merge_refuses_a_measured_temperature_diagnostic`: one finite value → names `temperature_diagnostic`.
  - `test_merge_refuses_an_unknown_field`: monkeypatch `_PER_ION` to drop `n_shell` → `"no merge rule for n_shell"`.
  - `test_merge_refuses_unequal_n`: members of N 4 and 3 → `PoolMergeError`.

- [ ] **Step 2: Run** `python -m pytest -q tests/test_pooling.py` — expected: collection error, `pooling` not found.

- [ ] **Step 3: Implement** `pooling.py` per the Interfaces. Field groups for `IonCheckpoint`: per-ion = every field with leading dimension `2N`; per-molecule = `b_ion_outside`; equal = `mass_scenario`, `schema_version`; summed = `num_molecules`; time axis = `time_ps`; all-NaN = `temperature_diagnostic`. `NeutralCheckpoint`: per-molecule = `r0`, `E_initial_eV`; equal = `schema_version`. `Stage1EventLog`: summed = `num_atoms`; equal = `dt_ps`, `stage1_events_schema_version` (if a dataclass field); event rows = `event_*` (concatenated, `event_ion` mapped), `crossing_*` (concatenated, `crossing_ion` mapped). The member-to-pooled ion map is the inverse of `pool_order`. Then replace the inline `order` list in `battery.pool_members` with `pool_order`.

- [ ] **Step 4: Run** `python -m pytest -q tests/test_pooling.py tests/test_battery.py` — expected: all pass (the battery tests prove `pool_members` is unchanged).

- [ ] **Step 5: Offer the commit** (`P6 Task 11: pooling.py merges member checkpoints in the pooled ion order`).

### Task 2: Verification of a written pool

**Files:**
- Modify: `i2_helium_md/simulation/pooling.py`
- Test: `tests/test_pooling.py`

**Interfaces:**
- Consumes: Task 1 `pool_order`, merge functions.
- Produces: `verify_pool(pool_dir: Path, member_dirs: list[Path], *, sample: int = 60, seed: int = 20260730) -> None`, raising `PoolMergeError` with the first mismatch.

Checks, in order: every artifact loads through `RunDirectory` / `load_stage1_events` / `load_detection_result` against the pool `cfg.json`; for `sample` molecules (fixed `seed`), both fragments, every per-ion and per-molecule field of `neutral.npz`, `ion.npz`, `detection.npz` equals the source member's, and the sampled ions' event and crossing rows equal the member's (ion mapped); `replay_n_shell` of the pooled log reproduces pooled `n_shell` at every stored column (`np.rint(time_ps / dt_ps)` steps, as `tier2_g13_shed_timing.read_member`); the 5-term stage boundary `detected_energy_totals(det).E_system_eV − ion_energy_totals(ion).E_system_eV[-1]` is below 1e-9 eV (the member test's bound: float summation over 2N ions).

- [ ] **Step 1: Write the failing tests:** `test_a_correct_pool_verifies` (write the Task 1 merges of the two smoke members plus `pool_members` detection into `tmp_path` through `RunDirectory`, `save_stage1_events`, `save_detection_result`, with the summed cfg; `verify_pool` returns `None`); `test_a_swapped_fragment_block_is_caught` (swap rows `0:8` and `8:16` of the merged ion `positions_x` before saving → `PoolMergeError` naming `positions_x`); `test_a_wrong_event_ion_is_caught` (add 1 to one `event_ion` → error names the event log or the replay); `test_a_broken_stage_boundary_is_caught` (add 1 meV to one ion's final `E_kin_eV` → error names the stage boundary). Use `sample` ≥ N·K so the smoke pool is checked fully.
- [ ] **Step 2: Run** them — expected: fail, `verify_pool` not defined.
- [ ] **Step 3: Implement** `verify_pool`.
- [ ] **Step 4: Run** `python -m pytest -q tests/test_pooling.py` — expected: pass.
- [ ] **Step 5: Offer the commit.**

### Task 3: `pool_battery` writes full pools, upgrades detection-only pools, removes members on request

**Files:**
- Modify: `i2_helium_md/simulation/battery.py`
- Test: `tests/test_battery.py`

**Interfaces:**
- Consumes: Tasks 1–2.
- Produces:
  - `POOL_ARTIFACTS = ("cfg.json", "neutral.npz", "ion.npz", STAGE1_EVENTS_FILENAME, "detection.npz", "pool.json")`
  - `DETECTION_ONLY_POOL_ARTIFACTS = ("cfg.json", "detection.npz", "README_POOLED.txt")` (the stored layout before this change)
  - `POOL_MANIFEST = "pool.json"`, content `{"format": 1, "ion_order": "<the Global Constraints rule as text>", "members": [{"name": str, "seed": int, "num_molecules": int}, …]}` in pool order.
  - `pool_battery(run_dirs: list[Path], out_dir: Path, *, keep_members: bool = True) -> Path` (library default keeps members: removing data is opt-in).

Behaviour: existing refusals unchanged. Then, by state of `out_dir`: complete new pool with the same model → compare stored `detection.npz` with the re-pooled one as today, skip, members untouched; complete detection-only pool with the same model → stored `detection.npz` must equal the re-pooled one (else `RunDirectoryMismatch`, nothing written; Review Focus 4), then add the MD artifacts and `pool.json` under `claimed(...)`, leaving `cfg.json`, `detection.npz`, `README_POOLED.txt` untouched; empty → write all `POOL_ARTIFACTS` under `claimed(...)` (no README for new pools). After writing, `verify_pool(out_dir, run_dirs)`; only if it passes and `keep_members` is False, `shutil.rmtree` each member directory and print which. A failed verification leaves everything as written and raises. Members are loaded one at a time per artifact; peak memory is the merged `ion.npz` plus one member (spec: accepted).

- [ ] **Step 1: Update and add tests** in `tests/test_battery.py`:
  - Replace `test_pool_readme_names_members_and_seeds` with `test_pool_manifest_names_members_seeds_and_order` (names, seeds, N in run order).
  - `test_new_pool_holds_every_artifact_and_verifies` (all `POOL_ARTIFACTS` present; `verify_pool` passes).
  - `test_members_are_kept_by_default` and `test_members_are_removed_only_after_a_verified_pool` (`keep_members=False`; with `verify_pool` monkeypatched to raise, the members still exist).
  - `test_a_detection_only_pool_is_upgraded` (build an old-layout pool by writing `cfg.json`, `detection.npz`, `README_POOLED.txt`; after `pool_battery` the three files are byte-identical and the MD artifacts exist).
  - `test_a_detection_only_pool_with_other_arrays_is_refused_and_untouched` (Review Focus 4).
  - `test_a_crashed_pool_write_is_refused_and_members_kept` (Review Focus 2: leave `.running` in `out_dir`, then a truncated `ion.npz` without the lock; both raise `RunDirectoryMismatch`; members untouched).
  - `test_member_order_is_recorded` (Review Focus 5: pool `[s2, s1]`; manifest lists s2 first; verification passes).
  - Keep `test_thesis_pool_is_rebuilt_array_for_array` (detection-only comparison of the committed pool still holds: compare `detection.npz` and cfg).
- [ ] **Step 2: Run** `python -m pytest -q tests/test_battery.py` — expected: the new tests fail.
- [ ] **Step 3: Implement** in `battery.py`.
- [ ] **Step 4: Run** `python -m pytest -q tests/test_battery.py tests/test_pooling.py` — expected: pass.
- [ ] **Step 5: Offer the commit.**

### Task 4: `gen_thesis_laws.py` runs members in the work directory

**Files:**
- Modify: `scripts/gen_thesis_laws.py`, `i2_helium_md/presets.py` (add `MEMBERS_ROOT = RUNS_ROOT / ".members"`)
- Test: `tests/test_gen_thesis_laws.py`, `tests/test_figure_inputs.py` (driver-made names: `.members`)

**Interfaces:**
- Consumes: Task 3 `pool_battery(..., keep_members=)`, `POOL_ARTIFACTS`, `is_finished`.
- Produces: USER SETTINGS `MEMBERS_ROOT = OUTPUT_ROOT / ".members"` and `KEEP_MEMBERS = False`; `member_dir(law, member)` builds under `MEMBERS_ROOT` (smoke: `OUTPUT_ROOT / "smoke" / ".members"`); smoke runs now pool too, into `OUTPUT_ROOT / "smoke" / <pool name with N = 6 · 20>`, and are not scored.

Behaviour: before running, a law whose pool `is_finished(pool_dir, _pool_cfg(law), POOL_ARTIFACTS)` is skipped entirely (printed), so a re-run after member removal runs nothing (Review Focus 3). Members of the other laws run as today; then `pool_battery(members, pool_dir(law), keep_members=KEEP_MEMBERS)`. The upgrade of the three stored pools (Task 5) is this driver with `MEMBERS_ROOT = RUNS_ROOT`, `KEEP_MEMBERS = True`.

- [ ] **Step 1: Update tests:** `test_directory_names` expects members under `.members`; add `test_a_complete_pool_skips_its_law` (create a complete pool via a smoke run, remove its members, run `main()` again with `run_member` monkeypatched to raise: no call); `test_smoke_run_pools_and_removes_members` (smoke run end to end: pool holds `POOL_ARTIFACTS`, `.members` empty); `test_keep_members_keeps_them`. `made_by_a_driver` in `tests/test_figure_inputs.py` adds `".members"`.
- [ ] **Step 2: Run** `python -m pytest -q tests/test_gen_thesis_laws.py tests/test_figure_inputs.py` — expected: new tests fail.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** the same — expected: pass.
- [ ] **Step 5: Offer the commit.**

### Task 5: Upgrade the three stored thesis pools (data step, user go-ahead)

**Files:** none in git. Writes `neutral.npz`, `ion.npz`, `stage1_events.npz`, `pool.json` into `data/runs/{B2,B3,h405}_N6000_pooled` (about 2 GB each).

- [ ] **Step 1: Ask the user** to confirm the write into `data/runs` (about 6 GB, members kept).
- [ ] **Step 2: Run** `scripts/gen_thesis_laws.py` with `MEMBERS_ROOT = RUNS_ROOT`, `KEEP_MEMBERS = True` set in a scratch copy of the settings or via a short scratchpad driver that sets them and calls `main()` (do not edit the committed defaults). Expected: every member "skip (complete)", each pool upgraded and verified, scores table unchanged (`git diff --stat data/runs/thesis_scores.csv` empty).
- [ ] **Step 3: Check** `python -m pytest -q tests/test_battery.py -k rebuilt` passes and each pool holds `POOL_ARTIFACTS`.

### Task 6: Analyses read pools; member plumbing removed

**Files:**
- Modify: `scripts/post_processing/thesis/tier2_g13_shed_timing.py` (`read_law(law)` reads `pool_dir(law)` through `read_runs([pool_dir(law)])`; `read_runs` stays the multi-directory reader; `main` takes `t_h`, `t_det` from the pool cfg), `scripts/post_processing/thesis/tier2_g6_chord_map.py` (`_decoupled_read` reads `[pool_dir(law)]`), `scripts/post_processing/common/thesis_panels.py` (remove `md_source_dirs`, `source_note`, `once` stays; pages require the artifacts in `run_dir` and skip naming the missing files), `scripts/post_processing/diagnostics/plot_detection_summary.py` (`_md_totals` reads `run_dir/ion.npz` or returns `(None, None)`), `i2_helium_md/presets.py` (remove `thesis_pool_members`; keep `thesis_law_of`, used by `run_name`), `i2_helium_md/postprocess/diagnostics/energy_balance.py` and `postprocess/__init__.py` (remove `pool_energy_totals`).
- Test: `tests/test_thesis_anchors.py` (`test_g13` skip condition on the pools' `stage1_events.npz`; the driver-name tests monkeypatch `pool_dir` instead of `member_dir`), `tests/test_plot_detection_summary.py` (drop the pool-member tests, keep skip tests), `tests/test_ion_energy_budget.py` (drop pooling tests; the pool stage-boundary test reads `B2_N6000_pooled/ion.npz` directly), `tests/test_thesis_runs.py` (drop `thesis_pool_members` test).

- [ ] **Step 1: Update the tests** as listed.
- [ ] **Step 2: Implement** the removals and switches.
- [ ] **Step 3: Run** `python -m pytest -q` — expected: all pass (the real-data tests run, since Task 5 wrote the pools).
- [ ] **Step 4: Run** `scripts/run_thesis_figures.py` (PYTHONPATH = repo, MPLBACKEND=Agg) — expected: "43 figures, 0 numbers differ", only the 8 `thesis_legacy` files "differs" (g6 scatter pixels may change; the g6 figures are not compared).
- [ ] **Step 5: Render** `plot_detection_summary` for `B2_N6000_pooled` into the scratchpad (load by path, `OUT_DIR` set) — expected: every page written, budget banner without a member note, stage boundary ~1e-15 eV.
- [ ] **Step 6: Offer the commit.**

### Task 7: Docs

**Files:** `docs/simulation/battery_module.md` (pool artifacts, manifest, merge and verification, member removal), `docs/simulation/run_directory_module.md` (pool layout), `docs/reproduce.md` (run layout, `.members`, `KEEP_MEMBERS`, the upgrade command, disk ~2 GB and memory ~4.5 GB per pooled `ion.npz`), `docs/config_and_presets.md` (`MEMBERS_ROOT`; drop `thesis_pool_members`), `scripts/post_processing/README.md` (pages read the run directory), `docs/superpowers/plans/2026-11-26-handover-p6.md` (Task 11 list: this item).

- [ ] **Step 1: Edit** the docs.
- [ ] **Step 2: Run** `python -m pytest -q tests/test_docs.py` — expected: pass.
- [ ] **Step 3: Offer the commit.**

After Task 7: tell the user the members under `data/runs/*_N1000_s*` are no longer read by any code and may be deleted by them.
