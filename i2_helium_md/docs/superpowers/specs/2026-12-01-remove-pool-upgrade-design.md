# Remove the detection-only pool upgrade path

Date: 2026-12-01. Branch `handover`, P6 Task 11. Follows
[2026-12-01-merged-thesis-pools-design.md](2026-12-01-merged-thesis-pools-design.md).

## Why

`pool_battery` can upgrade a pool of the earlier layout (`cfg.json`,
`detection.npz`, `README_POOLED.txt`) in place by adding the merged MD files.
Its only job was to upgrade the stored B2, B3 and h405 pools, and it did
that in 535820f. No thesis-named pool of the old layout is left
(`B2_N6000`, `B3_N6000` and `h405_N6000` are complete). A fresh clone starts
with an empty `data/runs/`. So the branch can no longer run on real data
(project rule 2: no dead code).

It also leaves a trap. If an old-layout pool turns up under a thesis name,
`gen_thesis_laws` treats it as "not complete" and queues all six members.
With the default `MEMBERS_ROOT` (`data/runs/.members`) it does not find the
stored members, so it re-runs them from scratch (hours) with no warning.

## What goes

`i2_helium_md/simulation/battery.py`

- `DETECTION_ONLY_POOL_ARTIFACTS` and `is_detection_only_pool`.
- The upgrade branch at the top of `pool_battery`'s pool step (the
  `if is_detection_only_pool(...)` block, its "upgraded" print and the
  "members of an upgrade are kept" rule).
- The upgrade wording in the docstrings of `pool_battery` (summary,
  `keep_members`, `PoolMergeError`) and `_removed_on_failure` ("a valid
  detection-only pool for an upgrade").

`scripts/gen_thesis_laws.py`

- The `"detection_only"` state in `_pool_state` and the imports
  `DETECTION_ONLY_POOL_ARTIFACTS` and `is_detection_only_pool`. This also
  settles the deferred minor "redundant check in `_pool_state`".
- The docstring paragraph on upgrading (lines 14–16).

Tests

- `tests/test_battery.py`: `_detection_only_pool`,
  `test_a_detection_only_pool_is_upgraded`,
  `test_a_failed_upgrade_leaves_the_detection_only_pool`,
  `test_an_upgrade_never_removes_members`,
  `test_a_detection_only_pool_with_other_arrays_is_refused_and_untouched`.
- `tests/test_gen_thesis_laws.py`:
  `test_a_detection_only_pool_is_upgraded_from_kept_members`.

Docs

- `docs/reproduce.md`: the paragraph "Upgrading a pool of the earlier
  layout".
- `docs/simulation/battery_module.md`: the `is_detection_only_pool` row,
  the "detection-only for an upgrade" clause, the paragraph "A
  detection-only pool of the earlier layout … gets the merged files added",
  and the upgrade half of the test-table row.

## What stays

- **Reading detection-only pools.** The 12 historical
  `9A_*_N6000_*pooled_th500` containers keep this layout and their names.
  `plot_detection_summary` still summarises such a pool with the MD pages
  skipped, and `tests/test_plot_detection_summary.py::
  test_a_detection_only_pool_skips_and_names_the_gap` stays. This spec does
  not change any analysis.
- **The layout description.** The "detection-only pool (the layout before
  2026-12-01)" row of the `battery_module.md` layout table stays as a
  description of stored data, without the constant name.
- **Everything else in `pool_battery`.** The new-pool path, the skip of a
  complete pool (`_require_same_detection`), `keep_members`, the refusal
  and cleanup on a failed merge, `verify_pool`, and the skip of a complete
  pool in `gen_thesis_laws`.

## Behavior afterwards

An old-layout directory at a pool path is refused **before any member
runs**:

- `gen_thesis_laws.main` calls `_pool_state` for each law before
  `run_battery`. `_pool_state` is just `is_finished(pool, cfg,
  POOL_ARTIFACTS)`. With `cfg.json` and `detection.npz` present and the
  other four files missing, that raises `RunDirectoryMismatch` "incomplete
  run, missing [...]. Move the directory away to run it again."
- `pool_battery` called directly on such a directory raises the same error
  from its `is_finished(out_dir, cfg, POOL_ARTIFACTS)` check.

That message is accurate, so no new message or code is added. Moving the
directory away and running the script rebuilds the pool in the current
layout.

## Tests

Two tests replace the removed ones:

- `tests/test_battery.py`: `pool_battery` on an old-layout pool raises
  `RunDirectoryMismatch` naming the missing files and leaves the directory
  untouched (the `battery_module.md` test table names this file).
- `tests/test_gen_thesis_laws.py`: an old-layout pool under a thesis name (`cfg.json`, `detection.npz`,
  `README_POOLED.txt`) makes `main()` raise `RunDirectoryMismatch` naming
  the missing files, and **no member runs** (`battery.run_member`
  monkeypatched to fail, as in the existing complete-pool test). The pool
  directory is unchanged.

Then run `tests/test_battery.py`, `tests/test_gen_thesis_laws.py`,
`tests/test_plot_detection_summary.py` and `tests/test_docs.py`, then the
full suite.

## Not in scope

- No change to stored data. The upgraded pools and the 9A containers stay as
  they are.
- No change to physics, checkpoint schema, draw order or merge rules.
- The other deferred minors (the `_write_merged` memory note, the g13 names
  `read_member` and `cat`, the `merge_stage1_events` row-order wording, a
  Windows lock during `rmtree`) are separate items.
