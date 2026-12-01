# The `battery.py` module

> Module `i2_helium_md/simulation/battery.py`, with the merge rules in
> `i2_helium_md/simulation/pooling.py`. Checked against the code on 2026-12-01.

## What problem does this file solve?

A thesis law is not one run but a **battery**: six members (seeds s1–s6) of
N = 1000 molecules each, every member running all three stages, then merged
into one N = 6000 pool that holds every artifact. The members are a work
product: they run in parallel, fail and resume one at a time, and are removed
once the pool is verified (unless kept). Without one owner for that, each generator would
re-implement:

- the stage chain: neutral → ion to the handover → detection;
- the rule for an existing directory: run, skip or refuse;
- the protection against two processes writing the same directory;
- parallel members and the pooling that keeps fragment pairs together.

This module is that owner. Its one rule: **nothing here overwrites a file.**
A run directory is run when it holds no artifact, skipped when it is complete
and holds the same model, and refused otherwise. The only removal is that of
member directories, after the pool they were merged into passed
`verify_pool`, and only with `keep_members=False`. A member is renamed to
`<name>.removing` before it is deleted, so a delete that fails part-way
(a Windows lock) never leaves a half-removed member under its name.

## Position in the dependency chain

```
simulation/neutral.py, simulation/ion.py, simulation/detection_stage.py   the three stages
simulation/run_directory.py, simulation/stage1_events.py                  the artifacts
simulation/pooling.py                                                     merge rules, verify_pool
presets.same_model                                                        "same model" test
   ↓
simulation/battery.py      ← THIS MODULE
   ↓
scripts/gen_thesis_laws.py      run_battery + pool_battery (the thesis laws)
scripts/gen_legacy_runs.py, scripts/gen_calibration_runs.py   run_neutral_and_ion (two-stage runs)
postprocess/scoring/battery_score.py    scores of finished members and pools
```

## Directory layouts

| kind | files (`ARTIFACTS` constants) |
|---|---|
| member | `cfg.json`, `neutral.npz`, `ion.npz`, `stage1_events.npz`, `detection.npz` (`ARTIFACTS`) |
| two-stage run (legacy, calibration) | `cfg.json`, `neutral.npz`, `ion.npz` (`TWO_STAGE_ARTIFACTS`) |
| pool | `cfg.json`, `neutral.npz`, `ion.npz`, `stage1_events.npz`, `detection.npz`, `pool.json` (`POOL_ARTIFACTS`) |
| detection-only pool (the layout before 2026-12-01; read only, never written or upgraded) | `cfg.json`, `detection.npz`, `README_POOLED.txt` |

Other entries in a directory are ignored. A pool's `cfg.json` is the first
member's with `num_molecules` summed. A pool is a self-contained run of
N = 6000 molecules: every analysis reads it like a member. `pool.json`
(`POOL_MANIFEST`) records the ion order and, per member in pool order, its
directory name, `seed` and `num_molecules`; it is what makes the pool
reproducible, since `cfg.json` holds only the first member's seed.

## Run, skip or refuse

`is_finished(run_dir, cfg, artifacts)` decides:

| directory state | result |
|---|---|
| none of the artifacts | `False`: run it |
| all of them, same model (`presets.same_model`) | `True`: skip, print `skip (complete)` |
| some missing | `RunDirectoryMismatch`, naming the missing files |
| a truncated `.npz` | `RunDirectoryMismatch` (damaged run) |
| unreadable `cfg.json` | `RunDirectoryMismatch` with its path |
| a different model | `RunDirectoryMismatch`, naming each differing field |
| `.running` present | `RunDirectoryMismatch` (claimed by another process, or a crash) |

`same_model` ignores the bundle labels (`drag_bundle`,
`drag_coefficients.bundle_id`), so a finished run with a historical bundle id
counts as the same model ([../calibration.md](../calibration.md) §Bundles).

**The claim.** `claimed(run_dir, cfg, artifacts)` creates the lock file
`.running` exclusively, yields whether the run still has to be written (another
process may have finished it meanwhile), and removes the lock afterwards, also
after a failure. A crash leaves the lock behind, and the next call refuses
until the directory is moved away.

## The handover

Stage I ends at `T_HANDOVER_PS` = 500 ps, and the detection stage starts from
the **last stored ion column**, which must therefore be the state at exactly
500 ps. `verify_handover_alignment(cfg)` checks that the last internal step
lies at 500 ps and that the storage stride is `STORAGE_STRIDE` = 16, which
divides the last step id 50 000. The ion-checkpoint budget
`ion_storage_budget_bytes(N)` scales with N: it holds `STORED_ION_COLUMNS` =
3126 columns at every ensemble size, so the stride is 16 for any N (at N = 1000
it is the budget of the thesis members). `run_member`
also checks the time of the last stored column after the ion stage. Smoke
runs (`smoke=True`) skip both checks.

## Public API

| function | does |
|---|---|
| `run_member(cfg, run_dir, *, smoke=False)` | the three stages of one member, with `record_events=True`; or skip |
| `run_battery(cfgs, *, concurrency=2, smoke=False)` | several members, `concurrency` processes at a time; returns the directories in the given order |
| `run_neutral_and_ion(cfg, run_dir)` | neutral and ion stage only, into `TWO_STAGE_ARTIFACTS`; or skip |
| `pool_battery(run_dirs, out_dir, *, keep_members=True)` | merge finished members into `out_dir`, verify, then remove the members if asked; or leave an equal pool as it is |
| `pool_members(members)` | the in-memory pooling of `DetectionResult`s |
| `is_finished`, `claimed`, `verify_handover_alignment` | as above |
| `RunDirectoryMismatch` | the error for partial, damaged, claimed or different directories |

**Failures in a battery.** After a failure, members already started finish
and no new one starts. Members are submitted one at a time, because a process
pool would otherwise prefetch queued jobs. A killed worker (out of memory, for
example) leaves its member incomplete and is reported as such. The
`RuntimeError` names every failed member; the first failure is its cause.

## Pooling

Every pooled artifact uses one ion order, `pooling.pool_order`: member `k`
of `K`, member ion `i` of `2N` goes to `k·N + i` for the first fragment
(`i < N`) and to `K·N + k·N + (i − N)` for the second; per-molecule arrays
(`r0`, `E_initial_eV`, `b_ion_outside`) are concatenated in member order. So
ion `i` is the same ion in all four files, and `(i, i + num_molecules)` stays
a pair, as in a member. Plain concatenation would break the pair covariance
that the angular analysis reads.

- `detection.npz`: `pool_members`, which also rebuilds the ragged per-ion
  event record (`event_offsets`) and checks 60 randomly chosen molecules
  (fixed seed) against their source members.
- `neutral.npz`, `ion.npz`: `merge_neutral`, `merge_ion`. Every field has an
  explicit rule (reordered per ion, concatenated per molecule, equal and
  copied, summed, or the time axis, which must be identical). The
  `temperature_diagnostic` of the ion checkpoint is a per-step ensemble
  value and must be all-NaN in every member, as it is in every drag run (no
  collisions). A field without a rule refuses the merge (`PoolMergeError`).
- `stage1_events.npz`: `merge_stage1_events` concatenates the event and
  crossing rows and maps `event_ion` and `crossing_ion` to pooled ions; steps
  and times are kept (one `dt_ps`).

`verify_pool` then checks the written pool against the members: every file
loads against the pool `cfg.json`; 60 sampled molecules (fixed seed) equal
their source in all four files, both fragments and their event rows; the
merged event log replays the merged `n_shell` at every stored column; and the
5-term ledger at the `ion.npz` end equals the detected one within 1e-9 eV
per molecule (`STAGE_BOUNDARY_TOL_EV`). `pool.json` is written only after
that. The thesis panels, the chord map and the shed timing read a pool only
when it holds `pool.json`; the other analyses read its `detection.npz`
directly. A refused
merge or a failed verification removes the files this call wrote, so the
directory is as before, empty; the members stay. A killed process leaves its `.running` lock and the next
call refuses until the directory is cleaned up. The merge holds the members' and the merged `ion.npz` in memory (about 9 GB for
six thesis members); a pooled `ion.npz` is about 2 GB on disk and 4.5 GB
when loaded.

A detection-only pool of the earlier layout is refused as incomplete (the
merged files are missing); move it away to pool again. A pool complete
before the call is skipped and its members are left as they are.

`pool_battery` refuses, before writing:

- members without, or with a truncated, `detection.npz`;
- members that differ in more than the seed, or that repeat or omit a seed;
- a `detection.npz` of another size than its `cfg.json`;
- two members holding the same ions under two seeds;
- an `out_dir` that holds a different pool, or is partial or claimed.

## Regression tests

These are locked in by `tests/test_battery.py`:

| Quantity | Expected |
|---|---|
| A smoke member writes every artifact; a complete member is skipped; extra entries are ignored | as stated |
| A different model, a partial directory, a truncated file, a corrupt cfg and a claimed directory are refused, and nothing is touched | `RunDirectoryMismatch` |
| A run finished while waiting for the claim is not overwritten; a failed run releases its claim | as stated |
| A list override and a historical bundle label count as the same model | skip |
| Handover alignment holds for the thesis settings; another stride or a window that misses 500 ps is refused | as stated |
| A failure stops new members and is named; started members finish; a killed worker is reported; zero workers refused | as stated |
| The thesis pool detection is rebuilt array for array; fragment pairs stay together; `pool.json` names members, seeds and order | exact |
| A new pool holds `POOL_ARTIFACTS` and verifies; members are kept by default, removed only after a verified merge (renamed to `.removing` first), and left beside a pool complete before the call | as stated |
| A detection-only pool is refused as incomplete, untouched; a crashed pool write is refused and the members kept | as stated |
| Every pool refusal listed above | as stated |
| Two-stage runs hold three files, are skipped when complete and refused otherwise | as stated |

`tests/test_pooling.py` locks the merge rules (the documented ion order, every
per-ion field, the event remap, the shared order with `pool_members`, each
refusal) and `verify_pool` (a correct pool passes; a swapped fragment block, a
spurious event and a 1 meV stage-boundary error are caught).
