# The `battery.py` module

> Module `i2_helium_md/simulation/battery.py`. Checked against the code on 2026-11-26.

## What problem does this file solve?

A thesis law is not one run but a **battery**: six members (seeds s1–s6) of
N = 1000 molecules each, every member running all three stages, then pooled
into one N = 6000 result. Without one owner for that, each generator would
re-implement:

- the stage chain: neutral → ion to the handover → detection;
- the rule for an existing directory: run, skip or refuse;
- the protection against two processes writing the same directory;
- parallel members and the pooling that keeps fragment pairs together.

This module is that owner. Its one rule: **nothing here overwrites a file.**
A run directory is run when it holds no artifact, skipped when it is complete
and holds the same model, and refused otherwise.

## Position in the dependency chain

```
simulation/neutral.py, simulation/ion.py, simulation/detection_stage.py   the three stages
simulation/run_directory.py, simulation/stage1_events.py                  the artifacts
presets.same_model                                                        "same model" test
   ↓
simulation/battery.py      ← THIS MODULE
   ↓
scripts/gen_thesis_laws.py      run_battery + pool_battery (the thesis laws)
scripts/gen_legacy_runs.py, scripts/gen_tier0_runs.py   run_neutral_and_ion (two-stage runs)
postprocess/scoring/battery_score.py    scores of finished members and pools
```

## Directory layouts

| kind | files (`ARTIFACTS` constants) |
|---|---|
| member | `cfg.json`, `neutral.npz`, `ion.npz`, `stage1_events.npz`, `detection.npz` (`ARTIFACTS`) |
| two-stage run (legacy, Tier 0) | `cfg.json`, `neutral.npz`, `ion.npz` (`TWO_STAGE_ARTIFACTS`) |
| pool | `cfg.json`, `detection.npz`, `README_POOLED.txt` (`POOL_ARTIFACTS`) |

Other entries in a directory are ignored. A pool's `cfg.json` is the first
member's with `num_molecules` summed; it is not an MD run.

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
divides the last step id 50 000. The ion-checkpoint budget `MAX_BYTES_ION` is
chosen to give that stride at N = 1000 (3126 stored columns). `run_member`
also checks the time of the last stored column after the ion stage. Smoke
runs (`smoke=True`) skip both checks.

## Public API

| function | does |
|---|---|
| `run_member(cfg, run_dir, *, smoke=False)` | the three stages of one member, with `record_events=True`; or skip |
| `run_battery(cfgs, *, concurrency=2, smoke=False)` | several members, `concurrency` processes at a time; returns the directories in the given order |
| `run_neutral_and_ion(cfg, run_dir)` | neutral and ion stage only, into `TWO_STAGE_ARTIFACTS`; or skip |
| `pool_battery(run_dirs, out_dir)` | pool finished members into `out_dir`, or leave an equal pool as it is |
| `pool_members(members)` | the in-memory pooling of `DetectionResult`s |
| `is_finished`, `claimed`, `verify_handover_alignment` | as above |
| `RunDirectoryMismatch` | the error for partial, damaged, claimed or different directories |

**Failures in a battery.** After a failure, members already started finish
and no new one starts. Members are submitted one at a time, because a process
pool would otherwise prefetch queued jobs. A killed worker (out of memory, for
example) leaves its member incomplete and is reported as such. The
`RuntimeError` names every failed member; the first failure is its cause.

## Pooling

`pool_members` keeps each molecule's two fragments together. Per-ion arrays
become `[all fragment-1 blocks | all fragment-2 blocks]`, so
`(i, i + num_molecules)` stays a pair in the pool, as in a member. The ragged
per-ion event record (`event_offsets`) is rebuilt in the same ion order. Plain
concatenation would break the pair covariance that the angular analysis reads.
A pairing oracle then checks 60 randomly chosen molecules (fixed seed) against
their source members, both fragments and their events.

`pool_battery` refuses, before writing:

- members without, or with a truncated, `detection.npz`;
- members that differ in more than the seed, or that repeat or omit a seed;
- a `detection.npz` of another size than its `cfg.json`;
- two members holding the same ions under two seeds;
- an `out_dir` that holds a different pool.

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
| The thesis pool is rebuilt array for array; fragment pairs stay together; the README names members and seeds | exact |
| Every pool refusal listed above | as stated |
| Two-stage runs hold three files, are skipped when complete and refused otherwise | as stated |
