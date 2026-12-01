# Merged thesis pools: one directory per law with every artifact

Status: draft for approval, 2026-12-01. P6 Task 11 item (user-directed).

## Intent

A thesis law is run as six members (seeds s1–s6, N = 1000 each) because they
run in parallel, fail and resume one at a time, and stay small. Today the
pool keeps only `detection.npz`; every analysis that needs the MD window
(`neutral.npz`, `ion.npz`, `stage1_events.npz`) has to find the members again,
read them one by one and put the results back together. Commit `ea67655`
added a second layer of that plumbing to the detection summary
(`presets.thesis_pool_members`, `thesis_panels.md_source_dirs`,
`pool_energy_totals`). The user wants this gone: the run should be split for
the computation only, and the stored result should be one self-contained
directory.

**Success:** after a battery run, `data/runs/<law>_N6000_pooled` holds
`cfg.json`, `neutral.npz`, `ion.npz`, `stage1_events.npz`, `detection.npz` and
a manifest. Every analysis reads that one directory like any other run. No
analysis code knows about members.

## Goals

- The battery runs the members as now (parallel, resumable), then merges all
  four artifacts into the pool, verifies the merge, and removes the member
  directories.
- The three existing thesis pools (B2, B3, h405) get the merged artifacts
  built from their stored members (user decision (a), 2026-12-01).
- Analyses read pools directly; the member-reading code is removed.

## Non-goals

- No change to the physics, the random draws or any member's numbers. A
  member run is bit-identical to today's.
- No change to the checkpoint schemas (`IonCheckpoint`, `NeutralCheckpoint`,
  stage-1 event log, `DetectionResult`): a merged file is a valid checkpoint
  of a run with N = 6000.
- No field-selective loading. `RunDirectory.load_ion` keeps loading every
  field; a pooled `ion.npz` is about 2 GB on disk and 4.5 GB in memory, which
  the user accepts (the storage stride can be raised for larger runs).
- The `9A_*pooled` containers keep only `detection.npz`; their members are gone.
- Deleting the 18 stored thesis member directories is not part of the code
  change; it is the user's own step once the merged pools are verified.

## Anti-goals

- A merged pool whose ion order differs between artifacts: ion `i` must be the
  same ion in `neutral.npz`, `ion.npz`, `stage1_events.npz` and
  `detection.npz`, and `(i, i + N)` must stay a fragment pair.
- A member deleted before its data is verified in the pool.
- A pool that cannot be traced back to its seeds.

## Constraints

- CLAUDE.md: never rewrite a stored `cfg.json` or rename a finished run;
  checkpoints carry `schema_version`; load with `allow_pickle=False`.
- `pool_members` (detection) defines the pooled ion order
  `[fragment 1 of s1 … s6 | fragment 2 of s1 … s6]`; every other artifact
  must follow it.
- Committed thesis tables (`data/runs/h2b_forward_model/*.csv`) and the anchor
  tests must come out identical when read from the merged pools.

## Approaches

1. **Merge at the end, members removed (chosen).** The battery keeps its
   member stage, then writes the merged artifacts into the pool and removes the
   members after verification. One directory per law, no member logic in
   analyses. Cost: 4.5 GB in memory per pooled `ion.npz` load; the pool can no
   longer be split back into members (it is not needed: a member can be
   re-run from its seed).
2. **Keep members, merge on demand** (today after `ea67655`). Small loads, but
   every analysis needs the member lookup. Rejected by the user: it is the
   complication to remove.
3. **One N = 6000 run, no members.** Simplest layout, but one core, no
   failure isolation, and different random streams, so every thesis number
   would move within noise. Rejected (see the pooling discussion, 2026-12-01).

## Design

### Pooled ion order (all artifacts)

For K members of N molecules, member `k`, member ion `i`:

- `i < N` (fragment 1) → pooled ion `k·N + i`;
- `i ≥ N` (fragment 2) → pooled ion `K·N + k·N + (i − N)`.

Per-molecule arrays (length N) map member molecule `j` → pooled molecule
`k·N + j`. This is the order `pool_members` already uses for `detection.npz`.

### Merging rules per field

| Kind | Fields | Rule |
|---|---|---|
| per-ion, `(2N,)` or `(2N, T)` | positions, velocities, masses, energies, `n_shell`, `relative_loss_per_ps`, `number_of_collisions`, `droplet_radii(_angstrom)`, `ce_*`, `L_droplet_eV_ps` | reorder by the map above |
| per-molecule, `(N,)` | `r0`, `E_initial_eV`, `b_ion_outside` | concatenate in member order |
| time axis | `time_ps` | must be identical in every member; copied |
| scalar count | `num_molecules`, `num_atoms` | summed |
| scalar setting | `schema_version`, `mass_scenario`, `dt_ps`, `stage1_events_schema_version` | must be equal; copied |
| ensemble diagnostic | `temperature_diagnostic` `(T, 3)` | must be all-NaN in every member (true for every drag run: no collisions); stays all-NaN. Anything else refuses the merge |
| event rows | `event_*`, `crossing_*` of `stage1_events.npz` | rows concatenated; `event_ion` and `crossing_ion` mapped to pooled ions; steps and times unchanged (same dt) |
| detection | `detection.npz` | `pool_members`, unchanged |

Any field not listed (a future schema field) refuses the merge until a rule
is added: no silent default.

### Verification before anything is removed

1. Every merged file is written through `RunDirectory` and loaded back
   (schema and shape validation against the pool `cfg.json`, N = 6000).
2. Pairing oracle, as in `pool_members`: a fixed-seed sample of molecules is
   compared field by field, both fragments, against their source members, in
   every artifact; for the event log, the sampled ions' event rows.
3. Whole-pool identities: `replay_n_shell` of the merged event log reproduces
   the merged `n_shell` at every stored column; the stage boundary of the
   5-term ledger (merged `ion.npz` end vs merged `detection.npz`) closes to
   1e-9 eV, as the member test does today.
4. Only then are the member directories removed (see below).

### Member directories during a run

My call: members are written to a work directory beside the pools,
`data/runs/.members/<law>{tag}_N1000_<member>`, exactly as today's member
directories (same artifacts, same resume rules: a finished member is skipped).
After a verified merge the battery removes them. A setting `KEEP_MEMBERS`
(default `False`) in `gen_thesis_laws.py` keeps them, for debugging or the
P2-style single-member rerun check. A crash before the merge leaves the
members, so a rerun resumes. If the work directory holds members while the
pool is already complete with the same model, the pool is skipped and the
members are left alone (reported).

### Pool directory and manifest

`POOL_ARTIFACTS` becomes `cfg.json`, `neutral.npz`, `ion.npz`,
`stage1_events.npz`, `detection.npz`, `pool.json`.

- `cfg.json`: as today, the first member's with `num_molecules` summed.
- `pool.json` (new, my call): machine-readable provenance, replacing the
  prose of `README_POOLED.txt` for new pools: format version, the ion-order
  rule, and per member its directory name, `seed` and `num_molecules`. This is
  what makes a pool reproducible, since `cfg.json` holds only s1's seed. It is
  not a cfg field, so the config schema is unchanged.
- Existing pools keep their `README_POOLED.txt` (not rewritten) and gain
  `pool.json`.

`pool_battery` keeps its refusals (members differing in more than the seed,
repeated seeds, truncated files, a different pool in `out_dir`) and its rule
that nothing is overwritten: a pool with the same model and equal arrays is
skipped; a detection-only pool with the same model gets the missing MD
artifacts added (this is the upgrade path for the existing three pools), after
its stored `detection.npz` is checked equal to the re-pooled one.

### Upgrading the three existing thesis pools

A one-off step, run by the user (not a test): pool the stored members
`B2/B3/h405_N1000_s1…s6` into the existing pools with the rules above. The
members are not touched. Disk: about 2 GB more per law while the members
still exist. Afterwards the user may delete the member directories.

### Analysis code after the switch

- `tier2_g13_shed_timing`, `tier2_g6_chord_map`: read the pool directory
  (`read_member(pool_dir(law))` and `_per_ion([pool_dir(law)])`); the member
  loops go. `read_member` works unchanged on a pool: it pairs ions by
  `i ± num_molecules` and replays the (remapped) event log.
- `plot_detection_summary` / `thesis_panels`: `md_source_dirs`,
  `thesis_pool_members`, `thesis_law_of` (if unused), `_md_totals`' pool branch
  and `pool_energy_totals` are removed; a run is read from its own directory,
  and a run without the artifacts skips the MD pages as before.
- `tests/test_thesis_anchors.py` and the stage-boundary test read the pools.
- `presets.member_dir` stays (the battery names its work members with it),
  pointed at the work directory.

### Expected result changes

- Committed thesis tables: identical (they are order-invariant statistics of
  the same ions). Checked with `scripts/run_thesis_figures.py`, expected
  "0 numbers differ".
- `g6_chord_map` figures: the scatter shows a random subset of ions drawn by
  index (`SCATTER_SEED`), so with the pooled order a different subset is
  drawn. Pixels change, numbers do not. Not committed figures.
- Summed or averaged MD quantities (energy budget) may differ in the last bits
  from the member-averaged values (summation order); the tests use 1e-9 eV.

## Tests (to add)

- Merge rules on synthetic members (K = 2, small N, few columns): per-ion
  reorder, per-molecule concatenation, summed counts, event remap; the merged
  checkpoint equals a hand-built expected one exactly.
- Refusals: different time axes, differing scalar settings, a non-NaN
  `temperature_diagnostic`, an unknown field, a truncated member file.
- The pairing oracle catches a swapped fragment block (fault injection).
- Event replay and stage-boundary identities on the merged synthetic pool.
- Battery: members land in the work directory; removed after a verified
  merge; kept with `KEEP_MEMBERS`; kept after a failed merge; resume after a
  crash between members; a detection-only pool is upgraded, not refused.
- Smoke run (N = 20, 1 ps): my call, it now pools too, so the whole chain is
  exercised in minutes.
- Real data (skipped when absent): merged B2 pool reproduces the committed g13
  and g6 tables.

## Docs to update

`docs/simulation/battery_module.md`, `docs/simulation/run_directory_module.md`
(pool layout), `docs/reproduce.md` (run layout, the upgrade step, disk and
memory), `scripts/post_processing/README.md`, `docs/config_and_presets.md`,
and the P6 plan's Task 11 list. The handover spec's P2-gate wording
("pooled B2 rebuilt array for array") stays true and is extended to the MD
artifacts.

## Left to the builder

- Whether the merge builds the pooled checkpoint in memory (simplest; about
  4.5 GB peak for `ion.npz` plus one member) or streams field by field.
- The oracle sample size (60 molecules today) and where the merge code lives
  (`simulation/battery.py` beside `pool_members`, or a new
  `simulation/pooling.py` if `battery.py` grows past one concern).
