# Reproducing the thesis runs and figures

Four scripts regenerate everything from a fresh clone; no data archive is
needed. Each script is set through its `USER SETTINGS` block at the top of the
file and takes no command-line arguments. Run them from the project folder
(`i2_helium_md/`), in this order:

```sh
python scripts/gen_thesis_laws.py
python scripts/gen_legacy_runs.py
python scripts/gen_calibration_runs.py
python scripts/run_thesis_figures.py
```

The defaults make the thesis runs. Each generator skips a run directory that
already holds the same finished model. It refuses a partial run, or one with a
different model, and never overwrites a file. Running a generator twice is
therefore safe.

Runtimes are measured on the fresh-clone run of handover P6 (Task 12) and
recorded here then.

## The scripts

### `scripts/gen_thesis_laws.py`: LQ, LQ_eff, CC

**Settings.**
- `LAWS` (default all three).
- `MEMBERS` (`"all"` or a list such as `["s1"]`).
- `RUN_SIZE`: `"production"`, or `"smoke"` for N = 20 and 1 ps, pooled under
  `data/runs/smoke/`, with no score.
- `CONCURRENCY`: members run at a time, default 2.
- `MEMBERS_ROOT`: where the members run, default `data/runs/.members/`.
- `KEEP_MEMBERS`: `False` (default) removes the members once their pool is
  verified.
- `OVERRIDES` with a `TAG` for a variant in its own directories.

**What it does.** Each law has six members, s1–s6, with fixed seeds
(`presets.THESIS_MEMBER_SEEDS`). Each member has N = 1000 molecules and runs:

1. the neutral stage;
2. Stage I to the 500 ps handover;
3. the detection stage to 8.53 µs.

The six members are then merged into one pool that holds every artifact,
keeping the two fragments of each molecule together; the pool is checked
against the members, the members are removed, and each pool is scored
against the experiment. A law whose pool is complete is skipped without
running a member.

**Output.**
- Pools: `data/runs/<law>_N6000`, a self-contained run of N = 6000
  (about 2 GB, mostly `ion.npz`; 4.5 GB in memory when an analysis loads
  it). These are what the figures read.
- Members, while they run or with `KEEP_MEMBERS`:
  `data/runs/.members/<law>_N1000_s1` … `_s6`.

A pool of the layout before 2026-12-01 (`cfg.json`, `detection.npz` and
`README_POOLED.txt` only) under a thesis name is refused as incomplete
before any member runs; move it away to build the pool again.
- Scores: `data/runs/thesis_scores.csv`. Its decoupled rows equal
  `data/runs/h2b_forward_model/decoupled_release_scores.csv` (see
  [calibration.md](calibration.md#scores)).

### `scripts/gen_legacy_runs.py`: hard-sphere runs

**Settings.** `INPUT_PRESET`:
- `"thesis_legacy"` (default) makes the three runs behind the legacy figures;
  the name of one of them makes only that one.
- A migrated MATLAB preset makes one run of your own in `RUN_DIR`. Use it with
  `RUN_SIZE` `"smoke"`, `"custom"` or `"production"`.

**Thesis runs** (`presets.LEGACY_THESIS_RUNS`, each with a fixed seed):

- `legacy_9A_N2000`: the 9 Å HeDFT comparison;
- `legacy_18A_N2000`: the 18 Å HeDFT comparison;
- `legacy_droplet_N20000`: the droplet size distribution, as in the experiment.

### `scripts/gen_calibration_runs.py`: Calibration drag runs

**Settings.**
- `RUN_SET = "thesis"` (default) makes the five runs of the calibration figures.
- `RUN_SET = "custom"` makes one run of your own: `CASE` `"9A"` or `"18A"`,
  `LAW` `"LQ"`, `"LQ_eff"` or `"CC"`, or a ridge point via `RIDGE_C`.

**Thesis runs** (`scripts/calibration_runs.py`): fixed mass m = I⁺ + 21 He, no noise.
- `calibration_18A_LQ`, `calibration_18A_LQ_stuck`;
- `calibration_9A_LQ`, `calibration_9A_LQ_eff`, `calibration_9A_CC`.

Score a custom run with `scripts/post_processing/diagnostics/plot_hedft_comparison.py`.

### `scripts/run_thesis_figures.py`: all figures and tables

**Settings.**
- `SCRIPTS`: `"all"`, or a list of script names without `.py`.
- `OUTPUT_ROOT`: default `data/figures_regenerated/`.

**What it does.** It runs every script of the figure table in
[data/figures/README.md](../data/figures/README.md), then the table script
`scripts/post_processing/thesis/production_thesis_observable_table.py`.

- The scripts write in place under `data/figures/` and
  `data/runs/h2b_forward_model/`, so `data/` must be clean before you start.
- The driver copies each output to `OUTPUT_ROOT` and puts every tracked file
  back.
- It compares each new file with the committed one.

**Report.**
- Each figure is listed as identical, differs or not rendered.
- Every quoted number that differs from the committed one is listed.
- Untracked files that appeared under `data/` are listed but not deleted.

**Exit code** 1 if a script failed, a figure was not rendered or a number
differs. A figure that only differs is not a failure.

The figure table in `data/figures/README.md` is read by the driver and by the
tests: one row per figure file, with its script and its inputs.

## Your own run: `scripts/gen_custom_run.py`

Not part of the regeneration: one run of your own, for trying out what the
model lets you vary. The full guide, every setting and examples:
[custom_run.md](custom_run.md).

**Settings.**
- `BASE_LAW`: `"LQ"`, `"LQ_eff"` or `"CC"`, the thesis model the run starts
  from.
- `LAW_SOURCE`:
  - `"thesis"` keeps the base law's drag (single coefficients through
    `COEFF_OVERRIDES`);
  - `"custom"` uses `DRAG_FORM` and `DRAG_COEFFS`.
- About 30 named settings in groups: drag gate, ion binding and birth
  energy, mass model, ion internal energy, detection stage, source and
  geometry. `None` keeps the base law's value. `OVERRIDES` sets any other
  `SimConfig` field.
- `RUN_NAME`; `RUN_SIZE`: `"quick"` (N = `NUM_MOLECULES`, default 500), or
  `"smoke"` for N = 20 and 1 ps.

**What it does.**
1. It prints every field that differs from the base law.
2. It runs member-style into `data/runs/custom/<RUN_NAME>`.
3. It writes the detection summary to `<run dir>/figures/`, including the
   calibration page of the run's own law.

A law with changed coefficients is stored as `drag_bundle = "custom"`, without
calibration stamps, and the binding and gate pairing checks warn rather than
refuse. A fixed-mass run has no detection stage, so it has no summary.

## Run directories

A run directory describes itself:

| file | content | written by |
|---|---|---|
| `cfg.json` | the full `SimConfig` | every run |
| `neutral.npz` | neutral-stage checkpoint (`NeutralCheckpoint`) | every run |
| `ion.npz` | ion-stage checkpoint (`IonCheckpoint`, schema v8) | every run |
| `stage1_events.npz` | every Stage-I shed, pickup and surface crossing | biphasic members, pools |
| `detection.npz` | per-ion state at the detector and the shed events of the detection stage | biphasic members, pools |

A pool holds all five files plus `pool.json`, which names its members, their
seeds and the ion order. The walkthroughs [simulation/battery_module.md](simulation/battery_module.md),
[simulation/stage1_events_module.md](simulation/stage1_events_module.md) and
[simulation/detection_stage_module.md](simulation/detection_stage_module.md)
describe how these files are written, skipped or refused. Load a run with `i2_helium_md.simulation.run_directory.RunDirectory`.
Loading its config drops the retired fields of [physics.md](physics.md) §6
(each only at its inert value) and reads a run without a drag law with the
current defaults. `SimConfig.validate` accepts the historical bundle ids.
The stored file is never rewritten.

`data/runs/` is git-ignored. The exception is `data/runs/h2b_forward_model/`,
which holds the committed tables that the figures and the docs quote.

## Which figures are bit-identical

The thesis has 43 figure files. On the exact versions of
[README §Install](../README.md#install), rerunning the four scripts gives:

- **35 identical.** Every drag and calibration run is seeded, the integrator draws
  in a frozen order, and the figure scripts are deterministic. These files are
  byte-identical, and every quoted number in the tables is equal.
- **8 differ: the files under `data/figures/thesis_legacy/`.** The hard-sphere
  runs behind the submitted legacy figures were unseeded. The legacy runs are
  seeded now, so their figures agree with the submitted ones statistically, not
  pixel for pixel. The committed files stay as submitted.

Pixel identity holds only for the exact versions; other matplotlib versions
move pixels without moving numbers. The counts are those of the handover gates
of P3 and P5 (figure driver: 35 identical, 8 legacy differ, 0 numbers differ).
