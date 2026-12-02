# Reproducing the thesis runs and figures

Four scripts regenerate everything from a fresh clone; no data archive is
needed. Each script is set through its `USER SETTINGS` block at the top of the
file and takes no command-line arguments. Run them from the project folder
(`i2_helium_md/`), in this order:

```sh
python scripts/gen_thesis_laws.py
python scripts/gen_legacy_runs.py
python scripts/gen_calibration_runs.py
python scripts/make_thesis_figures.py
```

The defaults make the thesis runs. Each generator skips a run directory that
already holds the same finished model. It refuses a partial run, or one with a
different model, and never overwrites a file. Running a generator twice is
therefore safe.

Runtimes from a fresh clone (16 logical cores, Windows 11, Python 3.13,
default settings; 2026-12-01):

| script | runtime |
|---|---|
| `gen_thesis_laws.py` | 18.5 min (18 members at 2 at a time) |
| `gen_legacy_runs.py` | 1.6 min |
| `gen_calibration_runs.py` | 17 s |
| `make_thesis_figures.py` | 1.5 min |

A second call of a generator finds its runs finished and takes about a second
(`gen_calibration_runs.py` still redraws its figures). The test suite
takes about 1 to 2 min.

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
  verified. A removal that fails part-way leaves `<member>.removing` under
  `MEMBERS_ROOT`; nothing reads it, and you can delete it by hand.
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
  `data/tables/decoupled_release_scores.csv` (see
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

A drag law is calibrated on two droplet cases: the 18 Å trace against TDDFT
and the 9 Å exit bound against HeDFT. Every law gets a folder with one run per
case and the diagnostic figures:

```
data/runs/calibration/<law>/18A/   <law>/9A/   <law>/figures/
```

The runs use fixed mass m = I⁺ + 21 He, no noise, N = 50, 30 ps and the
3.5 Å gate (`scripts/common/calibration_runs.py`).

**Settings.**
- `RUN_SET = "thesis"` (default) makes the runs of the calibration figures:
  - `LQ`, `LQ_eff` and `CC`, each with `18A` and `9A`;
  - `LQ_stuck/18A`, LQ at the TDDFT binding 0.308 eV, where the ion is
    trapped.
- `RUN_SET = "custom"` makes both cases of a law of your own in
  `calibration/custom/<RUN_NAME>`:
  - the law: `BASE_LAW`, plus `COEFF_OVERRIDES`; or a law of your own with
    `DRAG_FORM` and `DRAG_COEFFS`; or a ridge point via `RIDGE_C`;
  - `ION_BINDING_EV`, `DRAG_GATE_STEEPNESS_A`, `MASS_AMU`, `N`, `SEED`,
    `ION_TIME_PS` and `CASES_TO_RUN`.

  A law whose coefficients you set is stored as `drag_bundle = "custom"`, as
  in [custom_run.md](custom_run.md). With every setting at its default, the
  pair is the thesis pair of LQ.

**What it does.**
1. It makes the runs.
2. It writes to `<law>/figures/`, per case: the distance + speed figure, the
   force + energy figure and the kinetic-energy figure against HeDFT, the
   ensemble-mean series, and one `scores.csv` with a row per case. These
   are the outputs of `scripts/post_processing/diagnostics/plot_hedft_comparison.py`.
   To redraw a law folder, set that script's `LAW_DIR` and run it.

A settings error stops the custom mode with one `[calibration]` line, before
anything is written.

### `scripts/make_thesis_figures.py`: all figures and tables

**Settings.**
- `SCRIPTS`: `"all"`, or a list of script names without `.py`.
- `OUTPUT_ROOT`: default `data/figures_regenerated/`.

**What it does.** It runs every script of the figure table in
[data/figures/README.md](../data/figures/README.md), then the table script
`scripts/post_processing/thesis/production_thesis_observable_table.py`.

- The scripts write in place under `data/figures/` and
  `data/tables/`, so `data/` must be clean before you start.
- The driver copies each output to `OUTPUT_ROOT` and puts every tracked file
  back.
- It compares each new file with the committed one.

**Report.**
- Each figure is listed as identical, differs or not rendered.
- Every quoted number that differs from the committed one is listed.
- Untracked files that appeared under `data/` are listed but not deleted.

**Exit code** 1 if a script failed, a figure was not rendered or a number
differs. A figure that only differs is not a failure.

**Restore or replace the committed figures.** The driver never replaces a
committed file, and it refuses to start while a tracked file under `data/`
differs from git.
1. Changed or deleted by accident:
   `git restore --source=HEAD --staged --worktree data/figures data/tables`
   brings back the exact submitted files, including the unseeded
   `thesis_legacy` figures that no rerun reproduces.
2. A deliberate new version: run that figure's script directly (it writes in
   place), or copy the file from `data/figures_regenerated/`. Check
   what changed with `git diff --stat`, then commit.

The figure table in `data/figures/README.md` is read by the driver and by the
tests: one row per figure file, with its script and its inputs.

## Your own run: `scripts/gen_custom_run.py`

Not part of the regeneration: one run of your own, for trying out what the
model lets you vary. The full guide, every setting and examples:
[custom_run.md](custom_run.md).

**Settings.**
- `BASE_LAW`: `"LQ"`, `"LQ_eff"` or `"CC"`, the thesis model the run starts
  from.
- The drag law: `BASE_LAW`'s own, single coefficients replaced through
  `COEFF_OVERRIDES`, or a law of your own when `DRAG_FORM` and `DRAG_COEFFS`
  are set (not together with `COEFF_OVERRIDES`).
- About 30 named settings in groups: drag gate width, ion binding, mass
  model, ion internal energy (birth energy, retained fraction, cooling
  time), detection stage, source and geometry. `None` keeps the base law's value. `OVERRIDES` sets any other
  `SimConfig` field.
- `RUN_NAME`; `RUN_SIZE`: `"quick"` (N = `NUM_MOLECULES`, default 500), or
  `"smoke"` for N = 20 and 1 ps.

**What it does.**
1. It prints every field that differs from the base law.
2. It runs member-style into `data/runs/custom/<RUN_NAME>`.
3. It writes the detection summary to `<run dir>/figures/`, including the
   calibration page of the run's own law.
4. It scores the run as the thesis pools are scored, prints the main values
   and writes the row to `<run dir>/scores.csv`.

A law with changed coefficients is stored as `drag_bundle = "custom"`, without
calibration stamps, and the binding and gate pairing checks accept it instead
of refusing. A fixed-mass run has no detection stage, so it has no summary.

## One run in detail: the summary scripts

The thesis figures compare the laws; for a closer look at one run there are
two summary scripts. Each draws every diagnostic of one run directory as a
multi-page PDF, one page per figure, plus one PNG per page, and writes them
into that run's own folder, `<run dir>/figures/`. Neither is part of the
regeneration, and neither changes the run.

| script | for | needs in the run dir | writes |
|---|---|---|---|
| `scripts/post_processing/diagnostics/plot_detection_summary.py` | biphasic runs with the detection stage: the thesis pools, a custom run | `cfg.json`, `detection.npz` | `detection_summary.pdf` |
| `scripts/post_processing/legacy_diagnostics/plot_run_summary.py` | fixed-mass runs: the legacy hard-sphere runs, the calibration runs, a fixed-mass custom run | `cfg.json`, `neutral.npz`, `ion.npz` | `run_summary.pdf` |

Use the one that fits the run: `plot_run_summary.py` refuses a biphasic run
(its `ion.npz` is only the state at the end of the MD window), and
`plot_detection_summary.py` refuses a run without `detection.npz`.

**Settings.** Both are set in their `USER SETTINGS` block:

- `RUN_DIR`: the run directory, for example
  `PROJECT_ROOT / "data" / "runs" / "CC_N6000"` or
  `PROJECT_ROOT / "data" / "runs" / "custom" / "my_run"`.
- `OUT_DIR`: `None` (default) writes to `<RUN_DIR>/figures/`; set a path to
  write elsewhere. A second call overwrites the files of the first.
- The reference paths (`IHE_KED_REFERENCE_DIR`, `ABUNDANCE_REF_PATH`,
  `PAPER_V2_REFERENCE_DIR`, `PAPER_COV_REFERENCE_DIR`, and `BETA_REF_PATH` in
  the detection summary): the comparison with the experiment. `None` leaves
  out the matching pages. Keep the defaults for the thesis comparison.
- `plot_run_summary.py` only: `HEDFT_REF_PATH`, the TDDFT trajectory for the
  R(t), v(t) comparison of a run at one geometry, for example
  `PROJECT_ROOT / "data" / "reference" / "TDDFT" / "9A" / "9A_All_Data.csv"`
  with `RUN_DIR` = `legacy_9A_N2000` (`18A_All_Data.csv` in `TDDFT/18A` with
  `legacy_18A_N2000`). `None` (default) leaves the page out; keep it `None`
  for a run with a droplet-size distribution.

Then run it from the project folder:

```sh
python scripts/post_processing/diagnostics/plot_detection_summary.py
python scripts/post_processing/legacy_diagnostics/plot_run_summary.py
```

**What the detection summary shows**: the detected ensemble at the detector
(mean KE and KED shapes per n against the experiment, abundances, chord map,
exit vs detection, shed timing, anisotropy), the 5-term energy budget, and a
calibration page of the run's own drag law. The pages are listed in
[custom_run.md](custom_run.md), "Reading the summary". `gen_custom_run.py`
already writes it for its runs; the script redraws it, or draws it for a
thesis pool. A page whose input the run does not hold is skipped, and the
reason is printed.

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
Its config loads as written; a run from before handover P5 holds removed
fields ([physics.md](physics.md) §6) and is refused, so regenerate it.
`SimConfig.validate` accepts the historical bundle ids. The stored file is
never rewritten.

`data/runs/` is git-ignored and holds only generated runs, so it can be
moved or deleted. The committed tables that the figures and the docs quote
are in `data/tables/`.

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
