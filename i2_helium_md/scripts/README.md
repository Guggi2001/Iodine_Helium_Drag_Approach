# `scripts/`: what you run

Each script at this level is an **entry point**. Set its `USER SETTINGS`
block at the top of the file, then run it from the project folder
(`i2_helium_md/`), for example

```sh
python scripts/gen_custom_run.py
```

The scripts take no command-line arguments. A generator skips a run directory
that already holds the same finished model, refuses a partial run or one with
another model, and never overwrites a file.

| Script | What it is for | Writes | More |
|---|---|---|---|
| `gen_thesis_laws.py` | the thesis laws LQ, LQ_eff and CC: six members each, pooled and scored | `data/runs/<law>_N6000/` | [reproduce.md](../docs/reproduce.md) |
| `gen_legacy_runs.py` | the legacy hard-sphere runs behind the legacy figures, or one run of your own | `data/runs/<name>/` | [reproduce.md](../docs/reproduce.md) |
| `gen_calibration_runs.py` | calibrates a drag law, the thesis laws or one of your own: 18 Å against TDDFT, the 9 Å exit bound against HeDFT, with diagnostic figures | `data/runs/calibration/<law>/` | [reproduce.md](../docs/reproduce.md), [calibration.md](../docs/calibration.md) |
| `make_thesis_figures.py` | redraws every thesis figure and table and compares them with the committed ones | its `OUTPUT_ROOT` | [reproduce.md](../docs/reproduce.md) |
| `gen_custom_run.py` | one production run of a drag law or parameters of your own, plus its detection summary and scores | `data/runs/custom/<RUN_NAME>/` | [custom_run.md](../docs/custom_run.md) |

The first four, in that order, regenerate everything the thesis shows.

| Folder | What it is for |
|---|---|
| `post_processing/` | the figure and table scripts; see its [README](post_processing/README.md) |
| `common/` | modules the scripts import, not run on their own: `calibration_runs.py` (calibration configs, the stored calibration runs and their reader, a law calibrated on the spot) and `custom_law.py` (a drag law of your own and the pairings it accepts). The exception is `method_b_ridge.py`, the calibration ridge fit ([calibration.md](../docs/calibration.md)): imported for its ridge constants, and also run on its own |
