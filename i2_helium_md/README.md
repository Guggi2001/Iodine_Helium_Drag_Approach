# i2_helium_md

`i2_helium_md` is a molecular-dynamics model of I₂ in a helium nanodroplet. A
laser pulse ionises the molecule to two I⁺ ions, which separate by Coulomb
repulsion. The model follows them out of the droplet to the detector. It began
as a Python port of a MATLAB hard-sphere code.

It replaces the hard-sphere collisions with a continuous drag calibrated on
TDDFT. The I⁺Heₙ complex gains helium by pickup and loses it by energy-gated
evaporation. The output is the detected size distribution and the kinetic
energies, compared with the experiment.

The three thesis laws are LQ (production), LQ_eff and CC.
Each runs by name from the package presets.

## Install

Python 3.13 or newer. From this folder:

```sh
pip install -e .[dev]
python -m pytest -q
```

`pyproject.toml` gives the tested versions as lower bounds. Thesis figures come
out pixel-identical only with the exact versions of the thesis environment
(handover P0 baseline): Python 3.13.0 and

```sh
pip install numpy==2.4.2 scipy==1.16.3 matplotlib==3.10.7 pillow==12.0.0 pandas==2.3.3
```

The thesis figures are set in Palatino Linotype (a Windows font). Without it they
use the first installed Palatino clone (Palatino, TeX Gyre Pagella, URW Palladio L,
P052), else matplotlib's serif font; the figures then differ from `data/figures/`
in their lettering only.

## Quick start

1. Open `scripts/gen_thesis_laws.py` and set `RUN_SIZE = "smoke"` in its
   USER SETTINGS.
2. Run it. This makes an N = 20, 1 ps run of every member of LQ, LQ_eff and CC
   under `data/runs/smoke/`. It checks the whole pipeline; no pool and no
   scores are made.
3. Draw figures that need only committed data.

```sh
python scripts/gen_thesis_laws.py
python scripts/post_processing/thesis/calibration_law_comparison_figure.py
python scripts/post_processing/thesis/calibration_ridge_figure.py
```

Step 3 writes `calibration_LQ_LQ_eff.png`, `calibration_LQ_CC.png` and
`calibration_ridge_m21_laws.png` in place under `data/figures/`. With the exact versions,
`git status` then shows no change.

To regenerate every thesis run and figure, follow [docs/reproduce.md](docs/reproduce.md).
To try a drag law or parameters of your own, edit and run
`scripts/gen_custom_run.py`: one run plus its detection summary, explained in
[docs/custom_run.md](docs/custom_run.md).

## Where things are

| folder | content |
|---|---|
| `i2_helium_md/` | the package: `config/` (`SimConfig`), `physics/`, `sampling/`, `simulation/` (drivers, checkpoints, battery), `postprocess/` (references, scoring, diagnostics, legacy MATLAB ports; see [docs/postprocess/README.md](docs/postprocess/README.md)), `extraction/`, `presets.py` |
| `scripts/` | the four regeneration scripts, `gen_custom_run.py` (one run of your own), `scripts/post_processing/` (figure and table scripts) and `scripts/common/` (shared helpers, the calibration ridge fit); see its [README](scripts/README.md) |
| `tests/` | the test suite, `python -m pytest -q` |
| `data/reference/` | TDDFT traces, experimental references, drag bundles; see [docs/reference_data.md](docs/reference_data.md) |
| `data/figures/` | the submitted thesis figures and the table of their scripts ([data/figures/README.md](data/figures/README.md)) |
| `data/tables/` | the committed tables of the thesis numbers, read by the figures and the docs |
| `data/runs/` | run directories, git-ignored; free to move or delete |
| `docs/` | the documentation below |

Documentation:

- [PROJECT_OVERVIEW.md](PROJECT_OVERVIEW.md): the project as one story, from the hard-sphere predecessor to the thesis laws. Start here.
- [docs/physics.md](docs/physics.md): equations, units, stages, mass model, detection, options.
- [docs/config_and_presets.md](docs/config_and_presets.md): `SimConfig`, its guards and stored cfgs, and the presets.
- [docs/calibration.md](docs/calibration.md): the calibration ridge, parameter provenance, the three laws and their scores.
- [docs/reproduce.md](docs/reproduce.md): the scripts, run order, run directories, figures.
- [docs/limits_and_open_questions.md](docs/limits_and_open_questions.md): known misfits and open questions.
- [docs/reference_data.md](docs/reference_data.md): what is in `data/reference/` and where it came from.
- `docs/physics/`, `docs/simulation/`, `docs/sampling/`: one walkthrough per module.
- [docs/postprocess/README.md](docs/postprocess/README.md): the post-processing package `i2_helium_md/postprocess/`, group by group.
- [CLAUDE.md](CLAUDE.md): working rules for code changes.

## History

The working history (phase logs, plans, design notes, studies) is not on this
branch. It is in git tags:

- `thesis-final`: the state of the submitted thesis, with every log, plan and
  study document and the full model with all its options.
  The thesis numbers are in `THESIS_DISCUSSION.md` (tag thesis-final).
- `pre-docs-cleanup`: the handover branch just before the old documents were
  deleted. The handover records of P2–P5 are in its
  `drag_migration_log_tier2.md` (tag pre-docs-cleanup).
- `pre-drag-cleanup`: the drag-bundle tree before the bundle ids were renamed.

Handover phase P5 removed model options that no thesis number uses; the
families are listed in [docs/physics.md](docs/physics.md) §6. A run directory
written before P5 does not load with this code (its `cfg.json` holds fields
that no longer exist); regenerate it ([docs/reproduce.md](docs/reproduce.md)).
These field names occur in such `cfg.json` files:

- `noise_form`, `relaxation_stage_enabled`, `exit_strip_mode`, `ce_channel_mode`,
  `drag_state_coupling`;
- the `mass_scenario` value `anchored_discrete`.

## Known gaps

- **Table copies.** `scripts/make_thesis_figures.py` removes the old table
  copies under `data/figures_regenerated/tables/` even when `SCRIPTS` selects
  only figure scripts, which do not write them again. Changing this would
  change the driver's behaviour, so it was left as is.
- **Physics.** The model's misfits against the experiment and the open physics
  questions are in [docs/limits_and_open_questions.md](docs/limits_and_open_questions.md).
