# CLAUDE.md

These are the durable rules for agents that edit or review this repository.
What the project is, how to run it and where things are: [README.md](README.md).
The physics, calibration, reproduction, limits and reference data are in
`docs/`:

- [docs/physics.md](docs/physics.md)
- [docs/calibration.md](docs/calibration.md)
- [docs/reproduce.md](docs/reproduce.md)
- [docs/limits_and_open_questions.md](docs/limits_and_open_questions.md)
- [docs/reference_data.md](docs/reference_data.md)

The module walkthroughs are under `docs/physics/`, `docs/simulation/` and
`docs/sampling/`; the post-processing package is described in
[docs/postprocess/README.md](docs/postprocess/README.md). History is in the git tags named in README §History.

## Project Quality Principles

Use these for every porting decision, code review, and cleanup:

1. No duplicate implementations of the same physics. Shared conversions,
   formulas, and constants belong in `i2_helium_md/physics/constants.py` or the
   appropriate shared module.
2. No dead code. Remove unused imports, commented-out blocks, and speculative
   branches.
3. Encode units and conventions in names: `mass_kg`, `time_ps`, `T_particles_K`,
   `R0_GS_angstrom`, etc.
4. Validate early and fail loudly. Wrong shape, unsupported option, invalid
   type, or non-overlapping time axes should raise clear errors.
5. Public functions need docstrings with units, shapes, edge cases, inputs,
   and outputs.
6. Organize modules by concern: `physics/` is science, `sampling/` is
   randomness, `simulation/` is orchestration, `postprocess/` is analysis of
   finished runs.
7. Tests document intended behavior, units, tolerances, and known MATLAB/Python
   deviations.
8. Audit after refactors for dead imports, duplicate physics, and doc/code drift.
9. For any known reference output, literal transliteration comes before clean
   refactor. Reproduce the MATLAB behavior first, then refactor once verified.
10. Do not preserve bad legacy behavior for byte identity. Python uses corrected
    modern constants and fixes known MATLAB bookkeeping bugs unless the user
    explicitly asks for legacy behavior (the list: [docs/physics.md](docs/physics.md) §7).

## Architecture Rules

- **Config.** Use `SimConfig` instead of globals. It lives in the package
  `i2_helium_md/config/` (`sim_config`, `drag`, `biphasic`, `migration`).
  Functions that need parameters receive `cfg: SimConfig` explicitly.
  Overview of both config and presets: [docs/config_and_presets.md](docs/config_and_presets.md).
- **Presets.** Use preset functions instead of scripts. The thesis laws are
  `drag_LQ`, `drag_LQ_eff` and `drag_CC`, and the
  legacy MATLAB inputs are `single_pulse_N2000`, `single_pulse_N2000_18Angst`
  and `single_pulse_droplet_distribution`, all in `i2_helium_md/presets.py`.
- **Run directories.** Use `RunDirectory` for simulation artifacts. A run
  directory is self-describing (`cfg.json`, `neutral.npz`, `ion.npz`, and for
  biphasic runs `stage1_events.npz`, `detection.npz`).
- **Stored runs.** Never rewrite a stored `cfg.json` or rename a finished run.
  Old bundle ids map through `config.HISTORICAL_DRAG_BUNDLE_IDS`. A run written
  before handover P5 does not load: the code keeps no migration for removed
  fields.
- **Defaults.** A `SimConfig` with its defaults does no drag and no mass
  dynamics. Each thesis value is set by its preset.

Checkpoint I/O rules:

- checkpoints are explicit dataclasses, and every checkpoint has a
  `schema_version`;
- an incompatible version fails at load time;
- no constants are saved in checkpoints (config belongs in `cfg.json`);
- load with `allow_pickle=False`;
- shape validation uses `cfg` when available.

## Friction convention (do not reintroduce a second one)

- `γ(v)` is a force coefficient, units amu/ps, defined `γ(v) = |F_drag(v)| / v`.
  The friction force is `γ(v)·v`, with no leading `m`.
- The friction rate `γ/m` [1/ps] appears only inside the BAOAB damping
  exponent `e^(−γ·dt/m)`.
- An FDT noise amplitude would be `√(2·γ·k_B·T_eff)`, with `γ` in amu/ps.
- The drag module (`i2_helium_md/physics/drag.py`) is mass-agnostic and never
  takes `m`. Mass enters only at the integrator's O-step, as one division by
  `m(t)`. Do not pass mass into the drag module.

Before proposing a governing equation, show a dimensional analysis (forces in
amu·Å/ps², velocity in Å/ps) and reject any form whose units do not balance.
When replacing one model by another, list the trade-offs: lost degrees of
freedom, broken conservation laws, lost fluctuation channels.

## Scientific-Code Caution

Clean code is not automatically correct physics. Before changing a formula,
unit conversion, force sign, random sampler, normalization convention,
indexing convention, or draw order:

1. locate the corresponding MATLAB source or previous Python test;
2. explain the convention;
3. add a regression test or focused numerical check;
4. then edit.

Do not start validation with a full stochastic trajectory comparison; too
many effects are entangled. Validate in this order:

1. direct formula comparison,
2. shape and unit checks,
3. one-step deterministic comparison,
4. multi-step deterministic comparison,
5. energy bookkeeping comparison (the 5-term invariant of [docs/physics.md](docs/physics.md) §4),
6. stochastic statistical comparison,
7. full driver smoke test.

**Deterministic tests.** Disable the stochastic features: collisions off, no
mass dynamics (`mass_scenario="fixed"`), fixed initial state, fixed molecule
count, few timesteps, fixed droplet radius, fixed seed.

**Stochastic tests.** Prefer distribution and moment checks over exact
trajectory matching unless RNG identity is guaranteed. Histogram comparisons
default to the Wasserstein metric.

**Legacy figures.** When a figure disagrees with the legacy MATLAB figure:

1. inspect the exact MATLAB recipe;
2. port its normalization, binning, smoothing and fit literally;
3. verify the result;
4. only then refactor.

The post-processing helpers in `i2_helium_md/postprocess/` own the numeric
plotting recipes.

## Testing

Run the suite with `python -m pytest -q`. On the author's Windows machine the
Python 3.14 install has no numpy, so use the 3.13 interpreter:

```powershell
& "$env:LOCALAPPDATA\Programs\Python\Python313\python.exe" -m pytest -q
```

After editing code:

- run the narrowest relevant test first, then broader tests if several
  modules are affected;
- report exactly which tests ran, and report failures honestly;
- do not claim correctness without tests or a focused numerical check;
- `tests/test_docs.py` checks the kept documentation, so run it after any doc
  change.

Justify every numerical tolerance:

- tight for analytical ports;
- consistent with the FD step for finite-difference forces;
- based on the sample size for Monte Carlo;
- with a constant-update allowance for MATLAB/Python comparisons;
- with a comment for any loose tolerance.

Do not update expected values blindly. First determine which case applies:

- the code is wrong;
- the test encoded a legacy bug;
- the tolerance is unreasonable;
- the model changed;
- a constant difference is expected;
- the stochastic test is under-sampled;
- the reference came from the wrong MATLAB path.

Do not generate figures or production-sized checkpoints in tests.

## Forbidden Without Explicit User Approval

- deleting reference data,
- changing physical constants,
- changing checkpoint schema,
- changing random-number draw order,
- changing default simulation scope,
- changing neutral or ion propagation physics without a focused bug,
- changing collision or drag physics without a focused bug,
- broad refactors,
- optimizing performance by changing numerical behavior,
- implementing out-of-scope MATLAB paths (pump-probe, effusive dynamics, Abel
  inversion, full VMI image interpretation).

## General Request Handling

For investigation, audit, inspect, compare or explain requests:

- do not edit files;
- read the relevant docs and tests;
- report the files inspected, the conclusions and the uncertainties;
- suggest the smallest safe next edit.

For implementation or fix requests:

- run `git status` first, and preserve unrelated user changes;
- make the smallest coherent change, and do not touch unrelated files;
- add or update tests when behavior changes, and run the relevant tests;
- show the changed files and the remaining risks.

**Trigger.** Physics or model changes are specified first: mathematical
formulation, units, logic. Do not write implementation code until the user
gives the explicit trigger `[PROCEED TO IMPLEMENTATION]`.

**Commits.** Never commit without explicit approval. Do not run `git commit`
(or push) unless the user explicitly asks for that commit in the current
request. A general instruction such as "commit on branch X" names the branch,
not a standing permission. `[PROCEED TO IMPLEMENTATION]` authorizes code edits,
not commits. When work is done, leave the changes uncommitted and offer to
commit.

## Reporting

After a change, report:

1. the MATLAB files inspected;
2. the Python files changed;
3. the data files or run directories used;
4. the numerical or plotting behavior changed;
5. the tests run and their results;
6. the remaining risks or deferred behavior.

After a focused change, stop and report. Do not continue on your own into new
physics, out-of-scope analysis or broad cleanup.
