# Your own run: `scripts/gen_custom_run.py`

One script for trying out what the model lets you vary. You edit the
`USER SETTINGS` block at the top of the file, run it, and get one simulation
plus its detection summary (a PDF of plots). It adds no physics: it starts
from a thesis law (`presets.drag_LQ` and its siblings, [config_and_presets.md](config_and_presets.md))
and changes the fields you set.

For the thesis runs themselves use the scripts in [reproduce.md](reproduce.md).
For six pooled members as in the thesis use `scripts/gen_thesis_laws.py`
(`OVERRIDES` and `TAG`).

## Quick start

1. Open `scripts/gen_custom_run.py`. Set `RUN_SIZE = "smoke"`, then run it:

   ```sh
   python scripts/gen_custom_run.py
   ```

   This is a 20-molecule, 1 ps check that your settings are accepted. It takes
   seconds and makes no summary.
2. Set `RUN_SIZE = "quick"` and a new `RUN_NAME`, then run it again. This makes
   N = 500 over the full 500 ps window plus the detection stage, then the
   summary and the scores.
3. Open `data/runs/custom/<RUN_NAME>/figures/detection_summary.pdf`; the
   scores are printed and stored in `data/runs/custom/<RUN_NAME>/scores.csv`.

The script ships with an example set: smaller droplets, `RUN_NAME =
"smaller_droplets"` and `T_SOURCE_K = 20` (see [Examples](#examples)). With
`T_SOURCE_K = None` and every other setting at its default the run is the
thesis law LQ (member s1) at N = 500.

## How the settings work

- **The base law.** `BASE_LAW` is `"LQ"`, `"LQ_eff"` or `"CC"`. Everything
  the run does not change comes from it: the source, the mass model, the
  cooling, the detection stage, the binding energy and the drag law.
- **`None` keeps the base law's value.** Every named setting except
  `RUN_NAME`, `RUN_SIZE`, `NUM_MOLECULES` and the drag-law settings starts at
  `None`. The comment next to each setting gives the thesis value.
- **`OVERRIDES` takes any other `SimConfig` field**, for example
  `{"E_coulomb_scale": 0.9}`. A field that has a named setting must be set
  there, not in `OVERRIDES`; the script refuses the double entry.
- **What changed is printed first.** Before the run starts, the script prints
  every field that differs from the base law, as `field  old -> new`. Check
  that this is what you meant.

## Making a custom drag law

What you fill in decides which law runs:

| you set | the law |
|---|---|
| nothing | `BASE_LAW` unchanged (a thesis law) |
| `COEFF_OVERRIDES` | `BASE_LAW` with single coefficients replaced |
| `DRAG_FORM` and `DRAG_COEFFS` | a law of your own |

`DRAG_FORM` together with `COEFF_OVERRIDES` contradicts itself, and so does
`DRAG_COEFFS` without `DRAG_FORM`. Either stops the script with one line.

A law of your own takes three lines:

```python
RUN_NAME = "cubic_a15_b05"
DRAG_FORM = "linear_cubic"
DRAG_COEFFS = {"a": 15.0, "b": 0.5}
```

The drag force coefficient is γ(v) = |F_drag(v)| / v in amu/ps, and the force
is γ(v)·v ([physics.md](physics.md) §3). `DRAG_COEFFS` must hold exactly the
coefficients of the form:

| `DRAG_FORM` | γ(v) | coefficients | allowed |
|---|---|---|---|
| `"linear_quadratic"` | a + c·v | a [amu/ps], c [amu/Å] | a ≥ 0, c ≥ 0, a + c > 0 |
| `"linear_cubic"` | a + b·v² | a [amu/ps], b [amu·ps/Å²] | a ≥ 0; b > 0 when a = 0 |
| `"capped_cubic"` | b·v² below v_c, b·v_c²·(v/v_c)^p_tail above | b [amu·ps/Å²], v_c [Å/ps], p_tail | b > 0, v_c > 0, −4 ≤ p_tail ≤ 0 |

For comparison, the thesis laws:

| law | form | coefficients |
|---|---|---|
| LQ | linear_quadratic | a = 18.007, c = 1.6 |
| LQ_eff | linear_quadratic | a = 19.8, c = 1.6 |
| CC | capped_cubic | b = 2.515, v_c = 5.4, p_tail = −1 |

A missing or unknown coefficient, or a value outside the allowed range, stops
the script with an error before the run starts.

To change only one coefficient of the base law, leave `DRAG_FORM = None` and
set `COEFF_OVERRIDES`, for example `{"c": 2.0}`. That law counts as a custom
law too, because its coefficients no longer come from the bundle.

### What a custom law takes over from the base law

The binding energy, the birth energy and the cooling time were tuned together
with each thesis law's drag ([calibration.md](calibration.md)). A custom law
keeps the base law's values:

| setting | LQ | LQ_eff | CC | what it is |
|---|---|---|---|---|
| `ION_BINDING_EV` | 0.1173 | 0.0482 | 0.1168 | effective I⁺ droplet binding [eV] |
| `BIRTH_ENERGY_EV` | 0.3297 | 0.3389 | 0.424 | ion internal energy at birth [eV] |
| `COOLING_TAU_PS` | 6.4 | 6.4 | 4.4 | internal-energy cooling time [ps] |

So the first run of a custom law means "my drag with the base law's binding,
birth energy and cooling". The drag and the binding work as a pair: a law
with more drag traps more ions unless the binding is lower. If the result
looks wrong, the binding is the first thing to change alongside the drag.

### How a custom law is stored

- **Label.** A custom law is stored in `cfg.json` as `drag_bundle = "custom"`
  (`config.CUSTOM_DRAG_BUNDLE`), with its coefficients and no calibration
  stamps.
- **Accepted, not checked.** The script turns on
  `allow_unvalidated_binding_pairing` and `allow_inconsistent_gate_pairing`,
  so the config checks accept the law instead of refusing it. Three pairings
  are then not calibrated:
  - *mass*: the law runs at a changing ion mass. The thesis laws accept this
    too.
  - *binding*: nobody has calibrated your binding with your law.
  - *gate*: your law was never calibrated at the run's gate width.
- **One line for what is accepted.** An allow flag accepts its pairing
  silently, so the script prints one line instead, for example
  `[custom] mass, binding, gate pairing not calibrated for this run and
  accepted`. The line names only the pairings that the checks would refuse
  without their flag: under `MASS_SCENARIO = "fixed"` your law runs at the mass
  it is stored with, so *mass* is not named. Every warning that does show is
  news.

## The settings, group by group

The thesis value is the LQ value where the laws differ.

**Run**

| setting | thesis | meaning |
|---|---|---|
| `RUN_NAME` | | directory name under `data/runs/custom/` |
| `RUN_SIZE` | | `"quick"`: the settings below; `"smoke"`: N = 20, 1 ps, no summary |
| `NUM_MOLECULES` | 1000 per member (script default 500) | ensemble size N |
| `SEED` | member s1 | RNG seed |
| `ION_TIME_PS` | 500.005 | ion MD window [ps]; with detection on it must end at the 500 ps handover |

**Drag law**: `BASE_LAW`, `COEFF_OVERRIDES`, `DRAG_FORM`, `DRAG_COEFFS`
(above).

**Where drag acts**

| setting | thesis | meaning |
|---|---|---|
| `DRAG_GATE_STEEPNESS_A` | 3.5 | gate width [Å]: over how many Å drag fades out at the droplet surface |

**Ion binding**: `ION_BINDING_EV` (table above).

**Mass model**

| setting | thesis | meaning |
|---|---|---|
| `MASS_SCENARIO` | `"biphasic"` | helium pickup and evaporation; `"fixed"`: constant mass |
| `MASS_INITIAL_AMU` | I⁺ + 21 He | ion mass at birth; under `"fixed"` the mass of the whole run |
| `INITIAL_SHELL_MODEL` | `"density_tied"` | helium shell at birth; also `"full"`, `"bare"` |
| `PICKUP_RATE_PER_PS` | 0.9 | pickup rate coefficient λ₀ [1/ps] |
| `EVAP_RRK_DOF` | 8.0 | RRK degrees of freedom of the evaporation |
| `SHED_CONVENTION` | `"co_moving"` | velocity of an evaporated He; also `"cold"` |

**Ion internal energy**

| setting | thesis | meaning |
|---|---|---|
| `BIRTH_ENERGY_EV` | 0.3297 | internal energy at birth E₀ [eV] of an ion with the full shell; an ion born with n₀ He gets E₀·Σ(n₀)/Σ(21) |
| `RETAINED_FRACTION` | 0.1 | retained fraction f_ret in [0, 1] |
| `COOLING_TAU_PS` | 6.4 | cooling time to the helium [ps] |

Three model choices are not settings, and every run keeps the thesis value:
the drag gate type (`drag_spatial_gate = "erf_independent"`), the birth-energy
partition (`internal_energy_partition_law = "sigma_proportional"`) and the
cooling gate (`cooling_spatial_gate = "density_scaled"`, cooling only where
helium is). Their other values are explained in [physics.md](physics.md) §6;
`OVERRIDES` can still set them. The script refuses `cooling_spatial_gate = "none"`
while the detection stage is on, because ions cooled outside the helium never
hand over to it.

**Detection stage** (from the end of the MD window to the detector)

| setting | thesis | meaning |
|---|---|---|
| `DETECTION_ENABLED` | `True` | `False`: stop at the end of the MD window, no summary |
| `DETECTION_TIME_PS` | 8.53e6 | flight time to the detector [ps] |
| `RETAINED_POLICY` | `"exclude_all_coupled"` | ions still in the droplet; also `"exclude"`, `"refuse"` |
| `COULOMB_CLOSURE` | `"partner_aware"` | the remaining pair Coulomb energy; also `"none"` |
| `SELF_BOUND_RELEASE` | `"decoupled"` | where the self-bound gate is lifted; also `"never"` |

**Source and geometry**

| setting | thesis | meaning |
|---|---|---|
| `R0_GS_ANGSTROM` | 2.666 | I₂ ground-state distance [Å] |
| `SINGLE_INITIAL_POSITION` | `False` | `True`: every molecule at the droplet centre |
| `USE_SINGLE_DROPLET_SIZE` | `False` | `True`: one droplet size for all |
| `SINGLE_DROPLET_SIZE` | | He atoms per droplet, with the setting above |
| `T_SOURCE_K` | 14 | nozzle temperature [K] of the size distribution |
| `P_SOURCE_BAR` | 40 | nozzle pressure [bar] of the size distribution |
| `MOLECULE_BINDING_K` | 313.2 | I₂ droplet binding [K] |

## Rules the script applies for you

- **Fixed mass.** Under `MASS_SCENARIO = "fixed"` the ion keeps
  `MASS_INITIAL_AMU` for the whole run. The detection stage and the other
  options that the config allows only with the biphasic mass model
  (`INITIAL_SHELL_MODEL`, `SELF_BOUND_RELEASE`, `DETECTION_ENABLED` and the
  birth-energy partition law) go back to their off defaults. A fixed-mass run
  therefore has no detection summary.
- **Detection off.** With `DETECTION_ENABLED = False`, `COULOMB_CLOSURE` goes
  back to `"none"`. The run stops after the MD window, any `ION_TIME_PS` works,
  and there is no summary.
- **Your explicit settings win.** A setting you set yourself is never reset,
  so a contradiction (for example fixed mass with `DETECTION_ENABLED = True`)
  stops with the config's error message.
- **Changed binding or gate on a thesis law.** If you change `ION_BINDING_EV`
  or the gate width without changing the law, the matching allow flag is set,
  and the check accepts the pairing instead of refusing.
- **Any ensemble size.** `NUM_MOLECULES` can be any whole number N ≥ 1. The
  ion stage stores 3126 time columns at every N (every 16th step of the 500 ps
  window), so the detection stage starts from the state at exactly 500 ps.
  The ion checkpoint grows with N (about 0.4 GB at N = 500, 4.5 GB at
  N = 6000). An N = 500 run plus its summary took about a minute on the
  author's machine.
- **Settings are checked before anything is written.** A setting that cannot
  run (a wrong coefficient, a contradiction, an ion window that misses the
  500 ps handover while detection is on, a `RUN_NAME` that holds another run)
  stops the script with one line starting `[custom]`. The line says what is
  wrong and which setting to change.

## Where the run goes

- **Location.** Quick runs go to `data/runs/custom/<RUN_NAME>`, smoke runs to
  `data/runs/smoke/custom/<RUN_NAME>`. Both are git-ignored.
- **Contents.** A run directory holds `cfg.json`, `neutral.npz`, `ion.npz`,
  `stage1_events.npz` and `detection.npz`; [reproduce.md](reproduce.md)
  §Run directories lists them.
- **Reruns.** A finished run with the same model is skipped. A run name that
  holds another model or a partial run is refused, so you never lose a
  finished run: give each attempt a new `RUN_NAME`.

## Reading the summary

The summary is written to `<run dir>/figures/` as `detection_summary.pdf`
plus one PNG per page. For a new law the most useful pages are:

- **calibration**: your law against the TDDFT trace at 18 Å (RMSE), the
  9 Å HeDFT exit bound (pass or fail) and the bulk F(v). It is computed on the
  spot from `cfg.json` and takes about a second. This page answers whether
  the law is plausible on its own, independent of the production result.
- **KED shapes and mean KE per n**: the detected kinetic energies against
  the experiment.
- **ion energy budget**: the 5-term energy bookkeeping ([physics.md](physics.md)
  §4). Small residuals mean the run is consistent.

You can redraw the summary of any finished run with
`scripts/post_processing/diagnostics/plot_detection_summary.py` (set its
`RUN_DIR`).

## The scores

After the summary the script scores the run as the thesis scores its pools
(`battery_score.score_pool`): one row with the columns of
`data/runs/thesis_scores.csv`, labelled with `RUN_NAME`, in
`<run dir>/scores.csv`, so it can be set next to the thesis rows. The main
values are printed:

- `num_scored`: ions scored (the retained ones are left out); `trap`: the
  share the droplet keeps.
- `nbar_det`, `n1_solv`, `w1_solv`: mean He number at the detector, the n = 1
  share of n ≥ 1, and the Wasserstein-1 distance of the size distribution to
  the experiment.
- `midHot`, `deepKE`: the simulated mean kinetic energy over the experiment's,
  per bin, averaged over n = 2–8 (geometric mean) and n = 10–17 (arithmetic
  mean); 1 = the experiment.
- `KE1_mean`, `KE2_mean`: mean kinetic energy at n = 1 and n = 2 [eV];
  `chi2_med`: the profiled χ² of the KE curve.
- `S` = W₁/0.571 + |ln midHot|/ln 1.15: the joint score, lower is better and
  0 is the experiment. deepKE is reported but not part of S.

The columns are explained with the thesis values in
[calibration.md](calibration.md), "Scores". With the default N = 500 the
values scatter more than those of the N = 6000 thesis pools, and `KE*`,
`midHot` and `deepKE` are empty (NaN) when too few ions fill their bins; use
N = 1000 or more to compare with the thesis. Smoke runs and runs without the
detection stage are not scored.

## Examples

A softer LQ, everything else unchanged:

```python
RUN_NAME = "lq_c1p2"
COEFF_OVERRIDES = {"c": 1.2}
```

A pure cubic law with a lower binding:

```python
RUN_NAME = "pure_cubic_bind010"
DRAG_FORM = "linear_cubic"
DRAG_COEFFS = {"a": 0.0, "b": 2.0}
ION_BINDING_EV = 0.10
```

LQ without mass dynamics, stopped after the MD window:

```python
RUN_NAME = "lq_fixed_mass"
MASS_SCENARIO = "fixed"
```

LQ with a wider drag gate:

```python
RUN_NAME = "lq_gate5"
DRAG_GATE_STEEPNESS_A = 5.0
```

LQ with smaller droplets: a warmer nozzle at the same pressure. The script
ships with these settings; raise `NUM_MOLECULES` to 1000 or more to read the
scores.

```python
RUN_NAME = "smaller_droplets"
T_SOURCE_K = 20
```

The droplet sizes follow the nozzle correlation
⟨N⟩ = 4·10⁵ · p^0.97 · T^−3.88 · d² (`sampling.droplet_sizes.mean_droplet_size`;
p in bar, T in K, d = 5 µm), then the I₂ pickup keeps the droplets with exactly
one I₂, which favours the larger ones. Sampled for N = 1000:

| `T_SOURCE_K` | ⟨N⟩ at the nozzle | mean N after pickup | mean R |
|---|---|---|---|
| 14 (thesis) | 12 794 | 16 988 | 58.8 Å |
| 20 | 3 206 | 4 028 | 36.3 Å |

What to compare with the thesis LQ: the ions cross less helium, so expect
fewer He atoms at the detector (`nbar_det`, the abundance page), higher
kinetic energies (`KE1_mean`, `midHot`, the KED shapes) and less trapping
(`trap`). The scores still compare with the thesis experiment, measured at
14 K, so here they show how far the run moves from it, not how well it fits
small droplets. Binding, birth energy and cooling time were tuned at the thesis
droplet sizes; whether they carry over is what such a run tests. The nozzle
diameter, the pickup cell and the I₂ solvation energy are constants in
`sampling/droplet_sizes.py`, not settings.
