# `i2_helium_md/postprocess/`: analysis of finished runs

This package holds the **recipes**: binning, smoothing, fits, scorers and
reference loaders. They are importable, tested and draw nothing on their own
(except the two `*_plotting` builders of `postprocess/legacy_diagnostics/`). The **entry
points**, which pick a run, lay out a figure and write it, are the scripts in
[`scripts/post_processing/`](../../scripts/post_processing/README.md).

Everything public is re-exported here, so `from i2_helium_md.postprocess import X`
works for any group. Import from the submodule (`postprocess.scoring.battery_score`)
when you need a name that is not re-exported.

## `postprocess/references/`: reading the reference data

Readers for the frozen data under `data/reference/` ([docs/reference_data.md](../reference_data.md)).

| Module | What it reads |
|---|---|
| `hedft_loader` | HeDFT/TDDFT reference trajectories (`data/reference/TDDFT/`) |
| `abundance_loader` | the experimental I⁺Heₙ size distribution (`integrated_i_he_abundance.csv`) |
| `ihe_ked` | the I⁺Heₙ kinetic-energy reference (`data/reference/ihe_ked/`), plus the simulation-side helpers that put a run on the same axes |
| `csv_contract` | the column check shared by the CSV loaders |

## `postprocess/scoring/`: the thesis observables

The detected ensemble of a biphasic run and its scores against experiment.

| Module | What it does |
|---|---|
| `detected_view` | wraps `detection.npz` in the `IonCheckpoint` shape, so the mass-gated recipes run on the detected ensemble |
| `size_distribution` | the simulated I⁺Heₙ size distribution on integer n |
| `distribution_compare` | integer-support Wasserstein distance between simulated and measured size distributions |
| `production_scores` | the production confirmation scorer: size and energy observables against the references |
| `battery_score` | one score row per pooled battery (size, mean KE per n, joint score, high-n tail) |
| `emission_chord` | path length from birth point to droplet surface along the explosion axis |

## `postprocess/diagnostics/`: looking at one run

General recipes. Most port one panel of the legacy MATLAB post-processing.

| Module | What it does |
|---|---|
| `compare_trajectories` | MD ion and neutral trajectories against the HeDFT reference |
| `velocity_distribution` | final-velocity histogram, mass gates, experimental VMI reference loader |
| `velocity_2d` | 2-D (vx, vy) velocity density |
| `polar_velocity` | polar (\|v\|, φ) histogram and cos² anisotropy fit |
| `time_resolved` | radial distribution against time |
| `pair_correlation` | inter-particle distance histogram and angular pair covariance |
| `energy_balance` | the energy-balance and live-debug panels |
| `boltzmann_overlay` | analytic Boltzmann curve over the droplet potential |

## `postprocess/legacy_diagnostics/`: literal ports of the MATLAB paper figures

| Module | MATLAB source |
|---|---|
| `paper_v2`, `paper_v2_plotting` | `post_process_single_pulse_paper_IplusHe_comparison.m` |
| `paper_v3` | `post_process_single_pulse_paper_v3.m` |
| `paper_v4` | `post_process_single_pulse_paper_v4.m` |
| `paper_cov`, `paper_cov_plotting` | `post_process_single_pulse_paper_IplusHe_comparison_cov.m` |
| `scope` | `require_fixed_mass`: the check every script in `scripts/post_processing/legacy_diagnostics/` runs on the loaded checkpoint |

These read `ion.npz`, the state at the end of the MD window. That is the final
state of a fixed-mass run (the legacy collision runs). In a biphasic run about a
third of the ions still change mass before detection, so the mass gates select
a different population; the legacy-diagnostics scripts therefore refuse a checkpoint whose
`mass_scenario` is not `"fixed"`. For those runs, pass a `scoring.detected_view`
view instead of the checkpoint (as `plot_detection_summary` does).

## Top level

`_smoothing.py` holds the MATLAB-style `movmean` shared by all groups.

Dependencies between groups: `references.ihe_ked` uses a mass gate from
`diagnostics.velocity_distribution`, and `scoring` reads the references.
