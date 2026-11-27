# `scripts/post_processing/`: figure and table scripts

These are the **entry points**: each picks a run, lays out a figure or table
and writes it. The numeric recipes they call (binning, smoothing, fits,
scorers, reference loaders) live in the package
[`i2_helium_md/postprocess/`](../../i2_helium_md/postprocess/README.md).

Every script is configured by the constants at its top (`RUN_DIR`, `OUT_DIR`,
...) and run from the project root, for example

```
python scripts/post_processing/diagnostics/plot_run_summary.py
```

| Folder | What it is for | Run by `scripts/run_thesis_figures.py` |
|---|---|---|
| `thesis/` | the submitted thesis figures and tables | yes |
| `diagnostics/` | looking at one run of your own | no |
| `legacy_matlab/` | literal ports of the MATLAB paper figures | no |
| `common/` | helpers imported by the other folders, not run on their own | — |

## `thesis/`: the thesis figures and tables

Which figure each script draws, and from which run, is the table in
[data/figures/README.md](../../data/figures/README.md). All write under
`data/figures/`. `run_thesis_figures.py` redraws them and compares them with
the committed ones.

| Script | Thesis part |
|---|---|
| `tier0_thesis_figure`, `tier0_law_figure`, `tier0_calibration_figures` | microscopic calibration (Tier 0, the drag law against TDDFT) |
| `tier2_b2_thesis_figure`, `tier2_anisotropy_figure`, `tier2_g13_shed_timing`, `tier2_g6_chord_map` | results for the production law B2 |
| `tier2_law_comparison_figure` | B2 against the contrast laws B3 and h405 |
| `tier2_thesis_observable_table` | the final observable tables (CSV) |
| `legacy_continuum_drag_figure`, `legacy_ke_size_figure`, `legacy_ked_shapes_figure` | the legacy hard-sphere collision model (these are thesis figures *about* the legacy runs, not MATLAB ports) |
| `plot_ihe_ked_reference_mean_energy` | the experimental KE reference on its own |
| `anchors` | helper: prints the quoted thesis numbers that differ from the committed ones |

`tier0_thesis_figure` and `tier0_calibration_figures` import their builders
from `diagnostics/tier0_drag_comparison`.

## `diagnostics/`: looking at one run

Point `RUN_DIR` at any finished run.

| Script | What it shows | Default run | Output |
|---|---|---|---|
| `plot_run_summary` | every in-scope panel of the MD window (`ion.npz`) in one PDF | `legacy_droplet_N20000` | `<run>/figures/run_summary.pdf` + PNGs |
| `plot_detection_summary` | the same for the **detected** ensemble (`detection.npz`); use this for drag and biphasic runs, including pooled containers | `B2_N6000_pooled` | `<run>/figures/detection_summary.pdf` + PNGs |
| `plot_hedft_comparison` | ion trajectories against the HeDFT/TDDFT reference | `legacy_9A_N2000` | on screen; mean-velocity CSV |
| `plot_experimental_comparison` | final-velocity histograms against the experimental VMI | `legacy_droplet_N20000` | on screen |
| `tier0_drag_comparison` | scores a deterministic drag run against TDDFT inside the extraction window | `tier0_18A_B2` | printed scores, on screen |

## `legacy_matlab/`: the MATLAB paper figures

Literal ports of `post_process_single_pulse_paper_*.m`. The recipes are in
`i2_helium_md/postprocess/legacy_matlab/`.

| Script | MATLAB source | Output in `<run>/figures/` |
|---|---|---|
| `plot_paper_v2` | `post_process_single_pulse_paper_IplusHe_comparison.m` | `paper_v2_*.png` |
| `plot_paper_v3` | `post_process_single_pulse_paper_v3.m` | `compare_simulation_and_measurement.png`, `ion_mass_histogram.png` |
| `plot_paper_v4` | `post_process_single_pulse_paper_v4.m` | `compare_simulation_and_measurement_simpler.png`, `paper_v4_*.png` |
| `plot_paper_cov` | `post_process_single_pulse_paper_IplusHe_comparison_cov.m` | `paper_cov_*.png` |

All default to `legacy_droplet_N20000` and read `ion.npz`, the state at the
end of the MD window. **They are valid for fixed-mass runs only** (the legacy
collision runs, any `mass_scenario="fixed"` run). In a biphasic run about a
third of the ions still change mass before detection, so the mass gates pick
the wrong population; pooled containers have no `ion.npz` at all. The scripts
therefore stop with an error on any run whose `mass_scenario` is not `"fixed"`
(`postprocess.legacy_matlab.scope.require_fixed_mass`). For those runs use
`diagnostics/plot_detection_summary`, which runs the v2, cov and v4
angular-covariance recipes on the detected ensemble.

## `common/`: shared helpers

| Module | What it holds | Used by |
|---|---|---|
| `thesis_style` | one palette, font and size for every thesis figure | `thesis/`, `diagnostics/tier0_drag_comparison` |
| `summary_sections` | the detector-facing section builders and their constants | `diagnostics/plot_run_summary`, `diagnostics/plot_detection_summary`, several `thesis/` scripts |
