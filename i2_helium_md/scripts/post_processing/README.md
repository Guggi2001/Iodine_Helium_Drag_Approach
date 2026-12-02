# `scripts/post_processing/`: figure and table scripts

These are the **entry points**: each picks a run, lays out a figure or table
and writes it. The numeric recipes they call (binning, smoothing, fits,
scorers, reference loaders) live in the package
[`i2_helium_md/postprocess/`](../../docs/postprocess/README.md).

Every script is configured by the constants at its top (`RUN_DIR`, `OUT_DIR`,
...) and run from the project root, for example

```
python scripts/post_processing/legacy_diagnostics/plot_run_summary.py
```

| Folder | What it is for | Run by `scripts/make_thesis_figures.py` |
|---|---|---|
| `thesis/` | the submitted thesis figures and tables | yes |
| `diagnostics/` | looking at one run of your own, any model | no |
| `legacy_diagnostics/` | the MD-window diagnostics of the legacy model and the MATLAB paper ports; fixed-mass runs only | no |
| `common/` | helpers imported by the other folders, not run on their own | — |

## `thesis/`: the thesis figures and tables

Which figure each script draws, and from which run, is the table in
[data/figures/README.md](../../data/figures/README.md). All write under
`data/figures/`. `make_thesis_figures.py` redraws them and compares them with
the committed ones.

| Script | Thesis part |
|---|---|
| `calibration_run_figures`, `calibration_scores`, `calibration_law_comparison_figure`, `calibration_ridge_figure` | microscopic calibration (Calibration, the drag law against TDDFT): the single-run figures; the series and scores of LQ / LQ_eff / CC; the law comparison drawn from them; the ridge of linear + quadratic laws |
| `production_lq_thesis_figure`, `production_anisotropy_figure`, `production_shed_timing`, `production_chord_map` | results for the production law LQ |
| `production_law_comparison_figure` | LQ against the contrast laws LQ_eff and CC |
| `production_thesis_observable_table` | the final observable tables (CSV) |
| `legacy_continuum_drag_figure`, `legacy_ke_size_figure`, `legacy_ked_shapes_figure` | the legacy hard-sphere collision model (these are thesis figures *about* the legacy runs, not MATLAB ports) |
| `plot_ihe_ked_reference_mean_energy` | the experimental KE reference on its own |
| `anchors` | helper: prints the quoted thesis numbers that differ from the committed ones |

`calibration_scores` and `calibration_run_figures` import their builders
from `diagnostics/plot_hedft_comparison`.

## `diagnostics/`: looking at one run

Point `RUN_DIR` at a finished run.

| Script | What it shows | Default run | Output |
|---|---|---|---|
| `plot_detection_summary` | every in-scope panel of the **detected** ensemble (`detection.npz`) in one PDF, plus the ion energy budget; the summary for biphasic runs, including pooled containers | `LQ_N6000` | `<run>/figures/detection_summary.pdf` + PNGs |
| `plot_hedft_comparison` | scores the calibration runs of one law folder (its 18 Å and 9 Å runs) against the HeDFT/TDDFT reference inside the extraction window (the calibration step), and draws the full trajectories, forces and kinetic energies | `data/runs/calibration/<law>` (`LAW_DIR`) | `<law>/figures/`: PNGs, mean series, `scores.csv`; called by `gen_calibration_runs.py` |

`plot_detection_summary` is drawn in the thesis style (`common/thesis_style`)
at the thesis text width; colour maps are embedded as images in the PDF.
Two of its pages are the LQ thesis figures' own panels (`common/thesis_panels`,
the `thesis/production_lq_thesis_figure` data and draw layer):
the per-bin mean-KE ratio (`detected_ke_ratio`, panel (b) of `lq_2_mean_ke`,
right after the split mean-KE page) and the KED shapes for n = 0–7
(`detected_ked_shapes_3d`, `lq_3_ked_shapes` as 3-D P(E); the n = 5–7 curve
exports are not verified). Only the 3-D curves are shown: the distributions
are anisotropic, so the 2-D detector projections do not compare shapes.

Four whole thesis figures follow the KED shapes, drawn for the summarised run
(its printed law name, no contrast-law overlay, no anchor checks against the
thesis tables): the chord map (`detected_chord_map`, `chord_map_lq_only`),
exit vs detection and shed timing (`exit_vs_detection`, `shed_timing`, the two
shed figures) and the anisotropy beta per fragment (`detected_anisotropy`,
`lq_5_anisotropy`), the last before the angular VMI pages. The chord map
needs `neutral.npz` and the shed pages also `ion.npz` and `stage1_events.npz`,
which every member and every merged pool holds; for `LQ_N6000` these
pages are the thesis figures. A run without them (a detection-only pool)
skips them. The shed pages also skip, with the reason printed, for sheds other
than `co_moving` and when an identity check of `read_run_arrays` fails. The VMI,
polar and cov pages stay as diagnostics for further work.

Right after the ion energy budget, the calibration page (`calibration_law`) shows
the run's own drag law as `calibration_LQ_CC` shows the thesis laws: the 18 Å
trace against TDDFT, the 9 Å exit bound and the bulk F(v). It is calibrated on
the spot from `cfg.json` (fixed m = I⁺ + 21 He, the run's own gate width, about
a second), so a custom law needs no calibration run; a run without a drag law
skips the page.

The one MD-window section of `plot_detection_summary` is the **ion energy
budget** (`ion_energy_budget`): the five ledger terms of
[docs/physics.md](../../docs/physics.md) §4 over the MD window (stored samples marked, with the
storage interval noted), and the same terms at detection, with the
stage-boundary residual (Σ detected − Σ MD end) and the total one (Σ detected − E_system(0)). The MD window
comes from the run's own `ion.npz` (a member or a merged pool); a
detection-only pool shows the detected terms only. The other MD-window panels
of `plot_run_summary` are left out on purpose:

- temperature diagnostic: per hard-sphere collision, empty in drag runs;
- neutral energy balance: the neutral stage of a biphasic run is 0.01 ps;
- radial evolution, final pair distances: the ions leave the droplet within
  ~10 ps of a 500 ps window; the budget (E_pot → 0) and the detected panels
  carry the result, and `thesis/production_shed_timing` the exit timing;
- HeDFT comparison: one fixed-mass TDDFT trajectory does not match a sampled
  ensemble; the drag laws are compared in `plot_hedft_comparison`;
- Boltzmann overlay: assumes one droplet radius, the members sample 27–102 Å.

## `legacy_diagnostics/`: fixed-mass runs only

| Script | What it shows | Output in `<run>/figures/` |
|---|---|---|
| `plot_run_summary` | every in-scope panel of the MD window (`ion.npz`) in one PDF, in the thesis style: energy balances, temperature, mass spectrum, KE against `ihe_ked` (mean KE, and the KED shapes for n = 0–7 as 3-D P(E), `common/thesis_panels`; no 2-D projections), paper overlays, radial evolution, pair distances, HeDFT comparison, Boltzmann overlay | `run_summary.pdf` + PNGs |
| `plot_experimental_comparison` | I⁺He and I⁺He₂ final-velocity histograms against the `vmi_summary` VMI references | on screen |
| `plot_legacy_hedft_comparison` | port of `legacy_matlab_repository/single_pulse_simulation/HeDFT_comparison/simulation_image_only_trajectories.m`: MD distance and speed trajectories against HeDFT/TDDFT (default `legacy_9A_N2000`); replaced for the drag laws by `diagnostics/plot_hedft_comparison` | on screen |
| `plot_paper_v2` | port of `post_process_single_pulse_paper_IplusHe_comparison.m` | `paper_v2_*.png` |
| `plot_paper_v3` | port of `post_process_single_pulse_paper_v3.m` | `compare_simulation_and_measurement.png`, `ion_mass_histogram.png` |
| `plot_paper_v4` | port of `post_process_single_pulse_paper_v4.m` | `compare_simulation_and_measurement_simpler.png`, `paper_v4_*.png` |
| `plot_paper_cov` | port of `post_process_single_pulse_paper_IplusHe_comparison_cov.m` | `paper_cov_*.png` |

The recipes of the paper ports are in `i2_helium_md/postprocess/legacy_diagnostics/`.
All default to a legacy run and read `ion.npz`, the state at the
end of the MD window. **They are valid for fixed-mass runs only**: the legacy
collision runs and the calibration drag runs (`mass_scenario="fixed"`). In a
biphasic run about a third of the ions still change mass before detection, so
the mass gates pick the wrong population; the thesis pools are biphasic runs
too. Every script therefore stops with an error on a run whose
`mass_scenario` is not `"fixed"`
(`postprocess.legacy_diagnostics.scope.require_fixed_mass`). For those runs use
`diagnostics/plot_detection_summary`, which runs the v2, cov and v4
angular-covariance recipes on the detected ensemble
(`plot_legacy_hedft_comparison` names `diagnostics/plot_hedft_comparison` instead).

## `common/`: shared helpers

| Module | What it holds | Used by |
|---|---|---|
| `thesis_style` | one palette, font and size for every thesis figure | `thesis/`, `diagnostics/plot_hedft_comparison` |
| `summary_sections` | the detector-facing section builders and their constants, the ledger palette, the PDF colour-map rasterizer | `legacy_diagnostics/plot_run_summary`, `diagnostics/plot_detection_summary`, several `thesis/` scripts |
| `thesis_panels` | the LQ thesis panels as summary pages: KED shapes for n = 0–7, per-bin mean-KE ratio; the chord map, the two shed figures, the anisotropy and the calibration of the drag law for the summarised run | `legacy_diagnostics/plot_run_summary`, `diagnostics/plot_detection_summary` |
