# Thesis figures

Every figure in this folder and the script that writes it. Run scripts from the
`i2_helium_md` project root, for example:

```powershell
python scripts/post_processing/thesis/production_lq_thesis_figure.py
python data/reference/scripts/plotting_histogram.py
```

Shared style (fonts, colours, text width, printed law names):
[`thesis_style.py`](../../scripts/post_processing/common/thesis_style.py).

Inputs under `data/runs/` are not in git. Make them first: the laws with
`scripts/gen_thesis_laws.py`, the legacy hard-sphere runs with
`scripts/gen_legacy_runs.py`, the calibration runs with `scripts/gen_calibration_runs.py`.
`scripts/run_thesis_figures.py` then draws every
figure into `data/figures_regenerated/` and compares it with the one here. The legacy
runs behind `thesis_legacy/` were unseeded, so those figures agree statistically only.
Figures marked *committed data* need only files in this repo.

## `thesis_microscopic_calibration/`

| File | Script | Inputs |
|---|---|---|
| [`18A_Stuck_Velocity_R.png`](thesis_microscopic_calibration/18A_Stuck_Velocity_R.png) | [`calibration_figures.py`](../../scripts/post_processing/thesis/calibration_figures.py) | `data/runs/calibration_18A_LQ_stuck` |
| [`18A_Stuck_Force_Energy.png`](thesis_microscopic_calibration/18A_Stuck_Force_Energy.png) | [`calibration_figures.py`](../../scripts/post_processing/thesis/calibration_figures.py) | `data/runs/calibration_18A_LQ_stuck` |
| [`18A_LQ.png`](thesis_microscopic_calibration/18A_LQ.png) | [`calibration_figures.py`](../../scripts/post_processing/thesis/calibration_figures.py) | `data/runs/calibration_18A_LQ` |
| [`18A_LQ_Force_Energy.png`](thesis_microscopic_calibration/18A_LQ_Force_Energy.png) | [`calibration_figures.py`](../../scripts/post_processing/thesis/calibration_figures.py) | `data/runs/calibration_18A_LQ` |
| [`9A_LQ.png`](thesis_microscopic_calibration/9A_LQ.png) | [`calibration_figures.py`](../../scripts/post_processing/thesis/calibration_figures.py) | `data/runs/calibration_9A_LQ` |
| [`calibration_LQ_LQ_eff_CC_series.csv`](thesis_microscopic_calibration/calibration_LQ_LQ_eff_CC_series.csv) | [`calibration_thesis_figure.py`](../../scripts/post_processing/thesis/calibration_thesis_figure.py) | `data/runs/{calibration_9A_LQ,calibration_9A_LQ_eff,calibration_9A_CC}` (18 Å is integrated in memory) |
| [`calibration_LQ_LQ_eff_CC_scores.csv`](thesis_microscopic_calibration/calibration_LQ_LQ_eff_CC_scores.csv) | [`calibration_thesis_figure.py`](../../scripts/post_processing/thesis/calibration_thesis_figure.py) | `data/runs/{calibration_9A_LQ,calibration_9A_LQ_eff,calibration_9A_CC}` (18 Å is integrated in memory) |
| [`calibration_ridge_m21_laws.png`](thesis_microscopic_calibration/calibration_ridge_m21_laws.png) | [`calibration_law_figure.py`](../../scripts/post_processing/thesis/calibration_law_figure.py) | Committed data |

## `thesis_results_discussion/`

| File | Script | Inputs |
|---|---|---|
| [`lq_1_size_distribution.png`](thesis_results_discussion/lq_1_size_distribution.png) | [`production_lq_thesis_figure.py`](../../scripts/post_processing/thesis/production_lq_thesis_figure.py) | `data/runs/LQ_N6000` |
| [`lq_2_mean_ke.png`](thesis_results_discussion/lq_2_mean_ke.png) | [`production_lq_thesis_figure.py`](../../scripts/post_processing/thesis/production_lq_thesis_figure.py) | `data/runs/LQ_N6000` |
| [`lq_2_mean_ke_split.png`](thesis_results_discussion/lq_2_mean_ke_split.png) | [`production_lq_thesis_figure.py`](../../scripts/post_processing/thesis/production_lq_thesis_figure.py) | `data/runs/LQ_N6000` |
| [`lq_3_ked_shapes.png`](thesis_results_discussion/lq_3_ked_shapes.png) | [`production_lq_thesis_figure.py`](../../scripts/post_processing/thesis/production_lq_thesis_figure.py) | `data/runs/LQ_N6000` |
| [`lq_4_ked_shapes_2d.png`](thesis_results_discussion/lq_4_ked_shapes_2d.png) | [`production_lq_thesis_figure.py`](../../scripts/post_processing/thesis/production_lq_thesis_figure.py) | `data/runs/LQ_N6000` |
| [`lq_5_anisotropy.png`](thesis_results_discussion/lq_5_anisotropy.png) | [`production_anisotropy_figure.py`](../../scripts/post_processing/thesis/production_anisotropy_figure.py) | `data/runs/LQ_N6000`, `data/reference/ihe_ked/IHe_KED_beta.csv` |
| [`laws_1_size_distribution_lq_eff.png`](thesis_results_discussion/laws_1_size_distribution_lq_eff.png) | [`production_law_comparison_figure.py`](../../scripts/post_processing/thesis/production_law_comparison_figure.py) | `data/runs/{LQ,LQ_eff}_N6000` |
| [`laws_1_size_distribution_cc.png`](thesis_results_discussion/laws_1_size_distribution_cc.png) | [`production_law_comparison_figure.py`](../../scripts/post_processing/thesis/production_law_comparison_figure.py) | `data/runs/{LQ,CC}_N6000` |
| [`laws_2_mean_ke_lq_eff.png`](thesis_results_discussion/laws_2_mean_ke_lq_eff.png) | [`production_law_comparison_figure.py`](../../scripts/post_processing/thesis/production_law_comparison_figure.py) | `data/runs/{LQ,LQ_eff}_N6000` |
| [`laws_2_mean_ke_cc.png`](thesis_results_discussion/laws_2_mean_ke_cc.png) | [`production_law_comparison_figure.py`](../../scripts/post_processing/thesis/production_law_comparison_figure.py) | `data/runs/{LQ,CC}_N6000` |
| [`laws_3_ked_shapes_lq_eff.png`](thesis_results_discussion/laws_3_ked_shapes_lq_eff.png) | [`production_law_comparison_figure.py`](../../scripts/post_processing/thesis/production_law_comparison_figure.py) | `data/runs/{LQ,LQ_eff}_N6000` |
| [`laws_3_ked_shapes_cc.png`](thesis_results_discussion/laws_3_ked_shapes_cc.png) | [`production_law_comparison_figure.py`](../../scripts/post_processing/thesis/production_law_comparison_figure.py) | `data/runs/{LQ,CC}_N6000` |
| [`laws_4_size_with_bare_lq.png`](thesis_results_discussion/laws_4_size_with_bare_lq.png) | [`production_law_comparison_figure.py`](../../scripts/post_processing/thesis/production_law_comparison_figure.py) | `data/runs/LQ_N6000` |
| [`laws_5_ked_n012_lq.png`](thesis_results_discussion/laws_5_ked_n012_lq.png) | [`production_law_comparison_figure.py`](../../scripts/post_processing/thesis/production_law_comparison_figure.py) | `data/runs/LQ_N6000` |
| [`g13_shed_timing.png`](thesis_results_discussion/g13_shed_timing.png) | [`production_g13_shed_timing.py`](../../scripts/post_processing/thesis/production_g13_shed_timing.py) | `data/runs/{LQ,LQ_eff,CC}_N6000` |
| [`g13_exit_vs_detection.png`](thesis_results_discussion/g13_exit_vs_detection.png) | [`production_g13_shed_timing.py`](../../scripts/post_processing/thesis/production_g13_shed_timing.py) | `data/runs/{LQ,LQ_eff,CC}_N6000` |
| [`g6_chord_map_lq_only.jpg`](thesis_results_discussion/g6_chord_map_lq_only.jpg) | [`production_g6_chord_map.py`](../../scripts/post_processing/thesis/production_g6_chord_map.py) | `data/runs/LQ_N6000` |
| [`g6_chord_map_with_cc.jpg`](thesis_results_discussion/g6_chord_map_with_cc.jpg) | [`production_g6_chord_map.py`](../../scripts/post_processing/thesis/production_g6_chord_map.py) | `data/runs/{LQ,CC}_N6000` |
| [`production_LQ_LQ_eff.png`](thesis_results_discussion/production_LQ_LQ_eff.png) | [`calibration_law_figure.py`](../../scripts/post_processing/thesis/calibration_law_figure.py) | Committed data |
| [`production_LQ_CC.png`](thesis_results_discussion/production_LQ_CC.png) | [`calibration_law_figure.py`](../../scripts/post_processing/thesis/calibration_law_figure.py) | Committed data |

## `thesis_rest/`

| File | Script | Inputs |
|---|---|---|
| [`I+He_n_Abundance.png`](thesis_rest/I+He_n_Abundance.png) | [`plotting_histogram.py`](../reference/scripts/plotting_histogram.py) | Committed data |
| [`I+He_n_Abundance_with_bare.png`](thesis_rest/I+He_n_Abundance_with_bare.png) | [`plotting_histogram.py`](../reference/scripts/plotting_histogram.py) | Committed data |
| [`TDDFT_Reference.png`](thesis_rest/TDDFT_Reference.png) | [`visualize_trajectory_velocity.py`](../reference/scripts/visualize_trajectory_velocity.py) | Committed data |
| [`experimental_reference_fragments.png`](thesis_rest/experimental_reference_fragments.png) | [`experimental_reference_fragments.py`](../reference/scripts/experimental_reference_fragments.py) | Committed data |
| [`experimental_reference_fragments_velocity.png`](thesis_rest/experimental_reference_fragments_velocity.png) | [`experimental_reference_fragments.py`](../reference/scripts/experimental_reference_fragments.py) | Committed data |
| [`ihe_ked_reference_mean_energy.png`](thesis_rest/ihe_ked_reference_mean_energy.png) | [`plot_ihe_ked_reference_mean_energy.py`](../../scripts/post_processing/thesis/plot_ihe_ked_reference_mean_energy.py) | Committed data |
| [`ihe_ked_reference_mean_energy_with_bare.png`](thesis_rest/ihe_ked_reference_mean_energy_with_bare.png) | [`plot_ihe_ked_reference_mean_energy.py`](../../scripts/post_processing/thesis/plot_ihe_ked_reference_mean_energy.py) | Committed data |

## `thesis_legacy/`

| File | Script | Inputs |
|---|---|---|
| [`fig_continuum_drag.png`](thesis_legacy/fig_continuum_drag.png) | [`legacy_continuum_drag_figure.py`](../../scripts/post_processing/thesis/legacy_continuum_drag_figure.py) | `data/runs/{legacy_9A,legacy_18A}_N2000` |
| [`fig_continuum_drag.pdf`](thesis_legacy/fig_continuum_drag.pdf) | [`legacy_continuum_drag_figure.py`](../../scripts/post_processing/thesis/legacy_continuum_drag_figure.py) | `data/runs/{legacy_9A,legacy_18A}_N2000` |
| [`fig_continuum_drag_points.csv`](thesis_legacy/fig_continuum_drag_points.csv) | [`legacy_continuum_drag_figure.py`](../../scripts/post_processing/thesis/legacy_continuum_drag_figure.py) | `data/runs/{legacy_9A,legacy_18A}_N2000` |
| [`legacy_ke_and_size.png`](thesis_legacy/legacy_ke_and_size.png) | [`legacy_ke_size_figure.py`](../../scripts/post_processing/thesis/legacy_ke_size_figure.py) | `data/runs/legacy_droplet_N20000` |
| [`legacy_ke_split_and_size.png`](thesis_legacy/legacy_ke_split_and_size.png) | [`legacy_ke_size_figure.py`](../../scripts/post_processing/thesis/legacy_ke_size_figure.py) | `data/runs/legacy_droplet_N20000` |
| [`legacy_ke_and_size_points.csv`](thesis_legacy/legacy_ke_and_size_points.csv) | [`legacy_ke_size_figure.py`](../../scripts/post_processing/thesis/legacy_ke_size_figure.py) | `data/runs/legacy_droplet_N20000` |
| [`legacy_ked_shapes.png`](thesis_legacy/legacy_ked_shapes.png) | [`legacy_ked_shapes_figure.py`](../../scripts/post_processing/thesis/legacy_ked_shapes_figure.py) | `data/runs/legacy_droplet_N20000` |
| [`legacy_ked_shapes_points.csv`](thesis_legacy/legacy_ked_shapes_points.csv) | [`legacy_ked_shapes_figure.py`](../../scripts/post_processing/thesis/legacy_ked_shapes_figure.py) | `data/runs/legacy_droplet_N20000` |
