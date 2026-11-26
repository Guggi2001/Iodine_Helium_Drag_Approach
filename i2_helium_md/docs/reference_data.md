# Reference data

`data/reference/` holds the small, inspectable copies of every external input:

- the TDDFT trajectories that calibrate the drag;
- the experimental size distribution and kinetic energies that arbitrate
  the model;
- the VMI references of the legacy figures;
- the drag bundles.

This page indexes the folders. It does not repeat the detail of each folder's
README, so follow the last column of the table for that. The general
conventions and the known issues are in
[data/reference/README.md](../data/reference/README.md).

## Folders

| folder | content | source | units | loader | exporter | detail |
|---|---|---|---|---|---|---|
| `data/reference/TDDFT/` | HeDFT/TDDFT trajectories of I⁺ pairs in a droplet, one folder per case (`data/reference/TDDFT/9A/`, `data/reference/TDDFT/18A/`). Each folder holds `<case>_All_Data.csv` and two smoothed speed traces, `cleaned_data.csv` and `cleaned_data_long.csv`. | the HeDFT calculations of the legacy project (18 Å normalised) | Å, ps, Å/ps | `presets.tddft_reference_path`, `postprocess.hedft_loader.load_hedft_trajectory`, `load_smoothed_speed_reference` | none in this repo | [data/reference/README.md](../data/reference/README.md); figure script `data/reference/scripts/visualize_trajectory_velocity.py` |
| `data/reference/drag/` | the drag bundles `LQ` (B2), `LQ_eff` (B3), `CC` (h405) and the Tier-0 ridge `data/reference/drag/calibration_ridge/` | Method-B fits (`scripts/extraction/method_b_g412_ridge.py`); `LQ_eff` placed by hand | amu, Å, ps, eV | `presets.load_drag_bundle`, `presets.load_capped_cc` | the extraction driver | [calibration.md](calibration.md); [data/reference/README.md](../data/reference/README.md) |
| `data/reference/integrated_i_he_abundance.csv` | experimental I⁺Heₙ size distribution, n = 0–20, the Tier-2 arbiter | measurement; producer not documented (open item) | counts, % | `postprocess.abundance_loader.load_he_abundance_reference` | none | [data/reference/README.md](../data/reference/README.md) |
| `data/reference/ihe_ked/` | per-fragment kinetic energies of I⁺Heₙ (n = 0–17), reference release v2 (2026-10-23), with curves, β and the error budget | fragment scan 17.10.24, FLIR camera | eV (energy space) | `postprocess.ihe_ked.load_ihe_ked_reference`, `load_ihe_ked_curve` | `export_IHe_KED_withoutZaccess.m` in the MATLAB analysis repository | [README](../data/reference/ihe_ked/README.md), [COLUMNS.md](../data/reference/ihe_ked/COLUMNS.md) |
| `data/reference/vmi_summary/` | Abel-inverted I⁺He and I⁺ gas velocity distributions of the legacy summary | legacy VMI reduction | m/s | `postprocess.velocity_distribution.load_vmi_reference` | `data/reference/scripts/export_vmi_reference_data.m` | [README](../data/reference/vmi_summary/README.md) |
| `data/reference/paper_v2/` | radial and angular profiles and VMI images of the I⁺He paper comparison | `post_process_single_pulse_paper_IplusHe_comparison.m` | m/s, rad | `postprocess.paper_v2` loaders | `data/reference/scripts/export_paper_v2_reference_data.m`, `generate_high_snr_iplus_he_mat.m` | [README](../data/reference/paper_v2/README.md) |
| `data/reference/paper_v3/` | high-SNR I⁺He radial and angular profiles, time-scan radial | `post_process_single_pulse_paper_v3.m` | m/s, rad | `postprocess.paper_v3` loaders | `data/reference/scripts/export_paper_v3_reference_data.m` | [README](../data/reference/paper_v3/README.md) |
| `data/reference/paper_v4/` | per-measurement radial profiles | `post_process_single_pulse_paper_v4.m` | m/s | `postprocess.paper_v4` loaders | `data/reference/scripts/export_paper_v4_reference_data.m` | [README](../data/reference/paper_v4/README.md) |
| `data/reference/paper_cov/` | angular pair covariance of I⁺He and its angle profile | legacy covariance post-processing | rad | `postprocess.paper_cov.load_paper_cov_experimental_reference` | `data/reference/scripts/export_paper_cov_reference_data.m` | [README](../data/reference/paper_cov/README.md) |
| `data/reference/scripts/` | the MATLAB exporters above and three Python figure helpers (`plotting_histogram.py`, `experimental_reference_fragments.py`, `visualize_trajectory_velocity.py`), plus `imported_vmi_reference.py` | — | — | — | — | the header of each script |

## Data contracts

**HeDFT trajectory CSV** (`<case>_All_Data.csv`). The loader matches columns
by name, in any order, and refuses a file without these 16:

    Time_ps, V1_mag, V2_mag, V1_x, V1_y, V1_z, V2_x, V2_y, V2_z,
    R_distance, X1, Y1, Z1, X2, Y2, Z2

The units are ps, Å/ps and Å. Atom 1 and atom 2 are the two I⁺ fragments. Build
paths with `presets.tddft_reference_path(case, filename)`. The split 9 Å files
of the legacy project (`data_vabs2.csv`, `R1-R2.csv`) are provenance only, not
part of the loader contract.

**Velocity units.** The velocity-space reference CSVs use m/s, with the unit
in the column name (`v_mps`, `vx_mps`). The loaders convert to Å/ps (÷ 100).
The `data/reference/ihe_ked/` family is in energy space, eV.

**Before repurposing a CSV**, check whether it is VMI or HeDFT data; the
folder name says which.

## Adding a reference

When a legacy MATLAB script processes experimental data, that script is the
source of truth. Python does not reimplement opaque extraction. Instead:

1. **Export.** Adapt the MATLAB script to export a small reference: CSV
   preferred; for a 2-D VMI image, a `.mat` or `.npz` matrix with a JSON
   sidecar. Follow the existing sidecars for axis and grid conventions
   (`pcolormesh`), as `export_vmi_reference_data.m` and the `data/reference/paper_v2/` images
   do, and do not invent a new format.
2. **Store.** Save it under `data/reference/<folder>/` and keep the exporter
   under `data/reference/scripts/`.
3. **Document** the full provenance in the folder README:
   - the source script or function;
   - the measurement IDs or input files;
   - the processing steps and the calibration or scaling factors;
   - the output columns with units;
   - the toolbox requirements;
   - for simulated data: the seed, molecule count, timestep count and the
     physics that was on;
   - any known MATLAB bug and the Python correction.
4. **Load.** Add a Python loader in `i2_helium_md/postprocess/` that compares
   against the export and validates its columns (`postprocess.csv_contract`).
5. **Index.** Add a row to the table above, and add the README to `KEPT_DOCS`
   in `tests/test_docs.py`. A test fails if a README under `data/reference/`
   is not listed there.

Keep reference data small. Do not commit large checkpoints, large MAT files,
generated figures or run directories, and do not delete reference data without
the owner's approval.
