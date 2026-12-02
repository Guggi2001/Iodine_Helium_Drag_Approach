# Reference data

`data/reference/` holds the small, inspectable copies of every external input:

- the TDDFT trajectories that calibrate the drag;
- the experimental size distribution and kinetic energies that arbitrate
  the model;
- the VMI references of the legacy figures;
- the drag bundles.

This page indexes the folders. It does not repeat the detail of each folder's
README, so follow the last column of the table for that. The data contracts,
the abundance reference (which has no folder of its own) and the known issues
are below.

## Folders

| folder | content | source | units | loader | exporter | detail |
|---|---|---|---|---|---|---|
| `data/reference/TDDFT/` | HeDFT/TDDFT trajectories of I⁺ pairs in a droplet, one folder per case (`data/reference/TDDFT/9A/`, `data/reference/TDDFT/18A/`). Each folder holds `<case>_All_Data.csv`, the smoothed speed trace `<case>_smoothed_speed.csv` and a movie of the TDDFT simulation (`data/reference/TDDFT/9A/movie_I+-He-I+d=9.mp4`, `data/reference/TDDFT/18A/movie_I+-He-I+d=18.mp4`). | the HeDFT calculations of the legacy project (18 Å normalised) | Å, ps, Å/ps | `presets.tddft_reference_path`, `presets.tddft_smoothed_speed_path`, `postprocess.references.hedft_loader.load_hedft_trajectory`, `load_smoothed_speed_reference` | smoothed traces: `data/reference/scripts/export_smoothed_speed.py`; raw export: none in this repo | [Data contracts](#data-contracts) and [Smoothed speed traces](#smoothed-speed-traces) below; figure script `data/reference/scripts/visualize_trajectory_velocity.py` |
| `data/reference/drag/` | the drag bundles `LQ` (LQ), `LQ_eff` (LQ_eff), `CC` (CC) and the calibration ridge `data/reference/drag/calibration_ridge/` | Method-B fits (`scripts/common/method_b_ridge.py`); `LQ_eff` placed by hand | amu, Å, ps, eV | `presets.load_drag_bundle`, `presets.load_capped_cc` | the extraction driver | [calibration.md](calibration.md); [Drag bundle files](#drag-bundle-files) below |
| `data/reference/integrated_i_he_abundance.csv` | experimental I⁺Heₙ size distribution, n = 0–20, the production arbiter | measurement; producer not documented (open item) | normalised intensity, % | `postprocess.references.abundance_loader.load_he_abundance_reference` | none | [The abundance reference](#the-abundance-reference) below |
| `data/reference/ihe_ked/` | per-fragment kinetic energies of I⁺Heₙ (n = 0–17), reference release v2 (2026-10-23), with curves, β and the error budget | fragment scan 17.10.24, FLIR camera | eV (energy space) | `postprocess.references.ihe_ked.load_ihe_ked_reference`, `load_ihe_ked_curve` | `export_IHe_KED_withoutZaccess.m` in the MATLAB analysis repository | [README](../data/reference/ihe_ked/README.md), [COLUMNS.md](../data/reference/ihe_ked/COLUMNS.md) |
| `data/reference/vmi_summary/` | Abel-inverted I⁺He and I⁺ gas velocity distributions of the legacy summary | legacy VMI reduction | m/s | `postprocess.diagnostics.velocity_distribution.load_vmi_reference` | `data/reference/scripts/export_vmi_reference_data.m` | [README](../data/reference/vmi_summary/README.md) |
| `data/reference/paper_v2/` | radial and angular profiles and VMI images of the I⁺He paper comparison | `post_process_single_pulse_paper_IplusHe_comparison.m` | m/s, rad | `postprocess.legacy_diagnostics.paper_v2` loaders | `data/reference/scripts/export_paper_v2_reference_data.m`, `generate_high_snr_iplus_he_mat.m` | [README](../data/reference/paper_v2/README.md) |
| `data/reference/paper_v3/` | high-SNR I⁺He radial and angular profiles, time-scan radial | `post_process_single_pulse_paper_v3.m` | m/s, rad | `postprocess.legacy_diagnostics.paper_v3` loaders | `data/reference/scripts/export_paper_v3_reference_data.m` | [README](../data/reference/paper_v3/README.md) |
| `data/reference/paper_v4/` | per-measurement radial profiles | `post_process_single_pulse_paper_v4.m` | m/s | `postprocess.legacy_diagnostics.paper_v4` loaders | `data/reference/scripts/export_paper_v4_reference_data.m` | [README](../data/reference/paper_v4/README.md) |
| `data/reference/paper_cov/` | angular pair covariance of I⁺He and its angle profile | legacy covariance post-processing | rad | `postprocess.legacy_diagnostics.paper_cov.load_paper_cov_experimental_reference` | `data/reference/scripts/export_paper_cov_reference_data.m` | [README](../data/reference/paper_cov/README.md) |
| `data/reference/scripts/` | the MATLAB exporters above, the smoothed-trace exporter `export_smoothed_speed.py` and three Python figure helpers (`plotting_histogram.py`, `experimental_reference_fragments.py`, `visualize_trajectory_velocity.py`), plus `imported_vmi_reference.py` | — | — | — | — | the header of each script |

## Data contracts

**HeDFT trajectory CSV** (`<case>_All_Data.csv`). The loader matches columns
by name, in any order, and refuses a file without these 16:

    Time_ps, V1_mag, V2_mag, V1_x, V1_y, V1_z, V2_x, V2_y, V2_z,
    R_distance, X1, Y1, Z1, X2, Y2, Z2

The units are ps, Å/ps and Å. Atom 1 and atom 2 are the two I⁺ fragments. Build
paths with `presets.tddft_reference_path(case, filename)`. The split 9 Å files
of the legacy project (`data_vabs2.csv`, `R1-R2.csv`) are provenance only, not
part of the loader contract.

## Smoothed speed traces

`data/reference/TDDFT/<case>/<case>_smoothed_speed.csv` is the calibration
reference of every drag law: the speed of one iodine ion with the noise and the
1.2 ps bubble-breathing mode removed. Columns `time` [ps] and `cleaned_SG`
[Å/ps]; the 9 Å file also keeps `IMF_cleaned` [Å/ps], the trace before the
final smoothing. Load it with `load_smoothed_speed_reference`, build the path
with `presets.tddft_smoothed_speed_path(case)`.

| case | ion | window | recipe |
|---|---|---|---|
| 9A | 2 (`V2_mag`) | t ≥ 2.67 ps | CEEMDAN (80 trials, noise width 0.2, seed 0); drop the IMFs with a zero-crossing period within 1.2 ps ± 20 %; Savitzky–Golay (window 9401, order 2); smoothing spline (λ = 5) |
| 18A | 1 (`V1_mag`) | 4.54–14.768 ps | Savitzky–Golay (window 9401, order 1) |

The two cases use different ions for historical reasons; the stored
calibrations were made with exactly these traces, so they stay as they are.

`data/reference/scripts/export_smoothed_speed.py` reproduces both from
`<case>_All_Data.csv` (the 9 Å trace needs PyEMD:
`pip install -e .[reference]`). It writes to `data/reference_regenerated/` and
compares with the committed files: 18 Å is byte-identical; for 9 Å the CEEMDAN
part matches to 3e-15 Å/ps and the final smoothing spline of SciPy 1.16 differs
by at most 6e-7 Å/ps from the SciPy release that wrote the file.

Earlier names: the trace was `cleaned_data_long.csv` (before that under `data/reference/drag/<case>/velocity_smoothed/`), and each case folder also held a shorter trace, `cleaned_data.csv`, that nothing used; both are at tag thesis-final. The stored drag bundles still name the old file in `reference_file`.

**Velocity units.** The velocity-space reference CSVs use m/s, with the unit
in the column name (`v_mps`, `vx_mps`). The loaders convert to Å/ps (÷ 100).
They also accept the legacy column `v_Aps` (Å/ps) that older exports carry.
The `data/reference/ihe_ked/` family is in energy space, eV.

**Before repurposing a CSV**, check whether it is VMI or HeDFT data; the
folder name says which.

## The abundance reference

`data/reference/integrated_i_he_abundance.csv` is the measured I⁺Heₙ size
distribution, the production arbiter of the thesis. It is a single file with no
folder README, so its contract is here. It has 21 rows, n = 0–20; the
contract was verified against the file on 2026-07-03.

| column | unit | meaning |
|---|---|---|
| `n` | — | He count, integer, contiguous 0–20 |
| `label` | — | species: `I^+`, `I^+He_1`, …, `I^+He_20` |
| `massCenter_u_per_e` | u/e | mass-window centre, from the integer I mass (127 at n = 0, step 4.0026); not the 126.90 base of `complex_mass_amu` |
| `massWindowLower_u_per_e`, `massWindowUpper_u_per_e` | u/e | mass-window edges |
| `ionCounts` | — | per-species intensity, non-negative. Fractional, with a column sum of about 0.19: a normalised intensity, not raw detector counts |
| `ionPercent` | % | `ionCounts` as a percentage of the total; sums to 100 |

- **Loading.** `load_he_abundance_reference` normalises `ionPercent` by its own
  sum into `ion_fraction`, which sums to exactly 1.
- **Support.** The reference ends at n = 20, the simulation can reach n = 21
  (the first-shell cap). The size comparison fills the union support with
  zeros; it does not clip.
- **Figures.** `data/reference/scripts/plotting_histogram.py` draws
  `I+He_n_Abundance.png` and `I+He_n_Abundance_with_bare.png` under
  `data/figures/thesis_rest/`.
- **Provenance: open.** No exporter in the repo produces this file, and no
  measurement IDs are recorded. The column contract above is authoritative for
  loading; the measurement IDs, the producing script and its calibration steps
  are to be supplied by the data owner.

## Drag bundle files

Each bundle is `data/reference/drag/<id>/fit_parameters.json`. What the laws
are and how they were fitted is in [calibration.md](calibration.md); these are
the file-level details:

- `data/reference/drag/LQ/fit_summary.json` records the earlier free fit and keeps its old id.
- `LQ_eff` was placed by hand, not fitted.
- `data/reference/drag/CC/fit_parameters.json` holds the cubic b plus a `cap` block (v_c 5.40,
  p_tail −1). `load_drag_bundle("CC")` returns it uncapped; `load_capped_cc()`
  is the CC law.
- `data/reference/drag/calibration_ridge/ridge/ridge_m21.csv` also carries the m = 19 He values in
  its `_m19` columns. The ridge files are frozen.
- Everything else that once lived under `data/reference/drag/` is in git tag `pre-drag-cleanup`.

## Known issues

- **Two centres for measurement 43556.**
  `data/reference/paper_v2/iplus_he_160mw_43556_radial.csv` uses the VMI centre
  [524.5297, 380.8430], `data/reference/paper_v4/iplus_he_160mw_43556_radial.csv`
  [509.3664, 387.6409]: one raw measurement, two radial profiles. There is no
  reliable centring procedure to choose between them, so treat overlays of the
  two as approximate.
- **`paper_v3` I⁺He curves are the high-SNR co-add, not measurement 43563.**
  The files are named `iplus_he_high_snr_{radial,phi}.csv` for that reason. The
  stand-alone 43563 radial profile is
  `data/reference/paper_v4/iplus_he_300mw_43563_radial.csv`, which is not the
  co-add either.
- **`data/reference/vmi_summary/` is a different reduction pipeline.** It applies Abel
  inversion, image smoothing and a mass correction that the paper-era exports
  do not, and it averages raw measurements no paper-era export uses. Its two
  I⁺He CSVs are byte-identical: one reference, not two (see
  [its README](../data/reference/vmi_summary/README.md)).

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
4. **Load.** Add a Python loader in `i2_helium_md/postprocess/references/` that compares
   against the export and validates its columns (`postprocess.references.csv_contract`).
5. **Index.** Add a row to the table above, and add the README to `KEPT_DOCS`
   in `tests/test_docs.py`. A test fails if a README under `data/reference/`
   is not listed there.

Keep reference data small. Do not commit large checkpoints, large MAT files,
generated figures or run directories, and do not delete reference data without
the owner's approval.
