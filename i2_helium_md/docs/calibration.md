# Calibration

This page covers where each number of the three thesis laws comes from: the
calibration drag ridge fixed by TDDFT, the bundle files, the guards that tie a
bundle to a run, the provenance of every model parameter and the final scores.
The equations are in [physics.md](physics.md).

The short version: **TDDFT constrains, the experiment selects.**

1. Calibration fits the drag to the TDDFT velocity trace of the 18 Å droplet. This
   fixes a one-parameter ridge of laws `F = a·v + c·v²`, not a single law.
2. The detected I⁺Heₙ size distribution and kinetic energies (Production) select
   the ridge point `c` and the birth internal energy `E₀`.
3. A differently shaped law (CC) lands comparably. Neither data set
   identifies a unique drag function.

Sources: `THESIS_FINAL_GOALS.md` G4.9–G4.12, G5 and G11 (tag thesis-final),
and `CALIBRATION_MAP.md` (tag thesis-final).

## Calibration ridge

**Method B** (trajectory matching, `i2_helium_md.extraction.trajectory_matching`)
fits `linear_quadratic` drag with `c` held fixed, jointly with the effective
droplet binding `E_bind`.

- **Objective.** The in-window RMSE of the ensemble-mean clean-atom speed
  against the smoothed TDDFT trace, plus an escape penalty.
- **Model.** Each evaluation is a full ion-stage integration from the explosion
  onset, at fixed mass, with no noise and the 3.5 Å density gate.
- **Fit data.** Only the 18 Å trace (window 4.54–14.768 ps; trace band
  2.54–3.02 Å/ps). It fixes one number, the drag near 3 Å/ps.
- **9 Å.** This trace (2.83–4.95 Å/ps) is a one-sided exit bound, not part of
  the fit. A ridge point passes when the fragment that moves least
  transversely still leaves faster than the TDDFT exit speed.

The ridge is mapped at the shell mass of the 18 Å case,
m = I⁺ + 21 He = 210.955 amu, by `scripts/common/method_b_ridge.py`
(files in `data/reference/drag/calibration_ridge/`):

- `data/reference/drag/calibration_ridge/ridge/ridge_m21.csv`: one row per ridge point `c`, with `a`, `E_bind`, the
  18 Å RMSE, the 9 Å exit margin and the pass flags, at m = 21 He and m = 19 He.
- `ridge/c*.json`: each fixed-c fit. `data/reference/drag/calibration_ridge/ridge/check_LQ.json` and
  `data/reference/drag/calibration_ridge/ridge/check_A5.json` are the m = 19 fits re-scored at m = 21.
- `exit_bound_9A/*.json`: the 9 Å exit check of each point.

Reading of `ridge_m21.csv`:

- **18 Å.** Every c from 0 to 7.224 amu/Å passes (RMSE 0.113–0.119 Å/ps), and
  `a` falls from 22.84 to 0 amu/ps along the ridge.
- **9 Å exit bound.** Every point up to c = 5 passes (margin +0.20 Å/ps at
  c = 5). The pure quadratic end, c = 7.224, fails (−0.13 Å/ps).
- **LQ** (c 1.6): RMSE 0.118 Å/ps and exit margin +0.823 Å/ps at m = 21 He. It
  passes calibration unchanged at the shell mass, so its m = 19 coefficients are kept.

### What can be regenerated

`scripts/common/method_b_ridge.py` rewrites the outputs; the rest are records
that are accepted as they are.

- **Outputs.** `MODE = "ridge_m21"` writes `ridge/c*.json`, one fixed-c fit per
  value of `C_GRID` (or per value on the command line). It refuses to overwrite
  a point file, so move the old ones aside first. `MODE = "bound_m21"` reruns
  the 9 Å runs (N = 50, into `data/runs/`) and overwrites `exit_bound_9A/<label>.json`.
- **Records.** `data/reference/drag/calibration_ridge/ridge/ridge_m21.csv` was assembled from the point and exit-bound files
  and the m = 19 ridge, which fills its `_m19` columns; `check_LQ.json` and
  `check_A5.json` are the m = 19 fits re-scored at m = 21. No script in the tree
  writes them; the m = 19 fits and their drivers are only in git tag `pre-drag-cleanup`.
- **Bundles.** The three bundles are records too. The numbers of LQ come from a
  fixed-c fit at m = 19 He, with c = 1.6 chosen; LQ_eff was placed by hand; CC
  is an earlier joint 9 Å + 18 Å fit at the 14.2 Å gate, with the cap chosen by
  hand. Their `reference_file` fields keep the trace names of their time
  ([reference_data.md](reference_data.md), "Smoothed speed traces").

### Fitting a new drag law

- **Another point of the LQ ridge.** Run
  `python scripts/common/method_b_ridge.py ridge_m21 2.2` and then
  `python scripts/common/method_b_ridge.py bound_m21 2.2` for the 9 Å check. The
  shell mass is `RIDGE_N_HE`, the gate `GATE_OVERRIDES`.
- **Another form.** The fitter knows only the fixed-c linear-quadratic variant
  (`trajectory_matching.FORM_VARIANTS`). Any form can be scored without a fit:
  `trajectory_matching.evaluate_form_objective(form, coefficients, e_bind_eV, setup)`
  returns the 18 Å objective, with `setup` built by `build_case_setup` as
  `method_b_ridge.py` builds it. Fitting a new form means a new variant in the
  fit engine, a model change that is specified first.
- **Running it.** `scripts/gen_custom_run.py` runs any law through the
  production chain (`DRAG_FORM`, `DRAG_COEFFS`; [custom_run.md](custom_run.md)).
- **Naming it.** A new bundle is a `data/reference/drag/<id>/fit_parameters.json`
  with the keys `presets.load_drag_bundle` requires, an entry in
  `presets.DRAG_BUNDLE_CATALOG` and a preset in `i2_helium_md/presets.py`.

## The three laws

All three run the same production settings:

- `post_pickup` droplets, the 3.5 Å gate and the biphasic mass model;
- Stage I to 500 ps, the partner-aware closure and `decoupled` release;
- E_avail = 2.7 eV, λ₀ = 0.9 ps⁻¹, ν = 2.42 ps⁻¹, s = 8 and f_ret = 0.1.

They differ only in the drag law, the binding, E₀ and τ:

| law | role | preset | bundle | drag | E_bind [eV] | E₀ [eV] | τ [ps] |
|---|---|---|---|---|---|---|---|
| LQ | thesis production law | `drag_LQ` | `LQ` | `linear_quadratic`, a 18.007, c 1.6 | 0.1173 | 0.3297 | 6.4 |
| LQ_eff | effective high-tail variant, not calibration-consistent | `drag_LQ_eff` | `LQ_eff` | `linear_quadratic`, a 19.8, c 1.6 | 0.0482 | 0.3389 | 6.4 |
| CC | contrast law for the identifiability argument | `drag_CC` | `CC` + cap | `capped_cubic`, b 2.515, v_c 5.40, p −1 | 0.1168 | 0.424 | 4.4 |

Sources: `THESIS_DISCUSSION.md §15 (tag thesis-final)` and the presets in
`i2_helium_md/presets.py`.

- **LQ.** A ridge point. The experiment selected c = 1.6 on the ridge,
  with E₀ placed so that the scored mean size is n̄ ≈ 3.9.
- **LQ_eff.** Keeps c = 1.6 but leaves the ridge: its shallow well, 0.0482 eV,
  fails 18 Å (RMSE 0.580 Å/ps). It is kept because it fills the large-n
  tail best.
- **CC.** The calibration law of an earlier era: a pure cubic fitted at the
  14.2 Å gate and m = 19 He, then capped. It was re-landed at the production
  settings with v_c 5.40 Å/ps, τ 4.4 ps and E₀ 0.424 eV. It fails the 9 Å
  exit bound (`THESIS_DISCUSSION.md §0`, tag thesis-final).

## Bundles and their ids

A bundle is a coefficient file under `data/reference/drag/<id>/`, loaded by
`presets.load_drag_bundle`. `presets.load_capped_cc` gives the capped CC law.

Each law has the name of the bundle it uses, but the two are not the same
thing. A *law* is a preset: the bundle plus the gate, the mass model, the
cooling and the detection. A *bundle* is only the fitted drag coefficients.
Law CC is bundle CC with the cap at v_c = 5.40 Å/ps added.

The laws were renamed on 2026-12-01 (B2 → LQ, B3 → LQ_eff, h405 → CC; the
stages Tier 0 → calibration, Tier 2 → production). Historical run directories
and documents at tags keep the old names.

| current id | file | content | historical id |
|---|---|---|---|
| `LQ` | `data/reference/drag/LQ/fit_parameters.json` | LQ: the ridge point c 1.6 | `srho3p5A18A_linear_quadratic` |
| `LQ_eff` | `data/reference/drag/LQ_eff/fit_parameters.json` | LQ_eff | — |
| `CC` | `data/reference/drag/CC/fit_parameters.json` | the uncapped pure cubic of CC (`linear_cubic` with a = 0) | `shared_pure_cubic` |

Finished runs keep the old ids in their `cfg.json` and in their directory
names, and those files are never rewritten. `config.HISTORICAL_DRAG_BUNDLE_IDS`
is the one map from the current to the historical id. `SimConfig.validate`,
the calibration run names and the cfg comparison all accept both through it, but a
new run can select only a current id.

## Guards that tie a bundle to a run

`config.drag.check_drag_config` runs at config load (`SimConfig.validate`):

- **Drag surface.** `drag_form`, `drag_coefficients`, `drag_spatial_gate` and
  `drag_gate_steepness` are set together or not at all. The form of the
  coefficients must equal `drag_form`.
- **Dissipativity.** `capped_cubic` needs b > 0, v_c > 0 and −4 ≤ p ≤ 0.
  `linear_cubic` needs a ≥ 0 and b > 0.
- **Mass pairing (§6.5).**
  - **The rule.** Coefficients extracted at constant mass are self-consistent
    only with `mass_scenario = "fixed"` and an `m_eff_amu` within 8 amu
    (2 He) of the stamp.
  - **Where it trips.** The biphasic thesis runs trip this by construction and
    run with `allow_inconsistent_mass_pairing = True`, which accepts the
    pairing silently. Without the flag the run is refused, and the message
    names the assumption below.
  - **The defence.** Every bundle keeps its stamp of 19 He (202.954 amu). LQ
    passes calibration unchanged at 21 He, which is the production n₀ at birth
    (the ridge at m = 21). From there on the defence rests on the mass-free force law, a
    stated assumption.
- **Loader provenance check.** `presets.load_drag_bundle(bundle_id,
  expected_m_eff_amu=…)` requires the bundle's stamped mass to equal the
  expected one exactly. This is a wiring identity (the same number reaching
  the run two ways), not the 8 amu physics band above, and the two
  tolerances must not be merged.
- **Binding pairing (§6.5.1).** `binding_energy_I_ion_eV` must equal the
  bundle's stamped effective binding to 10⁻⁹ eV.
- **Gate pairing (§6.5.2).** The resolved gate width must equal the width the
  bundle was extracted at. `CC` was extracted at 14.2 Å, and CC runs it at
  3.5 Å with `allow_inconsistent_gate_pairing = True`.
- **Allow flags.** Each of the three pairings is refused unless its
  `allow_*` flag is set. A set flag accepts the pairing without a warning:
  the preset or script that sets it says why, so a warning would carry no
  news.

## Parameter provenance

Only the fields that the thesis laws read are listed. The classes are as
follows:

- **Sourced:** taken from literature or ab initio.
- **Ridge:** fixed by the calibration fit at the chosen c.
- **Selected:** chosen against the production experiment.
- **Prescribed:** a stated convention.
- **Derived:** computed from other entries.
- **Inert:** set, but without effect at production.

Rows are condensed from `CALIBRATION_MAP.md` (tag thesis-final); the row number
there is given.

| quantity (field) | LQ value | class | source |
|---|---|---|---|
| ridge position c (`drag_coefficients`) | 1.6 amu/Å | Selected | experiment; row 1 |
| linear drag a | 18.007 amu/ps | Ridge | 18 Å fit at fixed c; row 2 |
| effective binding (`binding_energy_I_ion_eV`) | 0.11727 eV | Ridge | co-fitted with a; row 3 |
| gate width (`drag_gate_steepness`) | 3.5 Å | Sourced | 10–90 % width 6.3 Å vs the ⁴He droplet surface (Harms et al., PRB 58, 3341 (1998)); row 5 |
| solvation-potential width (`potential_steepness`) | 14.2 Å | Sourced | legacy MATLAB / DFT fit |
| birth internal energy E₀ (`internal_energy_partition_fraction` × `coulomb_available_eV`) | 0.3297 eV | Selected | experiment, inside the sourced band 0.2–0.5 eV; row 16 |
| Coulomb budget (`coulomb_available_eV`) | 2.70 eV | Sourced | ½ · 14.40 eV·Å / 2.666 Å; row 15 |
| pickup rate λ₀ (`pickup_rate_coefficient`) | 0.9 ps⁻¹ | Prescribed | within 0.5–1.1 ps⁻¹ of García-Alfonso et al., J. Chem. Phys. 163, 144309 (2025), Table II (Rb⁺, Cs⁺); row 7 |
| occupancy exponent p (`pickup_occupancy_exponent`) | 1 | Prescribed | Langmuir cap; row 7p |
| RRK prefactor ν (`evap_rate_prefactor_per_ps`) | 2.42 ps⁻¹ | Sourced | I⁺–He stretch, ω_e 80.6 cm⁻¹ (Buchachenko / Viehland, JCP 122 (2005), EPAPS); row 9 |
| RRK effective modes s (`evap_rrk_dof`) | 8 | Prescribed | explored at s 5–30; ≥ 20 excluded by the size distribution; row 10 |
| cooling time τ (`internal_energy_cooling_tau_ps`) | 6.4 ps | Selected | preliminary calibration (the mean-n landing scan), not re-scanned at LQ; Na⁺ band 2.6–16.5 ps; row 11 |
| retained pickup fraction f_ret (`internal_energy_retained_fraction`) | 0.1 | Prescribed | never swept; row 13 |
| first rung D₀(1) (`tabulated_ladder_rungs_eV`) | 163.7 cm⁻¹ | Sourced × taper | base 74.4 cm⁻¹ (IHe05 statistical mixture) × 2.2; rungs 2, 3 × 1.5, 1.3; rows 18, 21 |
| bulk floor D_floor | 4.97 cm⁻¹ | Sourced | bulk He chemical potential; row 23 |
| first shell n* | 21 | Sourced | row 22 |
| asymptote \|S\| (`solv_struct_asymptote_eV`) | 0.308 eV | Inert | cancels in the fixed-n cooling step; row 12 |
| detection time (`detection_time_ps`) | 8.53 × 10⁶ ps | Sourced | time of flight of the setup; row 24 |
| birth well (`binding_energy_molecule_K`) | 313.2 K | Sourced | DFT fit, 26.99 meV; row 25 |
| shell at birth (`initial_shell_model` = `density_tied`) | n₀ = 21 for every ion | Inert | the shallowest birth (≈ 20 Å) lies where the 3.5 Å density is saturated; row 27 |
| birth E_int law (`internal_energy_partition_law` = `sigma_proportional`) | E_int(0) = E₀ | Inert | Σ(n₀)/Σ(n*) = 1; row 28 |
| droplet sizes (`use_single_droplet_size` = False) | ⟨N⟩ ≈ 16.7k, R̄ ≈ 54 Å | Selected (arm) | post-pickup chain at 40 bar / 14 K; row 30 |

## Scores

The scores below are those of the pooled N = 6000 runs (members s1–s6) against
the v2 experimental references, with the `decoupled` release. They are rounded
from `data/tables/decoupled_release_scores.csv`; a test checks the
two against each other. Columns:

- `n1_solv`: the n = 1 share of n ≥ 1.
- `w1_solv`: the Wasserstein-1 distance of the n ≥ 1 size distribution to the experiment.
- `KE1_mean`: the mean kinetic energy at n = 1, in eV.
- `chi2_med`: the profiled χ² of the KE curve.
- `S` = W₁/0.571 + |ln midHot|/ln 1.15: the joint score, lower is better.
  deepKE is reported but not part of S (`battery_score.LICENSED_AXES`).

| law | n1_solv | w1_solv | KE1_mean | chi2_med | S |
|---|---|---|---|---|---|
| LQ | 0.2110 | 0.9672 | 0.6088 | 349.69 | 2.0440 |
| LQ_eff | 0.2111 | 0.7952 | 0.5898 | 365.98 | 1.8445 |
| CC | 0.1888 | 0.9355 | 0.6356 | 422.25 | 2.0297 |

The experimental values are n₁ 0.3103 and KE₁ 1.1975 eV.

- **MD gate.** It requires n₁ in 0.19–0.30 and n̄ in 3.77–4.37. LQ and LQ_eff pass;
  CC fails on n₁.
- **Ranking.** By S it is LQ_eff < CC ≈ LQ, and by χ²_med it is LQ < LQ_eff < CC.

The full observable table, per-n profile included, is
`THESIS_DISCUSSION.md §15 (tag thesis-final)`. The misfits are discussed in
[limits_and_open_questions.md](limits_and_open_questions.md).
