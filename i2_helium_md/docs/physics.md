# Physics of the model

This page gives the governing equations and conventions of `i2_helium_md` as
the code stands. Each section links the module walkthrough that has the full
derivation. Numbers quoted for the thesis laws come from
`THESIS_DISCUSSION.md §15 (tag thesis-final)`. How they were calibrated is in
[calibration.md](calibration.md).

One run has three stages:

1. **Neutral stage.** I₂ in a helium droplet, from the pump pulse until ionisation.
2. **Ion stage** (Stage I). Two I⁺ fragments separate by Coulomb repulsion
   inside the droplet and feel either hard-sphere collisions (legacy runs) or
   a continuous drag (thesis runs). In the thesis runs the I⁺Heₙ complex also
   gains and loses helium.
3. **Detection stage.** The evaporation cascade continues, event by event,
   from the end of Stage I to the detector.

## 1. Units and conventions

| quantity | unit | note |
|---|---|---|
| length | Å | |
| time | ps | |
| velocity | Å/ps | 1 Å/ps = 100 m/s |
| energy | eV | ledger terms inside the integrator in amu·Å²/ps² |
| mass | amu | kg in the neutral stage and the checkpoints (`mass_kg`) |
| force | amu·Å/ps² | |

Constants are in `i2_helium_md/physics/constants.py` (CODATA 2022 / SI 2019).
The legacy MATLAB used rounded values. The Python port keeps the exact ones on
purpose (see [physics/constants_module.md](physics/constants_module.md)).

**Array layout.** The ensemble arrays have length 2N for N molecules. Index
`i` is atom 1 of molecule `i`, and `N + i` is its partner.

**Depth.** `depth = r_atom − R_droplet`. It is negative inside the droplet and
positive outside. The droplet potential, the drag gate, the helium density and
the self-bound gate release all use this one convention.

**Friction.** `γ(v)` is a force coefficient in amu/ps, defined as
`γ(v) = |F_drag(v)| / v`. The friction force is `γ(v)·v`, with no leading mass.
The friction rate `γ/m` [1/ps] appears only in the BAOAB damping factor
`exp(−γ·dt/m)`. The drag module never takes a mass; mass enters once, at the
integrator's O-step, as a division by `m(t)`.

A fluctuation term would have the amplitude `√(2·γ·k_B·T_eff)` (FDT, with γ in
amu/ps). The thesis model has **no noise**. What a noise model would need is
in [limits_and_open_questions.md](limits_and_open_questions.md).

Dimensional check of the convention:

- `[γ·v] = amu/ps · Å/ps = amu·Å/ps²`, which is a force.
- `[γ·dt/m] = amu/ps · ps / amu = 1`.
- `[2γ k_B T] = amu/ps · eV`, which equals `(amu·Å/ps)² / ps`, a momentum diffusion rate.

## 2. Neutral stage

Detail: [physics/physics_background.md](physics/physics_background.md),
[How the potentials work.md](physics/How%20the%20potentials%20work.md),
[physics/leapfrog_module.md](physics/leapfrog_module.md),
[physics/collisions_module.md](physics/collisions_module.md),
[simulation/neutral_module.md](simulation/neutral_module.md).

**Droplet solvation potential** (`physics.potentials.droplet_potential`), per atom:

    V_drop(depth) = ½ · (erf(depth / s) + 1) · E_b              [eV]
    dV/d(depth)   = E_b / (s·√π) · exp(−(depth / s)²)            [eV/Å]

`s = potential_steepness` = 14.2 Å. `E_b` is `binding_energy_I_atom_K` (318.43 K)
for neutral iodine and `binding_energy_I_ion_eV` for I⁺. The well is about 0 deep
inside the droplet and `E_b` outside. The force is analytic.

**I–I interaction** (`physics.potentials.morse_X`), the X ground state of I₂:

    U_X(r) = D_e · (1 − exp(−a·(r − R_e)))²  −  0.9 · exp(−(r − 9)² / (2·0.3²))   [eV]

`D_e` = 1.556 eV and `R_e` = 2.666 Å. The second term is the Xdip, a unit-height
Gaussian at 9 Å, switched on by `Xdip_active`. The pair force uses a forward
difference with h = 10⁻⁴ Å, as in the MATLAB.

**Integrator.** Velocity-Verlet (`physics.leapfrog.velocity_verlet_step`), with
dt = `dt_neutral` = 0.01 ps up to `t_max_neutral` = 200 ps.

**Hard-sphere collisions** (`physics.collisions`, MATLAB mode 3). Per atom and step:

    p_scatter = d_prev · σ · ρ_droplet        (dimensionless: Å · Å² · Å⁻³)
    collide  ⇔  u < p_scatter  ∧  depth < 0  ∧  E_kin ≥ E_min

`d_prev` is the path length of the previous step, `σ` =
`geometric_scattering_crosssection_I` (30 Å²) and `ρ_droplet` = 0.8 × 0.0219 Å⁻³.
A collision draws a hard-sphere impact parameter. The atom keeps the energy
fraction `(1 + 2ρ cosθ + ρ²)/(1 + ρ)²`, with `ρ = m_atom/m_He` and θ the
centre-of-mass scattering angle.

**Landau velocity.** `v_limit_m_per_s` has one meaning: the cutoff of the
collision sampler, `E_min = ½ · m_I · v_limit²`. Slower atoms do not collide.
It acts in the neutral stage of every run and in the ion stage of the legacy
hard-sphere runs. The thesis runs store 58 m/s, against a default of 40 m/s.
At production kinematics this changes no array: neutral.npz and ion.npz were
sha256-identical (`drag_migration_log_tier2.md`, S5L-P2, tag thesis-final).

**Samplers** ([sampling/radial_positions_module.md](sampling/radial_positions_module.md),
[sampling/droplet_sizes_module.md](sampling/droplet_sizes_module.md),
[sampling/orientations_module.md](sampling/orientations_module.md)):

- **Birth positions.** With `single_initial_position = False`, each molecule's
  radius is drawn from the thermal (Boltzmann) law
  `p(r) ∝ r² · exp(−V_drop(r − R)/(k_B T))` at `T_particles_K` = 0.4 K, by
  rejection sampling.
- **Droplet sizes.** With `use_single_droplet_size = False`, each size is drawn
  from the log-normal source distribution and then passed through I₂ pickup and
  evaporation (the legacy post-pickup chain).
- **Orientation.** The molecular axis is isotropic.

## 3. Ion stage

Detail: [simulation/ion_module.md](simulation/ion_module.md),
[simulation/ion_propagation_step_module.md](simulation/ion_propagation_step_module.md),
[simulation/ion_initial_state_module.md](simulation/ion_initial_state_module.md),
[physics/drag_module.md](physics/drag_module.md), [physics/baoab.md](physics/baoab.md),
[physics/interactions_module.md](physics/interactions_module.md).

**Coulomb explosion** (`physics.interactions.ion_interaction_potential`):

    U_C(r) = E_coulomb_scale · 14.39964548 / r       [eV; r in Å; 14.39964548 eV·Å = e²/(4πε₀)]

Both fragments are I⁺; there is no ionic Morse term. The droplet well uses the
ion binding `E_b = binding_energy_I_ion_eV`. For the thesis laws this is the
effective binding stamped in the drag bundle: 0.1173 eV (B2), 0.0482 eV (B3)
and 0.1168 eV (h405).

**Drag** (`physics.drag`, mass-free). With the gate `g(depth)`:

    linear_quadratic  F = g · (a·v + c·v²)          γ = g · (a + c·v)
    capped_cubic      F = g · b·v³                   (v ≤ v_c)
                      F = g · b·v_c²·v·(v/v_c)^p      (v > v_c)
    linear_cubic      F = g · (a·v + b·v³)

Dimensions, with F in amu·Å/ps² and v in Å/ps:

- `[a] = amu/ps`.
- `[c] = amu/Å`, so `[c·v²] = amu·Å/ps²`.
- `[b] = amu·ps/Å²`, so `[b·v³] = amu·Å/ps²`.
- `[b·v_c²] = amu/ps`, and the tail factor `(v/v_c)^p` is dimensionless.
- `capped_cubic` is continuous at `v_c`. With p = −1 the tail force is constant.

| law | form | coefficients |
|---|---|---|
| B2 | `linear_quadratic` | a 18.007 amu/ps, c 1.6 amu/Å |
| B3 | `linear_quadratic` | a 19.8, c 1.6 |
| h405 | `capped_cubic` | b 2.515 amu·ps/Å², v_c 5.40 Å/ps, p −1 |

`linear_cubic` is the uncapped form stored in the `CC` bundle. The bundle loader
`presets.load_capped_cc` caps it for h405, and the legacy presets and the
hard-sphere cfgs store it without effect.

**Density gate** (`physics.drag.spatial_gate`, shared with the helium density
through `physics/_gates.py`; see [physics/helium_density_module.md](physics/helium_density_module.md)):

    g(depth) = ½ · (1 − erf(depth / s_g))      (dimensionless, in [0, 1])

The same function with the same width is the helium density
`ρ̂ = ρ_He/ρ_bulk` that gates pickup and cooling (§4). The thesis laws use `drag_spatial_gate = "erf_independent"` with
`s_g = drag_gate_steepness` = 3.5 Å. The values `density_proportional` and
`erf_tied` take `s_g = potential_steepness` (14.2 Å). `sharp` is declared but
refused, because it has no continuous form.

**Integrator.** BAOAB (`physics.baoab.make_ion_baoab_step`), with
dt = `dt_ion` = 0.01 ps:

    B  v ← v + (dt/2)·a_cons(x)
    A  x ← x + (dt/2)·v
    O  v ← exp(−γ(v_in, depth)·dt/m) · v
    A  x ← x + (dt/2)·v
    B  v ← v + (dt/2)·a_cons(x)

`a_cons` is Coulomb plus droplet. In the O-step, γ is frozen at the O-step input
velocity and evaluated at the current depth. The dissipated kinetic energy is
booked to `E_dissip` exactly for that frozen γ. Without drag (the hard-sphere
runs) the ion stage is velocity-Verlet plus mode-3 collisions with
`geometric_scattering_crosssection_Iplus · v^sigma_ion_exponent` and He
attachment at `mass_attach_probability` per collision.

**Mass model.** `mass_scenario = "fixed"` keeps `m = m_eff_amu`
(202.954 amu = I⁺ + 19 He, the stamp of the drag bundles); Tier 0 and the
hard-sphere runs use it. `"biphasic"` is the thesis mass model of §4.

## 4. Mass model (biphasic)

Detail, one walkthrough per channel:
[physics/dissociation_ladder_module.md](physics/dissociation_ladder_module.md) (D₀, Σ),
[physics/pickup_module.md](physics/pickup_module.md),
[physics/evaporation_module.md](physics/evaporation_module.md),
[physics/solvation_cooling_module.md](physics/solvation_cooling_module.md),
[physics/internal_energy_budget_module.md](physics/internal_energy_budget_module.md),
[physics/mass_jump_module.md](physics/mass_jump_module.md),
[physics/shell_schedule_module.md](physics/shell_schedule_module.md) (m(n)) and
[physics/helium_density_module.md](physics/helium_density_module.md) (ρ̂).
[physics/drag_module.md](physics/drag_module.md) has the mass contract of the drag.

The tracked object is the complex I⁺Heₙ with mass `m(n) = m_I⁺ + n·m_He`
(`physics.shell_schedule.complex_mass_amu`; `m_I⁺` = 126.90 amu,
`m_He` = 4.0026 amu) and an internal energy `E_int` [eV].

**Birth.**

- **Shell.** Under `initial_shell_model = "density_tied"`, each ion starts with
  `n₀ = round(n*·ρ_He/ρ_bulk(depth_birth))`, where n* = 21 is the full first shell.
- **Internal energy.** Under `internal_energy_partition_law = "sigma_proportional"`:

      E_int(0) = E₀ · Σ(n₀)/Σ(n*),    E₀ = f_int · E_avail

  For B2, E_avail = `coulomb_available_eV` = 2.7 eV and E₀ = 0.3297 eV.

**Dissociation ladder.** `D₀(n)` is the cost of removing the n-th He. Its
cumulative sum `Σ(n) = Σᵢ₌₁ⁿ D₀(i)` is the self-bound threshold. The thesis
ladder is `tabulated`: the Form-U ladder with rungs 1–3 multiplied by
(2.2, 1.5, 1.3) (`physics.dissociation_ladder.rq4graded_rungs_eV`). Form U:

    D₀(n) = D_floor + (D₀(1) − D_floor) · (1 − σ(n)) / (1 − σ(1))
    σ(n)  = 1 / (1 + exp(−κ·(n − n* − ½)))

with `D₀(1)` = 74.4 cm⁻¹ and `D_floor` = 4.97 cm⁻¹.

**Channels per step and per ion**, applied before the BAOAB step in a fixed
draw order (`simulation.ion_propagation_step.biphasic_step_fired`):

1. **Newton cooling.** `E_int ← E_int · exp(−dt·ρ̂/τ)`, with ρ̂ the local
   `ρ_He/ρ_bulk` (`cooling_spatial_gate = "density_scaled"`) and τ = 6.4 ps
   for B2. The drained energy goes to `E_dissip`.
   Dimensions: `[dt/τ] = 1`.
2. **Evaporation** (energy-gated RRK):

       k(E_int, n) = ν · (1 − D₀(n)/E_int)^(s−1)    for D₀(n) < E_int < Σ(n),  n ≥ 2
       P_shed      = 1 − exp(−k·dt)

   ν = 2.42 ps⁻¹ and s = `evap_rrk_dof` = 8. At n = 1, `k = ν` whenever
   `E_int > D₀(1)`. A shed sets `n → n−1` and `E_int → E_int − D₀(n)`. Under
   `evaporation_shed_convention = "co_moving"` the velocity stays unchanged and
   the leaving He carries `½·m_He·v²` into `E_mass_transfer`.
   Dimensions: `[k] = ps⁻¹` and `[k·dt] = 1`.
3. **Pickup** (Poisson):

       λ = λ₀ · ρ̂ · (1 − n/n*)₊^p
       P = 1 − exp(−λ·dt)

   λ₀ = `pickup_rate_coefficient` = 0.9 ps⁻¹ and p = 1. A capture of a He at
   rest gives `v⁺ = m·v⁻/(m + m_He)`. A fraction `f_ret` = 0.1 of `D₀(n+1)`
   heats `E_int`; the rest goes to the bath (`E_dissip`). The reduced-mass
   kinetic-energy defect goes to `E_mass_transfer`.

The driver then rebuilds the BAOAB step at the new mass `m⁺` (the
variable-mass integrator: the O-step uses `m(t)` after the jump).

**Self-bound gate.** For n ≥ 2, shedding is suppressed while `E_int > Σ(n)`:
the complex is then net unbound, and the droplet holds it together.

- `self_bound_gate_release = "decoupled"` (the thesis runs) lifts the gate
  wherever `depth > 0`, in Stage I and in the detection stage. Outside the
  droplet an unbound complex then boils off to bare I⁺.
- `"never"` keeps the gate everywhere, and such a complex stays `suppressed`.

**Invariant.** Per ion, the five-term sum

    E_kin + E_pot + E_dissip + E_mass_transfer + E_int

is conserved to integrator accuracy. The binding fold `−Σ(n)` is part of
`E_pot`, so the `±D₀` bookings of a shed or a pickup cancel.

## 5. Detection stage

Detail: [simulation/detection_stage_module.md](simulation/detection_stage_module.md), and
[physics/coulomb_closure_module.md](physics/coulomb_closure_module.md) for the
closure.

- **Stage I** (BAOAB plus the biphasic channels) runs to the handover at
  `t_h` = 500 ps (`simulation.battery.T_HANDOVER_PS`).
- **Event loop.** From the handover the detection stage
  (`simulation.detection_stage.run_detection_stage`) continues the evaporation
  cascade to `detection_time_ps` = 8.53 × 10⁶ ps (8.53 µs time of flight).
  It is an exact Gillespie solver of the same rate `k(E_int, n)`: waiting
  times `Δt = −ln(u)/k`, one shed per event, no timestep.
- **Validity.** It holds when pickup, drag and cooling are dead along the rest
  of the flight. A guard checks this per ion from its position.
- **Coulomb closure.** Under `detection_coulomb_closure = "partner_aware"`,
  each free fragment first gets the exact asymptotic velocity of the residual
  pair Coulomb energy (`physics.coulomb_closure`). With both fragments free this
  is the two-body Kepler hyperbola; with the partner retained it is the
  fixed-centre limit.
- **Retained classes.** Ions still in the droplet at handover are classified
  and not scored:
  - `droplet_retained`: conservatively bound, so it cannot escape (physics);
  - `droplet_retained_marginal`: energetically free but still helium-coupled
    (a modelling exclusion).

  `detection_droplet_retained_policy = "exclude_all_coupled"` (thesis) excludes
  both classes. `"exclude"` excludes only the bound one, and `"refuse"` raises.

Each run writes `detection.npz`, and the Stage-I shed and pickup events go to
`stage1_events.npz` ([simulation/stage1_events_module.md](simulation/stage1_events_module.md)).
The battery driver that runs the three stages per member and pools the members
is described in [simulation/battery_module.md](simulation/battery_module.md).

## 6. Model options

The thesis value of every surviving enum field is the one the presets
`drag_production_B2`, `drag_effective_B3` and `drag_contrast_h405` set. The
`SimConfig` defaults are the inert values (see [config_and_presets.md](config_and_presets.md)); a config with the defaults does no
drag and no mass dynamics.

| field | thesis value | other implemented values |
|---|---|---|
| `drag_form` | `linear_quadratic` (B2, B3), `capped_cubic` (h405) | `linear_cubic`, the uncapped `CC` law that legacy cfgs store |
| `drag_spatial_gate` | `erf_independent` (3.5 Å) | `density_proportional`, `erf_tied` (both 14.2 Å); `sharp` is refused |
| `mass_scenario` | `biphasic` | `fixed` (Tier 0, hard-sphere runs) |
| `dissociation_ladder` | `tabulated` | `form_u` |
| `cooling_spatial_gate` | `density_scaled` | `none` |
| `evaporation_shed_convention` | `co_moving` | `cold` (momentum-conserving reset, He left at rest) |
| `initial_shell_model` | `density_tied` | `full` (n₀ = 21), `bare` (n₀ = 0) |
| `internal_energy_partition_law` | `sigma_proportional` | `constant` |
| `detection_droplet_retained_policy` | `exclude_all_coupled` | `exclude`, `refuse` |
| `detection_coulomb_closure` | `partner_aware` | `none` |
| `self_bound_gate_release` | `decoupled` | `never`, the quoted variant |

The `never` variant is the one second value the thesis quotes. Against the
`never` rows, the release set the suppressed share to 0 and moved every other
observable by at most 0.003 (`THESIS_DISCUSSION.md §15.3`, tag thesis-final).
The other values are implemented and tested alternatives that no thesis number
depends on.

### Removed options

Handover P5 removed these option families. A stored `cfg.json` that holds one
of their fields loads only at the inert value (`config.migration.RETIRED_FIELDS`
and `RETIRED_VALUES`). The code is in tag `thesis-final`.

- **Depth-graded exit strip**: `exit_strip_mode` and its five parameters.
- **CE channel mixture**: `ce_channel_mode` and its six parameters.
- **Drag–shell state coupling**: `drag_state_coupling` and its two parameters.
- **E2 relaxation stage**: `relaxation_stage_enabled`, `relaxation_time_ps`,
  `relaxation_dt_ps`, `relaxation_forces`, `relaxation_dissipation`. Production
  skipped it from 2026-09-30.
- **Tier-3 noise stubs**, never built: `noise_form`, `noise_calibration`,
  `noise_geometry`, `noise_low_v_behavior`. Also the histogram-metric selector
  `validation_histogram_metric`.
- **Gate-onset override**: `gate_onset_override_eV`, `allow_gate_onset_override`.
- **Tier-1a anchored shell schedule**: `mass_scenario` value `anchored_discrete`,
  and `t_star_ps`, `anchor_mode`, `anchor_n_final`.
- **Unused drag forms**: `power_law`, `pure_linear`, `capped_linear_quadratic`,
  `threshold`. Also the low-velocity floor `drag_low_v_floor`.
- **MATLAB scope flags** no thesis run set: `effusive_dynamics`,
  `single_charge_ionization_allowed`, `additional_droplet_charges`,
  `highly_charged_iodine`, `custom_DFT_start`. Also collision modes 1 and 2
  (`hard_sphere_collision_mode`, `scattering_probability`).
- **Sampler selectors** with one stored value: `birth_position_law`,
  `initial_position_margin_angstrom`, `droplet_size_prior`,
  `droplet_prior_mean_N`, `droplet_prior_delta`, `droplet_size_sampler_mode`.
- **Ladder, density and pickup selectors** with one stored value:
  `ladder_electronic_picture`, `helium_density_profile`, `pickup_rate_form`,
  `pickup_occupancy_cap`, `he_capture_velocity`.

## 7. Known MATLAB bugs not reproduced

The Python port fixes these t = 0 bookkeeping bugs of the legacy MATLAB.
Tests guard each fix (principle 10 of `CLAUDE.md`):

- neutral stage: `E_pot` at t = 0 omitted the partner Morse term;
- ion stage: `E_kin` at t = 0 used `m·(vx² + vy²)²/2`, which is squared and omits `vz`;
- ion stage: `E_pot` at t = 0 used the 2-D radius, omitting `z`;
- ion stage: `E_pot` at t = 0 omitted the partner Coulomb term.

The collision sampler keeps one MATLAB quirk on purpose: the azimuth is drawn
as `cos β = uniform(−1, 1)`. A test shows that the scattered directions are
still isotropic (see [physics/collisions_module.md](physics/collisions_module.md)).
