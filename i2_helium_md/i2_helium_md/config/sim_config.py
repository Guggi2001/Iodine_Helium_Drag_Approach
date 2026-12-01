"""The ``SimConfig`` dataclass: every tunable parameter of one run.

Its ``validate`` runs the config-load guards of the drag and biphasic surfaces.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

from ..physics.constants import EV, K_B, NU_EVAP_PER_PS, S_ABS_EV
from ..physics.drag import DragCoefficients
from .biphasic import (
    CoolingSpatialGate,
    DetectionCoulombClosure,
    DetectionDropletRetainedPolicy,
    EvaporationShedConvention,
    InitialShellModel,
    InternalEnergyPartitionLaw,
    LadderForm,
    SelfBoundGateRelease,
    check_biphasic_config,
    check_cooling_spatial_gate_config,
    check_detection_config,
    check_evaporation_config,
    check_initial_shell_config,
    check_internal_energy_budget_config,
    check_internal_energy_partition_config,
    check_ladder_config,
    check_solvation_cooling_config,
)
from .drag import DragForm, DragSpatialGate, MassScenario, check_drag_config


@dataclass
class SimConfig:
    """All tunable parameters for a single-pulse I2-in-He-droplet simulation.

    Defaults reproduce ``inputfiles_dft_comparison/single_pulse_N2000.m``
    combined with the constants set in ``run_simulation.m``.
    """

    # ------------------------------------------------------------------
    # Reproducibility
    # ------------------------------------------------------------------
    seed: Optional[int] = None          # None -> fresh randomness each run

    # ------------------------------------------------------------------
    # Simulation mode flags
    # ------------------------------------------------------------------
    single_pulse: bool = True
    debug: bool = False                 # was global DEBUG

    # ------------------------------------------------------------------
    # Time grid
    # ------------------------------------------------------------------
    t_max_neutral: float = 200.0        # ps  (hardcoded in neutral script)
    dt_neutral: float = 0.01            # ps

    ion_simulation_time: float = 20.0   # ps  (from ion script)
    dt_ion: float = 0.01                # ps

    # number of timesteps stored from neutral run for export
    num_neutral_export_timesteps: int = 40

    # ------------------------------------------------------------------
    # Laser / pump
    # ------------------------------------------------------------------
    lambda_pump_nm: float = 630.0       # nm
    fwhm_lambda_nm: float = 33.0        # nm
    E_diss_eV: float = 1.556            # dissociation energy of I2 X state

    # ------------------------------------------------------------------
    # Molecule ensemble
    # ------------------------------------------------------------------
    num_molecules: int = 2000
    R0_GS_angstrom: float = 9.0         # ground-state equilibrium distance
    deltaR0_angstrom: float = 0.0       # width of initial R distribution
    T_particles_K: float = 0.4          # translational temperature in droplet
    single_initial_position: bool = True    # all at droplet center
    partner_interaction: bool = True    # include I-I X potential

    # ------------------------------------------------------------------
    # Droplet parameters
    # ------------------------------------------------------------------
    use_single_droplet_size: bool = True
    single_droplet_size: int = 2000     # number of He atoms per droplet
    # Nozzle stagnation pressure (only for the size dist). The unit is bar
    # despite the field name: the legacy MATLAB `p_source = 40` is unitless,
    # and the nozzle correlation <N> = 4e5 * p^0.97 * T^-3.88 * d^2 expects
    # bar. The name stays as-is because renaming it changes cfg.json.
    p_source_mbar: float = 40.0
    T_source_K: float = 14.0            # nozzle temperature

    # droplet solvation potential
    potential_steepness: float = 14.2                # atoms
    potential_steepness_molecule: float = 14.3324    # from DFT fit
    binding_energy_I_atom_K: float = 318.43          # K -> converted below
    binding_energy_molecule_K: float = 573.3         # K -> converted below

    # Xdip: additional Gaussian dip in X ground-state potential
    Xdip_active: bool = True

    # ------------------------------------------------------------------
    # Landau / minimum velocity
    # ------------------------------------------------------------------
    v_limit_m_per_s: float = 40.0       # Landau velocity, m/s

    # ------------------------------------------------------------------
    # Hard-sphere collisions
    # ------------------------------------------------------------------
    geometric_scattering_crosssection_I: float = 30.0  # A^2, neutral I
    geometric_scattering_crosssection_Iplus: float = 2500.0  # A^2, ion I+
    scatter_mass_neutral_amu: float = 4.0              # He mass
    scatter_mass_ion_amu: float = 4.0
    sigma_dependent_on_v: bool = True   # v-dependent cross section for ions
    sigma_ion_exponent: float = -2.0    # sigma ~ v^sigma_ion_exponent

    neutral_scatter_angle_std_deg: float = 0.0
    ion_scatter_angle_std_deg: float = 0.0

    # ------------------------------------------------------------------
    # Ion-specific
    # ------------------------------------------------------------------
    binding_energy_I_ion_eV: float = 0.3
    mass_attach_probability: float = 0.09
    E_coulomb_scale: float = 1.0        # scaling factor for Coulomb potential

    # ------------------------------------------------------------------
    # Drag model (the drag config guard -- declarative + validation surface only; no
    # behavioral change. The collision path still runs until the ion-driver rewiring swaps
    # it. All ~18 fields declared now with INERT defaults; most are read by
    # the guard or the ion-driver rewiring. See CLAUDE.md "the drag config guard declared-field exception"
    # for the field -> activating-slice table.
    # ------------------------------------------------------------------
    # -- calibration-live (read by the guard now and/or the ion-driver rewiring stepper) --
    # The config defaults: no default implies a drag law. The coefficients and the four drag
    # fields (DRAG_SURFACE_FIELDS) are set together or not at all.
    drag_form: Optional[DragForm] = None                  # guard + the ion-driver rewiring build
    drag_coefficients: Optional[DragCoefficients] = None  # guard + the ion-driver rewiring gamma
    drag_spatial_gate: Optional[DragSpatialGate] = None   # erf-tied (§5.5)
    drag_gate_steepness: Optional[float] = None  # A; read under erf_independent
    mass_scenario: MassScenario = "fixed"                # inert member (guard)
    m_eff_amu: float = 202.953908         # amu; drag-law reference mass (§2.2)
    mass_initial_amu: float = 202.953908  # amu; = m_eff_amu under `fixed` (A-ii)
    allow_inconsistent_mass_pairing: bool = False        # §6.5 refuse -> accept (silent)
    allow_unvalidated_binding_pairing: bool = False      # §6.5.1 refuse -> accept (silent)
    # Bundle selector (the stamp refit): the catalog id the drag_coefficients came
    # from; resolved to a directory in presets.
    drag_bundle: Optional[str] = None
    allow_inconsistent_gate_pairing: bool = False        # §6.5.2 refuse -> accept (silent)

    # -- Coulomb energy available per ion (birth internal-energy normalisation) --
    coulomb_available_eV: float = 0.80    # eV; provenance stamp (d=9A); NO hard refuse (plan §8)

    # -- production dissociation ladder --
    # The Form-U ladder D_0(n) + its cumulative gate threshold Sigma(n). Read by
    # physics/dissociation_ladder.py (kappa, picture, selector) and by
    # check_ladder_config below (picture / selector reject + D_0(1) > D_floor).
    # All three fields are LIVE at the dissociation ladder (removed from the rule-2 exception
    # table). ladder_steepness kappa stays a Free knob (parameter-campaign calibration).
    dissociation_ladder: LadderForm = "form_u"                 # Form-U sigmoid vs tabulated fallback
    ladder_steepness: float = 1.0                              # kappa [per-unit-n]; Free (parameter-campaign fit)
    # Tabulated-ladder data path: the 1-indexed per-rung D_0
    # table [eV] (rungs[i-1] = D_0(i)) consumed only under
    # dissociation_ladder="tabulated" -- dissociation_ladder.resolve_ladder
    # builds the TabulatedLadder the three stages inject into every ladder
    # consumer. None (default) is inert. Validation (single-sourced in
    # resolve_ladder, called from check_ladder_config): 'tabulated' without a
    # table, or a table under 'form_u', is refused; floor >= N_STAR positive
    # finite entries (Sigma(n*) must be table-covered). Under 'tabulated',
    # kappa/picture are D_0/Sigma-dead (the table replaces the Form-U
    # parametrisation) but stay guard-checked and reportable. Rung tables are
    # built generator-side (rq4graded / floor1 -- no taper physics in the
    # package; the pilot runs).
    tabulated_ladder_rungs_eV: Optional[tuple[float, ...]] = None

    # -- production solvation cooling --
    # Newton cooling of E_solv.struct toward the occupancy-resolved asymptote
    # E_inf(N) = -|S(N)|, with the pair/electrostriction binding split. Read by
    # physics/solvation_cooling.py and by check_solvation_cooling_config below.
    # |S| is Sourced (defaults to the constants.py anchor, single source); tau is
    # Bounded -- the [2.6,16.5] ps R8 band is a soft prior (NOT guard-enforced),
    # default = its geometric mid (the parameter campaign sweeps tau).
    solv_struct_asymptote_eV: float = S_ABS_EV     # |S|; Sourced (MASS K2), eV-primary 0.308
    internal_energy_cooling_tau_ps: float = 6.55   # tau [ps]; Bounded, geometric-mid of [2.6,16.5]
    # Cooling spatial gate arm (see CoolingSpatialGate above). Default "none" =
    # locked ungated bath dissipation (byte-identical); "density_scaled" attenuates
    # the K2 drain by rho_He/rho_bulk. Read by biphasic_step; guard-checked below.
    cooling_spatial_gate: CoolingSpatialGate = "none"   # inert member (arm default)

    # -- production internal-energy budget --
    # S2 onset partition f_int and S1 pickup retained fraction f_ret. Both Bounded
    # [0,1] (docs/calibration.md (parameter provenance)). DECLARED-BUT-UNREAD in the internal-energy primitives (rule-2): the
    # E_int budget *module* (physics/internal_energy_budget.py) takes them as kwargs;
    # generative driver reads these config fields. Defaults stay None --
    # the committed values are parameter-campaign outputs (the f_int floor is
    # scenario-split, 0.21-0.35 @ 0.80 eV vs 0.065-0.10 @ 2.70 eV, so no single
    # default serves both budgets; f_ret is fit from the 9/18 A density contrast).
    # check_internal_energy_budget_config below bounds them to [0,1] WHEN set (the
    # soft ~0.2 f_int ceiling and the self-unbound floor are advisory, NOT enforced).
    internal_energy_partition_fraction: Optional[float] = None  # f_int; Bounded [0,1], parameter campaign
    internal_energy_retained_fraction: Optional[float] = None   # f_ret; Bounded [0,1], parameter campaign

    # -- production pickup channel --
    # The Poisson He-capture gain channel: density-only rate, Langmuir occupancy cap,
    # He captured at rest (the one stored law; the selectors were removed in P5).
    # The generative driver reads ``pickup_rate_coefficient``
    # (lambda_0, ps^-1) and ``pickup_occupancy_exponent`` (p). ``pickup_rate_coefficient``
    # defaults to 0.0 (inert -- no pickup until a scenario sets it); lambda_0 is a
    # Sourced+Bounded prior (~0.7-1.1 ps^-1, GAH25) pinned at the parameter campaign, not here.
    # ``pickup_occupancy_exponent`` p is held fixed at 1.0 (NOT p=kappa -- the A12 tie is
    # physically inverse; freed at the parameter campaign only if the size-dist first-shell edge demands
    # it). Renamed atomically from the retired mass-dynamics mass_rate_* fields (no alias);
    # mass_relaxation_tau_ps was dead (superseded by internal_energy_cooling_tau_ps).
    pickup_rate_coefficient: float = 0.0    # lambda_0 [ps^-1]; Bounded; generative-driver reader
    pickup_occupancy_exponent: float = 1.0  # p; fixed (not p=kappa); generative-driver reader

    # -- production evaporation channel --
    # The energy-gated, RRK-rate-limited He-loss channel. ``evap_rate_prefactor_per_ps``
    # (nu) defaults to the sourced/pinned NU_EVAP_PER_PS constants anchor (single source,
    # the solvation-cooling |S| precedent); Sourced, never tuned. ``evap_rrk_dof`` (s) is an OPTIONAL
    # effective-scalar override of the per-n effective_dof(n): None -> per-n mode count
    # (n=2->4, n>=3->3n-3), a set float -> a fixed s applied to the n>=2 bracket only (n=1
    # stays the direct k=nu branch), GUARDED s>=1 WHEN SET by check_evaporation_config
    # (s<1 diverges the rate). The self-bound gate threshold is the parameter-free
    # Sigma(n). Both are read by the generative driver / the evaporation module.
    evap_rate_prefactor_per_ps: float = NU_EVAP_PER_PS  # nu [ps^-1]; Sourced (=constants anchor)
    evap_rrk_dof: Optional[float] = None          # s override; None=per-n; guarded s>=1 when set
    # Shed velocity/momentum convention (OQ-J arm; see EvaporationShedConvention
    # above). "cold" = delivered momentum-conserving reset (byte-inert default);
    # "co_moving" = the physical co-moving He (shell-dressing/leg-B legs stamp it explicitly).
    evaporation_shed_convention: EvaporationShedConvention = "cold"

    # -- production initial-shell dressing (H.3b revived) --
    # "full" = delivered 21-for-all (byte-inert default); "density_tied" =
    # per-ion n_0 = round(n* * rho_hat(d_birth)) through the shared
    # erf-complement surface (see InitialShellModel above); "bare" = n_0 = 0
    # for every ion (bare-start screen; needs the E0-dressing p-law sigma_proportional law).
    # Biphasic-only (check_initial_shell_config); no preset selects either
    # non-default arm — the generators stamp it explicitly (the birth-position-law arm precedent).
    initial_shell_model: InitialShellModel = "full"

    # -- production E0-dressing p-law E_int(0)-dressing coupling (the D2 p-law) --
    # "constant" = delivered onset E_int(0) = f_int * E_avail (byte-inert
    # default, p = 0); "sigma_proportional" = onset * (Sigma(n0)/Sigma(n*))^1
    # (see InternalEnergyPartitionLaw above). Structurally inert without the initial-shell dressing arm
    # dressing (ratio 1 at n0 = n*); biphasic-only
    # (check_internal_energy_partition_config); no preset or generator selects
    # the arm -- the dressed confirmation re-run legs stamp it explicitly (shell-dressing and birth-position-law precedent).
    internal_energy_partition_law: InternalEnergyPartitionLaw = "constant"

    # -- production detection-time continuation stage (opt-in) --
    # Event-driven (Gillespie) continuation of the post-ejection evaporation
    # cascade to the detector arrival time -- an *exact solver* of the delivered
    # mechanism under the P1-P3 handover guard (docs/physics.md §5), not a
    # model choice, so the enabled flag alone selects it. The stage seeds from
    # the final column of ion.npz.
    # ``detection_time_ps`` is **Sourced calibration data with no baked-in
    # default** (8.53e6 ps = 8.53 us TOF flight time, docs/calibration.md (parameter provenance));
    # required-when-enabled. Both read by check_detection_config below and by
    # simulation/detection_stage.run_detection_stage.
    detection_stage_enabled: bool = False                # opt-in; default off = default scope
    detection_time_ps: Optional[float] = None            # Sourced (8.53e6); required-when-enabled
    # Droplet-retained (well-trapped) ions at handover (the dressed confirmation re-run leg A′, 2026-07-16):
    # "refuse" (default) = the delivered loud P1–P3 guard; "exclude" = classify
    # energetically bound violators `droplet_retained` per the V0-2 scoring
    # convention (excluded from the event loop and the IHe_n read; unbound
    # violators still refuse loudly); "exclude_all_coupled" (atlas §3.5b,
    # 2026-07-27) = also classify the still-coupled *unbound* violators
    # `droplet_retained_marginal` and exclude them, so nothing refuses.
    detection_droplet_retained_policy: DetectionDropletRetainedPolicy = "refuse"
    # Residual pair-Coulomb closure at handover (DetectionCoulombClosure above;
    # docs/physics.md §5). "none" = byte-inert default.
    detection_coulomb_closure: DetectionCoulombClosure = "none"
    # Where the self-bound gate is lifted (SelfBoundGateRelease above;
    # docs/physics.md §4). "never" = byte-inert default.
    self_bound_gate_release: SelfBoundGateRelease = "never"

    # ------------------------------------------------------------------
    # Output
    # ------------------------------------------------------------------
    output_dir: str = "results"
    data_dir: str = "data/reference"

    # ==================================================================
    # Derived quantities (do not set by hand)
    # ==================================================================
    @property
    def num_timesteps_neutral(self) -> int:
        """Number of leapfrog steps in the neutral propagation stage."""
        import math
        return math.ceil(self.t_max_neutral / self.dt_neutral)

    @property
    def v_limit_angstrom_per_ps(self) -> float:
        """Landau velocity converted to A/ps (1 A/ps = 100 m/s)."""
        return self.v_limit_m_per_s / 100.0

    @property
    def binding_energy_I_atom_eV(self) -> float:
        """binding_energy_I_atom_K converted to eV (MATLAB: 318.43 * k_B / eV)."""
        return self.binding_energy_I_atom_K * K_B / EV

    @property
    def binding_energy_molecule_meV(self) -> float:
        """binding_energy_molecule_K converted to meV (MATLAB: 573.3 * k_B / eV * 1000)."""
        return self.binding_energy_molecule_K * K_B / EV * 1000.0

    @property
    def E_min_eV(self) -> float:
        """Minimum allowed kinetic energy (Landau cutoff), eV.

        MATLAB: E_min = (127*u) * v_limit^2 / 2 / eV, with v_limit in A/ps.
        """
        from ..physics.constants import U, EV, MASS_I_AMU
        v = self.v_limit_angstrom_per_ps * 100.0          # back to m/s
        return (MASS_I_AMU * U) * v ** 2 / 2.0 / EV

    @property
    def electrostriction_binding_eV(self) -> float:
        """Full-shell electrostriction binding ``E_elec(n*)`` [eV] (derived).

        Surfaced for inspection only (solvation cooling): the non-positive collective binding
        marginal at full occupancy, ``-(|S| - Sigma(n*))``, computed from the
        configured ladder (Form-U picture/kappa, or the tabulated rung table --
        review fix 2026-07-16: under ``dissociation_ladder='tabulated'`` the
        Form-U parametrisation is Sigma-dead and must not be reported). Not a
        stored or tunable field -- it is N- and ladder-dependent, hence a
        derived property.
        """
        from ..physics.constants import N_STAR
        from ..physics.dissociation_ladder import LADDER_PICTURE, resolve_ladder
        from ..physics.solvation_cooling import e_electrostriction_eV
        return e_electrostriction_eV(
            N_STAR,
            picture=LADDER_PICTURE,
            kappa=self.ladder_steepness,
            s_abs_eV=self.solv_struct_asymptote_eV,
            ladder=resolve_ladder(
                self.dissociation_ladder, self.tabulated_ladder_rungs_eV
            ),
        )

    # ==================================================================
    # Validation
    # ==================================================================
    def validate(self) -> None:
        """Sanity checks — fail fast rather than produce garbage."""
        if self.E_min_eV > self.binding_energy_I_atom_eV:
            # matches the MATLAB warning "all neutrals will escape!"
            import warnings
            warnings.warn(
                f"E_min ({self.E_min_eV*1000:.2f} meV) > binding energy "
                f"({self.binding_energy_I_atom_eV*1000:.2f} meV): all neutrals "
                "will escape the droplet.",
                RuntimeWarning,
            )
        if self.num_molecules <= 0:
            raise ValueError("num_molecules must be positive")
        if self.dt_neutral <= 0 or self.dt_ion <= 0:
            raise ValueError("timesteps must be positive")
        check_drag_config(self)
        check_ladder_config(self)
        check_solvation_cooling_config(self)
        check_cooling_spatial_gate_config(self)
        check_internal_energy_budget_config(self)
        check_evaporation_config(self)
        check_initial_shell_config(self)
        check_internal_energy_partition_config(self)
        check_biphasic_config(self)
        check_detection_config(self)
