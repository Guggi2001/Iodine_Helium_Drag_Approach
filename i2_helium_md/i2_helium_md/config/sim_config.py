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
    # No default implies a drag law. The coefficients and the four drag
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

    # -- Coulomb energy available per ion (birth internal energy) --
    coulomb_available_eV: float = 0.80    # E_avail [eV]; E_0 = f_int * E_avail; thesis 2.7

    # -- production dissociation ladder --
    # The ladder D_0(n) and its cumulative sum Sigma(n) (docs/physics.md §4);
    # checked by check_ladder_config.
    dissociation_ladder: LadderForm = "form_u"                 # "form_u" | "tabulated" (thesis)
    ladder_steepness: float = 1.0                              # kappa of the Form-U sigmoid [per He]
    # Rung table [eV], rungs[i-1] = D_0(i), used only under
    # dissociation_ladder="tabulated" and refused otherwise; at least n* = 21
    # positive rungs. The thesis table is ``rq4graded_rungs_eV`` (presets).
    tabulated_ladder_rungs_eV: Optional[tuple[float, ...]] = None

    # -- production solvation cooling --
    # Newton cooling of the ion's internal energy into the helium, time constant tau
    # (physics/solvation_cooling.py, docs/physics.md §4). |S| is the solvation energy
    # of the full first shell; the cooling asymptote is -|S| * Sigma(N)/Sigma(n*).
    # Both must be > 0 (check_solvation_cooling_config).
    solv_struct_asymptote_eV: float = S_ABS_EV     # |S| [eV]; sourced, 0.308
    internal_energy_cooling_tau_ps: float = 6.55   # tau [ps]; thesis LQ and LQ_eff 6.4, CC 4.4
    # Where cooling acts (CoolingSpatialGate above): "density_scaled" (thesis) or
    # "none" (default).
    cooling_spatial_gate: CoolingSpatialGate = "none"

    # -- production internal-energy budget --
    # f_int: the share of E_avail the ion gets at birth (E_0 = f_int * E_avail).
    # f_ret: the share of the binding D_0(n+1) of a picked-up He that stays in E_int;
    # the rest goes to the bath. Both in [0, 1] when set
    # (check_internal_energy_budget_config); None (default) = not set. The presets
    # set the thesis values (f_int = E_0 / 2.7 eV, f_ret = 0.1).
    internal_energy_partition_fraction: Optional[float] = None  # f_int
    internal_energy_retained_fraction: Optional[float] = None   # f_ret

    # -- production pickup channel --
    # Poisson capture of He (docs/physics.md §4):
    # lambda = lambda_0 * rho_He/rho_bulk * (1 - n/n*)^p. lambda_0 = 0 (default) means
    # no pickup; the thesis uses 0.9 per ps. p stays at 1.
    pickup_rate_coefficient: float = 0.0    # lambda_0 [1/ps]
    pickup_occupancy_exponent: float = 1.0  # p

    # -- production evaporation channel --
    # Energy-gated RRK shedding of one He (docs/physics.md §4):
    # k = nu * (1 - D_0(n)/E_int)^(s-1), and k = nu at n = 1. nu is the sourced
    # constant. s is the effective number of modes: None (default) = per n
    # (n = 2 -> 4, n >= 3 -> 3n-3); a number = that s for every n >= 2 (thesis 8),
    # which must be >= 1 (check_evaporation_config).
    evap_rate_prefactor_per_ps: float = NU_EVAP_PER_PS  # nu [1/ps]; sourced
    evap_rrk_dof: Optional[float] = None          # s; None = per-n mode count
    # Velocity of a shed (EvaporationShedConvention above): "co_moving" (thesis) or
    # "cold" (default).
    evaporation_shed_convention: EvaporationShedConvention = "cold"

    # -- production initial shell --
    # He shell at birth (InitialShellModel above): "density_tied" (thesis), "full"
    # (default, 21 for every ion) or "bare". Biphasic only.
    initial_shell_model: InitialShellModel = "full"

    # -- birth internal energy against the shell --
    # (InternalEnergyPartitionLaw above): "sigma_proportional" (thesis),
    # E_int(0) = E_0 * Sigma(n_0)/Sigma(n*), or "constant" (default), E_int(0) = E_0.
    # Biphasic only.
    internal_energy_partition_law: InternalEnergyPartitionLaw = "constant"

    # -- production detection stage (opt-in) --
    # Continues the evaporation cascade after the ion stage up to the detector,
    # event by event (Gillespie). It solves the same mechanism, so the flag alone
    # switches it on (docs/physics.md §5); it starts from the last column of
    # ion.npz. detection_time_ps has no default and is required when enabled; the
    # thesis uses 8.53e6 ps (8.53 us time of flight). Checked by check_detection_config.
    detection_stage_enabled: bool = False                # off by default
    detection_time_ps: Optional[float] = None            # [ps]; required when enabled
    # Ions the droplet still holds at the handover (DetectionDropletRetainedPolicy
    # above): "exclude_all_coupled" (thesis), "exclude" or "refuse" (default).
    detection_droplet_retained_policy: DetectionDropletRetainedPolicy = "refuse"
    # Fragment Coulomb repulsion left at the handover (DetectionCoulombClosure
    # above): "partner_aware" (thesis) or "none" (default).
    detection_coulomb_closure: DetectionCoulombClosure = "none"
    # Where the self-bound gate is lifted (SelfBoundGateRelease above): "decoupled"
    # (thesis) or "never" (default).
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
