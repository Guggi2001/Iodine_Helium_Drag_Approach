"""Biphasic (Production) surface of the simulation configuration.

The enums and config-load guards of the generative mass mechanism and the
detection stage: dissociation ladder, solvation cooling and its spatial gate,
internal-energy budget and partition law, evaporation, initial-shell dressing,
the biphasic pairing guard, the detection stage and the self-bound gate release.
"""

from __future__ import annotations

import warnings
from typing import TYPE_CHECKING, Literal

from ._validation import _reject_unknown_enum, _require_pairing

if TYPE_CHECKING:
    from .sim_config import SimConfig


# Production drag-port cooling spatial gate. Selects whether the K2 Newton-cooling drain
# (``physics.solvation_cooling.newton_cool_step``) is attenuated by the local He
# density: ``none`` (default) is the locked ungated bath dissipation (``-E_int/tau``
# everywhere, byte-identical to the pre-arm code); ``density_scaled`` scales the drain
# by ``rho_He/rho_bulk`` from the SAME erf-complement surface drag+pickup share
# (``tau_eff = tau/rho_ratio``), so cooling switches off once the complex is ejected
# into vacuum (no droplet bath to radiate into). A first-class interchangeable model
# arm (docs/physics.md §6); reuses ``drag_gate_steepness(cfg)`` -- no new
# steepness knob. A residual out-of-bubble floor ``rho_min`` is a deferred OQ.
CoolingSpatialGate = Literal["none", "density_scaled"]

# Dissociation ladder. ``LadderForm`` selects the Form-U
# sigmoid vs the tabulated fallback; the electronic picture is fixed
# (``physics.dissociation_ladder.LADDER_PICTURE``).
LadderForm = Literal["form_u", "tabulated"]

# The dressed confirmation re-run leg A′: what the detection stage does with an ion
# that is energetically bound in the droplet well at handover (the V0-2
# droplet-retained class). ``refuse`` keeps the delivered loud guard;
# ``exclude`` classifies bound ions as ``droplet_retained`` and excludes
# them from the free-flight event loop (they can never decouple).
#
# ``exclude_all_coupled`` (atlas plan §3.5b, 2026-07-27) additionally counts —
# rather than integrates — the *marginal* class: ions that are energetically
# able to escape but are still helium-coupled at handover. They are classified
# ``droplet_retained_marginal`` and excluded, instead of raising. The two
# classes stay decomposed on purpose: ``droplet_retained`` is **physics** (an
# exact conservative verdict — the ion cannot escape at any relaxation length),
# while ``droplet_retained_marginal`` is a **modelling** exclusion conditional
# on the drag law and the window length. Merging them would make the retained
# fraction unreadable. Needed by the Axis A geometry cells at R >= 49 A, where
# cubic drag over a 25-50 A path leaves a third to a half of the ions
# undecided inside the droplet; see the plan section for the standing caveat
# that the marginal fraction is conditional on a law extrapolated ~3x beyond
# its 9/18 A calibration band.
DetectionDropletRetainedPolicy = Literal[
    "refuse", "exclude", "exclude_all_coupled"
]

# Detector-stage fix (docs/physics.md §5, 2026-09-30):
# the residual pair Coulomb at the detection-stage handover. ``none`` (byte-
# inert default) carries the handover velocities verbatim -- the E2-era
# behaviour, where an 8 ns E2 had already spent almost all of it.
# ``partner_aware`` maps every free (non-retained) ion to its exact Coulomb
# asymptote before the event loop: both fragments free -> two-body repulsive
# Kepler asymptote (momentum-fixed split, magnitude and direction); partner
# retained -> fixed-centre limit (the droplet absorbs the partner's recoil);
# both retained -> nothing. Required when the handover is early (Stage I to
# ~0.5 ns, E2 skipped). Valid only under the ``co_moving`` shed convention.
DetectionCoulombClosure = Literal["none", "partner_aware"]

# docs/physics.md §4 (RQ3, user 2026-10-26): where the self-bound gate
# (shedding suppressed while E_int >= Sigma(n)) stops acting. The gate is
# argued from droplet confinement, which ends once the complex is outside.
# ``never`` (byte-inert default): the gate acts everywhere; an ion ejected net
# self-unbound rides to the detector intact (state ``suppressed``).
# ``decoupled``: lifted wherever the ion is outside the nominal droplet
# surface (depth > 0, memoryless, every step) -- in Stage I and the
# detection stage alike. epsilon = 0, so a lifted cascade runs to bare I+.
SelfBoundGateRelease = Literal["never", "decoupled"]

# OQ-J adjudication (2026-07-17; TIER2_STAIRCASE_PROBE_PLAN.md §I.11.2 item 1 (tag thesis-final), findings §4n/I59):
# the velocity/momentum convention of the generative evaporation channel.
# ``cold`` (byte-inert default) leaves the shed He at rest in the LAB frame —
# the complex keeps its full momentum, ``v -> m/(m - m_He)*v``, and the ledger
# books the (negative) reduced-mass KE injection; the delivered behaviour,
# retained as the diagnostic bound arm (a directed backward kick, exact only
# for a complex at rest — the [Nat23] regime). ``co_moving`` is the physical
# zeroth order for thermal evaporation from a moving complex: the He leaves
# co-moving, the velocity is unchanged, and the ledger books the (positive)
# ``+0.5*m_He*|v|^2`` the He carries away (Anchored-schedule's continuous-velocity
# path). Read by evaporation_step(_components) via biphasic_step (ion
# stage) and by the detection-stage event loop — one field, two stages.
# RQ10 (co-moving + thermal recoil ε, coupled to RQ2) stays open.
EvaporationShedConvention = Literal["cold", "co_moving"]

# The initial-shell dressing arm (revives H.3b): the t = 0 shell-dressing law of
# the biphasic seed. ``full`` (byte-inert default) keeps the delivered
# 21-for-all convention — every ion born with the complete n* = 21 first
# shell. ``density_tied`` dresses each ion by the local He availability at
# its birth position, ``n_0i = round(n* * rho_He/rho_bulk(d_birth,i))``,
# through the SAME erf-complement surface the drag/pickup/cooling gates share
# (``helium_density.rho_he_ratio`` at ``drag_gate_steepness(cfg)``) — zero
# new free parameters. Read by the biphasic column-0 seed only (per-ion
# ``n_shell(0)`` / mass / ``e_bind_pair`` E_pot fold; the E_int(0) onset is
# NOT coupled here — that is the E0-dressing p-law); biphasic-only by guard
# (check_initial_shell_config). A first-order occupancy statement, not
# shell-restructuring dynamics — under-dressed ions may re-fill via the live
# pickup channel (a reported twin-divergence candidate, boundary of the initial-shell dressing arm).
# ``bare`` (THESIS_FINAL_GOALS.md G8 (tag thesis-final), the bare-start screen): n_0 = 0 for every
# ion -- born with no shell, dressed only by the live pickup channel. Requires
# the E0-dressing p-law ``sigma_proportional`` law, which then gives E_int(0) = 0 (no shell,
# no reservoir); the guard refuses ``constant`` so the onset cannot silently
# stay on a bare ion.
InitialShellModel = Literal["full", "density_tied", "bare"]

# The E0-dressing p-law (the D2 p-law): how the S2 Coulomb onset E_int(0)
# couples to initial-shell dressing. ``constant`` (byte-inert default,
# p = 0) keeps the delivered per-ion onset E_int(0) = f_int * E_avail (no
# coupling). ``sigma_proportional`` (p = 1) scales the onset by the
# ladder-resolved ratio (Sigma(n0)/Sigma(n*))^1, so under-dressed births
# (n0 < n*) get less onset (the §4j direction — p = 0 over-suppresses). The
# factor is supplied by ``internal_energy_budget.sigma_partition_factor``;
# structurally inert at n0 = n* (ratio 1) regardless of law, and read by the
# biphasic column-0 seed only (the E_int(0) onset). Biphasic-only by guard
# (check_internal_energy_partition_config); a parameter-free arm, not a knob.
InternalEnergyPartitionLaw = Literal["constant", "sigma_proportional"]


# ---------------------------------------------------------------------------
# Dissociation-ladder config-load guard
# ---------------------------------------------------------------------------
# Known ladder selector forms (mirrors _KNOWN_DRAG_FORMS): Literal is not
# runtime-enforced, so this is the typo-recovery set the guard rejects against.
_KNOWN_LADDER_FORMS = ("form_u", "tabulated")


def check_ladder_config(cfg: "SimConfig") -> None:
    """Validate the dissociation-ladder surface of ``cfg`` at config-load.

    A separate, unit-testable guard called from :meth:`SimConfig.validate`. It is a
    load-time fail-loud check (no silent clamp):

    1. **Selector reject** -- ``cfg.dissociation_ladder`` must be a known Form-U /
       tabulated selector (mirrors the ``drag_form`` typo-recovery arm).
    2. **Steepness positivity** -- ``cfg.ladder_steepness`` (kappa) must be > 0. A
       non-positive steepness inverts/flattens the Form-U cliff and drives the rung
       normalisation ``(1 - sigma(1))`` to zero (inf rungs), so it is refused at
       load (CLAUDE.md principle 4). This is the field's live read at the dissociation ladder.
    3. **D_0(1) > D_floor** -- the first rung of the fixed picture
       (``dissociation_ladder.LADDER_PICTURE``) must exceed the bulk-He floor.
       Defensive: a future floor edit that violated it would be a physics error,
       caught loudly here rather than producing a non-dissipative inverted ladder.
    4. **Tabulated data path** (ladder config surface) -- the
       ``(dissociation_ladder, tabulated_ladder_rungs_eV)`` pairing resolves
       through ``dissociation_ladder.resolve_ladder`` (single source; the stages
       call the same resolver at point-of-use): ``'tabulated'`` requires a table
       with >= ``N_STAR`` positive finite rungs, and a table under ``'form_u'``
       is refused (the off-diagonal stale-intent hazard).

    Raises
    ------
    ValueError
        On an unrecognised ladder selector, a non-positive ``ladder_steepness``, a
        resolved ``D_0(1)`` that does not
        exceed ``D_floor``, or an invalid tabulated-ladder pairing/table
        (see :func:`~i2_helium_md.physics.dissociation_ladder.resolve_ladder`).
    """
    # Local import avoids a module-load cycle (dissociation_ladder imports only
    # constants; config is imported widely) and keeps the guard self-contained.
    from ..physics.dissociation_ladder import (
        D_FLOOR_EV,
        LADDER_PICTURE,
        first_rung_d0_eV,
        resolve_ladder,
    )

    _reject_unknown_enum(
        cfg.dissociation_ladder, _KNOWN_LADDER_FORMS, field="dissociation_ladder"
    )

    if not (cfg.ladder_steepness > 0.0):
        raise ValueError(
            f"ladder_steepness (kappa) must be > 0 (a non-positive steepness "
            f"inverts/flattens the Form-U cliff and diverges the rung "
            f"normalisation); got {cfg.ladder_steepness!r}"
        )

    d0_1_eV = first_rung_d0_eV(LADDER_PICTURE)
    if not (d0_1_eV > D_FLOOR_EV):
        raise ValueError(
            f"ladder first rung D_0(1)={d0_1_eV!r} eV must exceed the bulk-He "
            f"floor D_floor={D_FLOOR_EV!r} eV (picture={LADDER_PICTURE!r})"
        )

    # Tabulated data path (arm 5): pairing + table validation, single-sourced in
    # the resolver the stages also call at point-of-use.
    resolve_ladder(cfg.dissociation_ladder, cfg.tabulated_ladder_rungs_eV)


# ---------------------------------------------------------------------------
# Production drag-port cooling-spatial-gate config-load guard
# ---------------------------------------------------------------------------
# Known cooling-gate selectors (mirrors _KNOWN_LADDER_FORMS): Literal is
# not runtime-enforced, so this is the typo-recovery set the guard rejects against.
_KNOWN_COOLING_SPATIAL_GATES = ("none", "density_scaled")


def check_cooling_spatial_gate_config(cfg: "SimConfig") -> None:
    """Validate the K2 cooling-spatial-gate arm of ``cfg`` at config-load.

    A separate, unit-testable guard called from :meth:`SimConfig.validate`. It is a
    load-time fail-loud enum reject arm (no silent clamp): ``cfg.cooling_spatial_gate``
    must be a known ``none`` / ``density_scaled`` selector (mirrors the
    ``drag_form`` typo-recovery arm). This is the field's
    live read at config-load; the physics read is in
    :func:`~i2_helium_md.simulation.ion_propagation_step.biphasic_step`.

    The gate steepness is **not** a cooling field: the ``density_scaled`` arm reuses
    ``drag_gate_steepness(cfg)`` so the cooling, density, and drag gates share one
    surface (no new steepness knob). There is nothing steepness-related to guard here.

    Raises
    ------
    ValueError
        On an unrecognised ``cooling_spatial_gate`` selector.
    """
    _reject_unknown_enum(
        cfg.cooling_spatial_gate,
        _KNOWN_COOLING_SPATIAL_GATES,
        field="cooling_spatial_gate",
    )


# ---------------------------------------------------------------------------
# Evaporation-channel config-load guard
# ---------------------------------------------------------------------------
def check_evaporation_config(cfg: "SimConfig") -> None:
    """Validate the evaporation-channel surface of ``cfg`` at config-load.

    A separate, unit-testable guard called from :meth:`SimConfig.validate`. Two
    load-time fail-loud checks (no silent clamp):

    1. **RRK dof ``s >= 1`` (when set).** ``cfg.evap_rrk_dof`` is an *optional*
       effective-scalar override of the per-``n`` mode count; ``None`` is the production
       path (no check). When set it must satisfy ``s >= 1`` -- ``s < 1`` makes the RRK
       bracket exponent ``s - 1 < 0`` diverge the rate as ``E_int -> D_0`` (the
       divergent-rate regime). The nu *value* prior and the parameter-free ``Sigma(n)``
       gate carry no bound here (nu is Sourced/pinned, the gate is Derived); the nu
       *sign* guard lives in :func:`check_biphasic_config` plus the
       ``physics.evaporation.rrk_rate`` module defense (stochastic-channel post-review fix
       2026-07-02).

    2. **Shed-convention enum typo guard (OQ-J arm, 2026-07-17).**
       ``cfg.evaporation_shed_convention`` selects the evaporation channel's
       velocity/momentum convention (``cold`` = delivered momentum-conserving
       reset, byte-inert default; ``co_moving`` = the physical co-moving He).
       An unknown value is refused here (earliest), mirroring the other enum
       surfaces (``_reject_unknown_enum``).

    Raises
    ------
    ValueError
        On ``evap_rrk_dof < 1`` when set, or an unknown
        ``evaporation_shed_convention``.
    """
    _reject_unknown_enum(
        cfg.evaporation_shed_convention,
        ("cold", "co_moving"),
        field="evaporation_shed_convention",
    )

    if cfg.evap_rrk_dof is not None and not (cfg.evap_rrk_dof >= 1.0):
        raise ValueError(
            f"evap_rrk_dof (s) must be >= 1 when set (s < 1 diverges the RRK rate as "
            f"E_int -> D_0); got {cfg.evap_rrk_dof!r}. Leave it None for the per-n "
            f"effective_dof(n) default."
        )


# ---------------------------------------------------------------------------
# Production initial-shell-model config-load guard
# ---------------------------------------------------------------------------
_KNOWN_INITIAL_SHELL_MODELS = ("full", "density_tied", "bare")


def check_initial_shell_config(cfg: "SimConfig") -> None:
    """Validate the initial-shell dressing surface of ``cfg`` at config-load.

    Rules
    -----
    1. ``initial_shell_model`` must be a known selector (typo guard).
    2. ``density_tied`` is a biphasic-seed law: the dressing is read only by
       the biphasic column-0 seed (per-ion ``n_0`` / mass / E_pot binding
       fold), so under any other ``mass_scenario`` the advertised arm would
       be silently inert — refused loudly instead (the birth-position-law/F3
       no-silent-inert convention). The same holds for ``bare``.
    3. ``bare`` requires ``internal_energy_partition_law='sigma_proportional'``:
       a bare ion has no shell to hold the S2 onset, and the E0-dressing p-law gives
       ``Sigma(0)/Sigma(n*) = 0`` -> ``E_int(0) = 0``. Under ``constant`` the
       full onset would stay on the bare ion (THESIS_FINAL_GOALS.md G8 "Case 2" (tag thesis-final),
       deliberately not offered).

    ``density_tied`` under center-pinned births (``single_initial_position=
    True``) is deliberately **legal**: the arm is then *physically* inert
    (``rho_hat(center) ≈ 1`` → ``n_0 = 21`` exactly — the H.3b wiring
    oracle) and there is no RNG draw-stream shift, so nothing is silently
    broken.

    Raises
    ------
    ValueError
        On an unknown ``initial_shell_model``, ``density_tied`` / ``bare``
        outside ``mass_scenario='biphasic'``, or ``bare`` without the
        ``sigma_proportional`` onset law.
    """
    _reject_unknown_enum(
        cfg.initial_shell_model,
        _KNOWN_INITIAL_SHELL_MODELS,
        field="initial_shell_model",
    )
    for trigger in ("density_tied", "bare"):
        _require_pairing(
            field="initial_shell_model", value=cfg.initial_shell_model,
            trigger=trigger, dep_field="mass_scenario",
            dep_value="biphasic", actual=cfg.mass_scenario,
            reason=(
                "the dressing law is read only by the biphasic column-0 seed "
                "(per-ion n_0 / mass / E_pot binding fold), so it would be "
                "silently inert otherwise (keep the 'full' default there)"
            ),
        )
    _require_pairing(
        field="initial_shell_model", value=cfg.initial_shell_model,
        trigger="bare", dep_field="internal_energy_partition_law",
        dep_value="sigma_proportional",
        actual=cfg.internal_energy_partition_law,
        reason=(
            "a bare ion has no shell to hold the S2 onset; the E0-dressing p-law gives "
            "E_int(0) = 0 at n_0 = 0, while 'constant' would keep the full "
            "onset on it"
        ),
    )


# ---------------------------------------------------------------------------
# Production E_int(0)-dressing p-law config-load guard
# ---------------------------------------------------------------------------
_KNOWN_INTERNAL_ENERGY_PARTITION_LAWS = ("constant", "sigma_proportional")


def check_internal_energy_partition_config(cfg: "SimConfig") -> None:
    """Validate the E_int(0)-dressing coupling surface of ``cfg`` at config-load (E0-dressing p-law).

    Rules
    -----
    1. ``internal_energy_partition_law`` must be a known selector (typo guard).
    2. ``sigma_proportional`` couples the S2 onset to the t0 shell, and that
       onset is deposited only by the biphasic column-0 seed, so under any other
       ``mass_scenario`` the advertised arm would be silently inert -- refused
       loudly instead (shell-dressing and birth-position-law no-silent-inert convention). ``constant`` (the
       byte-inert default) is legal everywhere.

    Raises
    ------
    ValueError
        On an unknown ``internal_energy_partition_law``, or
        ``sigma_proportional`` outside ``mass_scenario='biphasic'``.
    """
    _reject_unknown_enum(
        cfg.internal_energy_partition_law,
        _KNOWN_INTERNAL_ENERGY_PARTITION_LAWS,
        field="internal_energy_partition_law",
    )
    _require_pairing(
        field="internal_energy_partition_law",
        value=cfg.internal_energy_partition_law,
        trigger="sigma_proportional", dep_field="mass_scenario",
        dep_value="biphasic", actual=cfg.mass_scenario,
        reason=(
            "the p-law couples the S2 onset E_int(0) to the t0 shell, which is "
            "deposited only by the biphasic column-0 seed, so it would be "
            "silently inert otherwise (keep the 'constant' default there)"
        ),
    )


# ---------------------------------------------------------------------------
# Solvation-cooling config-load guard
# ---------------------------------------------------------------------------
def check_solvation_cooling_config(cfg: "SimConfig") -> None:
    """Validate the solvation-cooling surface of ``cfg`` at config-load.

    A separate, unit-testable guard called from :meth:`SimConfig.validate`. Both are
    load-time fail-loud checks (no silent clamp):

    1. **tau positivity** -- ``cfg.internal_energy_cooling_tau_ps`` must be > 0. A
       non-positive relaxation time is unphysical and inverts the Newton cooling.
       The cooling-time band [2.6, 16.5] ps is a *soft* R8 prior and is deliberately
       NOT enforced (decision 2026-06-30) -- the parameter campaign may probe its edges.
    2. **|S| positivity** -- ``cfg.solv_struct_asymptote_eV`` must be > 0. A
       non-positive collective asymptote inverts the binding split (the
       electrostriction marginal ``-(|S(N)| - Sigma(N))`` would flip sign).

    Raises
    ------
    ValueError
        On a non-positive ``internal_energy_cooling_tau_ps`` or
        ``solv_struct_asymptote_eV``.
    """
    if not (cfg.internal_energy_cooling_tau_ps > 0.0):
        raise ValueError(
            f"internal_energy_cooling_tau_ps (tau) must be > 0 (a non-positive "
            f"relaxation time is unphysical and inverts the cooling); got "
            f"{cfg.internal_energy_cooling_tau_ps!r}"
        )

    if not (cfg.solv_struct_asymptote_eV > 0.0):
        raise ValueError(
            f"solv_struct_asymptote_eV (|S|) must be > 0 (a non-positive collective "
            f"asymptote inverts the binding split); got "
            f"{cfg.solv_struct_asymptote_eV!r}"
        )


# ---------------------------------------------------------------------------
# Internal-energy-budget config-load guard
# ---------------------------------------------------------------------------
def check_internal_energy_budget_config(cfg: "SimConfig") -> None:
    """Validate the E_int-budget surface of ``cfg`` at config-load (internal-energy budget).

    A separate, unit-testable guard called from :meth:`SimConfig.validate`. The two
    partition fractions are **declared-but-unread** in the internal-energy primitives (rule-2): the budget
    *module* takes them as kwargs; generative driver reads the config. Their defaults
    are ``None`` (committed values are parameter-campaign outputs), so the guard is a
    **bounded-when-set** load-time fail-loud check:

    * ``None`` -> no-op (the field is not yet pinned).
    * set -> must satisfy ``0 <= f <= 1`` (the hard cap; docs/calibration.md,
      parameter provenance of f_int and f_ret).

    The soft ~0.2 ``f_int`` ceiling and the self-unbound floor ``Sigma(n*)/E_avail``
    are **advisory, not constraints** (docs/calibration.md (parameter provenance)) and are deliberately NOT enforced --
    production may probe sub-floor / above-ceiling values.

    Raises
    ------
    ValueError
        On an ``internal_energy_partition_fraction`` or
        ``internal_energy_retained_fraction`` outside ``[0, 1]`` when set.
    """
    for name in (
        "internal_energy_partition_fraction",
        "internal_energy_retained_fraction",
    ):
        value = getattr(cfg, name)
        if value is None:
            continue
        if not (0.0 <= value <= 1.0):
            raise ValueError(
                f"{name} must be in [0, 1] when set (a partition fraction; the "
                f"~0.2 ceiling and self-unbound floor are advisory, not enforced); "
                f"got {value!r}"
            )


# ---------------------------------------------------------------------------
# Biphasic generative-driver config-load guard
# ---------------------------------------------------------------------------
def check_biphasic_config(cfg: "SimConfig") -> None:
    """Validate the ``biphasic`` generative-driver surface at config-load.

    Fires **only** when ``cfg.mass_scenario == "biphasic"`` (the production
    scenario); a no-op for ``fixed``. Four checks:

    1. **Required partition fractions (fail-loud).** ``internal_energy_partition_
       fraction`` (f_int, the S2 onset ``E_int(0)=f_int*E_avail``) and
       ``internal_energy_retained_fraction`` (f_ret, the S1 pickup heat
       ``+f_ret*D_0``) are ``None``-defaulted (their committed values are parameter-campaign
       calibration outputs). Under ``biphasic`` the generative driver *cannot*
       compute the onset or S1 heat without them, so a ``None`` is refused here at
       the earliest point (CLAUDE.md principle 4), not deep in the loop. Their
       ``[0, 1]`` range is still enforced by
       :func:`check_internal_energy_budget_config`; this guard only enforces
       *presence*.
    2. **Required drag bundle (fail-loud; generative pre-step review fix).** ``biphasic`` is a
       *drag-path* scenario: ``run_ion_propagation`` dispatches on
       ``drag_coefficients is not None``, so a biphasic config without a bundle
       would silently fall onto the hard-sphere collision path -- where nothing
       evolves ``E_int`` or re-applies the E_pot binding fold and the seeded
       column-0 physics corrupts the ledger. Refused here (earliest) and again at
       the driver (``ion._check_scope_ion_driver``) for non-validated configs.
    3. **Non-negative channel rates (fail-loud; generative pre-step review fix + stochastic-channel
       post-review fix 2026-07-02).** A negative ``pickup_rate_coefficient``
       (lambda_0) gives ``P_attach < 0`` and a negative
       ``evap_rate_prefactor_per_ps`` (nu) gives ``P_shed < 0``, so the channel
       silently never fires (draws live in ``[0, 1)``) -- unphysical and
       indistinguishable from "channel on" without this refusal. The pickup channel/Q
       decisions that lambda_0 / nu carry no load-time bound cover the *value
       priors* (lambda_0 pinned at the parameter campaign, nu Sourced 2.42), not the sign;
       ``physics.pickup.lambda_attach`` and ``physics.evaporation.rrk_rate`` carry
       the mirroring module-level defenses.
    4. **Rate-zero inert warnings (advisory, not refuses).** ``pickup_rate_coefficient
       == 0.0`` (the default) -> the Poisson pickup channel is structurally inert
       (``P_attach = 0``). That is a *legitimate* biphasic run -- the
       evaporation-only cascade from the seeded ``n_0`` shell) -- so it warns
       rather than raises (the generative pre-step decision
       #5, user 2026-07-01). ``evap_rate_prefactor_per_ps == 0.0`` mirrors it
       symmetrically (the generative pre-step re-review fix 2026-07-02): the evaporation channel is
       structurally inert (``k = 0``, ``P_shed = 0``), the run is pickup-only growth
       -- and since nu defaults to the Sourced 2.42 an explicit 0 is a deliberate
       diagnostic, warned so it can never pass silently. The genuinely-undefined
       knobs (f_int/f_ret) fail loud; the merely-inert ones are advisory.

    Raises
    ------
    ValueError
        When ``mass_scenario == "biphasic"`` and ``internal_energy_partition_
        fraction`` or ``internal_energy_retained_fraction`` is ``None``, or
        ``drag_coefficients`` is ``None``, or ``pickup_rate_coefficient < 0``, or
        ``evap_rate_prefactor_per_ps < 0``.
    """
    if cfg.mass_scenario != "biphasic":
        return

    for name in (
        "internal_energy_partition_fraction",
        "internal_energy_retained_fraction",
    ):
        if getattr(cfg, name) is None:
            raise ValueError(
                f"mass_scenario='biphasic' requires {name} to be set (not None): "
                "the generative driver needs both partition fractions (f_int for the "
                "S2 onset, f_ret for the S1 pickup heat) to compute the E_int budget. "
                "Their committed values are a parameter-campaign output; set them "
                "explicitly to run a biphasic simulation."
            )

    if cfg.drag_coefficients is None:
        raise ValueError(
            "mass_scenario='biphasic' requires a drag_coefficients bundle: the "
            "generative biphasic mechanism runs on the BAOAB drag path "
            "(run_ion_propagation dispatches on drag_coefficients is not None), "
            "and without a bundle the run would silently fall onto the hard-sphere "
            "collision path, where E_int is never evolved and the E_pot binding "
            "fold is lost after column 0."
        )

    if cfg.pickup_rate_coefficient < 0.0:
        raise ValueError(
            "pickup_rate_coefficient (lambda_0) must be >= 0: a negative rate "
            "gives P_attach = 1 - exp(+|lambda_0|*dt) < 0, so the pickup channel "
            f"silently never fires; got {cfg.pickup_rate_coefficient!r}."
        )

    if cfg.evap_rate_prefactor_per_ps < 0.0:
        raise ValueError(
            "evap_rate_prefactor_per_ps (nu) must be >= 0: a negative RRK "
            "prefactor gives k < 0 -> P_shed < 0, so the evaporation channel "
            "silently never fires (the lambda_0 sign class; stochastic-channel post-review "
            f"fix 2026-07-02); got {cfg.evap_rate_prefactor_per_ps!r}."
        )

    if cfg.pickup_rate_coefficient == 0.0:
        warnings.warn(
            "mass_scenario='biphasic' with pickup_rate_coefficient=0.0: the Poisson "
            "He-pickup channel is structurally inert (P_attach=0), so this run is an "
            "evaporation-only cascade from the seeded n_0 shell. Set "
            "pickup_rate_coefficient>0 to enable pickup.",
            UserWarning,
        )

    if cfg.evap_rate_prefactor_per_ps == 0.0:
        warnings.warn(
            "mass_scenario='biphasic' with evap_rate_prefactor_per_ps=0.0: the "
            "energy-gated RRK evaporation channel is structurally inert (k=0, "
            "P_shed=0), so this run is pickup-only growth from the seeded n_0 "
            "shell. nu defaults to the Sourced NU_EVAP_PER_PS=2.42; an explicit 0 "
            "is a diagnostic configuration.",
            UserWarning,
        )


_KNOWN_DETECTION_RETAINED_POLICIES = ("refuse", "exclude", "exclude_all_coupled")
_KNOWN_DETECTION_COULOMB_CLOSURES = ("none", "partner_aware")
_KNOWN_SELF_BOUND_GATE_RELEASES = ("never", "decoupled")


def check_detection_config(cfg: "SimConfig") -> None:
    """Validate the production detection-stage surface at config-load.

    Fires **only** when ``cfg.detection_stage_enabled`` is True; a no-op
    otherwise, so the default
    config (stage disabled) is unaffected and existing ``cfg.json`` files that
    predate the fields load with the defaults (the Wave-7 back-compat
    criterion, TIER2_STAIRCASE_PROBE_PLAN.md Addendum C.2 (tag thesis-final)). When enabled it requires:

    1. ``mass_scenario == "biphasic"`` -- the detection stage continues the
       biphasic evaporation cascade (``E_int`` reservoir + RRK channel), which
       no other scenario carries.
    2. ``detection_time_ps`` set and > 0 -- **Sourced calibration data with no
       baked-in default** (8.53e6 ps TOF flight time, docs/calibration.md (parameter provenance));
       the constant is data, not code, so it must be supplied explicitly.
    3. ``detection_time_ps`` beyond the earliest possible handover on the
       absolute time axis, ``ion_simulation_time`` (the stage seeds from the
       seed checkpoint's *final* column, so a detection time inside the seed
       window can never be reached forward). The stage re-checks against the actual
       handover time ``t_h`` at entry (the config cannot know realized times).
    4. ``evap_rate_prefactor_per_ps > 0`` -- with ``nu == 0`` the RRK rate is
       identically zero, so every in-band ion would sit at ``k = 0`` *without*
       being in a permanent state: the frozen/suppressed/time-exhausted
       taxonomy (design §2.3) becomes unsound and the detector read is
       meaningless. The biphasic guard merely *warns* at ``nu == 0`` (a legal
       pickup-only diagnostic run); the detection stage refuses it.

    5. ``detection_coulomb_closure == "partner_aware"`` requires
       ``evaporation_shed_convention == "co_moving"``: under ``co_moving`` a
       later shed never changes velocity, so closing the pair Coulomb at
       handover is exactly what an integrated flight would give
       (docs/physics.md §5); under ``cold`` every shed rescales v
       and the order of closure and kicks matters -- unvalidated, refused.

    The stage seeds directly from ``ion.npz``; the P1-P3 handover guard is
    the sole defense.

    Always (stage enabled or not): an unknown ``detection_droplet_retained_policy``
    or ``detection_coulomb_closure`` is rejected, ``partner_aware`` with the
    stage disabled is refused (it would be silently inert), and the
    ``self_bound_gate_release`` surface is checked
    (:func:`check_self_bound_gate_release`).

    Raises
    ------
    ValueError
        On any failed check above (fail-loud; CLAUDE.md principle 4).
    """
    _reject_unknown_enum(
        cfg.detection_droplet_retained_policy,
        _KNOWN_DETECTION_RETAINED_POLICIES,
        field="detection_droplet_retained_policy",
    )
    _reject_unknown_enum(
        cfg.detection_coulomb_closure,
        _KNOWN_DETECTION_COULOMB_CLOSURES,
        field="detection_coulomb_closure",
    )
    check_self_bound_gate_release(cfg)
    if not cfg.detection_stage_enabled:
        if cfg.detection_coulomb_closure != "none":
            raise ValueError(
                f"detection_coulomb_closure={cfg.detection_coulomb_closure!r} "
                "requires detection_stage_enabled=True: the closure is applied "
                "by the detection stage at handover, so with the stage off it "
                "would be silently inert."
            )
        return

    if cfg.mass_scenario != "biphasic":
        raise ValueError(
            "detection_stage_enabled=True requires mass_scenario='biphasic': the "
            "detection stage continues the biphasic E_int/RRK evaporation "
            "cascade, which no other mass scenario carries; got "
            f"mass_scenario={cfg.mass_scenario!r}."
        )

    if cfg.detection_time_ps is None or cfg.detection_time_ps <= 0.0:
        raise ValueError(
            "detection_stage_enabled=True requires detection_time_ps to be set "
            "and > 0: the detector arrival time is Sourced calibration data "
            "(8.53e6 ps TOF flight time, docs/calibration.md (parameter provenance)) with no "
            f"baked-in default; got detection_time_ps={cfg.detection_time_ps!r}."
        )

    earliest_handover_ps = float(cfg.ion_simulation_time)
    if cfg.detection_time_ps <= earliest_handover_ps:
        raise ValueError(
            f"detection_time_ps={cfg.detection_time_ps!r} must lie beyond the "
            f"seed window end on the absolute time axis (>= {earliest_handover_ps} "
            "ps = ion_simulation_time): the stage continues the cascade forward "
            "from the handover state and cannot read a time inside the seed window."
        )

    if not (cfg.evap_rate_prefactor_per_ps > 0.0):
        raise ValueError(
            "detection_stage_enabled=True requires evap_rate_prefactor_per_ps "
            "(nu) > 0: with nu = 0 the RRK rate is identically zero, so in-band "
            "ions sit at k = 0 without being frozen or suppressed -- the "
            "detection stage's permanent-state taxonomy (frozen / suppressed / "
            "time_exhausted) is unsound and the detector read meaningless; got "
            f"{cfg.evap_rate_prefactor_per_ps!r}."
        )

    if (cfg.detection_coulomb_closure == "partner_aware"
            and cfg.evaporation_shed_convention != "co_moving"):
        raise ValueError(
            "detection_coulomb_closure='partner_aware' requires "
            "evaporation_shed_convention='co_moving': the closure maps the "
            "handover state to its Coulomb asymptote once, which equals the "
            "integrated flight only when later sheds leave v unchanged; under "
            f"{cfg.evaporation_shed_convention!r} every shed rescales v "
            "(docs/physics.md §5)."
        )


def check_self_bound_gate_release(cfg: "SimConfig") -> None:
    """Validate ``cfg.self_bound_gate_release`` (docs/physics.md §4).

    Rejects an unknown value; otherwise ``never`` (the default) always
    passes. ``decoupled`` requires ``mass_scenario == "biphasic"``: the
    self-bound gate exists only in the biphasic evaporation channel; elsewhere
    the field is inert.

    It acts in Stage I as well, so it does not need the detection stage.

    Raises
    ------
    ValueError
        On any failed check (fail-loud; CLAUDE.md principle 4).
    """
    _reject_unknown_enum(
        cfg.self_bound_gate_release,
        _KNOWN_SELF_BOUND_GATE_RELEASES,
        field="self_bound_gate_release",
    )
    release = cfg.self_bound_gate_release
    if release == "never":
        return
    if cfg.mass_scenario != "biphasic":
        raise ValueError(
            f"self_bound_gate_release={release!r} requires mass_scenario="
            "'biphasic': the self-bound gate exists only in the biphasic "
            f"evaporation channel; got mass_scenario={cfg.mass_scenario!r} "
            "(the release would be silently inert)."
        )
