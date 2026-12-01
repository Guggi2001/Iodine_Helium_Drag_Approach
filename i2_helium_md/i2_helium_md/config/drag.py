"""Drag surface of the simulation configuration.

The drag-form, spatial-gate and mass-scenario enums, the bundle ids (current and
historical), the gate-steepness resolver and the drag config-load guard
(docs/calibration.md, guards). Pure cfg logic: no I/O, no mass.
"""

from __future__ import annotations

from dataclasses import replace
from typing import TYPE_CHECKING, Literal, Optional

from ..physics.drag import CAPPED_CUBIC, LINEAR_CUBIC, LINEAR_QUADRATIC
from ._validation import _reject_unknown_enum

if TYPE_CHECKING:
    from .sim_config import SimConfig


# ---------------------------------------------------------------------------
# Drag-model enum aliases (docs/physics.md §3 and §6).
#
# Named module-scope ``Literal`` aliases
# house style: a single source of truth for each enum's *members* (greppable,
# all members declared) without introducing ``enum.Enum``. The full member sets
# are declared now -- even members unreachable at calibration -- because the §6.5
# guard's refusal logic references the non-``fixed`` mass scenarios, so they
# must exist as types to be referenced. Field defaults (below) pick each enum's
# *inert* member, not the design's "primary" (a default config must do nothing
# surprising).
# ---------------------------------------------------------------------------
DragForm = Literal["linear_cubic", "linear_quadratic", "capped_cubic"]
DragSpatialGate = Literal["density_proportional", "erf_tied", "erf_independent", "sharp"]
MassScenario = Literal["fixed", "biphasic"]

# Mass<->coefficient consistency band (§6.5/§6.6). A *physical* statement -- the
# drag curve is mass-insensitive within ~1-2 He -- NOT a user knob. 8.0 amu is
# the 2-He edge (2 x 4.0026), the looser, safer-against-false-refuse choice.
# DISTINCT from the loader's exact-match provenance check (presets.py): that one
# is a plumbing identity (same number flowing two ways), this is a physics band.
_MASS_COEFFICIENT_CONSISTENCY_TOL_AMU = 8.0

# The non-``fixed`` mass scenario (it requires time-resolved coefficients, or the
# §6.6 mid-window defence via allow_inconsistent_mass_pairing=True). A/B retired
# 2026-06-23/24; the anchored_discrete scenario in handover P5 (tag thesis-final).
_EVOLVING_MASS_SCENARIOS = ("biphasic",)

# Recognised drag-form members (reuses the drag.py tags -- no duplicate string
# literals). The guard rejects anything outside this set: ``Literal`` is not
# enforced at runtime, so this is the recovery for the typo-catching given up by
# choosing named ``Literal`` aliases over ``enum.Enum``.
_KNOWN_DRAG_FORMS = (
    LINEAR_CUBIC,
    LINEAR_QUADRATIC,
    CAPPED_CUBIC,
)

# Drag-bundle selector enum (docs/calibration.md): the three thesis
# laws. The id -> directory mapping lives in ``presets.DRAG_BUNDLE_CATALOG`` (the
# config layer does no I/O); a test asserts the two key sets are identical.
_DRAG_BUNDLES = ("LQ", "LQ_eff", "CC")

# Current id -> the id finished runs carry in their cfg.json and directory names.
# Those runs stay as written: ``validate`` accepts the stored ids, but they are
# not catalog ids, so no new run can select one.
HISTORICAL_DRAG_BUNDLE_IDS: dict[str, str] = {
    "LQ": "srho3p5A18A_linear_quadratic",
    "CC": "shared_pure_cubic",
}
#: ``drag_bundle`` of a hand-made law (``scripts/gen_custom_run.py``): known to the
#: guard but not a catalog id (no bundle directory). Its coefficients carry no
#: ``bundle_id`` stamp.
CUSTOM_DRAG_BUNDLE = "custom"
_KNOWN_DRAG_BUNDLES = (_DRAG_BUNDLES + tuple(HISTORICAL_DRAG_BUNDLE_IDS.values())
                       + (CUSTOM_DRAG_BUNDLE,))

# CC is the unstamped bundle: it carries neither a ``bundle_id`` nor a gate stamp.
_UNSTAMPED_LEGACY_DRAG_BUNDLES = ("CC", HISTORICAL_DRAG_BUNDLE_IDS["CC"])


def current_drag_bundle_id(bundle_id: Optional[str]) -> Optional[str]:
    """The current catalog id of ``bundle_id``, which may be a stored historical id.

    Parameters
    ----------
    bundle_id : str or None
        A ``drag_bundle`` / ``bundle_id`` value, as built or as read from a
        finished run's ``cfg.json``.

    Returns
    -------
    str or None
        The current id for a historical id; any other value unchanged.
    """
    for current, historical in HISTORICAL_DRAG_BUNDLE_IDS.items():
        if bundle_id == historical:
            return current
    return bundle_id

# The density/drag-gate width every unstamped bundle was extracted under:
# the gate was tied to the solvation-potential width, 14.2 A (§5.5). A bundle
# without an ``extraction_gate_steepness_angstrom`` stamp reads as this value.
_LEGACY_EXTRACTION_GATE_STEEPNESS_ANGSTROM = 14.2

#: The drag surface set together with ``drag_coefficients``.
DRAG_SURFACE_FIELDS = ("drag_form", "drag_bundle", "drag_spatial_gate", "drag_gate_steepness")


def drag_gate_steepness(cfg: "SimConfig") -> float:
    """Resolve the spatial-gate steepness for the drag branch (§5.5 collapse).

    The drag gate stays the erf complement: ``density_proportional`` collapses
    to it -- identical to ``erf_tied`` -- and both use
    ``cfg.potential_steepness``. ``erf_independent`` uses its own
    ``cfg.drag_gate_steepness``.
    (The production helium-density gate is the *pickup* occupancy gate, a
    separate erf-complement surface-density quantity -- **not** a promotion of
    the drag gate to ``density_proportional``; the
    the helium-density gate reuses this resolver's steepness so the two share one
    surface.) The discarded ``sharp`` boolean gate has no
    continuous implementation in ``physics/drag.py`` and is rejected here; so is
    a config without a drag law (``drag_spatial_gate=None``, the config defaults default).

    Lives in the config layer (pure cfg logic) so the §6.5.2 gate-pairing guard
    can use it; ``simulation.ion`` re-exports it for the existing importers.

    Returns
    -------
    float
        The resolved gate width [A].

    Raises
    ------
    NotImplementedError
        On ``drag_spatial_gate="sharp"``, any unsupported gate, or no drag law.
    """
    gate = cfg.drag_spatial_gate
    if gate is None:
        raise NotImplementedError(
            "drag_spatial_gate is None: the config has no drag law, so "
            "there is no drag gate to resolve; set the drag surface with "
            "drag_coefficients."
        )
    if gate in ("density_proportional", "erf_tied"):
        return cfg.potential_steepness
    if gate == "erf_independent":
        return cfg.drag_gate_steepness
    raise NotImplementedError(
        f"drag_spatial_gate={gate!r} is not supported on the calibration drag path; "
        "use 'density_proportional', 'erf_tied', or 'erf_independent'. "
        "'sharp' is discarded -- a discontinuous force breaks the BAOAB "
        "O-step (docs/physics.md §3)."
    )


# ---------------------------------------------------------------------------
# Drag config-load guard (docs/calibration.md, guards)
# ---------------------------------------------------------------------------
def check_drag_config(cfg: "SimConfig") -> None:
    """Validate the drag surface of ``cfg`` at config-load (§3.3 + §6.5).

    A separate, unit-testable function called from :meth:`SimConfig.validate`.

    First the config defaults all-or-nothing rule: without coefficients every field of
    :data:`DRAG_SURFACE_FIELDS` must be ``None`` (the default -- no default
    implies a drag law); with coefficients all four must be set. Then an
    unrecognised ``drag_form`` / ``drag_bundle`` is rejected (``Literal`` is not
    runtime-enforced).

    When coefficients are present, ``coeffs.form`` must equal ``cfg.drag_form`` (the
    The ion stepper builds from ``cfg.drag_form`` while consuming ``coeffs``, so
    they must name the same form), then:

    1. **Per-form dissipativity (§3.3, relaxed per docs/calibration.md (Calibration ridge))** -- the
       only live, non-vacuous refusal on calibration-reachable input. For
       ``linear_cubic`` requires ``a >= 0`` (``a = 0`` is the pure-cubic
       variant: ``gamma = g*(a + b*v^2) >= 0`` still vanishes only at
       ``v = 0`` where no energy can be added, so it is strictly dissipative
       -- but only while ``b > 0``, so ``a = 0`` with ``b <= 0`` is refused)
       and asserts there is no real turnover speed ``v_dagger = sqrt(-a/b)``
       (true whenever ``b > 0``, which both extracted cases satisfy; the
       max-trajectory-speed ceiling that a ``b < 0`` re-extraction would need
       is unsourced and recorded as a §7 open item, not invented here). The
       ``capped_cubic`` arm requires ``b > 0``,
       ``v_c > 0``, and ``-4 <= p_tail <= 0`` (the tail force must not grow
       with v).
    2. **Mass <-> coefficient consistency (§6.5)** -- ``fixed`` is
       self-consistent only with ``constant``-mass coefficients whose
       ``extraction_mass_amu`` matches ``m_eff_amu`` within
       :data:`_MASS_COEFFICIENT_CONSISTENCY_TOL_AMU` (~2 He); the evolving
       scenarios require ``time_resolved`` coefficients (none exist yet: running
       constant-mass coefficients at an evolving mass assumes a mass-free force
       law, docs/calibration.md). An inconsistent pairing is a hard error unless
       ``allow_inconsistent_mass_pairing`` accepts it, silently.
    3. **Drag <-> binding consistency (§6.5.1)** -- the coefficients and the
       effective droplet binding are a jointly-calibrated coupled pair. A
       bundle stamped with ``effective_binding_energy_I_ion_eV`` requires
       ``cfg.binding_energy_I_ion_eV`` to equal the stamp exactly (1e-9 eV --
       a wiring identity, not a physics band); an unstamped (legacy /
       Method-A) bundle is refused outright because its pairing was never
       jointly validated. ``allow_unvalidated_binding_pairing`` accepts either,
       silently (used deliberately by the
       Method-B fit loop, which by construction evaluates not-yet-validated
       pairings).
    4. **Gate <-> bundle consistency (§6.5.2, docs/calibration.md)** --
       the coefficients were extracted under one density/drag-gate width, so
       the run's resolved :func:`drag_gate_steepness` must equal the bundle's
       ``extraction_gate_steepness_angstrom`` stamp (1e-9 A, a wiring
       identity); an unstamped bundle reads as
       :data:`_LEGACY_EXTRACTION_GATE_STEEPNESS_ANGSTROM`.
       ``allow_inconsistent_gate_pairing`` accepts a mismatch, silently. Then the
       **bundle id** (no hatch -- pure wiring): a stamped ``bundle_id`` must
       equal ``cfg.drag_bundle``; an unstamped bundle requires
       ``cfg.drag_bundle`` to be an unstamped legacy id or
       :data:`CUSTOM_DRAG_BUNDLE` (a hand-made law).

    ``cfg.drag_bundle`` must always be a known catalog id (typo arm).

    Parameters
    ----------
    cfg : SimConfig
        The configuration to validate.

    Raises
    ------
    ValueError
        On a half-set drag surface, an unrecognised ``drag_form``, a ``drag_form``/coefficient-form
        mismatch, a non-dissipative form, or a mass, binding or gate pairing
        that is not calibrated and whose ``allow_*`` flag is ``False``. A flag
        set to ``True`` accepts its pairing without a warning: the preset that
        sets it documents why.
    """
    coeffs = cfg.drag_coefficients
    if coeffs is None:
        stray = [f for f in DRAG_SURFACE_FIELDS if getattr(cfg, f) is not None]
        if stray:
            raise ValueError(
                f"{', '.join(stray)} set without drag_coefficients: the drag "
                "surface is all or nothing"
            )
        return  # no drag law: nothing further to validate.
    missing = [f for f in DRAG_SURFACE_FIELDS if getattr(cfg, f) is None]
    if missing:
        raise ValueError(
            f"drag_coefficients set but {', '.join(missing)} is None: the drag "
            "surface is all or nothing"
        )
    # Typo-recovery arm: Literal is not runtime-enforced.
    _reject_unknown_enum(cfg.drag_form, _KNOWN_DRAG_FORMS, field="drag_form")
    _reject_unknown_enum(cfg.drag_bundle, _KNOWN_DRAG_BUNDLES, field="drag_bundle")

    # The stepper (ion-driver rewiring) builds from cfg.drag_form while consuming coeffs, so
    # the two must name the same form.
    if coeffs.form != cfg.drag_form:
        raise ValueError(
            f"drag_form {cfg.drag_form!r} does not match coefficient form "
            f"{coeffs.form!r}"
        )

    # --- 1. Per-form dissipativity (§3.3) ---
    form = cfg.drag_form  # == coeffs.form (cross-checked above); §2.1 "reads drag_form"
    c = coeffs.coefficients
    if form == LINEAR_CUBIC:
        a = float(c["a"])
        b = float(c["b"])
        if a < 0.0:
            raise ValueError(
                f"linear_cubic drag requires a >= 0 (dissipative at low v; "
                f"a = 0 is the docs/calibration.md (Calibration ridge) pure-cubic variant), got a={a!r}"
            )
        if a == 0.0 and not (b > 0.0):
            raise ValueError(
                f"linear_cubic with a == 0 (pure-cubic variant, METHOD_B "
                f"§9.5) requires b > 0, got b={b!r}"
            )
        # Turnover v_dagger = sqrt(-a/b): real only if b < 0. b > 0 => no real
        # turnover => vacuously dissipative everywhere (assert-and-skip, §3.2).
        # A b < 0 re-extraction would need a max-trajectory-speed ceiling to
        # bound v_dagger against; that ceiling is unsourced (§7 open item) and
        # is deliberately NOT invented here.
        assert b > 0.0 or a > 0.0  # documents the intent (see refusals above)
    elif form == LINEAR_QUADRATIC:
        a = float(c["a"])
        cc = float(c["c"])
        # §10.3 dissipativity arm (mirrors the §9.5 linear_cubic relaxation):
        # a >= 0, c >= 0, a + c > 0. gamma = g*(a + c*v) >= 0 with no
        # turnover; pure-quadratic (docs/calibration.md (Calibration ridge), the Method-A n~+2
        # hypothesis) is the a == 0, c > 0 corner.
        if a < 0.0 or cc < 0.0:
            raise ValueError(
                f"linear_quadratic drag requires a >= 0 and c >= 0 "
                f"(dissipative; a = 0 is the pure-quadratic variant, "
                f"docs/physics.md §3), got a={a!r}, c={cc!r}"
            )
        if not (a + cc > 0.0):
            raise ValueError(
                f"linear_quadratic drag requires a + c > 0 (a zero-drag law "
                f"is not a drag law), got a={a!r}, c={cc!r}"
            )
    elif form == CAPPED_CUBIC:
        # The capped_cubic drag arm: locked pure cubic in-band, tail
        # gamma = b*v_c^2*(v/v_c)^p_tail above the cap. gamma >= 0 everywhere
        # with no turnover for b > 0, so dissipativity reduces to b > 0 plus a
        # positive cap speed.
        b = float(c["b"])
        v_c = float(c["v_c"])
        p_tail = float(c["p_tail"])
        if not (b > 0.0):
            raise ValueError(
                f"capped_cubic drag requires b > 0 (the locked in-band pure "
                f"cubic is dissipative only for b > 0), got b={b!r}"
            )
        if not (v_c > 0.0):
            raise ValueError(
                f"capped_cubic drag requires v_c > 0 (the cap is a speed; "
                f"v_c = inf is the pure-cubic byte-identity limit), got "
                f"v_c={v_c!r}"
            )
        if not (-4.0 <= p_tail <= 0.0):
            raise ValueError(
                f"capped_cubic drag requires -4 <= p_tail <= 0 (tail force "
                f"F ~ v^(p_tail+1) must not grow with v — dissipative "
                f"softening only; the continuous range was adjudicated for "
                f"the low-n KE axis, TIER2_SENSITIVITY_ATLAS_PLAN.md §3.5h (tag thesis-final), "
                f"2026-07-29, superseding the Step-1c set {{0, -1}}), "
                f"got p_tail={p_tail!r}"
            )
    else:  # pragma: no cover -- membership already enforced above
        raise ValueError(f"unknown drag form {form!r}")

    # --- 2. Mass <-> coefficient consistency (§6.5) ---
    if cfg.mass_scenario == "fixed":
        consistent = (
            coeffs.extraction_mass_model == "constant"
            and abs(coeffs.extraction_mass_amu - cfg.m_eff_amu)
            <= _MASS_COEFFICIENT_CONSISTENCY_TOL_AMU
        )
        detail = (
            f"mass_scenario='fixed' requires constant-mass coefficients within "
            f"{_MASS_COEFFICIENT_CONSISTENCY_TOL_AMU} amu of m_eff_amu="
            f"{cfg.m_eff_amu}; got extraction_mass_model="
            f"{coeffs.extraction_mass_model!r}, extraction_mass_amu="
            f"{coeffs.extraction_mass_amu}"
        )
    elif cfg.mass_scenario in _EVOLVING_MASS_SCENARIOS:
        consistent = coeffs.extraction_mass_model == "time_resolved"
        detail = (
            f"mass_scenario={cfg.mass_scenario!r} evolves the ion mass, but the "
            f"coefficients were calibrated at {coeffs.extraction_mass_model} mass "
            f"(extraction_mass_amu={coeffs.extraction_mass_amu}); running them "
            "assumes a mass-free force law (docs/calibration.md, Mass pairing)"
        )
    else:  # pragma: no cover -- Literal type forbids other members
        raise ValueError(f"unknown mass_scenario {cfg.mass_scenario!r}")

    if not consistent and not cfg.allow_inconsistent_mass_pairing:
        raise ValueError(
            f"inconsistent mass<->coefficient pairing: {detail} "
            "(set allow_inconsistent_mass_pairing=True to accept)"
        )

    # --- 3. Drag <-> binding consistency (§6.5.1) ---
    # The drag coefficients and the effective droplet binding are a
    # jointly-calibrated COUPLED PAIR (TIER0_FINDINGS.md (tag thesis-final) "Correct drag traps the
    # ions"): an in-window-correct drag delivers sub-barrier surface KE, so the
    # binding the run uses must be the one the coefficients were jointly
    # validated with. Enforced like the §6.5 mass arm.
    stamped_binding = coeffs.effective_binding_energy_I_ion_eV
    if stamped_binding is None:
        binding_msg = (
            "drag<->binding pairing not jointly validated (§6.5.1): the "
            "coefficient bundle carries no effective_binding_energy_I_ion_eV "
            f"stamp (extraction_method={coeffs.extraction_method!r}), so "
            f"binding_energy_I_ion_eV={cfg.binding_energy_I_ion_eV} was never "
            "validated against these coefficients"
        )
    elif abs(cfg.binding_energy_I_ion_eV - stamped_binding) > 1e-9:
        # Exact pairing: presets copy the value from the bundle stamp, so a
        # real difference is a wiring bug, not a physics band.
        binding_msg = (
            "drag<->binding pairing mismatch (§6.5.1): "
            f"cfg.binding_energy_I_ion_eV={cfg.binding_energy_I_ion_eV} != "
            f"stamped effective_binding_energy_I_ion_eV={stamped_binding}"
        )
    else:
        binding_msg = None

    if binding_msg is not None and not cfg.allow_unvalidated_binding_pairing:
        raise ValueError(
            binding_msg + " (set allow_unvalidated_binding_pairing=True to accept)"
        )

    # --- 4. Gate <-> bundle consistency (§6.5.2) + bundle id ---
    stamped_gate = coeffs.extraction_gate_steepness_angstrom
    if stamped_gate is None:
        stamped_gate = _LEGACY_EXTRACTION_GATE_STEEPNESS_ANGSTROM
    run_gate = drag_gate_steepness(cfg)
    if abs(run_gate - stamped_gate) > 1e-9 and cfg.drag_bundle == CUSTOM_DRAG_BUNDLE:
        # Same condition as for any unstamped law; only the text differs, since
        # a hand-made law was never extracted under any gate.
        gate_msg = (
            "drag-gate <-> law pairing not calibrated (§6.5.2): drag_bundle="
            f"{CUSTOM_DRAG_BUNDLE!r} is a hand-made law with no extraction gate "
            f"width, so the run's drag_gate_steepness={run_gate} A "
            f"(drag_spatial_gate={cfg.drag_spatial_gate!r}) was never calibrated "
            "with these coefficients"
        )
    elif abs(run_gate - stamped_gate) > 1e-9:
        gate_msg = (
            "drag-gate <-> bundle pairing mismatch (§6.5.2): the run's resolved "
            f"drag_gate_steepness={run_gate} A (drag_spatial_gate="
            f"{cfg.drag_spatial_gate!r}) != the width the coefficients were "
            f"extracted under ({stamped_gate} A"
            + (", legacy unstamped bundle" if
               coeffs.extraction_gate_steepness_angstrom is None else "")
            + ")"
        )
    else:
        gate_msg = None
    if gate_msg is not None and not cfg.allow_inconsistent_gate_pairing:
        raise ValueError(
            gate_msg + " (set allow_inconsistent_gate_pairing=True to accept)"
        )

    if coeffs.bundle_id is not None:
        if coeffs.bundle_id != cfg.drag_bundle:
            raise ValueError(
                f"drag_bundle={cfg.drag_bundle!r} does not match the coefficient "
                f"bundle's stamped bundle_id={coeffs.bundle_id!r}"
            )
    elif cfg.drag_bundle not in _UNSTAMPED_LEGACY_DRAG_BUNDLES + (CUSTOM_DRAG_BUNDLE,):
        raise ValueError(
            f"drag_bundle={cfg.drag_bundle!r} names a stamped bundle, "
            "but drag_coefficients carries no bundle_id stamp -- the "
            "coefficients did not come from that bundle"
        )


def with_current_bundle_ids(cfg: SimConfig) -> SimConfig:
    """``cfg`` with historical bundle ids replaced by the current ones.

    For comparing a finished run's loaded config with a freshly built one; the
    ids are labels, every other field is returned unchanged.
    """
    coeffs = cfg.drag_coefficients
    if coeffs is not None:
        coeffs = replace(
            coeffs, bundle_id=current_drag_bundle_id(coeffs.bundle_id))
    return replace(
        cfg, drag_bundle=current_drag_bundle_id(cfg.drag_bundle),
        drag_coefficients=coeffs)
