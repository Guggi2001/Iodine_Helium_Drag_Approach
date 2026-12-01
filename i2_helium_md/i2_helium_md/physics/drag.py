"""Gated drag-force physics for I+ in a helium bubble.

TDDFT-calibrated continuous drag model that will replace the hard-sphere
collision model (:mod:`i2_helium_md.physics.collisions`) for the ion stage.
This module is the pure-physics swap-point content: three config-free,
**mass-free** functions plus the coefficient-bundle *type* they consume.
``collisions.py`` is left intact and importable -- this module is **additive
and parallel**, not a replacement.

Friction convention (unified, docs/physics.md §1)
---------------------------------------------------------------------
``gamma(v)`` is a **force coefficient** with units ``amu/ps``, defined
``gamma(v) = |F_drag(v)| / v``, so the friction force is ``gamma(v) * v`` with
**no leading mass**. The friction *rate* ``gamma/m`` [1/ps] appears only inside
the BAOAB damping exponent ``e^(-gamma*dt/m)`` (the BAOAB ion stepper, not here). Because
``gamma`` is a force coefficient, this module is **fully mass-agnostic**: it
never takes ``m``. Mass enters only at the integrator's O-step, as one explicit
division by ``m(t)``.

Governing equations (realised forms; docs/physics.md §3)
---------------------------------------------------------------------------
With ``depth = r_atom - r_droplet`` (negative inside the droplet, positive
outside -- the same convention as :func:`i2_helium_md.physics.potentials.droplet_potential`)::

    g(depth) = 0.5 * (1 - erf(depth / steepness))    # dimensionless in [0, 1]

    linear_cubic     {a [amu/ps], b [amu*ps/A^2]}:
        F_drag = g * (a*v + b*v**3)                  # amu*A/ps^2
        gamma  = g * (a + b*v**2)                    # amu/ps
    linear_quadratic {a [amu/ps], c [amu/A]}:
        F_drag = g * (a*v + c*v**2)                  # [c*v**2] = amu*A/ps^2 OK
        gamma  = g * (a + c*v)                       # [c*v]    = amu/ps     OK
    capped_cubic     {b [amu*ps/A^2], v_c [A/ps], p_tail [dimensionless]}:
        v <= v_c:  F_drag = g * b*v**3               # the LOCKED pure cubic
                   gamma  = g * b*v**2               # amu/ps
        v >  v_c:  F_drag = g * b*v_c**2 * v * (v/v_c)**p_tail
                   gamma  = g * b*v_c**2 * (v/v_c)**p_tail
                   # [b*v_c**2] = amu/ps, tail factor dimensionless -> OK
        # continuous at v_c (both branches -> b*v_c**2); p_tail = 0 is a
        # Stokes-like linear-force tail, p_tail = -1 a saturated (constant-
        # force) tail. the capped_cubic drag arm: the in-band law
        # is byte-identical to linear_cubic(a=0, b) -- the calibration lock rides
        # on it -- and only the high-v tail (above the TDDFT-calibrated band)
        # is new.

All unit checks balance to a force / force coefficient; see
``docs/physics/drag_module.md`` and docs/physics.md §3. The drag opposes
motion; these functions return the **positive magnitude** form and the consumer
applies ``-F_drag`` along ``v_hat`` at the integrator (``physics/baoab.py``).

``gamma`` is exposed via its **closed form** per form, *never* via
``|F_drag|/v``: the two are analytically equal, but the division manufactures a
``0/0`` singularity at ``v -> 0`` that the closed forms do not have
(``gamma -> g*a`` for ``linear_cubic``/``linear_quadratic``, ``-> 0`` for
``capped_cubic``).

The forms ``power_law``, ``capped_linear_quadratic``, ``pure_linear`` and the
reserved ``threshold`` were removed in handover P5 (no thesis law uses them; tag thesis-final).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

import numpy as np

from ._gates import _erf_complement


# Drag-form tags: LINEAR_CUBIC (the gated drag module; the CC bundle), LINEAR_QUADRATIC
# (docs/calibration.md (Calibration ridge); LQ and LQ_eff) and CAPPED_CUBIC (the capped_cubic
# drag arm: locked pure cubic in-band + a softened high-v tail; CC).
LINEAR_CUBIC = "linear_cubic"
LINEAR_QUADRATIC = "linear_quadratic"
CAPPED_CUBIC = "capped_cubic"

# Required coefficient keys per form (variable arity by form, §3.8).
_REQUIRED_COEFF_KEYS: dict[str, tuple[str, ...]] = {
    LINEAR_CUBIC: ("a", "b"),            # amu/ps, amu*ps/A^2
    LINEAR_QUADRATIC: ("a", "c"),        # amu/ps, amu/A
    CAPPED_CUBIC: ("b", "v_c", "p_tail"),  # amu*ps/A^2, A/ps, dimensionless
}

# The realised forms -- the single source for the loader's form acceptance and
# the driver's scope guard.
REALIZED_FORMS: tuple[str, ...] = (LINEAR_CUBIC, LINEAR_QUADRATIC, CAPPED_CUBIC)

_VALID_MASS_MODELS = ("constant", "time_resolved")

# How the coefficients were extracted (provenance, docs/calibration.md (Calibration ridge)):
# "force_balance" = Method A (direct F_drag-vs-v regression, the original
# pipeline); "trajectory_matching" = Method B (joint {a, b, E_bind} fit by
# forward-integrated trajectory RMSE); "free_form" = NOT extracted -- a
# counterfactual free-form parameter selected by a twin-scan instrument (the
# mass fields then describe the selection instrument's context and
# effective_binding_energy_I_ion_eV must be None -- no §6.5.1 joint
# calibration exists to claim).
_VALID_EXTRACTION_METHODS = ("force_balance", "trajectory_matching", "free_form")


@dataclass(frozen=True)
class DragCoefficients:
    """Form-tagged, mass-stamped drag-coefficient bundle.

    The gated drag module owns this *type*; the ``SimConfig`` enum surface and the §6.5
    ``mass_scenario`` <-> ``drag_coefficients`` consistency guard are the drag config guard.
    The module **consumes** a bundle and never constructs one from config.

    Attributes
    ----------
    form : str
        Drag-form tag, one of ``{LINEAR_CUBIC, LINEAR_QUADRATIC, CAPPED_CUBIC}``.
    coefficients : Mapping[str, float]
        Form-tagged, variable-arity coefficients. ``LINEAR_CUBIC``:
        ``{"a": <amu/ps>, "b": <amu*ps/A^2>}``; ``LINEAR_QUADRATIC``:
        ``{"a": <amu/ps>, "c": <amu/A>}``; ``CAPPED_CUBIC``: ``{"b": <amu*ps/A^2>, "v_c": <A/ps>,
        "p_tail": <dimensionless, -4 <= p_tail <= 0 (config-load guard;
        §3.5h adjudication 2026-07-29)>}``.
    extraction_mass_model : str
        How mass was treated during extraction: ``"constant"`` or
        ``"time_resolved"``. The §6.5 guard (drag config guard) reads this; the gated drag module
        only carries it.
    extraction_mass_amu : float
        The constant effective mass [amu] the coefficients were extracted
        under (or the reference value for a ``time_resolved`` ``m(t)``).
        **Provenance only** -- this module is mass-agnostic and never uses it
        in any force or gamma evaluation.
    extraction_method : str
        Provenance: ``"force_balance"`` (Method A, the original direct
        ``F_drag``-vs-``v`` regression -- the default, so legacy bundles load
        unchanged) or ``"trajectory_matching"`` (Method B, the joint
        ``{a, b, E_bind}`` forward-integration fit). Carried for the §6.5.1
        guard and artifact stamping; never used in any force evaluation.
    effective_binding_energy_I_ion_eV : float or None
        The effective droplet binding depth [eV] the coefficients were
        **jointly calibrated with** (Method B, §6.5.1 coupled pair), or
        ``None`` for a legacy bundle whose drag<->binding pairing was never
        jointly validated. **Provenance only** -- consumed by the config-load
        guard, never by this module.
    extraction_gate_steepness_angstrom : float or None
        The density/drag-gate width [A] the coefficients were extracted under
        (docs/calibration.md), or ``None`` for an unstamped bundle,
        which the config-load §6.5.2 guard reads as the legacy 14.2 A
        (gate tied to the potential width). **Provenance only.**
    bundle_id : str or None
        The drag-bundle catalog id the coefficients were loaded from (the
        stamp refit), or ``None`` for an unstamped bundle. Cross-checked
        against ``cfg.drag_bundle`` by the config-load guard. **Provenance
        only.**

    Raises
    ------
    ValueError
        On unknown form, missing required coefficients, invalid mass model,
        invalid extraction method, non-positive extraction mass,
        non-positive effective binding energy, non-positive gate stamp, or
        an empty bundle id.
    """

    form: str
    coefficients: Mapping[str, float]
    extraction_mass_model: str
    extraction_mass_amu: float
    extraction_method: str = "force_balance"
    effective_binding_energy_I_ion_eV: float | None = None
    extraction_gate_steepness_angstrom: float | None = None
    bundle_id: str | None = None

    def __post_init__(self) -> None:
        if self.form not in _REQUIRED_COEFF_KEYS:
            raise ValueError(
                f"unknown drag form {self.form!r}; expected one of "
                f"{sorted(_REQUIRED_COEFF_KEYS)}"
            )
        required = _REQUIRED_COEFF_KEYS[self.form]
        missing = [k for k in required if k not in self.coefficients]
        if missing:
            raise ValueError(
                f"form {self.form!r} requires coefficients {required}; "
                f"missing {missing}"
            )
        if self.extraction_mass_model not in _VALID_MASS_MODELS:
            raise ValueError(
                f"extraction_mass_model must be one of {_VALID_MASS_MODELS}, "
                f"got {self.extraction_mass_model!r}"
            )
        if not (self.extraction_mass_amu > 0):
            raise ValueError(
                f"extraction_mass_amu must be positive, got "
                f"{self.extraction_mass_amu!r}"
            )
        if self.extraction_method not in _VALID_EXTRACTION_METHODS:
            raise ValueError(
                f"extraction_method must be one of "
                f"{_VALID_EXTRACTION_METHODS}, got {self.extraction_method!r}"
            )
        if self.effective_binding_energy_I_ion_eV is not None and not (
            self.effective_binding_energy_I_ion_eV > 0
        ):
            raise ValueError(
                f"effective_binding_energy_I_ion_eV must be positive or None, "
                f"got {self.effective_binding_energy_I_ion_eV!r}"
            )
        if (self.extraction_method == "free_form"
                and self.effective_binding_energy_I_ion_eV is not None):
            raise ValueError(
                "extraction_method='free_form' forbids an "
                "effective_binding_energy_I_ion_eV stamp: a free-form "
                "parameter was never jointly calibrated with any binding "
                "(§6.5.1), so the stamp would claim a validation that does "
                f"not exist; got {self.effective_binding_energy_I_ion_eV!r}"
            )
        if self.extraction_gate_steepness_angstrom is not None and not (
            self.extraction_gate_steepness_angstrom > 0
        ):
            raise ValueError(
                f"extraction_gate_steepness_angstrom must be positive or None, "
                f"got {self.extraction_gate_steepness_angstrom!r}"
            )
        if self.bundle_id is not None and not (
            isinstance(self.bundle_id, str) and self.bundle_id
        ):
            raise ValueError(
                f"bundle_id must be a non-empty string or None, got "
                f"{self.bundle_id!r}"
            )


def _raise_unrealised_form(form: str) -> None:
    """Raise for a form without a branch (``DragCoefficients`` already rejects them)."""
    raise ValueError(f"unknown drag form {form!r}")


def spatial_gate(depth, steepness: float) -> np.ndarray:
    """Erf-complement spatial gate ``g(depth)`` in ``[0, 1]``.

    ``g(depth) = 0.5 * (1 - erf(depth / steepness))``: 1 deep inside
    (``depth << 0``), 0.5 at the nominal surface (``depth = 0``), 0 outside
    (``depth >> 0``). Smooth and ``C^1`` -- the continuity the discarded sharp
    boolean gate (``sharp``) lacked. Reuses the same erf/steepness machinery as
    :func:`i2_helium_md.physics.potentials.droplet_potential`, *complemented* so
    that drag turns **off** outside the droplet (``density_proportional`` collapsing to the erf complement, §5.5).

    Parameters
    ----------
    depth : array_like
        ``r_atom - r_droplet`` in Angstrom. Negative inside, positive outside.
    steepness : float
        Width of the erf transition in Angstrom (> 0); e.g.
        ``cfg.potential_steepness = 14.2``.

    Returns
    -------
    np.ndarray
        Dimensionless gate factor in ``[0, 1]``, broadcast to the shape of
        ``depth``.

    Raises
    ------
    ValueError
        If ``steepness`` is not positive.

    Notes
    -----
    Routed through the single-source :func:`i2_helium_md.physics._gates._erf_complement`
    (helium-density gate) so this drag gate and the production ``rho_He/rho_bulk`` density gate are
    one formula in one place (CLAUDE.md rule 1). No-behaviour-change refactor:
    arithmetic and the ``steepness > 0`` guard are identical to the former in-lined
    form, locked by the parity regression tests.
    """
    return _erf_complement(depth, steepness)


def drag_force(v, depth, coeffs: DragCoefficients, steepness: float) -> np.ndarray:
    """Gated drag-force magnitude ``F_drag(v, depth)`` [amu*A/ps^2].

    Per realised form::

        linear_cubic:     F_drag = g(depth) * (a*v + b*v**3)
        linear_quadratic: F_drag = g(depth) * (a*v + c*v**2)
        capped_cubic:     F_drag = g(depth) * b*v**3                (v <= v_c)
                          F_drag = g(depth) * b*v_c**2 * v * (v/v_c)**p_tail
                                                                    (v >  v_c)

    Returns the **positive magnitude** form (drag opposes motion); the consumer
    applies ``-F_drag`` along ``v_hat`` at the integrator (``physics/baoab.py``).
    ``capped_cubic`` is continuous at ``v_c`` and byte-identical to the locked
    pure cubic (``linear_cubic`` with ``a = 0``) everywhere in-band -- only the
    high-v tail above the TDDFT-calibrated band is new (capped_cubic drag arm).

    Parameters
    ----------
    v : array_like
        Speed in A/ps. Same shape as (or broadcastable with) ``depth``.
    depth : array_like
        ``r_atom - r_droplet`` in Angstrom (negative inside).
    coeffs : DragCoefficients
        Form-tagged coefficient bundle.
    steepness : float
        Gate width in Angstrom (> 0).

    Returns
    -------
    np.ndarray
        Drag-force magnitude in amu*A/ps^2.

    """
    v = np.asarray(v, dtype=float)
    g = spatial_gate(depth, steepness)
    if coeffs.form == LINEAR_CUBIC:
        a = float(coeffs.coefficients["a"])
        b = float(coeffs.coefficients["b"])
        return g * (a * v + b * v**3)
    if coeffs.form == LINEAR_QUADRATIC:
        a = float(coeffs.coefficients["a"])
        c = float(coeffs.coefficients["c"])
        return g * (a * v + c * v**2)
    if coeffs.form == CAPPED_CUBIC:
        b = float(coeffs.coefficients["b"])
        v_c = float(coeffs.coefficients["v_c"])
        p_tail = float(coeffs.coefficients["p_tail"])
        masked = _capped_cubic_tail_factor(v, v_c, p_tail)
        if masked is None:
            # In-band everywhere (includes the v_c = inf byte-identity limit):
            # exactly the locked pure cubic's arithmetic.
            return g * (b * v**3)
        tail, v_t, tail_pow = masked
        return g * np.where(tail, b * v_c**2 * v_t * tail_pow, b * v**3)
    _raise_unrealised_form(coeffs.form)


def _capped_cubic_tail_factor(v, v_c: float, p_tail: float):
    """Shared ``capped_cubic`` tail scaffold for :func:`drag_force` / :func:`drag_gamma`.

    Returns ``None`` when no sample is above the cap (the callers' in-band
    fast path, which realises the v_c = inf byte-identity limit), else the
    triple ``(tail mask, v_t = max(v, v_c), (v_t / v_c) ** p_tail)``.

    The singularity guard lives ONLY here so the two closed forms cannot
    drift apart (a one-sided edit would silently break the gamma = |F|/v
    identity the ensemble-width FDT amplitude and BAOAB O-step both ride on): any
    tail sample implies a finite v_c, and ``np.where`` evaluates BOTH
    branches, so the tail expression must be regular on the whole array --
    ``max(v, v_c) >= v_c > 0`` is a safe stand-in below the cap (discarded by
    the mask) and equals ``v`` in the tail, keeping ``p_tail = -1`` free of
    ``0**-1`` at rest. Each caller keeps its own final multiplication order
    (the delivered bitwise tail pins).
    """
    tail = v > v_c
    if not np.any(tail):
        return None
    v_t = np.maximum(v, v_c)
    return tail, v_t, (v_t / v_c) ** p_tail


def drag_gamma(v, depth, coeffs: DragCoefficients, steepness: float) -> np.ndarray:
    """Gated friction force-coefficient ``gamma(v, depth)`` [amu/ps] (closed form).

    Per realised form::

        linear_cubic:     gamma = g(depth) * (a + b*v**2)
        linear_quadratic: gamma = g(depth) * (a + c*v)
        capped_cubic:     gamma = g(depth) * b*v**2                 (v <= v_c)
                          gamma = g(depth) * b*v_c**2 * (v/v_c)**p_tail
                                                                    (v >  v_c)

    Exposed via the **closed form**, *not* ``|F_drag|/v``: analytically equal,
    but the division is singular at ``v -> 0`` where the closed forms are
    regular (``gamma -> g*a`` for ``linear_cubic``/``linear_quadratic``).
    Later consumed by *both* the O-step rate ``gamma/m`` and the FDT noise
    amplitude ``sqrt(2*gamma*kB*Teff)``; carries the **same** ``g(depth)`` as
    :func:`drag_force` (hard FDT coupling, §5.2), so the noise the future
    O-step reads is gated consistently with the drag.

    Parameters
    ----------
    v : array_like
        Speed in A/ps. Same shape as (or broadcastable with) ``depth``.
    depth : array_like
        ``r_atom - r_droplet`` in Angstrom (negative inside).
    coeffs : DragCoefficients
        Form-tagged coefficient bundle.
    steepness : float
        Gate width in Angstrom (> 0).

    Returns
    -------
    np.ndarray
        Friction force-coefficient in amu/ps. Finite at ``v = 0`` for every
        realised form within its guard-validated coefficient domain.

    """
    v = np.asarray(v, dtype=float)
    g = spatial_gate(depth, steepness)
    if coeffs.form == LINEAR_CUBIC:
        a = float(coeffs.coefficients["a"])
        b = float(coeffs.coefficients["b"])
        return g * (a + b * v**2)
    if coeffs.form == LINEAR_QUADRATIC:
        a = float(coeffs.coefficients["a"])
        c = float(coeffs.coefficients["c"])
        return g * (a + c * v)
    if coeffs.form == CAPPED_CUBIC:
        b = float(coeffs.coefficients["b"])
        v_c = float(coeffs.coefficients["v_c"])
        p_tail = float(coeffs.coefficients["p_tail"])
        masked = _capped_cubic_tail_factor(v, v_c, p_tail)
        if masked is None:
            # In-band everywhere (includes the v_c = inf byte-identity limit):
            # exactly the locked pure cubic's arithmetic. v = 0 sits on this
            # branch, so the p_tail = -1 tail never sees the rest singularity.
            return g * (b * v**2)
        tail, _v_t, tail_pow = masked
        return g * np.where(tail, b * v_c**2 * tail_pow, b * v**2)
    _raise_unrealised_form(coeffs.form)
