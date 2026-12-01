"""A drag law of your own, shared by ``gen_custom_run.py`` and ``gen_calibration_runs.py``.

Also the pairing warnings such a law brings (hidden when accepted) and the check
of a run script's ``RUN_NAME``.

A law is either a thesis law's bundle unchanged, the bundle with single coefficients
replaced, or a form with coefficients of your own. A law whose coefficients were set
here did not come from a bundle, so it is stored as ``drag_bundle = "custom"``
(``config.CUSTOM_DRAG_BUNDLE``) with no calibration stamps, and the binding and gate
pairing checks warn instead of refusing (docs/custom_run.md).

Forms and units (``physics.drag``): gamma(v) = |F_drag(v)| / v [amu/ps];
``linear_quadratic`` {a [amu/ps], c [amu/A]}, ``linear_cubic`` {a [amu/ps],
b [amu*ps/A^2]}, ``capped_cubic`` {b [amu*ps/A^2], v_c [A/ps], p_tail}.
"""

from __future__ import annotations

import contextlib
import dataclasses
import warnings
from collections.abc import Iterable, Iterator, Mapping

from i2_helium_md.config import CUSTOM_DRAG_BUNDLE, SimConfig
from i2_helium_md.physics.drag import DragCoefficients

#: The drag forms a custom law can take.
DRAG_FORMS = ("linear_quadratic", "linear_cubic", "capped_cubic")


def custom_law(
    base_coeffs: DragCoefficients,
    *,
    coeff_overrides: Mapping[str, float] | None,
    drag_form: str | None,
    drag_coeffs: Mapping[str, float] | None,
) -> tuple[str, dict[str, float]] | None:
    """The law the settings ask for, or ``None`` for the base law unchanged.

    What is filled in decides: ``drag_form`` set is a law of your own
    (``drag_form`` with ``drag_coeffs``); otherwise the base law, changed by
    ``coeff_overrides`` if any are given. Setting both contradicts itself.

    Parameters
    ----------
    base_coeffs : DragCoefficients
        The base law's coefficients (a thesis bundle).
    coeff_overrides : mapping or None
        Coefficients of the base law to replace; keys must be coefficients of its
        form. Empty or ``None`` keeps the base law.
    drag_form : str or None
        Form of a law of your own, one of :data:`DRAG_FORMS`; ``None`` keeps the
        base law's.
    drag_coeffs : mapping or None
        Every coefficient of ``drag_form``; checked when the law is built into a
        config (``DragCoefficients``) and validated (``check_drag_config``).

    Returns
    -------
    tuple of (str, dict) or None
        ``(form, coefficients)`` of a law set here, ``None`` for the base law.

    Raises
    ------
    ValueError
        On an unknown form, ``drag_form`` together with ``coeff_overrides``,
        ``drag_coeffs`` without ``drag_form``, or a coefficient override that is not
        a coefficient of the base law's form.
    """
    if drag_form is not None:
        if coeff_overrides:
            raise ValueError(
                "set DRAG_FORM (a law of your own) or COEFF_OVERRIDES (a change to "
                "BASE_LAW), not both")
        if drag_form not in DRAG_FORMS:
            raise ValueError(f"DRAG_FORM must be one of {list(DRAG_FORMS)}, got {drag_form!r}")
        return drag_form, {k: float(v) for k, v in (drag_coeffs or {}).items()}
    if drag_coeffs:
        raise ValueError("DRAG_COEFFS needs DRAG_FORM, the form they belong to")
    if not coeff_overrides:
        return None
    unknown = sorted(set(coeff_overrides) - set(base_coeffs.coefficients))
    if unknown:
        raise ValueError(
            f"COEFF_OVERRIDES keys {unknown} are not coefficients of the base law's form "
            f"{base_coeffs.form!r}; its coefficients are {sorted(base_coeffs.coefficients)}")
    coefficients = {**base_coeffs.coefficients,
                    **{k: float(v) for k, v in coeff_overrides.items()}}
    return base_coeffs.form, coefficients


def with_custom_law(cfg: SimConfig, form: str, coefficients: Mapping[str, float]) -> SimConfig:
    """``cfg`` running the law ``form`` / ``coefficients``, labelled ``"custom"``.

    The coefficients carry no calibration stamps; their extraction mass is the run's
    ``m_eff_amu`` (constant), so a fixed-mass run has a consistent mass pairing.
    ``allow_unvalidated_binding_pairing`` and ``allow_inconsistent_gate_pairing``
    are set: the law was never calibrated with this binding or gate width.

    Parameters
    ----------
    cfg : SimConfig
        The run, with its final mass.
    form : str
        One of :data:`DRAG_FORMS`.
    coefficients : mapping
        The form's coefficients (units in the module docstring).

    Returns
    -------
    SimConfig
        Not validated.

    Raises
    ------
    ValueError
        On a missing coefficient of ``form`` (``DragCoefficients``).
    """
    return dataclasses.replace(
        cfg, drag_form=form, drag_bundle=CUSTOM_DRAG_BUNDLE,
        drag_coefficients=DragCoefficients(
            form=form, coefficients=dict(coefficients), extraction_mass_model="constant",
            extraction_mass_amu=cfg.m_eff_amu),
        allow_unvalidated_binding_pairing=True, allow_inconsistent_gate_pairing=True)


#: Start of each pairing warning of ``config.drag.check_drag_config`` (regex). A
#: pairing check warns instead of refusing only when the run allows it, so these
#: warnings carry no news; the run scripts hide them (:func:`hidden_pairing_warnings`)
#: and name them in one line.
PAIRING_WARNINGS: dict[str, str] = {
    "mass": r"inconsistent mass<->coefficient pairing",
    "binding": r"drag<->binding pairing",
    "gate": r"drag-gate <-> (bundle|law) pairing",
}
_PAIRING_FLAGS = {
    "mass": "allow_inconsistent_mass_pairing",
    "binding": "allow_unvalidated_binding_pairing",
    "gate": "allow_inconsistent_gate_pairing",
}


def accepted_pairings(cfg: SimConfig) -> tuple[str, ...]:
    """Labels of the pairing checks ``cfg`` allows (``"mass"``, ``"binding"``, ``"gate"``).

    Each is allowed by the base law's preset, or by the run script for a custom law,
    a changed binding or a changed gate width.
    """
    return tuple(label for label, flag in _PAIRING_FLAGS.items() if getattr(cfg, flag))


@contextlib.contextmanager
def hidden_pairing_warnings(labels: Iterable[str]) -> Iterator[None]:
    """Hide the pairing warnings of ``labels`` (keys of :data:`PAIRING_WARNINGS`).

    Every other warning still shows.
    """
    with warnings.catch_warnings():
        for label in labels:
            warnings.filterwarnings("ignore", message=PAIRING_WARNINGS[label],
                                    category=RuntimeWarning)
        yield


def check_run_name(run_name: str) -> str:
    """``run_name`` if it is a plain directory name (the ``RUN_NAME`` of a run script).

    Raises
    ------
    ValueError
        If ``run_name`` is empty, ``.``/``..`` or contains a path separator.
    """
    if not run_name or run_name in (".", "..") or any(c in run_name for c in "/\\"):
        raise ValueError(f"RUN_NAME must be a plain directory name, got {run_name!r}")
    return run_name
