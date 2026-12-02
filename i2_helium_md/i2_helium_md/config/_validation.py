"""Shared reject arms of the config-load guards (typo guard, pairing guard)."""

from __future__ import annotations


def _reject_unknown_enum(value: object, known: tuple, *, field: str) -> None:
    """Fail-loud on an unrecognised string-enum selector (CLAUDE.md principle 4).

    ``Literal`` type hints are not runtime-enforced, so every interchangeable
    string-enum ``SimConfig`` field (``drag_form``, ``dissociation_ladder``,
    ``cooling_spatial_gate``, ...)
    is typo-guarded at config-load against its ``_KNOWN_*`` tuple. This is the single
    shared reject arm; each caller passes its own ``field`` name so the message stays
    field-specific (byte-identical to the per-field copies it replaces).

    Raises
    ------
    ValueError
        When ``value`` is not in ``known``.
    """
    if value not in known:
        raise ValueError(f"unknown {field} {value!r}; expected one of {known}")


def _require_pairing(
    *, field: str, value: object, trigger: object,
    dep_field: str, dep_value: object, actual: object, reason: str,
) -> None:
    """Enforce the no-silent-inert pairing convention (the shell-dressing and E0-dressing arms, E2 arm (c)).

    Several interchangeable arms are read by only one upstream configuration --
    a biphasic-seed law, or the coulomb translation's drag O-step. When the
    advertised arm (``value == trigger``) is selected but its consumer is absent
    (``actual != dep_value``), the arm would be silently inert; refuse loudly
    instead. This is the single shared pairing arm (the ``_reject_unknown_enum``
    idiom for the typo guard); each caller passes its ``reason`` so the message
    stays field-specific. Centralising it keeps the three guards (shell dressing, E0 dressing, E2) from
    drifting apart when the convention changes.

    Raises
    ------
    ValueError
        When ``value == trigger`` and ``actual != dep_value``.
    """
    if value == trigger and actual != dep_value:
        raise ValueError(
            f"{field}={trigger!r} requires {dep_field}={dep_value!r}: {reason}; "
            f"got {dep_field}={actual!r}."
        )
