"""Helium density gate ``rho_He(depth)/rho_bulk in [0, 1]`` (Production Phase-B Slice rho).

The occupancy field that gates the pickup channel (Slice P): the local He density,
normalised to bulk, as a function of the ion's depth below the droplet surface. It
is the first, fully-independent Phase-B build unit -- pure, config-agnostic, and
mass-agnostic (``depth`` + ``steepness`` only; no ``n``, no Langmuir cap, no
``gamma``, no mass). Slice P *mocks* it; the generative driver (Phase C) threads it.

Encoded form (docs/physics.md §3, density gate)
-------------------------------------------------------------
With ``depth = r_atom - r_droplet`` (negative inside the droplet, positive
outside)::

    rho_He(depth) / rho_bulk = 0.5 * (1 - erf(depth / steepness))    # in [0, 1]

-> 1 deep inside (``depth << 0``), 0.5 at the nominal surface (``depth = 0``),
-> 0 outside (``depth >> 0``, ion exit -> pickup rate lambda -> 0 -> termination).

This reuses the **same** erf-complement form as the drag spatial gate, routed
through the single-source helper :func:`i2_helium_md.physics._gates._erf_complement`
so the density and drag surfaces are one formula in one place (CLAUDE.md rule 1).
rho is kept a *distinct* quantity feeding P -- its role (occupancy/capture gate) is
independent of the drag law. The profile is the analytic erf complement; the
tabulated sourced-profile fallback (never filled with data) was removed in
handover P5.

Vectorised: scalar-in -> float-out, array-in -> ndarray-out (the ``shell_schedule`` /
``dissociation_ladder`` idiom).
"""

from __future__ import annotations

import numpy as np

from ._gates import _erf_complement


def rho_he_ratio(depth, *, steepness: float) -> float | np.ndarray:
    """``rho_He(depth)/rho_bulk in [0, 1]`` -- the erf-complement occupancy gate.

    Parameters
    ----------
    depth : array_like
        ``r_atom - r_droplet`` in Angstrom (negative inside, positive outside).
    steepness : float
        Width of the erf transition in Angstrom (``> 0``). **No default** --
        mirrors :func:`i2_helium_md.physics.drag.spatial_gate`; the Phase-C driver
        passes ``drag_gate_steepness(cfg)`` (3.5 A for the thesis laws under
        ``erf_independent``; ``cfg.potential_steepness`` under the legacy gates)
        so density and drag see the *same* surface.

    Returns
    -------
    float or np.ndarray
        Dimensionless ratio in ``[0, 1]``: ``float`` for scalar ``depth``,
        ``ndarray`` (shape of ``depth``) otherwise.

    Raises
    ------
    ValueError
        If ``steepness`` is not positive (propagated from ``_erf_complement``).
    """
    out = _erf_complement(depth, steepness)
    return float(out) if np.ndim(depth) == 0 else out
