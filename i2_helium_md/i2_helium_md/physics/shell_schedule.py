"""I+He_n complex mass and the first-shell count.

The anchored He-shell schedule that gave this module its name was
removed in handover P5 (Anchored-schedule is retired). What stays is shared by the
biphasic production path and the post-processing:

* :data:`ANCHOR_N_START` -- the full first shell, ``n* = 21`` He, the shell
  count every biphasic ion is born with under ``initial_shell_model="full"``
  and the reference of the density-tied birth shell;
* :func:`complex_mass_amu` -- ``m(n) = MASS_I_ION_AMU + n*MASS_HE_AMU`` [amu].

``MASS_I_ION_AMU = 126.90`` is the shell-model iodine-ion reference,
intentionally distinct from the MD ``MASS_I_AMU = 127.0`` (see ``constants.py``).
"""

from __future__ import annotations

import numpy as np

from .constants import MASS_HE_AMU, MASS_I_ION_AMU

#: The full first shell [He atoms] (9 A TDDFT anchor, author-confirmed).
ANCHOR_N_START: int = 21


def complex_mass_amu(n) -> np.ndarray | float:
    """I+He_n complex mass [amu] at integer shell count ``n``.

    ``m(n) = MASS_I_ION_AMU + n*MASS_HE_AMU``. Accepts a scalar or an array;
    returns the same shape (scalar in -> float out).
    """
    m = MASS_I_ION_AMU + np.asarray(n, dtype=float) * MASS_HE_AMU
    return float(m) if np.ndim(n) == 0 else m
