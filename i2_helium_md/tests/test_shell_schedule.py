"""Tests for i2_helium_md/physics/shell_schedule.py: the complex mass and the first shell.

The Tier-1a anchored schedule and its tests were removed in handover P5. The
Sec.10 pre-shed masses of TIER1A_IMPLEMENTATION_PLAN.md (tag thesis-final) stay a loose oracle:
they are internally rounded (the ``n=19`` row is pinned to ``m_eff =
202.953908``, which uses the iodine mass 126.9045), so they sit up to ~5e-3 amu
off the ``126.90 + n*4.0026`` formula this module uses.
"""

from __future__ import annotations

import numpy as np
import pytest

from i2_helium_md.physics.constants import MASS_HE_AMU, MASS_I_ION_AMU
from i2_helium_md.physics.shell_schedule import ANCHOR_N_START, complex_mass_amu

# Sec.10 pre-shed masses, n = 21 -> 15.
ORACLE_PRESHED_MASSES = (
    210.955, 206.952, 202.954, 198.951, 194.949, 190.946, 186.939,
)


def test_first_shell_is_21():
    assert ANCHOR_N_START == 21


def test_mass_is_ion_plus_n_helium():
    for n in (0, 1, 14, 21):
        assert complex_mass_amu(n) == pytest.approx(MASS_I_ION_AMU + n * MASS_HE_AMU,
                                                    rel=1e-12)


def test_masses_match_the_sec10_table_within_rounding():
    masses = [complex_mass_amu(n) for n in range(21, 14, -1)]
    np.testing.assert_allclose(masses, ORACLE_PRESHED_MASSES, atol=5e-3)


def test_scalar_in_float_out_array_keeps_shape():
    assert isinstance(complex_mass_amu(21), float)
    out = complex_mass_amu(np.array([[0, 1], [2, 3]]))
    assert out.shape == (2, 2)
