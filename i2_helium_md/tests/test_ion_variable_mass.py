"""Vectorised mass-shed operators of the biphasic channels.

The per-ion component forms of the cold shed and the co-moving
(continuous-velocity) shed against their scalar oracles. The anchored-schedule schedule
pre-step these tests also covered was removed in handover P5.
"""

import numpy as np
import pytest

from i2_helium_md.physics.constants import MASS_HE_AMU
from i2_helium_md.physics.mass_jump import (
    cold_shed,
    cold_shed_velocity_components,
    continuous_velocity_shed,
    continuous_velocity_shed_components,
)
from i2_helium_md.physics.shell_schedule import complex_mass_amu


# ---------------------------------------------------------------------------
# cold_shed_velocity_components vs the scalar cold_shed diagnostic oracle
# ---------------------------------------------------------------------------
class TestVectorizedColdShed:
    def test_matches_scalar_oracle_per_atom(self):
        m = complex_mass_amu(21)
        vx = np.array([1.0, -2.0])
        vy = np.array([0.5, 0.0])
        vz = np.array([0.0, 3.0])
        vxp, vyp, vzp, m_plus, dE = cold_shed_velocity_components(vx, vy, vz, m)
        for i in range(2):
            oracle = cold_shed([vx[i], vy[i], vz[i]], m)
            assert m_plus == pytest.approx(oracle.m_plus_amu)
            np.testing.assert_allclose([vxp[i], vyp[i], vzp[i]], oracle.v_plus)
            assert dE[i] == pytest.approx(oracle.dE_mass_transfer)

    def test_defect_non_positive_and_mass_drops_one_he(self):
        m = complex_mass_amu(17)
        vxp, vyp, vzp, m_plus, dE = cold_shed_velocity_components(
            np.array([2.0]), np.array([0.0]), np.array([0.0]), m,
        )
        assert m_plus == pytest.approx(complex_mass_amu(16))
        assert np.all(dE <= 0.0)

    def test_guard_rejects_mass_below_he(self):
        with pytest.raises(ValueError, match="m_he|pre-shed"):
            cold_shed_velocity_components(
                np.array([1.0]), np.array([0.0]), np.array([0.0]), 2.0,
            )


# ---------------------------------------------------------------------------
# continuous_velocity_shed_components vs the scalar production oracle
# ---------------------------------------------------------------------------
class TestVectorizedContinuousVelocityShed:
    def test_matches_scalar_oracle_per_atom(self):
        m = complex_mass_amu(21)
        vx = np.array([1.0, -2.0])
        vy = np.array([0.5, 0.0])
        vz = np.array([0.0, 3.0])
        vxp, vyp, vzp, m_plus, dE = continuous_velocity_shed_components(vx, vy, vz, m)
        for i in range(2):
            oracle = continuous_velocity_shed([vx[i], vy[i], vz[i]], m)
            assert m_plus == pytest.approx(oracle.m_plus_amu)
            np.testing.assert_array_equal([vxp[i], vyp[i], vzp[i]], oracle.v_plus)
            assert dE[i] == pytest.approx(oracle.dE_mass_transfer)

    def test_velocity_unchanged_positive_transfer_and_mass_drops_one_he(self):
        m = complex_mass_amu(17)
        vx = np.array([2.0])
        vy = np.array([0.0])
        vz = np.array([0.0])
        vxp, vyp, vzp, m_plus, dE = continuous_velocity_shed_components(vx, vy, vz, m)
        assert m_plus == pytest.approx(complex_mass_amu(16))
        np.testing.assert_array_equal(vxp, vx)
        np.testing.assert_array_equal(vyp, vy)
        np.testing.assert_array_equal(vzp, vz)
        assert np.all(dE > 0.0)

    def test_batch_vectorized_energy_uses_removed_count(self):
        m = complex_mass_amu(21)
        vx = np.array([2.0])
        vy = np.array([0.0])
        vz = np.array([0.0])
        vxp, vyp, vzp, m_plus, dE = continuous_velocity_shed_components(
            vx, vy, vz, m, n_removed=21,
        )

        np.testing.assert_array_equal(vxp, vx)
        np.testing.assert_array_equal(vyp, vy)
        np.testing.assert_array_equal(vzp, vz)
        assert m_plus == pytest.approx(complex_mass_amu(0))
        assert dE[0] == pytest.approx(0.5 * 21 * MASS_HE_AMU * 4.0)

    @pytest.mark.parametrize("bad_n_removed", [1.5, 2.0, True, None, "2", np.array([1, 2])])
    def test_batch_vectorized_rejects_non_integer_removed_count(self, bad_n_removed):
        with pytest.raises(ValueError, match="n_removed"):
            continuous_velocity_shed_components(
                np.array([1.0]),
                np.array([0.0]),
                np.array([0.0]),
                complex_mass_amu(21),
                n_removed=bad_n_removed,
            )

    def test_guard_rejects_mass_below_he(self):
        with pytest.raises(ValueError, match="m_he|pre-shed"):
            continuous_velocity_shed_components(
                np.array([1.0]), np.array([0.0]), np.array([0.0]), 2.0,
            )

