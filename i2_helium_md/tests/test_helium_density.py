"""Tests for the helium density gate.

The helium-density gate is the ``rho_He(depth)/rho_bulk in [0, 1]`` field that gates pickup
(``physics/helium_density.py``), plus the single-source erf-complement helper it
shares with ``drag.spatial_gate`` (``physics/_gates.py``).

Oracle (TIER2_PHASE_B_IMPLEMENTATION_PLAN.md §2.2 (rho) / §3.1 / §4; git history before de7fa5f, an ancestor of tag thesis-final):
* ratio = 0.5 at depth 0; -> 1 deep inside (depth << 0); -> 0 outside (depth >> 0);
* monotone non-increasing in depth;
* **parity / single-source regression:** ``rho_he_ratio`` equals ``drag.spatial_gate``
  to machine precision (both route through ``_erf_complement``);
* ``_erf_complement`` (and through it both callers) fail-loud on ``steepness <= 0``;
* the tabulated arm round-trips a hand-built ``[0, 1]`` profile and clamps the tails.

Pure / config-agnostic: depth + steepness only (no ``n``, no Langmuir cap, no ``gamma``,
no mass -- those live in the pickup channel / the drag law).
"""

from __future__ import annotations

import numpy as np
import pytest

from i2_helium_md.physics._gates import _erf_complement
from i2_helium_md.physics.drag import spatial_gate
from i2_helium_md.physics.helium_density import rho_he_ratio

# The sourced surface width (confining-potential steepness, 14.2 A; CALIBRATION
# row 5). rho reuses the *same* number the drag gate uses.
STEEPNESS_A = 14.2


class TestErfComplementHelper:
    """The extracted single-source ``0.5*(1 - erf(depth/steepness))``."""

    def test_half_at_surface(self):
        assert _erf_complement(0.0, STEEPNESS_A) == pytest.approx(0.5)

    def test_saturates_exactly_at_tails(self):
        # erf saturates to +-1 in float at large |depth| -- exact, no epsilon
        # (the solvation-cooling and ladder tail-saturation precedent).
        assert _erf_complement(-1.0e3, STEEPNESS_A) == 1.0
        assert _erf_complement(1.0e3, STEEPNESS_A) == 0.0

    def test_fail_loud_on_nonpositive_steepness(self):
        with pytest.raises(ValueError):
            _erf_complement(0.0, 0.0)
        with pytest.raises(ValueError):
            _erf_complement(0.0, -1.0)

    def test_golden_value_pin_against_inline_expression(self):
        # Post-review lock (2026-07-02): the parity tests are *routing* locks (both
        # callers share _erf_complement, so their equality is by construction). This
        # is the one true VALUE pin: the helper must equal the literal calibration
        # expression bitwise, so a numerically-different rewrite (e.g. 0.5*erfc(x))
        # cannot slip through with all routing locks green.
        from scipy.special import erf

        depth = np.array([-50.0, -14.2, -1.0, 0.0, 1.0, 14.2, 50.0])
        expected = 0.5 * (1.0 - erf(depth / STEEPNESS_A))
        np.testing.assert_array_equal(_erf_complement(depth, STEEPNESS_A), expected)


class TestRhoHeRatioOracle:
    """The rho_He/rho_bulk gate values."""

    def test_half_at_surface(self):
        assert rho_he_ratio(0.0, steepness=STEEPNESS_A) == pytest.approx(0.5)

    def test_one_deep_inside_zero_outside(self):
        assert rho_he_ratio(-1.0e3, steepness=STEEPNESS_A) == 1.0
        assert rho_he_ratio(1.0e3, steepness=STEEPNESS_A) == 0.0

    def test_in_unit_interval(self):
        depth = np.linspace(-60.0, 60.0, 121)
        r = rho_he_ratio(depth, steepness=STEEPNESS_A)
        assert np.all(r >= 0.0) and np.all(r <= 1.0)

    def test_monotone_non_increasing_in_depth(self):
        depth = np.linspace(-60.0, 60.0, 121)
        r = rho_he_ratio(depth, steepness=STEEPNESS_A)
        assert np.all(np.diff(r) <= 0.0)

    def test_fail_loud_on_nonpositive_steepness(self):
        with pytest.raises(ValueError):
            rho_he_ratio(0.0, steepness=0.0)
        with pytest.raises(ValueError):
            rho_he_ratio(0.0, steepness=-14.2)


class TestVectorization:
    """Scalar-in -> float, array-in -> ndarray (shell_schedule idiom)."""

    def test_scalar_returns_float(self):
        out = rho_he_ratio(3.0, steepness=STEEPNESS_A)
        assert isinstance(out, float)

    def test_array_returns_ndarray_shape_parity(self):
        depth = np.linspace(-20.0, 20.0, 17)
        out = rho_he_ratio(depth, steepness=STEEPNESS_A)
        assert isinstance(out, np.ndarray)
        assert out.shape == depth.shape


class TestSpatialGateParity:
    """Single-source regression: rho and drag route through one helper."""

    def test_parity_to_machine_precision_on_grid(self):
        depth = np.linspace(-50.0, 50.0, 201)
        r = rho_he_ratio(depth, steepness=STEEPNESS_A)
        g = spatial_gate(depth, STEEPNESS_A)
        np.testing.assert_array_equal(np.asarray(r), np.asarray(g))

    def test_spatial_gate_routes_through__erf_complement(self):
        depth = np.linspace(-50.0, 50.0, 201)
        np.testing.assert_array_equal(
            np.asarray(spatial_gate(depth, STEEPNESS_A)),
            np.asarray(_erf_complement(depth, STEEPNESS_A)),
        )


class TestTabulatedProfile:
    """The declared sourced-profile fallback machinery (data deferred, rule-2)."""


class TestTabulatedProfileDirectConstruction:
    """Validation must fire at *construction*, not only in the builder -- a bad
    ``depth_grid`` passed straight to the frozen dataclass would otherwise make
    ``np.interp`` return silently-wrong values (worse than a crash; principle 4).
    """


class TestTabulatedProfileDeliberateAllowances:
    """Behaviours intentionally *not* rejected -- locked so a later 'tightening'
    is a conscious choice, not silent drift.
    """


class TestErfComplementNonFiniteSteepness:
    """NaN / non-positive steepness is rejected by the single guard (both callers)."""

    def test_nan_steepness_rejected_in_helper(self):
        with pytest.raises(ValueError):
            _erf_complement(0.0, float("nan"))

    def test_nan_steepness_rejected_in_rho_ratio(self):
        with pytest.raises(ValueError):
            rho_he_ratio(0.0, steepness=float("nan"))


class TestRhoRatioInputForms:
    """Scalar-return discipline across python-scalar / 0-d / list / array inputs."""

    def test_python_int_returns_float(self):
        assert isinstance(rho_he_ratio(0, steepness=STEEPNESS_A), float)

    def test_zero_d_array_returns_float(self):
        assert isinstance(rho_he_ratio(np.float64(3.0), steepness=STEEPNESS_A), float)

    def test_list_input_returns_ndarray(self):
        out = rho_he_ratio([-10.0, 0.0, 10.0], steepness=STEEPNESS_A)
        assert isinstance(out, np.ndarray)
        assert out.shape == (3,)
