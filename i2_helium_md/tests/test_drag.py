"""Tests for i2_helium_md/physics/drag.py (Slice 1: pure gated-drag module).

Pure-physics, no stepper -- mirrors ``tests/test_collisions.py`` in spirit.
The killer test (``TestForceBalanceReproduction``) confirms the module *is* the
extracted law: re-evaluating ``drag_force`` with the in-hand 9 A {a, b} on the
extraction's own trusted-interior (v, F_drag) scatter reproduces it.

Reference values are the Method-A force-balance coefficients of both bubble sizes
(``docs/physics/drag_module.md``), kept here as literals; their export
is in git tag ``pre-drag-cleanup``.
"""

from __future__ import annotations

import inspect

import numpy as np
import pytest

from i2_helium_md.physics.drag import (
    CAPPED_CUBIC,
    LINEAR_CUBIC,
    LINEAR_QUADRATIC,
    DragCoefficients,
    drag_force,
    drag_gamma,
    spatial_gate,
)

# Both extracted bubble sizes: Method-A linear_cubic (a [amu/ps], b [amu*ps/A^2]).
CASES = ("9A", "18A")
_METHOD_A_AB = {
    "9A": (36.79962487165992, 1.3872804179164857),
    "18A": (14.555626399148123, 2.0534044239692157),
}
_METHOD_A_MEFF_AMU = 202.953908

# cfg.potential_steepness (Angstrom): the gate reuses the confining-potential
# erf width (§5.5 collapse to the erf complement).
STEEPNESS_A = 14.2


# ===========================================================================
# Fixtures / loaders
# ===========================================================================
def _load_linear_cubic_bundle(case: str) -> DragCoefficients:
    """Build the ``case`` Method-A linear_cubic bundle."""
    a, b = _METHOD_A_AB[case]
    return DragCoefficients(
        form=LINEAR_CUBIC,
        coefficients={"a": a, "b": b},
        extraction_mass_model="constant",
        extraction_mass_amu=_METHOD_A_MEFF_AMU,
    )


def test_deep_inside_gate_is_unity():
    """Sanity: a depth of -1000 A really gives g = 1."""
    assert spatial_gate(-1.0e3, STEEPNESS_A) == pytest.approx(1.0)


# ===========================================================================
# Dissipativity (docs/physics/drag_module.md) + guard-not-vacuous (§8)
# ===========================================================================
@pytest.mark.parametrize("case", CASES)
class TestDissipativity:
    def test_drag_opposes_motion_over_operating_range(self, case):
        """F_drag * v >= 0 everywhere: drag never adds energy."""
        coeffs = _load_linear_cubic_bundle(case)
        v = np.linspace(0.0, 30.0, 300)  # generous max-speed ceiling [A/ps]
        depth = np.full_like(v, -50.0)
        F = drag_force(v, depth, coeffs, STEEPNESS_A)
        assert np.all(F * v >= 0.0)

    def test_guard_not_vacuous_b_nonnegative(self, case):
        """docs/physics/drag_module.md: confirm the in-hand {a,b} actually satisfy a>0, b>=0.

        With b >= 0 there is no turnover speed v_dagger = sqrt(-a/b), so the
        dissipativity assertion above is testing a real (non-empty) condition.
        """
        coeffs = _load_linear_cubic_bundle(case)
        a = float(coeffs.coefficients["a"])
        b = float(coeffs.coefficients["b"])
        assert a > 0.0
        assert b >= 0.0


# ===========================================================================
# Spatial gate (docs/physics/drag_module.md)
# ===========================================================================
class TestSpatialGate:
    def test_limits(self):
        assert spatial_gate(-1.0e3, STEEPNESS_A) == pytest.approx(1.0)
        assert spatial_gate(0.0, STEEPNESS_A) == pytest.approx(0.5)
        assert spatial_gate(1.0e3, STEEPNESS_A) == pytest.approx(0.0)

    def test_monotone_decreasing_in_depth(self):
        depth = np.linspace(-60.0, 60.0, 500)
        g = spatial_gate(depth, STEEPNESS_A)
        assert np.all(np.diff(g) <= 0.0)

    def test_in_unit_interval(self):
        depth = np.linspace(-100.0, 100.0, 1000)
        g = spatial_gate(depth, STEEPNESS_A)
        assert np.all(g >= 0.0)
        assert np.all(g <= 1.0)

    def test_c1_continuity_matches_analytic_derivative(self):
        """C^1: central finite difference matches the analytic gate slope.

        d/d(depth) [0.5(1 - erf(depth/s))] = -exp(-(depth/s)^2)/(s*sqrt(pi)).
        """
        s = STEEPNESS_A
        depth = np.linspace(-30.0, 30.0, 61)
        h = 1.0e-5
        fd = (spatial_gate(depth + h, s) - spatial_gate(depth - h, s)) / (2.0 * h)
        analytic = -np.exp(-((depth / s) ** 2)) / (s * np.sqrt(np.pi))
        np.testing.assert_allclose(fd, analytic, atol=1e-7)

    def test_rejects_nonpositive_steepness(self):
        with pytest.raises(ValueError):
            spatial_gate(0.0, 0.0)
        with pytest.raises(ValueError):
            spatial_gate(0.0, -1.0)


# ===========================================================================
# FDT-coupling carrier: gamma carries the SAME gate as force (docs/physics/drag_module.md)
# ===========================================================================
@pytest.mark.parametrize("case", CASES)
class TestFdtCouplingCarrier:
    def test_gamma_and_force_share_gate_factor(self, case):
        coeffs = _load_linear_cubic_bundle(case)
        a = float(coeffs.coefficients["a"])
        b = float(coeffs.coefficients["b"])
        v = np.array([0.5, 2.0, 7.0, 15.0])
        for d in (-40.0, -10.0, 0.0, 5.0, 30.0):
            depth = np.full_like(v, d)
            g = spatial_gate(depth, STEEPNESS_A)
            F = drag_force(v, depth, coeffs, STEEPNESS_A)
            gam = drag_gamma(v, depth, coeffs, STEEPNESS_A)
            np.testing.assert_allclose(F, g * (a * v + b * v**3), rtol=1e-12)
            np.testing.assert_allclose(gam, g * (a + b * v**2), rtol=1e-12)
            # Gate cancels in F/gamma => v exactly (same g in both, §5.2).
            np.testing.assert_allclose(F, gam * v, rtol=1e-12)


# ===========================================================================
# Low-velocity regularity (docs/physics/drag_module.md)
# ===========================================================================
@pytest.mark.parametrize("case", CASES)
class TestLowVelocityRegularity:
    def test_gamma_finite_at_rest_equals_g_times_a(self, case):
        coeffs = _load_linear_cubic_bundle(case)
        a = float(coeffs.coefficients["a"])
        for d in (-40.0, 0.0, 10.0):
            g = spatial_gate(d, STEEPNESS_A)
            gam0 = drag_gamma(0.0, d, coeffs, STEEPNESS_A)
            assert np.isfinite(gam0)
            assert float(gam0) == pytest.approx(g * a)

    def test_closed_form_avoids_division_singularity(self, case):
        """Documented contrast: |F_drag|/v is 0/0 at rest; closed form is finite.

        For linear_cubic, F_drag -> 0 as v -> 0, so computing gamma by division
        would be 0/0. The module's closed form gives the finite g*a instead.
        None of the implemented forms diverges at rest (see
        TestFormPhaseFamilies and TestCappedCubic).
        """
        coeffs = _load_linear_cubic_bundle(case)
        assert float(drag_force(0.0, -40.0, coeffs, STEEPNESS_A)) == pytest.approx(0.0)
        assert float(drag_gamma(0.0, -40.0, coeffs, STEEPNESS_A)) > 0.0


# ===========================================================================
# Mass-agnosticism (docs/physics/drag_module.md)
# ===========================================================================
class TestMassAgnosticism:
    def test_no_function_accepts_a_mass_argument(self):
        mass_names = {"m", "mass", "mass_amu", "m_eff", "m_amu", "m_eff_amu"}
        for fn in (spatial_gate, drag_force, drag_gamma):
            params = set(inspect.signature(fn).parameters)
            assert not (params & mass_names), f"{fn.__name__} takes a mass arg"


# ===========================================================================
# Form dispatch (docs/calibration.md (Calibration ridge))
# ===========================================================================
def _bundle(form: str, coeffs: dict) -> DragCoefficients:
    return DragCoefficients(
        form=form,
        coefficients=coeffs,
        extraction_mass_model="constant",
        extraction_mass_amu=200.0,
    )


class TestFormDispatch:
    @pytest.mark.parametrize(
        "form,coeffs",
        [
            (LINEAR_QUADRATIC, {"a": 1.0, "c": 1.0}),
        ],
    )
    def test_form_phase_families_are_realised(self, form, coeffs):
        bundle = _bundle(form, coeffs)
        v = np.array([1.0, 3.0])
        depth = np.array([-10.0, -10.0])
        assert np.all(np.isfinite(drag_force(v, depth, bundle, STEEPNESS_A)))
        assert np.all(np.isfinite(drag_gamma(v, depth, bundle, STEEPNESS_A)))


# ===========================================================================
# docs/calibration.md (Calibration ridge) form-phase families: closed forms, v=0 regularity, nesting
# ===========================================================================
class TestFormPhaseFamilies:
    """linear_quadratic governing equations (docs/physics.md §3)."""

    V = np.linspace(0.2, 6.0, 25)         # away from v=0 (division is legal)
    DEPTHS = np.array([-40.0, -5.0, 0.0, 10.0])

    @pytest.mark.parametrize(
        "form,coeffs",
        [
            (LINEAR_QUADRATIC, {"a": 4.0, "c": 11.0}),
            (LINEAR_QUADRATIC, {"a": 0.0, "c": 11.0}),   # pure-quadratic
        ],
    )
    def test_gamma_closed_form_equals_force_over_v(self, form, coeffs):
        # gamma(v) = |F_drag(v)| / v away from rest -- the defining identity
        # of the force-coefficient convention; analytical, tight tolerance.
        bundle = _bundle(form, coeffs)
        for d in self.DEPTHS:
            F = drag_force(self.V, d, bundle, STEEPNESS_A)
            gam = drag_gamma(self.V, d, bundle, STEEPNESS_A)
            np.testing.assert_allclose(gam, F / self.V, rtol=1e-12)

    def test_linear_quadratic_explicit_values(self):
        # F = g*(a*v + c*v^2), gamma = g*(a + c*v) at unit gate (deep inside).
        bundle = _bundle(LINEAR_QUADRATIC, {"a": 2.0, "c": 3.0})
        d = -400.0  # gate -> 1 to round-off
        v = 2.0
        assert float(drag_force(v, d, bundle, STEEPNESS_A)) == pytest.approx(
            2.0 * v + 3.0 * v**2, rel=1e-12
        )
        assert float(drag_gamma(v, d, bundle, STEEPNESS_A)) == pytest.approx(
            2.0 + 3.0 * v, rel=1e-12
        )

    def test_linear_quadratic_gamma_finite_at_rest(self):
        # gamma -> g*a at v = 0 (closed form; division would be 0/0).
        bundle = _bundle(LINEAR_QUADRATIC, {"a": 4.0, "c": 11.0})
        for d in (-40.0, 0.0, 10.0):
            g = spatial_gate(d, STEEPNESS_A)
            gam0 = drag_gamma(0.0, d, bundle, STEEPNESS_A)
            assert np.isfinite(gam0)
            assert float(gam0) == pytest.approx(g * 4.0)

    @pytest.mark.parametrize(
        "form,coeffs",
        [
            (LINEAR_QUADRATIC, {"a": 4.0, "c": 11.0}),
        ],
    )
    def test_dissipative_and_gate_shared(self, form, coeffs):
        # Drag opposes motion (F >= 0 magnitude convention) and gamma carries
        # the SAME gate factor as the force (hard FDT coupling carrier, §5.2).
        bundle = _bundle(form, coeffs)
        for d in self.DEPTHS:
            F = drag_force(self.V, d, bundle, STEEPNESS_A)
            gam = drag_gamma(self.V, d, bundle, STEEPNESS_A)
            assert np.all(F >= 0.0)
            assert np.all(gam >= 0.0)
            np.testing.assert_allclose(F, gam * self.V, rtol=1e-12)


# ===========================================================================
# capped_cubic (Production Addendum I §I.10 Slice T1): locked in-band pure cubic
# + high-v tail gamma = b*v_c^2*(v/v_c)^p_tail, p_tail in {0, -1}
# ===========================================================================
class TestCappedCubic:
    """§I.3/§I.10 tail family: gamma = g*b*v^2 (v <= v_c), g*b*v_c^2*(v/v_c)^p
    (v > v_c); F = gamma*v. Continuous at v_c; exactly the locked pure cubic
    in-band. Analytical pins are tight (rtol 1e-12); byte-identity checks are
    exact (``==``, no tolerance) because the in-band branch must be the SAME
    arithmetic as ``linear_cubic(a=0)`` -- the calibration lock rides on it.
    """

    B = 2.0          # amu*ps/A^2 (arbitrary positive test value)
    V_C = 3.0        # A/ps
    DEPTHS = np.array([-400.0, -5.0, 0.0, 10.0])
    # speeds straddling the cap, including rest and the cap itself
    V = np.array([0.0, 0.5, 1.5, 3.0, 3.5, 4.5, 6.0])

    def _capped(self, p_tail, v_c=V_C, b=B):
        return _bundle(
            CAPPED_CUBIC, {"b": b, "v_c": v_c, "p_tail": p_tail}
        )

    # --- closed-form pins per branch (§I.10 oracle 1) ---
    def test_in_band_explicit_values(self):
        # v < v_c: F = g*b*v^3, gamma = g*b*v^2 at unit gate (deep inside).
        bundle = self._capped(p_tail=0.0)
        d, v = -400.0, 2.0
        assert float(drag_force(v, d, bundle, STEEPNESS_A)) == pytest.approx(
            self.B * v**3, rel=1e-12
        )
        assert float(drag_gamma(v, d, bundle, STEEPNESS_A)) == pytest.approx(
            self.B * v**2, rel=1e-12
        )

    def test_tail_p0_explicit_values(self):
        # p_tail = 0 (Stokes-like tail): gamma = g*b*v_c^2 constant above the
        # cap; F = g*b*v_c^2*v grows linearly.
        bundle = self._capped(p_tail=0.0)
        d, v = -400.0, 6.0
        assert float(drag_gamma(v, d, bundle, STEEPNESS_A)) == pytest.approx(
            self.B * self.V_C**2, rel=1e-12
        )
        assert float(drag_force(v, d, bundle, STEEPNESS_A)) == pytest.approx(
            self.B * self.V_C**2 * v, rel=1e-12
        )

    def test_tail_pm1_explicit_values(self):
        # p_tail = -1 (saturated/plastic tail): F = g*b*v_c^3 CONSTANT above
        # the cap; gamma = g*b*v_c^3/v falls off as 1/v.
        bundle = self._capped(p_tail=-1.0)
        d = -400.0
        F_sat = self.B * self.V_C**3
        for v in (4.0, 6.0):
            assert float(drag_force(v, d, bundle, STEEPNESS_A)) == pytest.approx(
                F_sat, rel=1e-12
            )
            assert float(drag_gamma(v, d, bundle, STEEPNESS_A)) == pytest.approx(
                F_sat / v, rel=1e-12
            )

    def test_tail_pm2_explicit_values(self):
        # p_tail = -2 (§3.5h softening tail): F = g*b*v_c^4/v falls off as
        # 1/v above the cap — an explicit exponent-law check the generic
        # identities cannot catch (an off-by-one in p_tail would survive
        # F = gamma*v and continuity-at-the-cap).
        bundle = self._capped(p_tail=-2.0)
        d = -400.0
        for v in (4.0, 6.0):
            expected_F = self.B * self.V_C**4 / v
            assert float(drag_force(v, d, bundle, STEEPNESS_A)) == pytest.approx(
                expected_F, rel=1e-12
            )
            assert float(drag_gamma(v, d, bundle, STEEPNESS_A)) == pytest.approx(
                expected_F / v, rel=1e-12
            )

    @pytest.mark.parametrize("p_tail", [0.0, -1.0, -2.0, -3.0])
    def test_continuous_at_the_cap(self, p_tail):
        # Both branches evaluate to g*b*v_c^2 at v = v_c; approach from both
        # sides agrees to first order (eps*rel band, analytical continuity).
        bundle = self._capped(p_tail=p_tail)
        d = -5.0
        g = float(spatial_gate(d, STEEPNESS_A))
        expected = g * self.B * self.V_C**2
        eps = 1e-9
        for v in (self.V_C - eps, self.V_C, self.V_C + eps):
            assert float(drag_gamma(v, d, bundle, STEEPNESS_A)) == pytest.approx(
                expected, rel=1e-6
            )

    # --- convention identities (mirror TestFormPhaseFamilies) ---
    @pytest.mark.parametrize("p_tail", [0.0, -1.0, -2.0, -3.0])
    def test_gamma_closed_form_equals_force_over_v(self, p_tail):
        bundle = self._capped(p_tail=p_tail)
        v = self.V[self.V > 0.0]  # away from rest (division is legal)
        for d in self.DEPTHS:
            F = drag_force(v, d, bundle, STEEPNESS_A)
            gam = drag_gamma(v, d, bundle, STEEPNESS_A)
            np.testing.assert_allclose(gam, F / v, rtol=1e-12)

    @pytest.mark.parametrize("p_tail", [0.0, -1.0, -2.0, -3.0])
    def test_dissipative_and_gate_shared(self, p_tail):
        # F >= 0 (magnitude convention) and gamma carries the SAME gate factor
        # as the force (hard FDT coupling carrier, §5.2).
        bundle = self._capped(p_tail=p_tail)
        for d in self.DEPTHS:
            F = drag_force(self.V, d, bundle, STEEPNESS_A)
            gam = drag_gamma(self.V, d, bundle, STEEPNESS_A)
            assert np.all(F >= 0.0)
            assert np.all(gam >= 0.0)
            np.testing.assert_allclose(F, gam * self.V, rtol=1e-12)

    @pytest.mark.parametrize("p_tail", [0.0, -1.0, -2.0, -3.0])
    def test_gamma_at_rest_is_zero(self, p_tail):
        # v = 0 sits on the in-band pure-cubic branch: gamma -> 0 regularly
        # (the p_tail = -1 tail formula is never evaluated at rest).
        bundle = self._capped(p_tail=p_tail)
        gam0 = drag_gamma(0.0, -40.0, bundle, STEEPNESS_A)
        assert float(gam0) == 0.0

    @pytest.mark.parametrize("p_tail", [0.0, -1.0, -2.0, -3.0])
    def test_no_floating_point_warnings_across_the_cap(self, p_tail):
        # Mixed-speed arrays (rest + in-band + tail) and v_c = inf must never
        # touch a singular intermediate (0**-1, inf/inf): errstate-raise makes
        # any such leak a hard failure.
        for v_c in (self.V_C, np.inf):
            bundle = self._capped(p_tail=p_tail, v_c=v_c)
            with np.errstate(all="raise"):
                F = drag_force(self.V, -5.0, bundle, STEEPNESS_A)
                gam = drag_gamma(self.V, -5.0, bundle, STEEPNESS_A)
            assert np.all(np.isfinite(F))
            assert np.all(np.isfinite(gam))

    # --- §I.10 oracle 2: v_c = inf (or >= v_max) byte-identity with the
    # --- locked pure cubic. Exact ``==``: same arithmetic, not "close".
    @pytest.mark.parametrize("p_tail", [0.0, -1.0, -2.0, -3.0])
    @pytest.mark.parametrize("v_c", [np.inf, 6.0])  # 6.0 == max(V) >= v_max
    def test_vc_at_or_above_vmax_is_byte_identical_to_pure_cubic(
        self, p_tail, v_c
    ):
        b = 2.5153509  # the locked shared_pure_cubic scale (§I.3)
        capped = self._capped(p_tail=p_tail, v_c=v_c, b=b)
        pure = _bundle(LINEAR_CUBIC, {"a": 0.0, "b": b})
        for d in self.DEPTHS:
            F_capped = drag_force(self.V, d, capped, STEEPNESS_A)
            F_pure = drag_force(self.V, d, pure, STEEPNESS_A)
            assert np.array_equal(F_capped, F_pure)
            gam_capped = drag_gamma(self.V, d, capped, STEEPNESS_A)
            gam_pure = drag_gamma(self.V, d, pure, STEEPNESS_A)
            assert np.array_equal(gam_capped, gam_pure)

    def test_in_band_speeds_byte_identical_below_finite_cap(self):
        # Even with a finite in-range cap, every v <= v_c is the SAME
        # arithmetic as the locked pure cubic (the calibration in-band lock).
        b = 2.5153509
        capped = self._capped(p_tail=-1.0, v_c=self.V_C, b=b)
        pure = _bundle(LINEAR_CUBIC, {"a": 0.0, "b": b})
        v = self.V[self.V <= self.V_C]
        for d in self.DEPTHS:
            assert np.array_equal(
                drag_force(v, d, capped, STEEPNESS_A),
                drag_force(v, d, pure, STEEPNESS_A),
            )
            assert np.array_equal(
                drag_gamma(v, d, capped, STEEPNESS_A),
                drag_gamma(v, d, pure, STEEPNESS_A),
            )

    def test_missing_coefficients_rejected(self):
        with pytest.raises(ValueError, match="missing"):
            _bundle(CAPPED_CUBIC, {"b": 2.0})  # no v_c, no p_tail


# ===========================================================================
# Coefficient-bundle type validation (docs/physics/drag_module.md)
# ===========================================================================
class TestDragCoefficientsType:
    @pytest.mark.parametrize("case", CASES)
    def test_carries_extraction_metadata(self, case):
        c = _load_linear_cubic_bundle(case)
        assert c.form == LINEAR_CUBIC
        assert c.extraction_mass_model == "constant"
        assert set(c.coefficients) >= {"a", "b"}
        # Mass stamp is read from the export's meff_amu = I + 19 He (~203 amu).
        assert c.extraction_mass_amu == pytest.approx(126.90447 + 19 * 4.002602)

    def test_rejects_unknown_form(self):
        with pytest.raises(ValueError):
            DragCoefficients("nope", {"a": 1.0, "b": 1.0}, "constant", 200.0)

    def test_rejects_missing_coefficients(self):
        with pytest.raises(ValueError):
            DragCoefficients(LINEAR_CUBIC, {"a": 1.0}, "constant", 200.0)

    def test_rejects_bad_mass_model(self):
        with pytest.raises(ValueError):
            DragCoefficients(LINEAR_CUBIC, {"a": 1.0, "b": 1.0}, "weird", 200.0)

    def test_rejects_nonpositive_mass(self):
        with pytest.raises(ValueError):
            DragCoefficients(LINEAR_CUBIC, {"a": 1.0, "b": 1.0}, "constant", 0.0)

    def test_extraction_method_defaults_to_force_balance(self):
        # Legacy construction signature unchanged -> Method-A provenance with
        # no jointly-validated binding (None, handled by the §6.5.1 guard).
        c = DragCoefficients(LINEAR_CUBIC, {"a": 1.0, "b": 1.0}, "constant", 200.0)
        assert c.extraction_method == "force_balance"
        assert c.effective_binding_energy_I_ion_eV is None

    def test_trajectory_matching_carries_binding(self):
        c = DragCoefficients(
            LINEAR_CUBIC,
            {"a": 1.0, "b": 1.0},
            "constant",
            200.0,
            extraction_method="trajectory_matching",
            effective_binding_energy_I_ion_eV=0.2,
        )
        assert c.extraction_method == "trajectory_matching"
        assert c.effective_binding_energy_I_ion_eV == 0.2

    def test_rejects_unknown_extraction_method(self):
        with pytest.raises(ValueError, match="extraction_method"):
            DragCoefficients(
                LINEAR_CUBIC,
                {"a": 1.0, "b": 1.0},
                "constant",
                200.0,
                extraction_method="hand_tuned",
            )

    def test_rejects_nonpositive_binding(self):
        with pytest.raises(ValueError, match="effective_binding_energy"):
            DragCoefficients(
                LINEAR_CUBIC,
                {"a": 1.0, "b": 1.0},
                "constant",
                200.0,
                effective_binding_energy_I_ion_eV=0.0,
            )


class TestSpatialGateSingleSource:
    """Slice-rho single-source regression: ``spatial_gate`` routes through the
    shared ``_gates._erf_complement`` helper (no re-inlined erf formula), so the
    drag gate and the production ``rho_He/rho_bulk`` density gate stay one formula in
    one place. Locks the calibration no-behaviour-change refactor from the drag side.
    """

    def test_spatial_gate_equals_erf_complement_on_grid(self):
        from i2_helium_md.physics._gates import _erf_complement

        depth = np.linspace(-60.0, 60.0, 241)
        np.testing.assert_array_equal(
            np.asarray(spatial_gate(depth, STEEPNESS_A)),
            np.asarray(_erf_complement(depth, STEEPNESS_A)),
        )

    def test_spatial_gate_still_fails_loud_on_nonpositive_steepness(self):
        # The guard moved into _erf_complement; spatial_gate must still raise.
        with pytest.raises(ValueError):
            spatial_gate(0.0, 0.0)
        with pytest.raises(ValueError):
            spatial_gate(0.0, -1.0)


class TestFreeFormProvenance:
    """The ``free_form`` extraction-method vocabulary of DragCoefficients."""

    A = 27.5  # amu/ps

    def test_free_form_extraction_method_accepted(self):
        # The ring bundles carry the honest provenance vocabulary.
        bundle = DragCoefficients(
            form=LINEAR_CUBIC,
            coefficients={"a": self.A, "b": 0.0},
            extraction_mass_model="constant",
            extraction_mass_amu=202.953908,
            extraction_method="free_form",
            effective_binding_energy_I_ion_eV=None,
        )
        assert bundle.extraction_method == "free_form"

    def test_free_form_forbids_binding_stamp(self):
        # A free-form parameter was never jointly calibrated with any
        # binding: a stamp would claim a nonexistent §6.5.1 validation.
        with pytest.raises(ValueError, match="free_form"):
            DragCoefficients(
                form=LINEAR_CUBIC,
                coefficients={"a": self.A, "b": 0.0},
                extraction_mass_model="constant",
                extraction_mass_amu=202.953908,
                extraction_method="free_form",
                effective_binding_energy_I_ion_eV=0.1168,
            )
