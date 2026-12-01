"""Method-B trajectory matching: the ``lq_fixed_c`` ridge fit and the form objective.

Optimizer and objective tests run against a **stub** ``run_fn`` (no MD): the
stub synthesizes an ion-checkpoint-like object whose ensemble-mean |v2|
deviates from the reference linearly in the two coefficients and E, so the
objective has a unique known minimum. One wiring test runs a single real
objective evaluation on a tiny (N=2, 0.2 ps) drag run with a synthetic neutral
checkpoint. The force-balance, shared-fit and form-discrimination tests went
with that code in handover P5.
"""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from i2_helium_md import single_pulse_N2000_drag
from i2_helium_md.extraction.trajectory_matching import (
    CaseSetup,
    E_BIND_STATIC_EV,
    LQ_FIXED_C,
    evaluate_form_objective,
    evaluate_joint_form_objective,
    fit_form_trajectory_matching,
)

# Reuse the ion-driver rewiring synthetic neutral end-state (same cross-test reuse
# precedent as test_run_directory -> test_checkpoint).
from .test_drag_defaults import drag_cfg  # type: ignore
from .test_ion_drag_smoke import _synthetic_neutral  # type: ignore

# The linear_cubic stub's known optimum (a* [amu/ps], b* [amu*ps/A^2], E* [eV]);
# test_srho_refit reuses it with _make_stub_run_fn.
_TRUE = (14.0, 2.0, 0.20)

# linear_quadratic stub optimum (a*, c*, E*).
_LQ_TRUE = (4.0, 11.0, 0.20)


def _make_stub_run_fn(t_grid, ref_speed, *, trap_above_e_eV=None, true=_TRUE):
    """Stub ``run_fn(cfg, neutral)`` with an analytic objective landscape.

    Mean |v2|(t) = ref(t) + 0.05*(a-a*)*1 + 0.5*(b-b*)*sin + 2.0*(E-E*)*ramp,
    three linearly independent deviations -> the in-window RMSE is uniquely
    minimized (at 0) at ``true`` (default ``_TRUE``). If ``trap_above_e_eV``
    is set, candidate bindings above it place the ions at the droplet surface
    with no escape (depth 0 < 2*steepness), exercising the penalty branch.
    """
    t_grid = np.asarray(t_grid, dtype=float)
    ref_speed = np.asarray(ref_speed, dtype=float)
    T = t_grid.size
    f_const = np.ones(T)
    f_sin = np.sin(np.linspace(0.0, 2.0 * np.pi, T))
    f_ramp = np.linspace(-1.0, 1.0, T)

    def run_fn(cfg, neutral):
        a = float(cfg.drag_coefficients.coefficients["a"])
        b = float(cfg.drag_coefficients.coefficients["b"])
        e = float(cfg.binding_energy_I_ion_eV)
        speed = (
            ref_speed
            + 0.05 * (a - true[0]) * f_const
            + 0.5 * (b - true[1]) * f_sin
            + 2.0 * (e - true[2]) * f_ramp
        )
        n = 1  # one molecule -> atoms [0] = I1, [1] = I2
        velocities_x = np.vstack([speed, speed])  # both atoms along +x
        zeros = np.zeros((2 * n, T))
        radius = 30.0
        trapped = trap_above_e_eV is not None and e > trap_above_e_eV
        # Escaped: depth = 3*steepness > 2*steepness with v_r > 0.
        # Trapped: depth = 0 (at the surface, inside the gate band).
        r_final = radius if trapped else radius + 3.0 * cfg.drag_gate_steepness
        positions_x = np.full((2 * n, T), r_final)
        return SimpleNamespace(
            num_molecules=n,
            time_ps=t_grid,
            velocities_x=velocities_x,
            velocities_y=zeros.copy(),
            velocities_z=zeros.copy(),
            positions_x=positions_x,
            positions_y=zeros.copy(),
            positions_z=zeros.copy(),
            droplet_radii_angstrom=np.full(2 * n, radius),
        )

    return run_fn


@pytest.fixture
def joint_grid():
    t_grid = np.linspace(2.0, 12.0, 50)
    ref_speed = np.full(50, 3.5)
    return t_grid, ref_speed


def _make_form_stub_run_fn(
    t_grid, ref_speed, *, keys, true, trap_above_e_eV=None
):
    """Form-generic stub: deviations linear in the two form coefficients + E.

    Mirrors :func:`_make_stub_run_fn` with the coefficient keys parameterized
    (for example ``("a", "c")`` for linear_quadratic).
    """
    t_grid = np.asarray(t_grid, dtype=float)
    ref_speed = np.asarray(ref_speed, dtype=float)
    T = t_grid.size
    f_const = np.ones(T)
    f_sin = np.sin(np.linspace(0.0, 2.0 * np.pi, T))
    f_ramp = np.linspace(-1.0, 1.0, T)

    def run_fn(cfg, neutral):
        k1 = float(cfg.drag_coefficients.coefficients[keys[0]])
        k2 = float(cfg.drag_coefficients.coefficients[keys[1]])
        e = float(cfg.binding_energy_I_ion_eV)
        speed = (
            ref_speed
            + 0.05 * (k1 - true[0]) * f_const
            + 0.5 * (k2 - true[1]) * f_sin
            + 2.0 * (e - true[2]) * f_ramp
        )
        n = 1
        velocities_x = np.vstack([speed, speed])
        zeros = np.zeros((2 * n, T))
        radius = 30.0
        trapped = trap_above_e_eV is not None and e > trap_above_e_eV
        r_final = radius if trapped else radius + 3.0 * cfg.drag_gate_steepness
        positions_x = np.full((2 * n, T), r_final)
        return SimpleNamespace(
            num_molecules=n,
            time_ps=t_grid,
            velocities_x=velocities_x,
            velocities_y=zeros.copy(),
            velocities_z=zeros.copy(),
            positions_x=positions_x,
            positions_y=zeros.copy(),
            positions_z=zeros.copy(),
            droplet_radii_angstrom=np.full(2 * n, radius),
        )

    return run_fn


def _form_joint_setups(t_grid, ref_speed, *, keys, true_by_case):
    """Two-case (or one-case) stub context for the §10 form-phase fits."""
    setups, stubs = {}, {}
    for case, true in true_by_case.items():
        setups[case] = CaseSetup(
            case=case,
            cfg_base=drag_cfg(),   # the gate the stub reads; no MD runs
            neutral=case,  # dispatch marker, as in _joint_setups
            t_ref_ps=t_grid,
            ref_speed_Aps=ref_speed,
            window=(float(t_grid[0]), float(t_grid[-1])),
            a0=1.0,  # unused by the form-phase fits (anchors are explicit)
            b0=1.0,
            reference_path=Path(f"synthetic_{case}.csv"),
        )
        stubs[case] = _make_form_stub_run_fn(
            t_grid, ref_speed, keys=keys, true=true
        )

    def run_fn(cfg, neutral):
        return stubs[neutral](cfg, neutral)

    return setups, run_fn


class TestFormObjective:
    def test_zero_objective_at_true_params(self, joint_grid):
        t_grid, ref_speed = joint_grid
        setups, run_fn = _form_joint_setups(
            t_grid, ref_speed, keys=("a", "c"), true_by_case={"18A": _LQ_TRUE}
        )
        res = evaluate_form_objective(
            "linear_quadratic", {"a": _LQ_TRUE[0], "c": _LQ_TRUE[1]}, _LQ_TRUE[2],
            setups["18A"], run_fn=run_fn,
        )
        assert res.objective == pytest.approx(0.0, abs=1e-12)
        assert res.escape_fraction == 1.0
        assert res.form == "linear_quadratic"

    def test_joint_case_key_mismatch_raises(self, joint_grid):
        t_grid, ref_speed = joint_grid
        setups, run_fn = _form_joint_setups(
            t_grid, ref_speed, keys=("a", "c"), true_by_case={"18A": _LQ_TRUE}
        )
        with pytest.raises(ValueError, match="do not match"):
            evaluate_joint_form_objective(
                "linear_quadratic", {"a": 4.0, "c": 11.0}, {"9A": 0.2},
                setups, run_fn=run_fn,
            )


class TestFormFit:
    def test_lq_fixed_c_holds_c_and_recovers_a_and_e(self, joint_grid):
        # Ridge point: c is pinned at the anchor, {a, E} are fitted.
        # Stub optimum at the pinned c, so the true (a, E) is recoverable.
        t_grid, ref_speed = joint_grid
        setups, run_fn = _form_joint_setups(
            t_grid, ref_speed, keys=("a", "c"), true_by_case={"18A": _LQ_TRUE},
        )
        fit = fit_form_trajectory_matching(
            setups["18A"], variant=LQ_FIXED_C,
            anchors={"a0": 5.0, "c_fixed": _LQ_TRUE[1]},
            run_fn=run_fn, maxfev_per_start=400, extra_starts=False,
            prescan_e_bind_eV=np.linspace(0.05, 0.305, 8),
        )
        assert fit.form == "linear_quadratic"
        assert fit.best.coefficients["c"] == _LQ_TRUE[1]  # fixed, not fitted
        assert fit.best.coefficients["a"] == pytest.approx(_LQ_TRUE[0], rel=0.01)
        assert fit.best.e_bind_eV["18A"] == pytest.approx(_LQ_TRUE[2], abs=0.005)

    def test_lq_fixed_c_zero_is_the_linear_seam(self, joint_grid):
        # c_fixed = 0 is allowed (the linear end) and stays exactly 0.
        t_grid, ref_speed = joint_grid
        true = (4.0, 0.0, 0.20)
        setups, run_fn = _form_joint_setups(
            t_grid, ref_speed, keys=("a", "c"), true_by_case={"18A": true},
        )
        fit = fit_form_trajectory_matching(
            setups["18A"], variant=LQ_FIXED_C,
            anchors={"a0": 5.0, "c_fixed": 0.0},
            run_fn=run_fn, maxfev_per_start=400, extra_starts=False,
            prescan_e_bind_eV=np.linspace(0.05, 0.305, 8),
        )
        assert fit.best.coefficients["c"] == 0.0
        assert fit.best.coefficients["a"] == pytest.approx(true[0], rel=0.01)

    def test_lq_fixed_c_rejects_negative_c(self, joint_grid):
        t_grid, ref_speed = joint_grid
        setups, run_fn = _form_joint_setups(
            t_grid, ref_speed, keys=("a", "c"), true_by_case={"18A": _LQ_TRUE},
        )
        with pytest.raises(ValueError, match=">= 0"):
            fit_form_trajectory_matching(
                setups["18A"], variant=LQ_FIXED_C,
                anchors={"a0": 5.0, "c_fixed": -0.1}, run_fn=run_fn,
            )

    def test_unknown_variant_raises(self, joint_grid):
        t_grid, ref_speed = joint_grid
        setups, run_fn = _form_joint_setups(
            t_grid, ref_speed, keys=("a", "c"), true_by_case={"18A": _LQ_TRUE},
        )
        with pytest.raises(ValueError, match="variant"):
            fit_form_trajectory_matching(
                setups["18A"], variant="lq_shared_3param",
                anchors={"a0": 5.0, "c_fixed": 1.0}, run_fn=run_fn,
            )

    def test_missing_anchor_raises(self, joint_grid):
        t_grid, ref_speed = joint_grid
        setups, run_fn = _form_joint_setups(
            t_grid, ref_speed, keys=("a", "c"), true_by_case={"18A": _LQ_TRUE},
        )
        with pytest.raises(ValueError, match="anchors"):
            fit_form_trajectory_matching(
                setups["18A"], variant=LQ_FIXED_C, anchors={"a0": 5.0}, run_fn=run_fn,
            )

    def test_nonpositive_a0_raises(self, joint_grid):
        t_grid, ref_speed = joint_grid
        setups, run_fn = _form_joint_setups(
            t_grid, ref_speed, keys=("a", "c"), true_by_case={"18A": _LQ_TRUE},
        )
        with pytest.raises(ValueError, match="positive"):
            fit_form_trajectory_matching(
                setups["18A"], variant=LQ_FIXED_C,
                anchors={"a0": 0.0, "c_fixed": 1.0}, run_fn=run_fn,
            )


class TestRealWiring:
    def test_single_real_objective_evaluation(self):
        """One real (N=2, 0.2 ps) objective evaluation through the actual
        BAOAB ion driver on a synthetic neutral checkpoint: wiring only, no
        physics assertion, no production-sized run."""
        cfg = single_pulse_N2000_drag(
            num_molecules=2, ion_simulation_time=0.2, dt_ion=0.01, seed=0,
        )
        t_ref = np.linspace(0.05, 0.15, 5)
        coeffs = cfg.drag_coefficients.coefficients
        setup = CaseSetup(
            case="9A",
            cfg_base=cfg,
            neutral=_synthetic_neutral(num_molecules=2),
            t_ref_ps=t_ref,
            ref_speed_Aps=np.full(5, 3.0),
            window=(0.05, 0.15),
            a0=float(coeffs["a"]),
            b0=float(coeffs["b"]),
            reference_path=Path("synthetic_reference.csv"),
        )
        res = evaluate_form_objective(cfg.drag_form, dict(coeffs), 0.2, setup)
        assert np.isfinite(res.objective)
        assert np.isfinite(res.rmse_Aps)
        assert 0.0 <= res.escape_fraction <= 1.0
        assert res.num_overlap_points == 5

    def test_e_bind_upper_bound_is_the_static_solvation_energy(self):
        assert E_BIND_STATIC_EV == 0.308


class TestEscapeFraction:
    """``_escape_fraction``: escaped = depth > 2 * well reach and moving outward."""

    @staticmethod
    def _ion():
        # Two ions on +x, droplet radius 10 A, well reach 1 A (escape beyond depth 2 A).
        # Ion 0 escapes at step 1 and falls back inside at step 2; ion 1 is out and
        # moving outward at every step but step 0.
        x = np.array([[11.0, 13.0, 11.0],
                      [11.0, 13.0, 14.0]])
        vx = np.array([[1.0, 1.0, -1.0],
                       [1.0, 1.0, 1.0]])
        zeros = np.zeros_like(x)
        return SimpleNamespace(positions_x=x, positions_y=zeros, positions_z=zeros,
                               velocities_x=vx, velocities_y=zeros, velocities_z=zeros,
                               droplet_radii_angstrom=np.array([10.0, 10.0]))

    def test_default_is_the_final_stored_step(self):
        from i2_helium_md.extraction.trajectory_matching import _escape_fraction
        assert _escape_fraction(self._ion(), 1.0) == 0.5

    def test_step_picks_the_scored_step(self):
        from i2_helium_md.extraction.trajectory_matching import _escape_fraction
        ion = self._ion()
        assert _escape_fraction(ion, 1.0, step=1) == 1.0
        assert _escape_fraction(ion, 1.0, step=0) == 0.0
        assert _escape_fraction(ion, 1.0, step=2) == _escape_fraction(ion, 1.0)
