"""Method-B trajectory-matching drag extraction: the fixed-c ridge fit.

Fits a ``linear_quadratic`` drag law F = a*v + c*v**2 with ``c`` held fixed
(the ``lq_fixed_c`` variant) **jointly with the effective droplet binding
energy** by minimizing the forward-integrated, from-onset, in-window trajectory
RMSE of the ensemble-mean clean-atom speed ``|v2|`` against the same-smoothed
long reference (``data/reference/TDDFT/<case>/cleaned_data_long.csv``), plus an
escape penalty that steers the optimizer away from trapping binding depths
(TIER0_FINDINGS.md (tag thesis-final) -> "Correct drag traps the ions"). Driver:
``scripts/common/method_b_ridge.py`` (the m = 21 ridge and the 9 A
exit bound); :func:`evaluate_form_objective` also scores the thesis laws in
``scripts/post_processing/thesis/calibration_scores.py``.

Method spec: ``docs/calibration.md`` (Calibration ridge). Key properties:

* **From-onset objective** -- each evaluation is a full ion-stage forward
  integration from the explosion onset (t=0 on the reference clock), scored
  in-window only via :func:`compare_speed_to_reference`'s ``window=``.
* **Deterministic objective** -- the drag ion path is RNG-free (BAOAB at
  ``T_eff=0``, no collisions, no mass attachment), so the neutral checkpoint
  is computed **once** per (case, seed) and reused for every evaluation.
* **Exact §6.5.1 pairing per evaluation** -- each trial stamps the candidate
  ``E_bind`` into the coefficient bundle *and* sets
  ``cfg.binding_energy_I_ion_eV`` to the same value.
* **VMI stays held-out** -- it is never part of this objective.

Units: ``a`` [amu/ps], ``c`` [amu/A], ``E_bind`` [eV], speeds [A/ps], times
[ps]; the objective and RMSE are in A/ps.

The Method-A force balance, the §9 shared-form refits and the §10 form
discrimination (``power_law`` and the other variants) were removed in handover
P5; they and their results are in tag thesis-final.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Callable, Mapping, Sequence

import numpy as np
from scipy.optimize import Bounds, minimize

from ..config import SimConfig, drag_gate_steepness
from ..physics.drag import DragCoefficients, LINEAR_QUADRATIC
from ..presets import (
    single_pulse_N2000_18Angst_drag,
    single_pulse_N2000_drag,
    tddft_reference_path,
)
from ..postprocess.diagnostics.compare_trajectories import compare_speed_to_reference
from ..postprocess.references.hedft_loader import load_smoothed_speed_reference
from ..simulation.checkpoint import IonCheckpoint, NeutralCheckpoint
from ..simulation.ion import run_ion_propagation
from ..simulation.neutral import run_neutral_propagation

# Static solvation energy of I+ in the droplet [eV] -- the physical UPPER
# BOUND for the effective binding (TIER0_FINDINGS.md (tag thesis-final) §"Correct drag traps the
# ions": the dynamical escape barrier is below the static value, never above).
E_BIND_STATIC_EV = 0.308


# Objective sentinel [A/ps] for a non-finite trajectory: large but finite so
# Nelder-Mead can recover instead of crashing.
_NONFINITE_SENTINEL_APS = 1.0e3


_CASE_PRESETS = {
    "9A": single_pulse_N2000_drag,
    "18A": single_pulse_N2000_18Angst_drag,
}


@dataclass
class CaseSetup:
    """Per-case fit context: base config, cached neutral stage, reference.

    Build via :func:`build_case_setup`. The neutral checkpoint is computed
    once and reused across all objective evaluations (drag coefficients and
    binding only enter the ion stage).
    """

    case: str
    cfg_base: SimConfig
    neutral: NeutralCheckpoint
    t_ref_ps: np.ndarray      # ps, strictly increasing
    ref_speed_Aps: np.ndarray  # A/ps, same length
    window: tuple[float, float]  # ps; [first, last] sample of the reference
    a0: float                 # amu/ps; optimizer normalization anchor
    b0: float                 # amu*ps/A^2; optimizer normalization anchor
    reference_path: Path


def build_case_setup(
    case: str,
    *,
    num_molecules: int = 50,
    seed: int = 20260604,
    ion_time_ps: float = 20.0,
    dt_ion_ps: float = 0.01,
    reference_filename: str = "cleaned_data_long.csv",
    cfg_overrides: Mapping[str, object] | None = None,
) -> CaseSetup:
    """Build the per-case fit context (runs the neutral stage ONCE).

    Parameters
    ----------
    case : str
        ``"9A"`` or ``"18A"``.
    num_molecules : int
        Ensemble size for each forward integration. N=50 is the committed
        calibration evidence point (N=50 vs N=2000 in-window RMSE identical to
        0.001 A/ps; the test that held it, ``tests/test_tier0_drag_comparison.py``,
        was removed in commit 1a84092).
    seed : int
        Neutral-stage RNG seed (the ion drag path is RNG-free). 20260604 is
        the calibration run-generation seed (``scripts/gen_calibration_runs.py``).
    ion_time_ps, dt_ion_ps : float
        Ion-stage duration / timestep [ps]. 20 ps covers the [t*, ~14 ps]
        window with escape margin at the production dt of 0.01 ps.
    reference_filename : str
        File under ``data/reference/TDDFT/<case>/``; the
        extended same-smoothed reference by default.
    cfg_overrides : mapping, optional
        Extra ``SimConfig`` fields applied to the case preset before
        validation and before the neutral run -- the calibration refit's spatial
        gate pass-through (``drag_spatial_gate`` / ``drag_gate_steepness``,
        docs/calibration.md). ``_run_and_score`` derives every
        candidate config from ``cfg_base``, so the overrides reach every
        evaluation. ``None`` (default) leaves the preset unchanged.

    Raises
    ------
    ValueError
        On an unknown case.
    FileNotFoundError
        If the smoothed reference is absent (raised by the loader).
    """
    if case not in _CASE_PRESETS:
        raise ValueError(f"case must be one of {sorted(_CASE_PRESETS)}, got {case!r}")

    cfg = _CASE_PRESETS[case](
        num_molecules=num_molecules,
        ion_simulation_time=ion_time_ps,
        dt_ion=dt_ion_ps,
        seed=seed,
    )
    if cfg_overrides:
        cfg = replace(cfg, **dict(cfg_overrides))
        # The preset's bundle is a placeholder: _run_and_score replaces it in
        # every evaluation with the candidate coefficients (stamped with this
        # same gate width and cfg_base.m_eff_amu). Re-stamp it so the §6.5.2
        # gate guard and the §6.5 mass guard accept cfg_base under a
        # non-legacy gate / extraction mass (docs/calibration.md);
        # a0/b0 below are not fit anchors (the shared refit takes them from
        # the 18 A Method-A bundle).
        cfg = replace(
            cfg,
            drag_coefficients=replace(
                cfg.drag_coefficients,
                extraction_gate_steepness_angstrom=drag_gate_steepness(cfg),
                extraction_mass_amu=cfg.m_eff_amu,
            ),
        )
    cfg.validate()

    ref_path = tddft_reference_path(case, reference_filename)
    ref = load_smoothed_speed_reference(ref_path)
    window = (float(ref.time_ps[0]), float(ref.time_ps[-1]))
    if window[1] > ion_time_ps:
        raise ValueError(
            f"reference window end {window[1]:.2f} ps exceeds the ion run "
            f"duration {ion_time_ps:.2f} ps; raise ion_time_ps"
        )

    neutral = run_neutral_propagation(cfg)

    coeffs = cfg.drag_coefficients
    return CaseSetup(
        case=case,
        cfg_base=cfg,
        neutral=neutral,
        t_ref_ps=np.asarray(ref.time_ps, dtype=float),
        ref_speed_Aps=np.asarray(ref.speed_Aps, dtype=float),
        window=window,
        a0=float(coeffs.coefficients["a"]),
        b0=float(coeffs.coefficients["b"]),
        reference_path=ref_path,
    )


def _escape_fraction(ion: IonCheckpoint, well_reach_A: float, *, step: int = -1) -> float:
    """Fraction of ions (all 2N) escaped at stored step ``step``.

    Escaped: depth ``r - R_droplet`` at that step exceeds ``+2 * well_reach_A``
    (past the solvation well, whose reach is ``potential_steepness``) with
    non-negative radial velocity. The criterion is tied to the *potential*
    width, not the density/drag-gate width: with a sharp density gate an ion
    can sit outside the drag zone yet still inside the well (the stamp refit).
    A trapped ensemble (R(t) reversing inside the well) scores ~0.

    ``step`` indexes the time axis like a numpy index; the default ``-1`` is
    the final stored step (the objective's run ends at the scoring length).
    A longer stored run is scored at the objective's length by passing its
    last step index (``calibration_scores``).
    """
    px = ion.positions_x[:, step]
    py = ion.positions_y[:, step]
    pz = ion.positions_z[:, step]
    vx = ion.velocities_x[:, step]
    vy = ion.velocities_y[:, step]
    vz = ion.velocities_z[:, step]
    r = np.sqrt(px * px + py * py + pz * pz)
    depth = r - np.asarray(ion.droplet_radii_angstrom, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        v_radial = (px * vx + py * vy + pz * vz) / r
    escaped = (depth > 2.0 * well_reach_A) & (v_radial >= 0.0)
    return float(np.mean(escaped))


def _run_and_score(
    coeffs: DragCoefficients,
    e_bind: float,
    setup: CaseSetup,
    *,
    penalty_weight_Aps: float,
    run_fn: Callable[..., IonCheckpoint],
) -> tuple[float, float, float, float, int]:
    """Forward-integrate one candidate and score it (the shared objective core).

    Builds a config that differs from ``setup.cfg_base`` ONLY in the
    ion-stage fields (candidate form + coefficients + binding, stamped as an
    exact §6.5.1 pair), forward-integrates the ion stage from the cached
    neutral checkpoint, and scores the ensemble-mean ``|v2|`` against the
    smoothed reference over ``setup.window``.

    Returns ``(objective, rmse_Aps, escape_fraction, penalty_Aps,
    num_overlap_points)`` with the large finite sentinel as ``objective`` if
    the trajectory or score is non-finite (never raises into the optimizer
    for that reason).
    """
    cfg = replace(
        setup.cfg_base,
        drag_form=coeffs.form,
        drag_coefficients=coeffs,
        binding_energy_I_ion_eV=e_bind,
        # Exact stamped pairing above -> §6.5.1 passes strictly; no hatch.
        allow_unvalidated_binding_pairing=False,
    )
    cfg.validate()

    ion = run_fn(cfg, setup.neutral)

    comparison = compare_speed_to_reference(
        ion,
        atom="I2",
        t_ref_ps=setup.t_ref_ps,
        ref_speed_Aps=setup.ref_speed_Aps,
        window=setup.window,
    )
    escape = _escape_fraction(ion, cfg.potential_steepness)
    rmse = float(comparison.rmse)
    penalty = penalty_weight_Aps * (1.0 - escape)

    if not np.isfinite(rmse) or not np.isfinite(escape):
        objective = _NONFINITE_SENTINEL_APS
        rmse = float("nan") if not np.isfinite(rmse) else rmse
        penalty = float("nan") if not np.isfinite(escape) else penalty
    else:
        objective = rmse + penalty

    return objective, rmse, escape, penalty, int(comparison.num_overlap_points)


def _git_branch(repo_root: Path) -> str:
    """Current git branch, or 'unknown' (provenance stamp must not crash)."""
    try:
        out = subprocess.run(
            ["git", "rev-parse", "--abbrev-ref", "HEAD"],
            cwd=repo_root, capture_output=True, text=True, timeout=10,
        )
        return out.stdout.strip() or "unknown"
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def _shared_gate_stamp(setups: dict[str, CaseSetup]) -> tuple[str, float, float]:
    """The spatial gate all cases ran under: ``(mode, width [A], U width [A])``.

    Raises
    ------
    ValueError
        If the cases differ in gate mode, resolved gate width, or potential
        width (one fit carries one provenance stamp).
    """
    gate_stamp = {
        case: (
            s.cfg_base.drag_spatial_gate,
            float(drag_gate_steepness(s.cfg_base)),
            float(s.cfg_base.potential_steepness),
        )
        for case, s in setups.items()
    }
    if len(set(gate_stamp.values())) != 1:
        raise ValueError(
            "all cases must share the spatial gate (mode, resolved width, "
            f"potential width) for one joint provenance stamp; got {gate_stamp}"
        )
    return next(iter(gate_stamp.values()))


# Ridge map: c fixed at the anchor ``c_fixed`` (>= 0), fit {a, E}, a >= 0.
LQ_FIXED_C = "lq_fixed_c"


FORM_VARIANTS = (LQ_FIXED_C,)


_VARIANT_FORM = {LQ_FIXED_C: LINEAR_QUADRATIC}


# Anchor keys required per variant (pre-registered constants from the driver's
# USER SETTINGS, docs/calibration.md (Calibration ridge) -- never a runtime bundle read).
_VARIANT_ANCHOR_KEYS = {LQ_FIXED_C: ("a0", "c_fixed")}


# Anchor keys that are fixed model values, not normalization scales: they may
# be zero (the c = 0 seam with the linear law), only never negative.
_FIXED_VALUE_ANCHOR_KEYS = frozenset({"c_fixed"})


@dataclass(frozen=True)
class FormObjectiveResult:
    """One single-case objective evaluation of a form-phase candidate.

    ``objective = rmse_Aps + penalty_Aps``; the coefficients are carried as
    the form's raw closed-form dict (e.g. ``{a, c}``).
    """

    form: str
    coefficients: dict[str, float]
    e_bind_eV: float
    objective: float          # A/ps (rmse + penalty; sentinel if non-finite)
    rmse_Aps: float
    escape_fraction: float
    penalty_Aps: float
    num_overlap_points: int


@dataclass(frozen=True)
class JointFormObjectiveResult:
    """One joint objective evaluation of a form-phase candidate.

    ``objective`` is the equal-weight mean of the per-case objectives
    (per-case first prevents long-window dominance, §9.2).
    """

    form: str
    coefficients: dict[str, float]
    e_bind_eV: dict[str, float]         # per case; equal under shared variants
    objective: float                    # A/ps, equal-weight mean
    per_case: dict[str, FormObjectiveResult]


@dataclass
class SharedFormTrajectoryMatchingFit:
    """A completed form-phase fit (best of all starts) for one variant.

    Produced by :func:`fit_form_trajectory_matching` (single-case, record-only,
    never written as a bundle).
    """

    variant: str
    form: str
    cases: list[str]
    best: JointFormObjectiveResult
    starts: list[JointFormObjectiveResult]
    n_evaluations: int                  # joint evaluations (1 ion run/case)
    converged: bool
    seed: int
    n_molecules: int
    windows: dict[str, tuple[float, float]]
    reference_paths: dict[str, Path]
    meff_amu: float
    anchors: dict[str, float]           # pre-registered constants (§10.4.1)
    # Spatial-gate provenance the fit ran under (identical across cases;
    # stamped into both form bundles -- the stamp refit and the 18 A-only fit):
    drag_spatial_gate: str
    gate_steepness_angstrom: float      # resolved drag/density gate width
    potential_steepness_angstrom: float  # solvation-well width
    # Uncertainty (filled by the driver script; sensitivity-only per the §8
    # seed-insensitivity finding, same convention as the §9 shared fit):
    coeff_errs: dict[str, float] | None = None
    e_bind_err_eV: float | None = None
    uncertainty_model: str | None = None


def evaluate_form_objective(
    form: str,
    coefficients: dict[str, float],
    e_bind_eV: float,
    setup: CaseSetup,
    *,
    penalty_weight_Aps: float = 2.0,
    run_fn: Callable[..., IonCheckpoint] = run_ion_propagation,
) -> FormObjectiveResult:
    """Evaluate the Method-B objective for a form-phase candidate (one case).

    Form-generic front-end of :func:`_run_and_score`: builds the candidate
    bundle of the given ``form`` (raw closed-form ``coefficients``), stamps
    the exact §6.5.1 pairing, forward-integrates, and scores.

    Parameters
    ----------
    form : str
        A realised drag form (``linear_quadratic``, ``capped_cubic`` or
        ``linear_cubic``).
    coefficients : dict[str, float]
        The form's raw coefficients (e.g. ``{a, c}`` for ``linear_quadratic``).
    e_bind_eV : float
        Candidate effective binding [eV].
    """
    coeffs = DragCoefficients(
        form=form,
        coefficients={k: float(v) for k, v in coefficients.items()},
        extraction_mass_model="constant",
        extraction_mass_amu=setup.cfg_base.m_eff_amu,
        extraction_method="trajectory_matching",
        effective_binding_energy_I_ion_eV=float(e_bind_eV),
        extraction_gate_steepness_angstrom=drag_gate_steepness(setup.cfg_base),
    )
    objective, rmse, escape, penalty, n_overlap = _run_and_score(
        coeffs, float(e_bind_eV), setup,
        penalty_weight_Aps=penalty_weight_Aps, run_fn=run_fn,
    )
    return FormObjectiveResult(
        form=form,
        coefficients=dict(coeffs.coefficients),
        e_bind_eV=float(e_bind_eV),
        objective=objective,
        rmse_Aps=rmse,
        escape_fraction=escape,
        penalty_Aps=penalty,
        num_overlap_points=n_overlap,
    )


def evaluate_joint_form_objective(
    form: str,
    coefficients: dict[str, float],
    e_bind_by_case_eV: dict[str, float],
    setups: dict[str, CaseSetup],
    *,
    penalty_weight_Aps: float = 2.0,
    run_fn: Callable[..., IonCheckpoint] = run_ion_propagation,
) -> JointFormObjectiveResult:
    """Joint objective for a form-phase candidate: per-case score, then mean.

    Per-case-first equal-weight-mean construction (§9.2/§10.4).
    """
    if set(e_bind_by_case_eV) != set(setups):
        raise ValueError(
            f"e_bind_by_case_eV cases {sorted(e_bind_by_case_eV)} do not "
            f"match setups {sorted(setups)}"
        )
    per_case = {
        case: evaluate_form_objective(
            form, coefficients, e_bind_by_case_eV[case], setup,
            penalty_weight_Aps=penalty_weight_Aps, run_fn=run_fn,
        )
        for case, setup in setups.items()
    }
    objective = float(np.mean([r.objective for r in per_case.values()]))
    return JointFormObjectiveResult(
        form=form,
        coefficients={k: float(v) for k, v in coefficients.items()},
        e_bind_eV={c: float(e) for c, e in e_bind_by_case_eV.items()},
        objective=objective,
        per_case=per_case,
    )


def _check_form_anchors(variant: str, anchors: dict[str, float]) -> None:
    """Validate the pre-registered anchor dict for a form-phase variant."""
    required = _VARIANT_ANCHOR_KEYS[variant]
    missing = [k for k in required if k not in anchors]
    if missing:
        raise ValueError(
            f"variant {variant!r} requires anchors {required}; missing "
            f"{missing} (pre-registered §10.4.1 constants -- never a runtime "
            f"bundle read)"
        )
    negative = {
        k: anchors[k] for k in required
        if k in _FIXED_VALUE_ANCHOR_KEYS and not (anchors[k] >= 0.0)
    }
    if negative:
        raise ValueError(f"fixed-value anchors must be >= 0, got {negative}")
    nonpositive = {
        k: anchors[k] for k in required
        if k not in _FIXED_VALUE_ANCHOR_KEYS and not (anchors[k] > 0.0)
    }
    if nonpositive:
        raise ValueError(
            f"form-phase anchors must be positive, got {nonpositive} (the "
            f"re-wired shared bundle's a0 = 0 must not condition a fit)"
        )


def fit_form_trajectory_matching(
    setup: CaseSetup,
    *,
    variant: str,
    anchors: dict[str, float],
    **kwargs,
) -> SharedFormTrajectoryMatchingFit:
    """Single-case ``lq_fixed_c`` fit: c held at ``anchors["c_fixed"]``, fit {a, E_bind}.

    Fits ONE case (18 A by convention) so the other case can be scored as a
    prediction. Record-only output, never written as a loadable bundle; the
    "joint" objective over one case reduces to that case's objective.
    """
    return _fit_form_engine(
        {setup.case: setup}, variant=variant, anchors=anchors, **kwargs
    )


def _fit_form_engine(
    setups: dict[str, CaseSetup],
    *,
    variant: str,
    anchors: dict[str, float],
    e_bind_min_eV: float = 0.01,
    e_bind_max_eV: float = E_BIND_STATIC_EV,
    prescan_e_bind_eV: Sequence[float] | None = None,
    extra_starts: bool = True,
    penalty_weight_Aps: float = 2.0,
    maxfev_per_start: int = 400,
    fatol_Aps: float = 1.0e-3,
    xatol_normalized: float = 1.0e-3,
    run_fn: Callable[..., IonCheckpoint] = run_ion_propagation,
) -> SharedFormTrajectoryMatchingFit:
    """Optimizer engine behind :func:`fit_form_trajectory_matching`."""
    if variant not in FORM_VARIANTS:
        raise ValueError(
            f"variant must be one of {FORM_VARIANTS}, got {variant!r}"
        )
    _check_form_anchors(variant, anchors)
    form = _VARIANT_FORM[variant]

    cases = list(setups)
    first = setups[cases[0]]
    for case in cases[1:]:
        s = setups[case]
        if (
            s.cfg_base.seed != first.cfg_base.seed
            or s.cfg_base.num_molecules != first.cfg_base.num_molecules
            or s.cfg_base.m_eff_amu != first.cfg_base.m_eff_amu
        ):
            raise ValueError(
                "all cases must share seed, num_molecules, and m_eff_amu for "
                f"one joint provenance stamp; {cases[0]!r} vs {case!r} differ"
            )
    gate_mode, gate_width_A, potential_width_A = _shared_gate_stamp(setups)

    e_lo_n = e_bind_min_eV / E_BIND_STATIC_EV
    e_hi_n = e_bind_max_eV / E_BIND_STATIC_EV

    # --- normalized parameter vector (a / a0, E / E_static) ---
    a0, c_fixed = anchors["a0"], float(anchors["c_fixed"])
    scale = np.array([a0, E_BIND_STATIC_EV])
    lower = np.array([0.0, e_lo_n])   # a >= 0 (the pure-quadratic end)
    upper = np.array([10.0, e_hi_n])

    def unpack(x: np.ndarray) -> tuple[dict[str, float], float]:
        theta = np.asarray(x, dtype=float) * scale
        return {"a": float(theta[0]), "c": c_fixed}, float(theta[1])

    anchor_coeffs = {"a": a0, "c": c_fixed}
    n_evals = 0

    def evaluate_x(x: np.ndarray) -> JointFormObjectiveResult:
        nonlocal n_evals
        n_evals += 1
        coefficients, e_bind = unpack(x)
        return evaluate_joint_form_objective(
            form, coefficients, {c: e_bind for c in cases}, setups,
            penalty_weight_Aps=penalty_weight_Aps, run_fn=run_fn,
        )

    # --- shared-E_bind pre-scan at the anchor coefficients ---
    if prescan_e_bind_eV is None:
        prescan_e_bind_eV = np.linspace(0.05, 0.305, 8)
    prescan = [
        evaluate_joint_form_objective(
            form, anchor_coeffs, {c: float(e) for c in cases}, setups,
            penalty_weight_Aps=penalty_weight_Aps, run_fn=run_fn,
        )
        for e in prescan_e_bind_eV
    ]
    n_evals += len(prescan)
    e_start = min(prescan, key=lambda r: r.objective).e_bind_eV[cases[0]]
    e_start_n = e_start / E_BIND_STATIC_EV

    # --- multi-starts (conditioning only; recorded via the optimizer stamp) ---
    x0s = [np.array([1.0, e_start_n])]
    if extra_starts:
        x0s.append(np.array([1.0, 0.9 * e_hi_n]))
        x0s.append(np.array([0.7, e_start_n]))
    x0s = [np.clip(x0, lower, upper) for x0 in x0s]

    start_results: list[JointFormObjectiveResult] = []
    converged = True
    for x0 in x0s:
        res = minimize(
            lambda x: evaluate_x(x).objective,
            x0,
            method="Nelder-Mead",
            bounds=Bounds(lower, upper),
            options={
                "fatol": fatol_Aps,
                "xatol": xatol_normalized,
                "maxfev": maxfev_per_start,
            },
        )
        converged = converged and bool(res.success)
        start_results.append(evaluate_x(np.asarray(res.x, dtype=float)))

    best = min(start_results, key=lambda r: r.objective)
    return SharedFormTrajectoryMatchingFit(
        variant=variant,
        form=form,
        cases=cases,
        best=best,
        starts=start_results,
        n_evaluations=n_evals,
        converged=converged,
        seed=first.cfg_base.seed,
        n_molecules=first.cfg_base.num_molecules,
        windows={c: setups[c].window for c in cases},
        reference_paths={c: setups[c].reference_path for c in cases},
        meff_amu=float(first.cfg_base.m_eff_amu),
        anchors={k: float(v) for k, v in anchors.items()},
        drag_spatial_gate=gate_mode,
        gate_steepness_angstrom=gate_width_A,
        potential_steepness_angstrom=potential_width_A,
    )
