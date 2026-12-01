"""calibration drag runs: config builders, run naming, the thesis runs and their reading.

Calibration runs one drag law at fixed mass, without noise, against the TDDFT traces.
This module holds

- the builders: :func:`build_calibration_cfg`, the calibration config of a thesis law
  (``LQ``, ``LQ_eff``, ``CC`` with its cap, or an m = 21 calibration-ridge point),
  and the layer below it, :func:`build_drag_cfg` (a bundle with free coefficient,
  binding and mass overrides on a base preset);
- :func:`run_dir_name`, the directory name of a custom run, and
  :data:`CALIBRATION_WINDOWS_PS`, the scoring window per droplet case;
- the five runs the thesis figures read (:func:`calibration_runs`) and the reader that
  refuses a missing, partial or other-model run (:func:`finished_calibration_run`);
- :func:`calibrate_drag_law`, the same calibration for any law on the spot (the
  detection summary's calibration page; its 9 A run goes to a scratch directory).

Stored runs are made by ``scripts/gen_calibration_runs.py``; the figure scripts only
read them.
Two masses appear: :data:`BUNDLE_M_EFF_AMU` (I+ + 19 He) is the mass every bundle
was fitted at and stamps, and the loader checks it; the thesis runs use
:data:`CALIBRATION_M_EFF_AMU` (I+ + 21 He). Drag laws: force a*v + c*v^2 with a
in amu/ps, c in amu/Angstrom; bindings in eV.
"""

from __future__ import annotations

from dataclasses import replace
import json
import sys
from pathlib import Path
from typing import Mapping, NamedTuple, Optional

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from i2_helium_md import (  # noqa: E402
    DRAG_BUNDLE_CATALOG,
    load_capped_cc,
    load_drag_bundle,
    single_pulse_N2000,
    single_pulse_N2000_18Angst,
)
from i2_helium_md.config import (  # noqa: E402
    HISTORICAL_DRAG_BUNDLE_IDS,
    LEGACY_DRAG_DEFAULTS,
    SimConfig,
)
from i2_helium_md.physics.drag import _REQUIRED_COEFF_KEYS  # noqa: E402
from i2_helium_md.presets import CALIBRATION_RIDGE_ROOT, RUNS_ROOT, require_run  # noqa: E402
from i2_helium_md.simulation.battery import TWO_STAGE_ARTIFACTS, is_finished  # noqa: E402
from i2_helium_md.simulation.run_directory import RunDirectory  # noqa: E402
from scripts.common.method_b_ridge import (  # noqa: E402
    BOUND_DT_ION_PS,
    BOUND_ION_TIME_PS,
    BOUND_N,
    RIDGE_M_EFF_AMU,
    SEED,
    check_point,
    point_cfg,
)

DRIVER = "gen_calibration_runs.py"

# The single reference mass every Method-B bundle stamps, I+ + 19 He
# (= presets._DRAG_M_EFF_AMU). The loader compares it exactly (float-eps) against
# each bundle's meff_amu.
BUNDLE_M_EFF_AMU = 202.953908

#: Fixed ion mass of the thesis calibration runs, I+ + 21 He [amu].
CALIBRATION_M_EFF_AMU = RIDGE_M_EFF_AMU

# Valid droplet-geometry cases -> the non-drag base preset for each. The *drag*
# presets are form-frozen (linear_cubic / CC), so this module
# wires the drag surface onto the base presets directly instead.
BASE_PRESETS = {
    "9A": single_pulse_N2000,
    "18A": single_pulse_N2000_18Angst,
}

# In-window calibration scoring range per droplet case [ps] (METHOD_B extraction
# windows: from the onset to the end of the smoothed reference trace).
CALIBRATION_WINDOWS_PS: dict[str, tuple[float, float]] = {
    "9A": (2.67, 14.081),
    "18A": (4.54, 14.768),
}


# =============================================================================
# Builders
# =============================================================================

def _validate_case(case: str) -> None:
    if case not in BASE_PRESETS:
        raise ValueError(
            f"CASE must be one of {sorted(BASE_PRESETS)}, got {case!r}"
        )


def build_drag_cfg(
    case: str,
    variant: str,
    *,
    num_molecules: int,
    ion_time_ps: float,
    dt_ion_ps: float,
    seed: int,
    coeff_overrides: Optional[Mapping[str, float]] = None,
    e_bind_override: Optional[float] = None,
    m_eff_amu: Optional[float] = None,
) -> SimConfig:
    """Build a deterministic calibration drag ``SimConfig`` from a committed bundle.

    Loads the bundle for (``case``, ``variant``), optionally applies an inline
    hand-tuning override, and wires the resulting ``{form, coefficients,
    E_bind}`` onto the case's base preset under the calibration envelope
    (``mass_scenario="fixed"`` at ``m_eff``, no escape hatch). With no overrides
    the produced cfg is identical to the committed-bundle run.

    Parameters
    ----------
    case : str
        Droplet geometry, ``"9A"`` or ``"18A"`` (selects the base preset).
    variant : str
        A key of ``DRAG_BUNDLE_CATALOG``.
    num_molecules : int
        Ensemble size ``N``.
    ion_time_ps, dt_ion_ps : float
        Ion-stage duration and timestep [ps].
    seed : int
        RNG seed.
    coeff_overrides : Mapping[str, float] or None
        Optional per-coefficient overrides. Keys **must** be a subset of the
        bundle form's coefficient keys (``linear_cubic`` {a, b},
        ``linear_quadratic`` {a, c}); an unknown key is a
        hard error. Default ``None`` = use the committed coefficients exactly.
    e_bind_override : float or None
        Optional effective-binding override [eV]. When given it is wired into
        **both** ``binding_energy_I_ion_eV`` and the bundle's stamped
        ``effective_binding_energy_I_ion_eV`` so the section-6.5.1 pairing
        identity stays exact and ``validate()`` passes with no escape hatch.
        Default ``None`` = use the bundle's stamped binding.
    m_eff_amu : float or None
        Optional fixed ion mass [amu] (docs/calibration.md: the calibration
        extraction mass as a parameter). The cfg's ``m_eff_amu`` /
        ``mass_initial_amu`` and the run cfg's ``extraction_mass_amu`` stamp
        are all set to it (the §6.5 fixed-mass guard needs the pair equal).
        The bundle file is not touched: its ``meff_amu`` stays the mass it was
        fitted at (:data:`BUNDLE_M_EFF_AMU`), so a run at another mass is a
        cross-mass evaluation of that law, recorded in the run's cfg.json.
        Default ``None`` = :data:`BUNDLE_M_EFF_AMU`.

    Returns
    -------
    SimConfig
        A validated drag cfg dispatching to the BAOAB drag path.

    Raises
    ------
    ValueError
        On unknown case/variant, an override key not in the form's coefficient
        set, or any downstream bundle/config validation failure.
    """
    _validate_case(case)
    if variant not in DRAG_BUNDLE_CATALOG:
        raise ValueError(
            f"VARIANT must be one of {sorted(DRAG_BUNDLE_CATALOG)}, got {variant!r}"
        )
    coeffs = load_drag_bundle(variant, expected_m_eff_amu=BUNDLE_M_EFF_AMU)

    new_coefficients = dict(coeffs.coefficients)
    if coeff_overrides:
        allowed = set(_REQUIRED_COEFF_KEYS[coeffs.form])
        unknown = sorted(set(coeff_overrides) - allowed)
        if unknown:
            raise ValueError(
                f"coeff_overrides keys {unknown} are not coefficients of form "
                f"{coeffs.form!r}; allowed keys are {sorted(allowed)}"
            )
        new_coefficients.update({k: float(v) for k, v in coeff_overrides.items()})

    e_bind = (
        float(e_bind_override)
        if e_bind_override is not None
        else coeffs.effective_binding_energy_I_ion_eV
    )

    mass_amu = BUNDLE_M_EFF_AMU if m_eff_amu is None else float(m_eff_amu)
    if not mass_amu > 0.0:
        raise ValueError(f"m_eff_amu must be positive, got {m_eff_amu!r}")

    coeffs = replace(
        coeffs,
        coefficients=new_coefficients,
        effective_binding_energy_I_ion_eV=e_bind,
        extraction_mass_amu=mass_amu,
    )

    # The selector (the stamp refit): the bundle id rides on the cfg, and a bundle
    # that stamps the gate width it was extracted under brings that gate with it
    # (one VARIANT switches bundle + gate together; the §6.5.2 guard
    # cross-checks). Unstamped bundles run at the legacy gate they were
    # extracted under (set explicitly since the config defaults, which made the defaults None).
    gate_fields: dict[str, object] = {
        "drag_spatial_gate": LEGACY_DRAG_DEFAULTS["drag_spatial_gate"],
        "drag_gate_steepness": LEGACY_DRAG_DEFAULTS["drag_gate_steepness"],
    }
    if coeffs.extraction_gate_steepness_angstrom is not None:
        gate_fields = dict(
            drag_spatial_gate="erf_independent",
            drag_gate_steepness=coeffs.extraction_gate_steepness_angstrom,
        )

    base_preset = BASE_PRESETS[case]
    cfg = base_preset(
        num_molecules=num_molecules,
        ion_simulation_time=ion_time_ps,
        dt_ion=dt_ion_ps,
        seed=seed,
        drag_form=coeffs.form,
        drag_coefficients=coeffs,
        drag_bundle=variant,
        mass_scenario="fixed",
        m_eff_amu=mass_amu,
        mass_initial_amu=mass_amu,
        binding_energy_I_ion_eV=e_bind,
        **gate_fields,
    )
    return cfg


def build_calibration_cfg(
    case: str,
    law: str,
    *,
    num_molecules: int,
    ion_time_ps: float,
    dt_ion_ps: float,
    seed: int,
    m_eff_amu: Optional[float] = None,
    e_bind_override: Optional[float] = None,
    ridge_c: Optional[float] = None,
) -> SimConfig:
    """The validated calibration config of a thesis law.

    ``CC`` runs capped at the 3.5 A gate, as in the thesis. Its bundle was
    extracted at the legacy 14.2 A gate, so that pairing needs
    ``allow_inconsistent_gate_pairing``.

    Parameters
    ----------
    case : str
        Droplet geometry, ``"9A"`` or ``"18A"``.
    law : str
        ``"LQ"``, ``"LQ_eff"`` or ``"CC"``.
    num_molecules : int
        Ensemble size ``N``.
    ion_time_ps, dt_ion_ps : float
        Ion-stage duration and timestep [ps].
    seed : int
        RNG seed.
    m_eff_amu : float or None
        Fixed ion mass [amu]; see :func:`build_drag_cfg`.
    e_bind_override : float or None
        Effective binding [eV]; default the law's own.
    ridge_c : float or None
        With ``law="LQ"``: take a and E_bind from the ``calibration_ridge`` point
        at this c [amu/A] (the m = 21 fit, not LQ). ``e_bind_override`` still wins.

    Returns
    -------
    SimConfig
        A validated drag cfg dispatching to the BAOAB drag path.

    Raises
    ------
    ValueError
        On an unknown case or law, or ``ridge_c`` with a law other than ``LQ``.
    FileNotFoundError
        If the ridge has no point at ``ridge_c``.
    """
    coeff_overrides = None
    if ridge_c is not None:
        if law != "LQ":
            raise ValueError(f"ridge_c needs law='LQ', got {law!r}")
        label = f"c{ridge_c:.3f}".replace(".", "p")
        path = CALIBRATION_RIDGE_ROOT / "ridge" / f"{label}.json"
        point = json.loads(path.read_text(encoding="utf-8"))
        coeff_overrides = {"a": point["a_amu_per_ps"], "c": point["c_amu_per_A"]}
        if e_bind_override is None:
            e_bind_override = point["e_bind_eV"]
    cfg = build_drag_cfg(
        case, law, num_molecules=num_molecules, ion_time_ps=ion_time_ps,
        dt_ion_ps=dt_ion_ps, seed=seed, coeff_overrides=coeff_overrides,
        e_bind_override=e_bind_override, m_eff_amu=m_eff_amu,
    )
    if law == "CC":
        capped = load_capped_cc()
        cfg = replace(
            cfg, drag_form=capped.form,
            drag_coefficients=replace(cfg.drag_coefficients, form=capped.form,
                                      coefficients=capped.coefficients),
            drag_spatial_gate="erf_independent", drag_gate_steepness=3.5,
            allow_inconsistent_gate_pairing=True,
        )
    cfg.validate()
    return cfg


def run_dir_name(case: str, variant: str, n: int, run_tag: str = "") -> str:
    """Basename of a ``{case}_drag_...`` run under ``data/runs``: the extraction
    ridge's 9 A exit-bound runs (``scripts/common/method_b_ridge.py``).

    ``run_tag`` marks a variant. A renamed bundle keeps its historical id here, so
    the name still finds the finished runs on disk.
    """
    suffix = f"_{run_tag}" if run_tag else ""
    stem = HISTORICAL_DRAG_BUNDLE_IDS.get(variant, variant)
    return f"{case}_drag_{stem}_N{n}{suffix}"


# =============================================================================
# The thesis runs
# =============================================================================

#: Every calibration run lives in a law folder here, one run folder per case:
#: ``<law>/18A``, ``<law>/9A`` and the diagnostic figures in ``<law>/figures``.
CALIBRATION_ROOT = RUNS_ROOT / "calibration"
#: Law folders of your own (``gen_calibration_runs.py``, ``RUN_SET = "custom"``).
CUSTOM_ROOT = CALIBRATION_ROOT / "custom"
#: The droplet cases a law is calibrated on, in run order.
CASES = ("18A", "9A")

# The calibration recipe of both cases: N = 50, 30 ps, deterministic.
CALIBRATION_N = 50
CALIBRATION_SEED = 20260604
CALIBRATION_DT_ION_PS = 0.01
CALIBRATION_ION_TIME_PS = 30.0


class CalibrationRun(NamedTuple):
    """One calibration run: the case ``case`` of the law folder ``folder``."""

    folder: str                       # law folder: "LQ", "LQ_eff", "CC" or "LQ_stuck"
    case: str                         # droplet geometry, "9A" or "18A"
    ion_time_ps: float                # ion-stage duration [ps]
    law: str = "LQ"                   # the drag law run: "LQ", "LQ_eff" or "CC"
    e_bind_eV: float | None = None    # binding [eV]; None = the law's own

    @property
    def name(self) -> str:
        """``<folder>/<case>``, the run's path under :data:`CALIBRATION_ROOT`."""
        return f"{self.folder}/{self.case}"

    def cfg(self) -> SimConfig:
        """The config of this run."""
        return build_calibration_cfg(
            self.case, self.law, num_molecules=CALIBRATION_N, ion_time_ps=self.ion_time_ps,
            dt_ion_ps=CALIBRATION_DT_ION_PS, seed=CALIBRATION_SEED,
            m_eff_amu=CALIBRATION_M_EFF_AMU, e_bind_override=self.e_bind_eV)


STUCK_18A = CalibrationRun("LQ_stuck", "18A", 50.0, e_bind_eV=0.308)
LQ_18A = CalibrationRun("LQ", "18A", CALIBRATION_ION_TIME_PS)
LQ_9A = CalibrationRun("LQ", "9A", CALIBRATION_ION_TIME_PS)
LQ_EFF_18A = CalibrationRun("LQ_eff", "18A", CALIBRATION_ION_TIME_PS, law="LQ_eff")
CC_18A = CalibrationRun("CC", "18A", CALIBRATION_ION_TIME_PS, law="CC")
CC_9A = CalibrationRun("CC", "9A", CALIBRATION_ION_TIME_PS, law="CC")
#: The thesis runs built by :class:`CalibrationRun`; ``LQ_eff/9A`` is the ridge's
#: exit-bound config (:func:`calibration_runs`).
CALIBRATION_RUNS = (STUCK_18A, LQ_18A, LQ_9A, LQ_EFF_18A, CC_18A, CC_9A)
#: The thesis law folders.
LAW_FOLDERS = ("LQ", "LQ_eff", "CC", "LQ_stuck")

_LQ = check_point("LQ")
_LQ_EFF = load_drag_bundle("LQ_eff", expected_m_eff_amu=BUNDLE_M_EFF_AMU)
#: lq laws at m = 21 / 3.5 A gate: label -> (a [amu/ps], c [amu/A], E_bind [eV]).
LINEAR_QUADRATIC_LAWS = {
    "LQ": (_LQ["a_amu_per_ps"], _LQ["c_amu_per_A"], _LQ["e_bind_eV"]),
    "LQ_eff": (_LQ_EFF.coefficients["a"], _LQ_EFF.coefficients["c"],
           _LQ_EFF.effective_binding_energy_I_ion_eV),
}


def cc_9a_cfg() -> SimConfig:
    """Radial 9 A calibration config of the re-landed CC (9 A exit-bound settings, m = 21, 3.5 A)."""
    return CC_9A.cfg()


def bound_run_name(law: str) -> str:
    """Name of the 9 A exit-bound run of ``law`` ("LQ", "LQ_eff" or "CC"): ``<law>/9A``."""
    if law != "CC" and law not in LINEAR_QUADRATIC_LAWS:
        raise KeyError(f"unknown law {law!r}; expected one of {[*LINEAR_QUADRATIC_LAWS, 'CC']}")
    return f"{law}/9A"


def calibration_runs() -> dict[str, SimConfig]:
    """The thesis calibration runs: ``<law folder>/<case>`` -> config.

    Every law has both cases; ``LQ_stuck`` (LQ at the TDDFT binding 0.308 eV) has
    18 A only. The 9 A run of a law is also its exit-bound run.
    """
    runs = {run.name: run.cfg() for run in CALIBRATION_RUNS}
    a, c, e_bind = LINEAR_QUADRATIC_LAWS["LQ_eff"]
    runs[bound_run_name("LQ_eff")] = point_cfg(c, a, e_bind, mass_amu=CALIBRATION_M_EFF_AMU)
    return runs


def finished_calibration_run(name: str, *, root: Path = CALIBRATION_ROOT) -> RunDirectory:
    """The finished run ``name``, a key of :func:`calibration_runs`; runs nothing.

    Raises
    ------
    KeyError
        Unknown name; the message lists the choices.
    FileNotFoundError
        The run does not exist; the message names the driver that makes it.
    RunDirectoryMismatch
        The directory is partial or damaged, is being written, or holds another model.
    """
    runs = calibration_runs()
    if name not in runs:
        raise KeyError(f"unknown calibration run {name!r}; expected one of {list(runs)}")
    path = require_run(root / name, DRIVER)
    if not is_finished(path, runs[name], TWO_STAGE_ARTIFACTS):
        raise FileNotFoundError(f"{path} holds no run; make it with scripts/{DRIVER}")
    return RunDirectory(path)


def build_custom_calibration_cfg(
    case: str,
    *,
    base_law: str = "LQ",
    coeff_overrides: Optional[Mapping[str, float]] = None,
    drag_form: Optional[str] = None,
    drag_coeffs: Optional[Mapping[str, float]] = None,
    ridge_c: Optional[float] = None,
    e_bind_eV: Optional[float] = None,
    gate_A: Optional[float] = None,
    mass_amu: Optional[float] = None,
    num_molecules: int = CALIBRATION_N,
    seed: int = CALIBRATION_SEED,
    ion_time_ps: float = CALIBRATION_ION_TIME_PS,
    dt_ion_ps: float = CALIBRATION_DT_ION_PS,
) -> SimConfig:
    """One case of a calibration pair of your own, on the thesis recipe.

    :func:`build_calibration_cfg` of ``base_law`` (fixed mass, deterministic, 3.5 A
    gate), then the gate width, then the law of ``scripts.common.custom_law``. With every
    argument at its default this is the thesis run ``LQ/<case>``.

    Parameters
    ----------
    case : str
        ``"18A"`` or ``"9A"``.
    base_law : str
        ``"LQ"``, ``"LQ_eff"`` or ``"CC"``.
    coeff_overrides, drag_form, drag_coeffs
        The law (:func:`scripts.common.custom_law.custom_law`): ``drag_form`` set is a law
        of your own, else ``base_law`` changed by ``coeff_overrides``. A law set
        here is stored as ``drag_bundle = "custom"``.
    ridge_c : float or None
        With ``base_law = "LQ"``: a and E_bind of the m = 21 ridge point at this
        c [amu/A] (:func:`build_calibration_cfg`).
    e_bind_eV : float or None
        Effective I+ binding [eV]; ``None`` = the law's own.
    gate_A : float or None
        Drag-gate width [A] (``erf_independent``); ``None`` = 3.5. Another width
        than the law's sets ``allow_inconsistent_gate_pairing``.
    mass_amu : float or None
        Fixed ion mass [amu]; ``None`` = I+ + 21 He.
    num_molecules, seed, ion_time_ps, dt_ion_ps
        Ensemble size, RNG seed, ion window and timestep [ps].

    Returns
    -------
    SimConfig
        Validated.

    Raises
    ------
    ValueError
        On an unknown case, law, form or coefficient, or an invalid config.
    """
    from scripts.common.custom_law import (
        PAIRING_WARNINGS, accepted_pairings, custom_law, hidden_pairing_warnings,
        with_custom_law)

    # The base config validates on the way; the final validate below re-checks
    # every pairing, so its accepted warnings are not shown twice.
    with hidden_pairing_warnings(PAIRING_WARNINGS):
        cfg = build_calibration_cfg(
            case, base_law, num_molecules=num_molecules, ion_time_ps=ion_time_ps,
            dt_ion_ps=dt_ion_ps, seed=seed,
            m_eff_amu=CALIBRATION_M_EFF_AMU if mass_amu is None else mass_amu,
            e_bind_override=e_bind_eV, ridge_c=ridge_c)
    if gate_A is not None and gate_A != cfg.drag_gate_steepness:
        cfg = replace(cfg, drag_spatial_gate="erf_independent", drag_gate_steepness=gate_A,
                      allow_inconsistent_gate_pairing=True)
    law = custom_law(cfg.drag_coefficients, coeff_overrides=coeff_overrides, drag_form=drag_form,
                     drag_coeffs=drag_coeffs)
    if law is not None:
        cfg = with_custom_law(cfg, *law)
    with hidden_pairing_warnings(accepted_pairings(cfg)):
        cfg.validate()
    return cfg


# =============================================================================
# Calibrating any law on the spot
# =============================================================================

def scored_run(form, coefficients, e_bind, setup):
    """One 18 A engine integration: ``(objective result, ion checkpoint, coefficients)``.

    ``evaluate_form_objective`` with the ion checkpoint it scored kept (the
    thesis figure draws its ensemble-mean trace)."""
    from i2_helium_md.extraction.trajectory_matching import evaluate_form_objective
    from i2_helium_md.simulation.ion import run_ion_propagation

    captured = []

    def run_fn(cfg, neutral):
        captured.append((run_ion_propagation(cfg, neutral), cfg.drag_coefficients))
        return captured[-1][0]

    r = evaluate_form_objective(form, coefficients, e_bind, setup, run_fn=run_fn)
    return r, *captured[0]


def calibrate_drag_law(coeffs, e_bind_eV: float, *, drag_bundle: str | None,
                       drag_spatial_gate: str, gate_A: float, work_dir: Path,
                       key: str = "law") -> tuple[dict, dict[str, str]]:
    """Calibrate one drag law the way the thesis laws are calibrated.

    The recipe of the calibration runs (the calibration objective at 18 A, the
    9 A exit-bound runs), for any law: fixed mass m = I+ + 21 He, the given gate, N = 50, seeded;
    18 A integrated in memory and scored against the smoothed TDDFT trace, 9 A run
    radially into ``work_dir`` and scored against the HeDFT exit bound. About a
    second. For a thesis law it reproduces the committed series and scores exactly.

    Parameters
    ----------
    coeffs : DragCoefficients
        The law (form + coefficients), e.g. ``cfg.drag_coefficients`` of a run.
    e_bind_eV : float
        Effective I+ binding [eV] (``cfg.binding_energy_I_ion_eV``).
    drag_bundle : str or None
        The bundle id the coefficients came from (``cfg.drag_bundle``).
    drag_spatial_gate : str
        The drag gate (``cfg.drag_spatial_gate``).
    gate_A : float
        Drag-gate width [A] (``cfg.drag_gate_steepness``): the run's own width.
    work_dir : Path
        A scratch directory for the 9 A run (the caller removes it); never a
        stored run directory.
    key : str
        The law key of the returned records.

    Returns
    -------
    series : dict
        ``{("18A", key): (t_ps, v_Aps), ("9A", key): (t_ps, v_Aps)}``, as
        ``calibration_law_comparison_figure.read_series`` returns them.
    scores : dict[str, str]
        One row of the scores CSV, values as written (``rmse_18A_Aps``,
        ``v_exit_atom1_Aps``, ``margin_9A_Aps``, ``pass_9A``, ...).
    """
    from i2_helium_md.extraction.trajectory_matching import build_case_setup
    from i2_helium_md.postprocess import load_hedft_trajectory
    from i2_helium_md.simulation.battery import run_neutral_and_ion
    from scripts.common.method_b_ridge import (
        BOUND_VARIANT, DT_ION_PS, HEDFT_9A_PATH, ION_TIME_PS, N, REFERENCE_FILENAME,
        _window_9a, score_run)
    from scripts.post_processing.diagnostics.plot_hedft_comparison import ensemble_mean_series

    setup = build_case_setup(
        "18A", num_molecules=N, seed=SEED, ion_time_ps=ION_TIME_PS, dt_ion_ps=DT_ION_PS,
        reference_filename=REFERENCE_FILENAME,
        cfg_overrides={"drag_spatial_gate": drag_spatial_gate, "drag_gate_steepness": gate_A,
                       "m_eff_amu": CALIBRATION_M_EFF_AMU,
                       "mass_initial_amu": CALIBRATION_M_EFF_AMU},
    )
    r, ion18, _ = scored_run(coeffs.form, dict(coeffs.coefficients), e_bind_eV, setup)
    t18, _, _, v18 = ensemble_mean_series(ion18)

    base = build_drag_cfg("9A", BOUND_VARIANT, num_molecules=BOUND_N,
                          ion_time_ps=BOUND_ION_TIME_PS, dt_ion_ps=BOUND_DT_ION_PS, seed=SEED,
                          e_bind_override=e_bind_eV, m_eff_amu=CALIBRATION_M_EFF_AMU)
    cfg9 = replace(
        base, drag_form=coeffs.form, drag_bundle=drag_bundle,
        drag_coefficients=replace(coeffs, extraction_mass_amu=CALIBRATION_M_EFF_AMU,
                                  effective_binding_energy_I_ion_eV=e_bind_eV),
        drag_spatial_gate=drag_spatial_gate, drag_gate_steepness=gate_A,
        allow_inconsistent_gate_pairing=True,
    )
    cfg9.validate()
    run9 = Path(work_dir) / "9A"
    run_neutral_and_ion(cfg9, run9)
    row = score_run(run9, load_hedft_trajectory(HEDFT_9A_PATH), _window_9a())
    t9, _, v1, v2 = ensemble_mean_series(RunDirectory(run9).load_ion())

    series = {("18A", key): (t18, v18), ("9A", key): (t9, 0.5 * (v1 + v2))}
    scores = {"law": key, "e_bind_eV": str(e_bind_eV), "m_amu": str(CALIBRATION_M_EFF_AMU),
              "gate_A": str(gate_A), "rmse_18A_Aps": str(r.rmse_Aps),
              "escape_18A": str(r.escape_fraction), "v_exit_9A_Aps": str(row["v_exit_md_Aps"]),
              "v_exit_atom1_Aps": str(row["v_exit_atom1_Aps"]),
              "margin_9A_Aps": str(row["margin_Aps"]), "pass_9A": str(row["pass"])}
    return series, scores
