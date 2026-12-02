"""One drag run of your own: start from a thesis law, change what you like, look at it.

Edit USER SETTINGS, then run the file from your editor or with::

    python scripts/gen_custom_run.py

The run starts from a thesis law (``LQ``, ``LQ_eff`` or ``CC``: source, mass model,
cooling and detection as in the thesis, ``presets.drag_LQ`` and its siblings) and
applies your settings on top of it. A setting left at ``None`` keeps the base law's
value. The block ships with an example set, smaller droplets (``RUN_NAME =
"smaller_droplets"``, ``T_SOURCE_K = 20``; docs/custom_run.md, Examples); with
``T_SOURCE_K = None`` and every other setting at its default the run is
``drag_LQ("s1")`` at ``NUM_MOLECULES = 500``. Before the run starts, a table lists
every field that differs from the base law.

The drag law is the base law, optionally with single coefficients replaced
(``COEFF_OVERRIDES``), or, with ``DRAG_FORM`` set, one of your own (``DRAG_FORM`` and
``DRAG_COEFFS``). A law whose coefficients you set is stored as
``drag_bundle = "custom"`` with no calibration stamps, and the binding and gate
pairing checks accept it instead of refusing: such a law was never calibrated against
TDDFT. The calibration page of the summary shows how it does.

The run goes to ``data/runs/custom/<RUN_NAME>`` (smoke runs to
``data/runs/smoke/custom/<RUN_NAME>``). A finished run with the same model is
skipped; a partial run or one with another model is refused: pick a new
``RUN_NAME`` or move the old directory away. After the run the detection summary
(``scripts/post_processing/diagnostics/plot_detection_summary.py``) is written to
``<run dir>/figures/``, then the run is scored like a thesis pool: the main values
are printed and the row goes to ``<run dir>/scores.csv``.

For six pooled members as in the thesis use ``scripts/gen_thesis_laws.py``
(``OVERRIDES`` and ``TAG``).
"""

from __future__ import annotations

import dataclasses
import sys
from collections.abc import Mapping
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from i2_helium_md.config import SimConfig, drag_gate_steepness  # noqa: E402
from i2_helium_md.physics.drag import DragCoefficients  # noqa: E402
from i2_helium_md.presets import RUNS_ROOT, THESIS_PRESETS  # noqa: E402
from scripts.common.custom_law import (  # noqa: E402
    accepted_pairings,
    check_run_name,
    custom_law,
    with_custom_law,
)

# =============================================================================
# USER SETTINGS
# =============================================================================
# None = the base law's value. Units are in the names or comments.

# --- Run ---------------------------------------------------------------------
RUN_NAME = "smaller_droplets"          # directory name under data/runs/custom/
RUN_SIZE = "quick"           # "quick": the settings below; "smoke": N = 20, 1 ps, no summary
NUM_MOLECULES = 500          # ensemble size N (the thesis members have 1000, pools 6000)
SEED = None                  # RNG seed; None = the seed of thesis member s1
ION_TIME_PS = None           # ion MD window [ps]; None = 500.005 (last step at 500 ps).
                             # With the detection stage on it must end at the 500 ps handover.

# --- Drag law ----------------------------------------------------------------
BASE_LAW = "LQ"              # "LQ" | "LQ_eff" | "CC": the model everything starts from
# Change single coefficients of the base law, e.g. {"c": 2.0}.
# LQ and LQ_eff are linear_quadratic {a, c}; CC is capped_cubic {b, v_c, p_tail}.
COEFF_OVERRIDES: dict[str, float] = {}
# Or a law of your own: set DRAG_FORM (then not COEFF_OVERRIDES) and all its DRAG_COEFFS.
# gamma(v) = |F_drag(v)| / v [amu/ps], force = gamma(v) * v.
#   "linear_quadratic"  gamma = a + c*v       a [amu/ps], c [amu/A]       a, c >= 0
#   "linear_cubic"      gamma = a + b*v^2     a [amu/ps], b [amu*ps/A^2]
#   "capped_cubic"      gamma = b*v^2 below v_c, b*v_c^2*(v/v_c)^p_tail above
#                       b [amu*ps/A^2] > 0, v_c [A/ps] > 0, -4 <= p_tail <= 0
DRAG_FORM: str | None = None                 # None: the base law's drag
DRAG_COEFFS: dict[str, float] | None = None  # e.g. {"a": 15.0, "b": 0.5} with "linear_cubic"

# --- Where drag acts ---------------------------------------------------------
DRAG_GATE_STEEPNESS_A = None  # gate width [A]: thesis 3.5 based on experimental sources (see thesis)

# --- Ion binding -------------------------------------------
ION_BINDING_EV = None        # effective I+ droplet binding [eV]; None = the law's calibrated value

# --- Mass model --------------------------------------------------------------
MASS_SCENARIO = None         # "biphasic" (thesis: pickup + evaporation) | "fixed" (constant mass).
                             # "fixed" also switches off the detection stage and the other
                             # biphasic-only options (the config allows them only with biphasic).
MASS_INITIAL_AMU = None      # ion mass at birth [amu]; thesis I+ + 21 He. Under "fixed" the mass of the whole run
INITIAL_SHELL_MODEL = None   # "density_tied" (thesis) | "full" | "bare"
PICKUP_RATE_PER_PS = None    # He pickup rate coefficient lambda_0 [1/ps]; thesis 0.9
EVAP_RRK_DOF = None          # RRK degrees of freedom s of the evaporation; thesis 8.0
SHED_CONVENTION = None       # "co_moving" (thesis) | "cold": velocity of an evaporated He

# --- Ion internal energy -----------------------------------------------------
BIRTH_ENERGY_EV = None       # ion internal energy at birth E0 [eV]; None = the law's (LQ 0.3297)
RETAINED_FRACTION = None     # f_ret in [0, 1]; thesis 0.1
COOLING_TAU_PS = None        # internal-energy cooling time to the helium [ps]; LQ 6.4, CC 4.4

# --- Detection stage (to the detector, 8.53 us) ------------------------------
DETECTION_ENABLED = None     # True (thesis, biphasic only) | False: stop at the end of the
                             # MD window, no summary; then any ION_TIME_PS works
DETECTION_TIME_PS = None     # flight time to the detector [ps]; thesis 8.53e6
RETAINED_POLICY = None       # "exclude_all_coupled" (thesis) | "exclude" | "refuse"
COULOMB_CLOSURE = None       # "partner_aware" (thesis) | "none"
SELF_BOUND_RELEASE = None    # "decoupled" (thesis) | "never"

# --- Source and geometry -----------------------------------------------------
R0_GS_ANGSTROM = None        # I2 ground-state distance [A]; thesis 2.666
SINGLE_INITIAL_POSITION = None  # True: all molecules at the droplet centre; thesis False
USE_SINGLE_DROPLET_SIZE = None  # True: SINGLE_DROPLET_SIZE for all; thesis False (size distribution)
SINGLE_DROPLET_SIZE = None   # He atoms per droplet when USE_SINGLE_DROPLET_SIZE
T_SOURCE_K = 20            # nozzle temperature [K] of the size distribution; thesis 14
P_SOURCE_BAR = None          # nozzle pressure [bar] of the size distribution; thesis 40
MOLECULE_BINDING_K = None    # I2 droplet binding [K]; thesis 313.2

# --- Anything else -----------------------------------------------------------
# Any other SimConfig field, applied after the settings above, e.g.
# {"E_coulomb_scale": 0.9}. Fields listed in docs/config_and_presets.md.
OVERRIDES: dict[str, object] = {}
# =============================================================================

#: Named setting -> ``SimConfig`` field. ``BIRTH_ENERGY_EV`` and the drag-law
#: settings are not fields; :func:`build_custom_cfg` handles them.
SETTING_FIELDS: dict[str, str] = {
    "NUM_MOLECULES": "num_molecules",
    "SEED": "seed",
    "ION_TIME_PS": "ion_simulation_time",
    "DRAG_GATE_STEEPNESS_A": "drag_gate_steepness",
    "ION_BINDING_EV": "binding_energy_I_ion_eV",
    "MASS_SCENARIO": "mass_scenario",
    "MASS_INITIAL_AMU": "mass_initial_amu",
    "INITIAL_SHELL_MODEL": "initial_shell_model",
    "PICKUP_RATE_PER_PS": "pickup_rate_coefficient",
    "EVAP_RRK_DOF": "evap_rrk_dof",
    "SHED_CONVENTION": "evaporation_shed_convention",
    "RETAINED_FRACTION": "internal_energy_retained_fraction",
    "COOLING_TAU_PS": "internal_energy_cooling_tau_ps",
    "DETECTION_ENABLED": "detection_stage_enabled",
    "DETECTION_TIME_PS": "detection_time_ps",
    "RETAINED_POLICY": "detection_droplet_retained_policy",
    "COULOMB_CLOSURE": "detection_coulomb_closure",
    "SELF_BOUND_RELEASE": "self_bound_gate_release",
    "R0_GS_ANGSTROM": "R0_GS_angstrom",
    "SINGLE_INITIAL_POSITION": "single_initial_position",
    "USE_SINGLE_DROPLET_SIZE": "use_single_droplet_size",
    "SINGLE_DROPLET_SIZE": "single_droplet_size",
    "T_SOURCE_K": "T_source_K",
    "P_SOURCE_BAR": "p_source_mbar",
    "MOLECULE_BINDING_K": "binding_energy_molecule_K",
}

#: Fields the drag-law settings own; ``OVERRIDES`` may not set them.
_LAW_FIELDS = ("drag_form", "drag_coefficients", "drag_bundle",
               "internal_energy_partition_fraction")

#: Accepted only under ``mass_scenario = "biphasic"`` (the biphasic and
#: detection config guards); reset to the defaults under ``"fixed"``.
_BIPHASIC_ONLY_FIELDS = ("initial_shell_model", "internal_energy_partition_law",
                         "self_bound_gate_release", "detection_stage_enabled")
#: Accepted only with the detection stage on.
_DETECTION_ONLY_FIELDS = ("detection_coulomb_closure",)

#: ``RUN_SIZE = "smoke"``: a pipeline check, not a result.
SMOKE_FIELDS: dict[str, object] = {"num_molecules": 20, "ion_simulation_time": 1.0}

_SIM_FIELDS = frozenset(f.name for f in dataclasses.fields(SimConfig))


def settings_from_module(run_size: str | None = None) -> dict[str, object]:
    """The USER SETTINGS as keyword arguments of :func:`build_custom_cfg`.

    Parameters
    ----------
    run_size : str or None
        ``"quick"`` or ``"smoke"``; ``None`` reads ``RUN_SIZE``. Smoke replaces
        ``num_molecules`` and ``ion_simulation_time`` by :data:`SMOKE_FIELDS`.

    Returns
    -------
    dict
        ``base_law``, ``coeff_overrides``, ``drag_form``, ``drag_coeffs``,
        ``birth_energy_eV``, ``field_values`` (SimConfig field ->
        value, ``None`` = keep the base law's) and ``overrides``.

    Raises
    ------
    ValueError
        On an unknown run size.
    """
    run_size = RUN_SIZE if run_size is None else run_size
    if run_size not in ("quick", "smoke"):
        raise ValueError(f"RUN_SIZE must be 'quick' or 'smoke', got {run_size!r}")
    module = sys.modules[__name__]
    field_values = {field: getattr(module, name) for name, field in SETTING_FIELDS.items()}
    if run_size == "smoke":
        field_values.update(SMOKE_FIELDS)
    return dict(
        base_law=BASE_LAW, coeff_overrides=dict(COEFF_OVERRIDES),
        drag_form=DRAG_FORM, drag_coeffs=None if DRAG_COEFFS is None else dict(DRAG_COEFFS),
        birth_energy_eV=BIRTH_ENERGY_EV, field_values=field_values,
        overrides=dict(OVERRIDES),
    )


def build_custom_cfg(
    *,
    base_law: str,
    coeff_overrides: Mapping[str, float] | None,
    drag_form: str | None,
    drag_coeffs: Mapping[str, float] | None,
    birth_energy_eV: float | None,
    field_values: Mapping[str, object],
    overrides: Mapping[str, object],
) -> SimConfig:
    """The run's ``SimConfig``: a thesis law with the settings applied.

    Order: the base preset (member ``s1``), ``field_values``, ``overrides``; under
    ``mass_scenario = "fixed"`` the run mass ``m_eff_amu`` is ``mass_initial_amu``;
    then the birth energy and the drag law. Not validated here (the runner
    validates; it accepts a custom law's pairings).

    Parameters
    ----------
    base_law : str
        ``"LQ"``, ``"LQ_eff"`` or ``"CC"`` (``presets.THESIS_PRESETS``).
    coeff_overrides : mapping or None
        Coefficients of the base law to replace; keys must be coefficients of its
        form. Non-empty makes the law custom.
    drag_form : str or None
        Form of a law of your own: ``"linear_quadratic"``, ``"linear_cubic"`` or
        ``"capped_cubic"``; ``None`` keeps the base law's drag. Not together with
        ``coeff_overrides`` (:func:`scripts.common.custom_law.custom_law`).
    drag_coeffs : mapping or None
        Every coefficient of ``drag_form`` (units in the USER SETTINGS comment).
    birth_energy_eV : float or None
        Ion internal energy at birth [eV]; sets
        ``internal_energy_partition_fraction = E0 / coulomb_available_eV``.
    field_values : mapping
        ``SimConfig`` field -> value; ``None`` keeps the base law's value.
    overrides : mapping
        Any other ``SimConfig`` field -> value, applied last.

    Returns
    -------
    SimConfig
        A custom law has ``drag_bundle = "custom"``, unstamped coefficients
        (extraction mass = the run's ``m_eff_amu``) and both
        ``allow_unvalidated_binding_pairing`` and
        ``allow_inconsistent_gate_pairing``. A thesis law whose binding or gate
        width was changed gets the matching flag.

    Raises
    ------
    ValueError
        On an unknown base law or form, ``drag_form`` together with
        ``coeff_overrides``, ``drag_coeffs`` without ``drag_form``, an unknown
        coefficient key, a missing coefficient, an unknown field, an override of a field a named
        setting owns, an ensemble size that is not a whole number (positivity
        is checked by ``SimConfig.validate``), or ``cooling_spatial_gate = "none"``
        with the detection stage on.
    """
    if base_law not in THESIS_PRESETS:
        raise ValueError(f"BASE_LAW must be one of {list(THESIS_PRESETS)}, got {base_law!r}")
    unknown = sorted(set(field_values) - _SIM_FIELDS)
    if unknown:
        raise ValueError(f"not SimConfig fields: {unknown}")
    bad = sorted(set(overrides) - _SIM_FIELDS)
    if bad:
        raise ValueError(f"OVERRIDES keys are not SimConfig fields: {bad}")
    owned = {field: name for name, field in SETTING_FIELDS.items()}
    taken = sorted(set(overrides) & (set(owned) | set(_LAW_FIELDS)))
    if taken:
        raise ValueError(
            "set these in their named settings, not in OVERRIDES: "
            + ", ".join(f"{k} ({owned.get(k, 'the drag-law settings')})" for k in taken))
    n = field_values.get("num_molecules")
    if n is not None and (isinstance(n, bool) or not isinstance(n, int)):
        raise ValueError(f"NUM_MOLECULES must be a whole number such as 500, got {n!r}")

    base = THESIS_PRESETS[base_law]("s1")
    chosen = {k: v for k, v in field_values.items() if v is not None}
    cfg = dataclasses.replace(base, **chosen, **overrides)
    cfg = dataclasses.replace(cfg, **_switched_off(cfg, set(chosen) | set(overrides)))
    if cfg.detection_stage_enabled and cfg.cooling_spatial_gate == "none":
        # Ungated cooling never lets a non-frozen ion decouple, so the detection
        # handover guard would fail only after the whole MD window.
        raise ValueError(
            "cooling_spatial_gate='none' cannot hand over to the detection stage "
            "(ions cooled outside the helium never decouple); keep 'density_scaled' "
            "or set DETECTION_ENABLED = False")
    if cfg.mass_scenario == "fixed":
        cfg = dataclasses.replace(cfg, m_eff_amu=cfg.mass_initial_amu)
    if birth_energy_eV is not None:
        cfg = dataclasses.replace(
            cfg, internal_energy_partition_fraction=birth_energy_eV / cfg.coulomb_available_eV)

    law = custom_law(base.drag_coefficients, coeff_overrides=coeff_overrides, drag_form=drag_form,
                     drag_coeffs=drag_coeffs)
    if law is not None:
        return with_custom_law(cfg, *law)
    # A thesis law keeps its calibration stamps; a changed binding or gate width
    # breaks that pairing, so the guard accepts it instead of refusing.
    if cfg.binding_energy_I_ion_eV != base.binding_energy_I_ion_eV:
        cfg = dataclasses.replace(cfg, allow_unvalidated_binding_pairing=True)
    if drag_gate_steepness(cfg) != drag_gate_steepness(base):
        cfg = dataclasses.replace(cfg, allow_inconsistent_gate_pairing=True)
    return cfg


def _switched_off(cfg: SimConfig, chosen: set[str]) -> dict[str, object]:
    """Fields the config guards allow only with the biphasic mass model or the
    detection stage, back at their ``SimConfig`` defaults when that is off.

    A field the user set (``chosen``) is left alone, so a contradiction still
    fails at validation.
    """
    needs = []
    if cfg.mass_scenario != "biphasic":
        needs += [f for f in _BIPHASIC_ONLY_FIELDS if f not in chosen]
    detection_on = cfg.detection_stage_enabled and "detection_stage_enabled" not in needs
    if not detection_on:
        needs += [f for f in _DETECTION_ONLY_FIELDS if f not in chosen]
    defaults = SimConfig()
    return {f: getattr(defaults, f) for f in needs}


def changed_fields(base: SimConfig, cfg: SimConfig) -> list[tuple[str, object, object]]:
    """``(field, base value, run value)`` of every field where ``cfg`` differs from ``base``.

    In declaration order; values compare exactly. A drag law shows as its form,
    coefficients and bundle id.
    """
    def shown(v):
        if isinstance(v, DragCoefficients):
            return f"{v.form} {dict(v.coefficients)} (bundle {v.bundle_id})"
        return v

    return [(f.name, shown(getattr(base, f.name)), shown(getattr(cfg, f.name)))
            for f in dataclasses.fields(SimConfig)
            if getattr(base, f.name) != getattr(cfg, f.name)]


def run_dir_for(run_name: str, *, smoke: bool) -> Path:
    """``data/runs/custom/<run_name>``, or ``data/runs/smoke/custom/<run_name>``.

    Raises
    ------
    ValueError
        If ``run_name`` is empty, ``.``/``..`` or contains a path separator.
    """
    root = RUNS_ROOT / "smoke" if smoke else RUNS_ROOT
    return root / "custom" / check_run_name(run_name)


def check_runnable(cfg: SimConfig, *, smoke: bool) -> None:
    """Refuse a run the runner would refuse, naming the setting to change.

    With the detection stage on, the ion window has to end at the handover
    (``battery.verify_handover_alignment``); smoke runs and runs without the
    detection stage take any window.

    Raises
    ------
    ValueError
        If the ion window misses the handover.
    """
    from i2_helium_md.simulation.battery import T_HANDOVER_PS, verify_handover_alignment

    if smoke or not cfg.detection_stage_enabled:
        return
    try:
        verify_handover_alignment(cfg)
    except ValueError as exc:
        raise ValueError(
            f"with the detection stage on, the ion window must end at the "
            f"{T_HANDOVER_PS:g} ps handover ({exc}). Set ION_TIME_PS = None, or "
            "DETECTION_ENABLED = False for another window.") from None


def main() -> int:
    """Build the config, show what changed, run it, write the detection summary.

    A setting that cannot run stops the script with one line naming it, before
    anything is written.
    """
    from i2_helium_md.simulation.battery import RunDirectoryMismatch

    smoke = RUN_SIZE == "smoke"
    try:
        cfg = build_custom_cfg(**settings_from_module())
        run_dir = run_dir_for(RUN_NAME, smoke=smoke)
    except ValueError as exc:
        raise SystemExit(f"[custom] settings not accepted: {exc}") from None
    try:
        cfg.validate()
        check_runnable(cfg, smoke=smoke)
    except ValueError as exc:
        raise SystemExit(f"[custom] settings not accepted: {exc}") from None
    accepted = accepted_pairings(cfg)
    if accepted:
        print(f"[custom] {', '.join(accepted)} pairing not calibrated for this run "
              "and accepted (docs/custom_run.md)")
    _print_changes(cfg, run_dir)
    try:
        return _run(cfg, run_dir, smoke=smoke)
    except RunDirectoryMismatch as exc:
        raise SystemExit(f"[custom] {exc}\n[custom] pick a new RUN_NAME, or move "
                         "that directory away.") from None


def _print_changes(cfg: SimConfig, run_dir: Path) -> None:
    base = THESIS_PRESETS[BASE_LAW]("s1")
    print(f"[custom] base law {BASE_LAW} (member s1); run dir {run_dir}")
    rows = changed_fields(base, cfg)
    if not rows:
        print("[custom] no field differs from the base law")
    width = max((len(name) for name, _, _ in rows), default=0)
    for name, before, after in rows:
        print(f"  {name:<{width}}  {before!r}  ->  {after!r}")


def _run(cfg: SimConfig, run_dir: Path, *, smoke: bool) -> int:
    from i2_helium_md.simulation.battery import run_member, run_neutral_and_ion

    if not cfg.detection_stage_enabled:
        run_neutral_and_ion(cfg, run_dir)
        print(f"[custom] done: {run_dir} (no detection stage, so no detection summary)")
        return 0
    run_member(cfg, run_dir, smoke=smoke)
    if smoke:
        print(f"[custom] smoke run done: {run_dir} (no summary for smoke runs)")
        return 0
    from scripts.post_processing.diagnostics import plot_detection_summary
    code = plot_detection_summary.main(run_dir)
    write_scores(run_dir)
    return code


def write_scores(run_dir: Path) -> Path:
    """Score the finished run like a thesis pool and write ``<run_dir>/scores.csv``.

    The row has the columns of ``data/runs/thesis_scores.csv``
    (``battery_score.score_pool``), labelled with the run's directory name; the
    main values (``battery_score.SUMMARY_COLUMNS``) are printed. Needs
    ``cfg.json`` and ``detection.npz``. ``KE*``, ``midHot`` and ``deepKE`` are NaN
    when too few ions fill their bins, more likely at a small ``NUM_MOLECULES``.

    Returns
    -------
    Path
        The written ``scores.csv``.
    """
    from i2_helium_md.postprocess.scoring import battery_score

    row = battery_score.score_pool(run_dir, run_dir.name)
    print(battery_score.format_table([{c: row[c] for c in battery_score.SUMMARY_COLUMNS}]))
    path = battery_score.write_rows_csv(run_dir / "scores.csv", [row])
    print(f"[custom] scores -> {path}")
    return path


if __name__ == "__main__":
    raise SystemExit(main())
