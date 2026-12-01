"""Generate calibration drag runs: the thesis laws, or a law of your own, with diagnostics.

A drag law is calibrated on two droplet cases: the 18 A trace against TDDFT and the
9 A exit bound against HeDFT. Every law gets a folder under
``data/runs/calibration/`` (gitignored) with one run per case and the diagnostic
figures::

    calibration/<law>/18A/   calibration/<law>/9A/   calibration/<law>/figures/

The runs are deterministic and at fixed mass (I+ + 21 He), on the thesis recipe:
N = 50, 30 ps, dt 0.01 ps, seed 20260604, 3.5 A drag gate. After the runs the
figures and scores of
``scripts/post_processing/diagnostics/plot_hedft_comparison.py`` are written to
``<law>/figures/``. A finished run with the same model is skipped; a partial one
or one with another model is refused.

* ``RUN_SET = "thesis"``: LQ, LQ_eff and CC with both cases, and ``LQ_stuck/18A``
  (LQ at the TDDFT binding 0.308 eV, the trapped-ion demonstration). The runs
  behind the thesis calibration figures (``scripts/common/calibration_runs.py``).
* ``RUN_SET = "custom"``: both cases of a law of your own, in
  ``calibration/custom/<RUN_NAME>``. The law is a thesis law (``BASE_LAW``), with
  single coefficients replaced (``COEFF_OVERRIDES``), or, with ``DRAG_FORM`` set, a
  form with coefficients of your own. A law whose coefficients you set is stored
  as ``drag_bundle = "custom"`` (docs/custom_run.md).

Usage::

    # edit USER SETTINGS, then:
    python scripts/gen_calibration_runs.py
"""

from __future__ import annotations

from pathlib import Path
import sys

# =============================================================================
# USER SETTINGS
# =============================================================================

RUN_SET = "thesis"   # "thesis" | "custom"

# --- custom law (RUN_SET = "custom"); None = the thesis value ------------------
RUN_NAME = "my_law"          # folder under data/runs/calibration/custom/
BASE_LAW = "LQ"              # "LQ" | "LQ_eff" | "CC": the law, or with DRAG_FORM its binding
# Change single coefficients of the base law, e.g. {"c": 2.0}.
# LQ and LQ_eff are linear_quadratic {a, c}; CC is capped_cubic {b, v_c, p_tail}.
COEFF_OVERRIDES: dict[str, float] = {}
# Or a law of your own: set DRAG_FORM (then not COEFF_OVERRIDES) and all its DRAG_COEFFS.
# gamma(v) = |F_drag(v)| / v [amu/ps]:
#   "linear_quadratic"  a + c*v    a [amu/ps], c [amu/A]
#   "linear_cubic"      a + b*v^2  a [amu/ps], b [amu*ps/A^2]
#   "capped_cubic"      b*v^2 below v_c [A/ps], b*v_c^2*(v/v_c)^p_tail above
DRAG_FORM: str | None = None                 # None: the base law's drag
DRAG_COEFFS: dict[str, float] | None = None  # e.g. {"a": 15.0, "b": 0.5} with "linear_cubic"
RIDGE_C = None               # c [amu/A] of an m = 21 calibration-ridge point (BASE_LAW "LQ")
ION_BINDING_EV = None        # effective I+ binding [eV]; None = the law's own
DRAG_GATE_STEEPNESS_A = None  # drag-gate width [A]; None = 3.5
MASS_AMU = None              # fixed ion mass [amu]; None = I+ + 21 He (210.95)
N = 50                       # ensemble size
SEED = 20260604
ION_TIME_PS = 30.0           # ion window [ps] of both cases
DT_ION_PS = 0.01
CASES_TO_RUN = ("18A", "9A")  # both, or one of them

# =============================================================================
# PROJECT IMPORT SETUP
# =============================================================================

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from i2_helium_md.simulation.battery import (  # noqa: E402
    RunDirectoryMismatch,
    run_neutral_and_ion,
)
from scripts.common.calibration_runs import (  # noqa: E402
    CALIBRATION_ROOT,
    CASES,
    LAW_FOLDERS,
    build_custom_calibration_cfg,
    calibration_runs,
)
from scripts.common.custom_law import (  # noqa: E402
    PAIRING_WARNINGS,
    accepted_pairings,
    check_run_name,
    hidden_pairing_warnings,
)

OUTPUT_ROOT = CALIBRATION_ROOT


def write_figures(law_dir: Path) -> Path:
    """The diagnostic figures and scores of ``law_dir`` (``plot_hedft_comparison``)."""
    from scripts.post_processing.diagnostics.plot_hedft_comparison import write_law_figures

    return write_law_figures(law_dir)


def custom_cfgs() -> dict[str, object]:
    """The custom law's config per case of ``CASES_TO_RUN``, from USER SETTINGS.

    Raises
    ------
    ValueError
        On an unknown case or an invalid setting.
    """
    unknown = sorted(set(CASES_TO_RUN) - set(CASES))
    if unknown or not CASES_TO_RUN:
        raise ValueError(f"CASES_TO_RUN must name cases of {list(CASES)}, got {CASES_TO_RUN!r}")
    return {case: build_custom_calibration_cfg(
        case, base_law=BASE_LAW, coeff_overrides=COEFF_OVERRIDES,
        drag_form=DRAG_FORM, drag_coeffs=DRAG_COEFFS, ridge_c=RIDGE_C,
        e_bind_eV=ION_BINDING_EV, gate_A=DRAG_GATE_STEEPNESS_A, mass_amu=MASS_AMU,
        num_molecules=N, seed=SEED, ion_time_ps=ION_TIME_PS, dt_ion_ps=DT_ION_PS)
        for case in CASES if case in CASES_TO_RUN}


def main() -> int:
    """Make the selected runs, then write their figures."""
    if RUN_SET not in ("thesis", "custom"):
        raise SystemExit(f"RUN_SET must be 'thesis' or 'custom', got {RUN_SET!r}")
    if RUN_SET == "thesis":
        with hidden_pairing_warnings(PAIRING_WARNINGS):   # re-checked by each run
            runs = calibration_runs()
        for name, cfg in runs.items():
            with hidden_pairing_warnings(accepted_pairings(cfg)):
                run_neutral_and_ion(cfg, OUTPUT_ROOT / name)
        for folder in LAW_FOLDERS:
            write_figures(OUTPUT_ROOT / folder)
        return 0

    try:
        law_dir = OUTPUT_ROOT / "custom" / check_run_name(RUN_NAME)
        cfgs = custom_cfgs()
    except (ValueError, FileNotFoundError) as exc:
        raise SystemExit(f"[calibration] settings not accepted: {exc}") from None
    cfg = next(iter(cfgs.values()))
    print(f"[calibration] {law_dir}: {cfg.drag_form} {dict(cfg.drag_coefficients.coefficients)} "
          f"(bundle {cfg.drag_bundle}), E_bind {cfg.binding_energy_I_ion_eV:.4f} eV, "
          f"m {cfg.m_eff_amu:.4f} amu, gate {cfg.drag_gate_steepness} A, N {cfg.num_molecules}")
    accepted = accepted_pairings(cfg)
    if accepted:
        print(f"[calibration] {', '.join(accepted)} pairing not calibrated for this law "
              "and accepted; their warnings are hidden (docs/custom_run.md)")
    try:
        for case, case_cfg in cfgs.items():
            with hidden_pairing_warnings(accepted_pairings(case_cfg)):
                run_neutral_and_ion(case_cfg, law_dir / case)
    except RunDirectoryMismatch as exc:
        raise SystemExit(f"[calibration] {exc}\n[calibration] pick a new RUN_NAME, or move "
                         "that folder away.") from None
    write_figures(law_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
