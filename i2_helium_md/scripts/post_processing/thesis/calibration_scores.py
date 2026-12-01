"""Calibration series and scores of the thesis laws (docs/calibration.md): LQ / LQ_eff / CC vs TDDFT.

Reads the finished 18 A and 9 A runs of each law (``data/runs/calibration/<law>/``,
made by ``scripts/gen_calibration_runs.py``) and writes their series + scores; the thesis
figure is drawn from those CSVs by ``calibration_law_comparison_figure`` (plot-only,
called at the end) as ``data/figures/thesis_results_discussion/calibration_LQ*.png``.
Its three panels:

(a) 18 A: ensemble-mean |v| of I2 (the Method-B scored atom) vs the smoothed
    TDDFT reference (raw TDDFT |v1|, |v2| in the background), scoring window
    shaded, in-window RMSE in the legend.
(b) 9 A (validity check, radial MD): ensemble-mean |v| vs HeDFT atoms 1 / 2,
    exit window shaded, exit margin vs atom 1 in the legend (9 A exit bound).
(c) The ungated bulk laws F(v), with the speed range the 18 A trace probes.

Laws (production coefficients, not refit):

* LQ -- thesis production law: linear + quadratic, c 1.6 (committed
  ``calibration_ridge/ridge/check_LQ.json``), 3.5 A gate, run at the extraction mass
  m = I+ + 21 He.
* LQ_eff -- effective high-tail variant: LQ with a 19.8, E_bind 0.0482 eV
  (``LQ_eff`` bundle), same setup; not
  calibration-consistent by construction (it fails 18 A), shown as the departure.
* CC -- the contrast law re-landed at the production settings
  (preset ``THESIS_PRESETS["CC"]``): capped cubic (``CC`` bundle b with its stamped
  cap, p_tail -1, v_c 5.40), 3.5 A gate (``allow_inconsistent_gate_pairing``:
  the bundle was extracted at 14.2 A), run at m = 21 He like LQ / LQ_eff. Its
  production-only knobs (tau 4.4, E0 0.424) do not enter fixed-mass calibration.

Anchors (exact; a difference is reported): the LQ 18 A RMSE against the committed
``calibration_ridge/ridge/check_LQ.json`` and its 9 A margin against the committed
``calibration_ridge/exit_bound_9A/LQ.json``. LQ_eff and the re-landed CC have no committed
calibration value (new numbers, reported as measured).

18 A is scored over the ridge's 20 ps (``ION_TIME_PS``): the stored runs last 30 ps,
so the series is their first 2000 steps and the escape fraction is taken at 20 ps,
as the calibration objective takes them; their first 20 ps are bit-identical to
the objective's own integration.

Writes the series ``data/figures/thesis_microscopic_calibration/calibration_LQ_LQ_eff_CC_series.csv`` +
``calibration_LQ_LQ_eff_CC_scores.csv`` (the inputs of ``calibration_law_comparison_figure``).

Usage::

    python scripts/post_processing/thesis/calibration_scores.py
"""

from __future__ import annotations

import csv
from pathlib import Path
import sys

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

# =============================================================================
# USER SETTINGS
# =============================================================================
OUT_DIR = PROJECT_ROOT / "data" / "figures" / "thesis_microscopic_calibration"
GATE_A = 3.5                # density-gate width of every law here [A]

from i2_helium_md import load_capped_cc, tddft_reference_path  # noqa: E402
from i2_helium_md.extraction.trajectory_matching import _escape_fraction  # noqa: E402
from i2_helium_md.postprocess import load_hedft_trajectory  # noqa: E402
from i2_helium_md.postprocess.diagnostics.compare_trajectories import (  # noqa: E402
    compare_speed_to_reference,
)
from i2_helium_md.postprocess.references.hedft_loader import (  # noqa: E402
    load_smoothed_speed_reference,
)
from scripts.common.method_b_ridge import (  # noqa: E402
    DT_ION_PS, ION_TIME_PS, EXIT_BOUND_DIR, RIDGE_M_EFF_AMU, RIDGE_DIR,
    HEDFT_9A_PATH, REFERENCE_FILENAME, _window_9a, load_json, score_run,
)
from scripts.post_processing.thesis.anchors import report  # noqa: E402
from scripts.post_processing.diagnostics.plot_hedft_comparison import ensemble_mean_series  # noqa: E402
from scripts.common.calibration_runs import (  # noqa: E402
    BUNDLE_M_EFF_AMU,
    LINEAR_QUADRATIC_LAWS,
    bound_run_name,
    finished_calibration_run,
)


HEDFT_18A_PATH = tddft_reference_path("18A")
STEM = "calibration_LQ_LQ_eff_CC"
#: 18 A steps scored: the calibration objective's run length (20 ps at 0.01 ps).
SCORE_STEPS = round(ION_TIME_PS / DT_ION_PS)


def run_18a() -> dict:
    """18 A series, RMSE and escape per law, read from the stored runs ``<law>/18A``.

    All at m = 21, 3.5 A gate. Each run is scored over its first
    :data:`SCORE_STEPS` steps (the calibration objective's 20 ps): the ensemble-mean
    |v2| of I2 against the smoothed TDDFT trace inside its time span, and the escape
    fraction at the last of those steps.

    Returns
    -------
    dict
        ``law -> {t, v, rmse, escape, m_amu, gate_A, e_bind, law}``; ``t`` [ps],
        ``v`` [A/ps] the first :data:`SCORE_STEPS` steps.

    Raises
    ------
    FileNotFoundError, RunDirectoryMismatch
        A run is missing, partial or holds another model (``finished_calibration_run``).
    ValueError
        A run has fewer than :data:`SCORE_STEPS` steps.
    """
    ref = load_smoothed_speed_reference(tddft_reference_path("18A", REFERENCE_FILENAME))
    t_ref, v_ref = np.asarray(ref.time_ps, dtype=float), np.asarray(ref.speed_Aps, dtype=float)
    window = (float(t_ref[0]), float(t_ref[-1]))

    h = load_capped_cc(expected_m_eff_amu=BUNDLE_M_EFF_AMU)
    laws = {label: (e_bind, f"a {a:.2f}, c {c}, E {e_bind:.3f}")
            for label, (a, c, e_bind) in LINEAR_QUADRATIC_LAWS.items()}
    # CC re-landed: the CC bundle's b / E_bind with its stamped cap, scored in
    # the same m = 21 / 3.5 A setup (no committed anchor at 3.5 A).
    laws["CC"] = (h.effective_binding_energy_I_ion_eV,
                  f"b {h.coefficients['b']:.3f}, v_c {h.coefficients['v_c']:.2f}")

    out = {}
    for label, (e_bind, law) in laws.items():
        run = finished_calibration_run(f"{label}/18A")
        ion = run.load_ion()
        t, _, _, v2 = ensemble_mean_series(ion)
        if len(t) < SCORE_STEPS:
            raise ValueError(f"{run.root}: {len(t)} steps, fewer than the {SCORE_STEPS} "
                             f"scored; make it again with scripts/gen_calibration_runs.py")
        rmse = float(compare_speed_to_reference(
            ion, atom="I2", t_ref_ps=t_ref, ref_speed_Aps=v_ref, window=window).rmse)
        escape = _escape_fraction(ion, run.load_cfg().potential_steepness,
                                  step=SCORE_STEPS - 1)
        out[label] = dict(t=t[:SCORE_STEPS], v=v2[:SCORE_STEPS], rmse=rmse, escape=escape,
                          m_amu=RIDGE_M_EFF_AMU, gate_A=GATE_A, e_bind=e_bind, law=law)
        print(f"  18A {label}: rmse {rmse:.4f}, escape {escape}")
    return out


def run_9a() -> tuple[dict, object]:
    hedft, window = load_hedft_trajectory(HEDFT_9A_PATH), _window_9a()
    runs = {label: finished_calibration_run(bound_run_name(label)) for label in (*LINEAR_QUADRATIC_LAWS, "CC")}
    out = {}
    for label, run in runs.items():
        row = score_run(run.root, hedft, window)
        t, _, v1, v2 = ensemble_mean_series(run.load_ion())
        out[label] = dict(t=t, v=0.5 * (v1 + v2), row=row)
        print(f"  9A {label}: margin {row['margin_Aps']:+.3f} ({'pass' if row['pass'] else 'FAIL'}), "
              f"m {row['m_eff_amu']:.3f}")
    return out, hedft


def committed_lq() -> tuple[float, float]:
    """Committed LQ 18 A RMSE and 9 A exit margin [A/ps]."""
    return (load_json(RIDGE_DIR / "check_LQ.json")["rmse_18A_Aps"],
            load_json(EXIT_BOUND_DIR / "LQ.json")["margin_Aps"])


def anchor_differences(runs18: dict, runs9: dict) -> list[str]:
    """LQ values that differ from the committed ones (exact comparison)."""
    rmse, margin = committed_lq()
    return [f"LQ {name}: {value!r} vs {ref!r}" for name, value, ref in (
        ("18 A RMSE", runs18["LQ"]["rmse"], rmse),
        ("9 A margin", runs9["LQ"]["row"]["margin_Aps"], margin)) if value != ref]


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("===== calibration thesis runs: LQ / LQ_eff / CC =====")
    runs18 = run_18a()
    runs9, _ = run_9a()
    report(anchor_differences(runs18, runs9), "anchor OK: LQ bit-exact")

    series_rows = []
    for label, d in runs18.items():
        series_rows += [("18A", label, ti, vi) for ti, vi in zip(d["t"], d["v"])]
    for label, d in runs9.items():
        series_rows += [("9A", label, ti, vi) for ti, vi in zip(d["t"], d["v"])]

    with open(OUT_DIR / f"{STEM}_series.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(("case", "law", "time_ps", "mean_speed_Aps"))
        w.writerows(series_rows)
    with open(OUT_DIR / f"{STEM}_scores.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(("law", "drag", "e_bind_eV", "m_amu", "gate_A", "rmse_18A_Aps",
                    "escape_18A", "v_exit_9A_Aps", "v_exit_atom1_Aps", "margin_9A_Aps", "pass_9A"))
        for label, d in runs18.items():
            row = runs9[label]["row"]
            w.writerow((label, d["law"], d["e_bind"], d["m_amu"], d["gate_A"], d["rmse"],
                        d["escape"], row["v_exit_md_Aps"], row["v_exit_atom1_Aps"],
                        row["margin_Aps"], row["pass"]))
    # the thesis figure drawn from the CSVs just written (lazy:
    # calibration_law_comparison_figure imports this module)
    from scripts.post_processing.thesis import calibration_law_comparison_figure
    return calibration_law_comparison_figure.main()


if __name__ == "__main__":
    raise SystemExit(main())
