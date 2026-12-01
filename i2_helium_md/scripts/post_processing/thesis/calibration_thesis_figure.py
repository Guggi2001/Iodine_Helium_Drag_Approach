"""calibration thesis runs (docs/calibration.md): LQ / LQ_eff / CC vs TDDFT.

Integrates 18 A in memory, reads the finished 9 A runs (made by
``scripts/gen_calibration_runs.py``) and writes their series + scores; the thesis
figure is drawn from those CSVs by ``calibration_law_figure`` (plot-only, called at
the end) as ``data/figures/thesis_results_discussion/production_LQ*.png``. The three panels:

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

Writes the series ``data/figures/thesis_microscopic_calibration/calibration_LQ_LQ_eff_CC_series.csv`` +
``calibration_LQ_LQ_eff_CC_scores.csv`` (the inputs of ``calibration_law_figure``, which
also draws ``calibration_ridge_m21_laws.png`` from the committed ``ridge_m21.csv``).

Usage::

    python scripts/post_processing/thesis/calibration_thesis_figure.py
"""

from __future__ import annotations

import csv
from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

# =============================================================================
# USER SETTINGS
# =============================================================================
OUT_DIR = PROJECT_ROOT / "data" / "figures" / "thesis_microscopic_calibration"
GATE_A = 3.5                # density-gate width of every law here [A]

from i2_helium_md import load_capped_cc, tddft_reference_path  # noqa: E402
from i2_helium_md.extraction.trajectory_matching import (  # noqa: E402
    build_case_setup,
    evaluate_form_objective,
)
from i2_helium_md.physics.drag import CAPPED_CUBIC, LINEAR_QUADRATIC  # noqa: E402
from i2_helium_md.postprocess import load_hedft_trajectory  # noqa: E402
from i2_helium_md.simulation.ion import run_ion_propagation  # noqa: E402
from scripts.extraction.method_b_ridge import (  # noqa: E402
    DT_ION_PS, ION_TIME_PS, N, SEED, EXIT_BOUND_DIR, RIDGE_M_EFF_AMU, RIDGE_DIR,
    GATE_OVERRIDES, HEDFT_9A_PATH, REFERENCE_FILENAME, _window_9a, load_json, score_run,
)
from scripts.post_processing.thesis.anchors import report  # noqa: E402
from scripts.post_processing.diagnostics.plot_hedft_comparison import ensemble_mean_series  # noqa: E402
from scripts.calibration_runs import (  # noqa: E402
    BUNDLE_M_EFF_AMU,
    LINEAR_QUADRATIC_LAWS,
    bound_run_name,
    finished_calibration_run,
)


HEDFT_18A_PATH = tddft_reference_path("18A")
STEM = "calibration_LQ_LQ_eff_CC"


def _scored_run(form, coefficients, e_bind, setup):
    """Engine objective + the ion checkpoint it scored (one integration)."""
    captured = []

    def run_fn(cfg, neutral):
        captured.append((run_ion_propagation(cfg, neutral), cfg.drag_coefficients))
        return captured[-1][0]

    r = evaluate_form_objective(form, coefficients, e_bind, setup, run_fn=run_fn)
    return r, *captured[0]


def run_18a() -> dict:
    """18 A ensemble means + RMSE per law (all at m = 21, 3.5 A gate)."""
    setup21 = build_case_setup(
        "18A", num_molecules=N, seed=SEED, ion_time_ps=ION_TIME_PS, dt_ion_ps=DT_ION_PS,
        reference_filename=REFERENCE_FILENAME,
        cfg_overrides={**GATE_OVERRIDES, "m_eff_amu": RIDGE_M_EFF_AMU,
                       "mass_initial_amu": RIDGE_M_EFF_AMU},
    )
    out = {}
    for label, (a, c, e_bind) in LINEAR_QUADRATIC_LAWS.items():
        r, ion, coeffs = _scored_run(LINEAR_QUADRATIC, {"a": a, "c": c}, e_bind, setup21)
        out[label] = dict(ion=ion, coeffs=coeffs, rmse=r.rmse_Aps, escape=r.escape_fraction,
                          m_amu=RIDGE_M_EFF_AMU, gate_A=GATE_A, e_bind=e_bind,
                          law=f"a {a:.2f}, c {c}, E {e_bind:.3f}")
        print(f"  18A {label}: rmse {r.rmse_Aps:.4f}, escape {r.escape_fraction}")

    # CC re-landed: the CC bundle's b / E_bind with its stamped cap, scored in
    # the same m = 21 / 3.5 A setup (no committed anchor at 3.5 A).
    h = load_capped_cc(expected_m_eff_amu=BUNDLE_M_EFF_AMU)
    e_bind = h.effective_binding_energy_I_ion_eV
    r, ion, coeffs = _scored_run(CAPPED_CUBIC, h.coefficients, e_bind, setup21)
    out["CC"] = dict(ion=ion, coeffs=coeffs, rmse=r.rmse_Aps, escape=r.escape_fraction,
                       m_amu=RIDGE_M_EFF_AMU, gate_A=GATE_A, e_bind=e_bind,
                       law=f"b {h.coefficients['b']:.3f}, v_c {h.coefficients['v_c']:.2f}")
    print(f"  18A CC: rmse {r.rmse_Aps:.4f}, escape {r.escape_fraction}, "
          f"b {h.coefficients['b']:.4f}, E_bind {e_bind:.4f}")
    return out, setup21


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
    runs18, _ = run_18a()
    runs9, _ = run_9a()
    report(anchor_differences(runs18, runs9), "anchor OK: LQ bit-exact")

    series_rows = []
    for label, d in runs18.items():
        t, _, _, v2 = ensemble_mean_series(d["ion"])
        series_rows += [("18A", label, ti, vi) for ti, vi in zip(t, v2)]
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
    # the thesis figures (law + ridge), from the CSVs just written (lazy:
    # calibration_law_figure imports this module)
    from scripts.post_processing.thesis import calibration_law_figure
    return calibration_law_figure.main()


if __name__ == "__main__":
    raise SystemExit(main())
