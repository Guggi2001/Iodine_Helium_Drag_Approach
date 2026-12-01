"""``calibration_law_figure.py`` — the thesis-style calibration law figure (plot-only).

Runs no MD: it reads the committed calibration series / scores CSVs
(``data/figures/thesis_microscopic_calibration/``), the TDDFT references and the drag bundles.
Locks the anchor report (LQ RMSE / 9 Å margin bit-exact vs the committed ridge
JSONs), the variant table, the bulk-law coefficients and that the builder
draws one trace per law in every panel. Agg backend, figures closed, nothing
written to disk.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = PROJECT_ROOT / "scripts" / "post_processing" / "thesis" / "calibration_law_figure.py"


@pytest.fixture(scope="module")
def mod():
    spec = importlib.util.spec_from_file_location("calibration_law_figure_under_test", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def data(mod):
    from i2_helium_md import tddft_reference_path
    from i2_helium_md.postprocess import load_hedft_trajectory
    from i2_helium_md.postprocess.references.hedft_loader import load_smoothed_speed_reference
    return dict(
        series=mod.read_series(), scores=mod.read_scores(), coeffs=mod.law_coefficients(),
        ref18=load_smoothed_speed_reference(
            tddft_reference_path("18A", mod.REFERENCE_FILENAME)),
        hedft18=load_hedft_trajectory(mod.HEDFT_18A_PATH),
        hedft9=load_hedft_trajectory(mod.HEDFT_9A_PATH),
    )


class TestData:
    def test_variants(self, mod):
        assert mod.VARIANTS == {"production_LQ_CC": ("LQ", "CC"),
                                "production_LQ_LQ_eff": ("LQ", "LQ_eff")}

    def test_exit_bound_is_the_committed_atom1_exit_speed(self, mod, data):
        bound = mod.exit_bound_Aps(data["scores"], ("LQ", "LQ_eff", "CC"))
        assert bound == float(data["scores"]["LQ"]["v_exit_atom1_Aps"])
        # margin = law exit mean - bound (the pass criterion the figure annotates)
        for k in ("LQ", "LQ_eff", "CC"):
            row = data["scores"][k]
            assert float(row["v_exit_9A_Aps"]) - bound == pytest.approx(
                float(row["margin_9A_Aps"]), abs=1e-12)

    def test_anchor_passes_on_committed_csvs(self, mod, data):
        assert mod.anchor_differences(data["scores"], data["series"]) == []

    def test_anchor_reports_a_drifted_lq_rmse(self, mod, data):
        scores = {k: dict(v) for k, v in data["scores"].items()}
        scores["LQ"]["rmse_18A_Aps"] = str(float(scores["LQ"]["rmse_18A_Aps"]) + 1e-12)
        (text,) = mod.anchor_differences(scores, data["series"])
        assert "LQ 18 Å RMSE" in text

    def test_missing_series_raises(self, mod, data):
        with pytest.raises(ValueError, match="series CSV lacks"):
            mod.anchor_differences(data["scores"], {})

    def test_coefficients_match_the_scored_laws(self, mod, data):
        # LQ / LQ_eff: lq at the LINEAR_QUADRATIC_LAWS (a, c); CC: capped cubic at the production cap
        for label, (a, c, _) in mod.LINEAR_QUADRATIC_LAWS.items():
            assert data["coeffs"][label].coefficients == {"a": a, "c": c}
        h = data["coeffs"]["CC"].coefficients
        assert h["v_c"] == 5.40
        assert f"b {h['b']:.3f}" in data["scores"]["CC"]["drag"]

    def test_bulk_force_is_ungated(self, mod, data):
        v = np.array([1.0, 3.0])
        a, c = mod.LINEAR_QUADRATIC_LAWS["LQ"][:2]
        f = mod.drag_force(v, np.full_like(v, mod.BULK_DEPTH_A), data["coeffs"]["LQ"], mod.GATE_A)
        np.testing.assert_allclose(f, a * v + c * v * v, rtol=1e-12)


class TestBuilder:
    @pytest.mark.parametrize("keys", [("LQ", "CC"), ("LQ", "LQ_eff", "CC")])
    def test_one_trace_per_law_in_every_panel(self, mod, data, keys):
        fig = mod.build_calibration(keys, data["series"], data["scores"], data["coeffs"],
                              data["ref18"], data["hedft18"], data["hedft9"])
        try:
            assert fig.get_size_inches()[1] == pytest.approx(
                mod.FIG_T0["height_by_nlaws"][len(keys)])
            ax18, ax9, axF = fig.axes
            assert len(ax18.lines) == 3 + len(keys)      # raw v1, raw v2, smoothed
            assert len(ax9.lines) == 3 + len(keys)       # raw atoms 1 / 2, exit bound
            assert len(axF.lines) == len(keys)
            # (b) draws the TDDFT atoms exactly like (a)'s raw traces (one legend entry)
            raw18, raw9 = ax18.lines[0], ax9.lines[0]
            assert (raw18.get_color(), raw18.get_linewidth()) == (raw9.get_color(),
                                                                  raw9.get_linewidth())
            labels = [t.get_text() for leg in fig.legends for t in leg.get_texts()]
            assert labels[:3] == [r"TDDFT $|v_1|$, $|v_2|$", r"Smoothed $|v_1|$",
                                  "Exit-speed bound"]
            assert labels[3:] == [mod.LAWS[k][1] for k in keys]
        finally:
            plt.close(fig)

    def test_figure_spans_the_text_width(self, mod):
        for fig_style in (mod.FIG_T0, mod.FIG_RIDGE):
            assert fig_style["figsize"][0] == pytest.approx(mod.TEXTWIDTH_IN)


class TestRidge:
    def test_grid_rows_and_lq_check(self, mod, data):
        ridge = mod.read_ridge(data["coeffs"]["LQ"])
        cs = [c for c, _, _ in ridge]
        assert cs == sorted(cs) and 1.6 in cs
        # the 9 Å bound cuts the steepest point only (c 7.224, THESIS_DISCUSSION.md §0 (tag thesis-final))
        assert [c for c, _, ok in ridge if not ok] == [7.224]

    def test_rejects_a_lq_that_is_not_the_ridge_lq(self, mod, data):
        from dataclasses import replace
        lq = data["coeffs"]["LQ"]
        off = replace(lq, coefficients={**lq.coefficients, "a": lq.coefficients["a"] + 1e-9})
        with pytest.raises(ValueError, match="LQ row"):
            mod.read_ridge(off)

    def test_draws_every_ridge_point_once_per_panel(self, mod, data):
        lq = data["coeffs"]["LQ"]
        ridge = mod.read_ridge(lq)
        fig = mod.build_ridge(ridge, lq, data["ref18"])
        try:
            ax, axz, cbar = fig.axes
            for a in (ax, axz):
                assert len(a.lines) == len(ridge)        # c = 1.6 drawn as LQ, not twice
            labels = [t.get_text() for t in ax.get_legend().get_texts()]
            assert labels == ["18 Å trace speeds", "Fails 9 Å bound", "LQ ($c$ = 1.6)"]
        finally:
            plt.close(fig)
