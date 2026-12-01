"""``production_lq_thesis_figure.py`` — the LQ thesis figures (LQ-1 / LQ-2 / LQ-3).

Locks recipe parity with ``summary_sections`` (the script re-draws, it must
not re-derive): the size and KE arrays equal the ones the detection-summary
sections draw, and the KED-shape arrays are the committed curve recipe
(exported columns, smoothing windows, histogram grid, v(<E>) markers). Also locks the style merge, the anchor guard
and that the builders render. Synthetic detections only (same fixture as
``test_plot_detection_summary``); committed ihe_ked / abundance references;
Agg backend, figures closed, nothing written to disk.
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

from tests.test_detected_view import make_rich_detection  # noqa: E402

from i2_helium_md.postprocess import (  # noqa: E402
    detected_ensemble_view,
    load_he_abundance_reference,
    load_ihe_ked_reference,
)
from i2_helium_md.postprocess.scoring.production_scores import (  # noqa: E402
    read_production_detection,
)

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = PROJECT_ROOT / "scripts" / "post_processing" / "thesis" / "production_lq_thesis_figure.py"
IHE_KED_DIR = PROJECT_ROOT / "data" / "reference" / "ihe_ked"
ABUNDANCE = PROJECT_ROOT / "data" / "reference" / "integrated_i_he_abundance.csv"


@pytest.fixture(scope="module")
def mod():
    spec = importlib.util.spec_from_file_location("production_lq_thesis_figure_under_test", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def sections(mod):
    # the script imports it from scripts/post_processing/common/
    from scripts.post_processing.common import summary_sections
    return summary_sections


@pytest.fixture(scope="module")
def inputs():
    # 6 molecules / 12 ions: solvated n = 1 / 2 / 3 (several each, so the
    # chi^2 min-count passes), one suppressed, one retained; A/ps speeds.
    n = [1.0, 1.0, 2.0, 2.0, 1.0, 3.0, 2.0, 1.0, 6.0, 9.0, 3.0, 1.0]
    reason = ["frozen"] * 8 + ["suppressed", "droplet_retained", "frozen", "frozen"]
    det = make_rich_detection(
        n, reason,
        vx=[9.0, 9.5, 8.0, 8.4, 9.2, 7.5, 8.1, 9.8, 8.0, 99.0, 7.2, 9.1],
        vy=[1.0, 0.5, 1.0, 0.2, 0.3, 0.4, 0.9, 0.1, 6.0, 99.0, 0.6, 0.8],
        vz=[0.1, 0.2, 0.3, 0.1, 0.0, 0.2, 0.1, 0.3, 0.0, 99.0, 0.1, 0.2],
    )
    read = read_production_detection(det, label="synthetic")
    return dict(
        read=read,
        view=detected_ensemble_view(det),
        ked_ref=load_ihe_ked_reference(IHE_KED_DIR / "IHe_KED_reference.csv"),
        abundance=load_he_abundance_reference(ABUNDANCE),
    )


class TestStyleMerge:
    def test_override_wins_and_nested_dicts_merge(self, mod):
        common = {"sim": {"color": "b", "lw": 1.0}, "a": 1}
        st = mod.merged_style({"sim": {"color": "r"}, "a": 2, "new": 3}, common)
        assert st == {"sim": {"color": "r", "lw": 1.0}, "a": 2, "new": 3}
        assert common["sim"]["color"] == "b"   # common untouched


class TestRecipeParity:
    def test_size_matches_section_bars(self, mod, sections, inputs):
        d = mod.size_data(inputs["read"], inputs["abundance"])
        fig = sections._section_detected_size_distribution(inputs["read"], inputs["abundance"])
        try:
            scored, solv = fig.axes[0], fig.axes[1]
            np.testing.assert_allclose([p.get_height() for p in scored.patches],
                                       100.0 * d.frac_scored)
            heights = [p.get_height() for p in solv.patches]
            n_ref = d.n_ref_solv.size
            np.testing.assert_allclose(heights[:n_ref], 100.0 * d.frac_ref_solv)
            np.testing.assert_allclose(heights[n_ref:], 100.0 * d.frac_sim_solv)
        finally:
            plt.close(fig)

    def test_ke_scores_match_section(self, mod, sections, inputs):
        d = mod.ke_data(inputs["read"], inputs["ked_ref"])
        med, _ = sections._detected_ke_scores(inputs["read"], inputs["ked_ref"])
        assert d.chi2_score.chi2_profiled == med.chi2_profiled
        np.testing.assert_array_equal(d.chi2_score.z_profiled, med.z_profiled)
        # scored bins are exactly the section's min-count bins
        ke2 = inputs["read"].ke_by_n(min_count=sections.DETECTED_KE_MIN_BIN_COUNT)
        keep = ke2.n >= sections.DETECTED_KE_N_MIN
        np.testing.assert_array_equal(d.n[d.scored_mask], ke2.n[keep])
        np.testing.assert_allclose(d.mean_eV[d.scored_mask], ke2.mean_eV[keep])

    @pytest.mark.parametrize("representation", ["3d", "2d"])
    def test_pv_is_the_committed_curve_recipe(self, mod, sections, inputs, representation):
        # The recipe the summary pages and LQ-3 / LQ-4 draw: experiment = the exported P(v) column, smoothed by the exporter's
        # own movmean window (10, NaN-aware); simulation = the n-gate |v|
        # (3-D) or sqrt(vx^2 + vy^2) (2-D) histogram on the 0.04 A/ps grid to
        # 31 A/ps, moving mean 15, peak-normalized; markers at v(<E>).
        from i2_helium_md.physics.shell_schedule import complex_mass_amu
        from i2_helium_md.postprocess import (
            compute_final_velocity_histogram, fragment_mean_kinetic_energy,
            load_ihe_ked_curve, speed_mps_of_energy_eV,
        )
        from i2_helium_md.postprocess._smoothing import moving_mean, normalise_trace
        assert (sections.IHE_KED_EXP_SMOOTHING_WINDOW, sections.HIST_SMOOTHING_WINDOW,
                sections.HIST_BIN_WIDTH_APS, sections.IHE_KED_HIST_V_MAX_APS) == (10, 15, 0.04, 31.0)
        view, ked_ref = inputs["view"], inputs["ked_ref"]
        for n in (1, 2):
            d = mod.pv_data(view, IHE_KED_DIR, ked_ref, n, representation)
            mass = float(complex_mass_amu(n))
            raw_exp = getattr(load_ihe_ked_curve(IHE_KED_DIR, n), f"signal_{representation}_Pv")
            np.testing.assert_array_equal(d.exp_raw, raw_exp)
            np.testing.assert_allclose(
                d.exp_smooth, sections._nan_aware_moving_mean(raw_exp, 10), equal_nan=True)
            hist = compute_final_velocity_histogram(
                view, mass_amu=mass, num_bins=sections.IHE_KED_HIST_NUM_BINS,
                v_max_Aps=31.0, projected=(representation == "2d"))
            np.testing.assert_allclose(d.v_sim_Aps, hist.bin_centers_Aps)
            np.testing.assert_allclose(d.sim_trace,
                                       normalise_trace(moving_mean(hist.density, 15)))
            idx = int(np.flatnonzero(np.asarray(ked_ref.n) == n)[0])
            np.testing.assert_allclose(
                d.v_mean_E_exp_Aps,
                speed_mps_of_energy_eV(float(ked_ref.mean_KE_eV[idx]), mass) / 100.0)
            np.testing.assert_allclose(
                d.v_mean_E_sim_Aps,
                fragment_mean_kinetic_energy(view, n).v_of_mean_E_mps / 100.0)

    def test_ratio_is_the_band_ratio_ingredient(self, mod, inputs):
        # per-bin ratio = ke_band_ratio's (sim mean / raw ref mean), so the
        # plotted points are the ones midHot / deepKE aggregate
        from i2_helium_md.postprocess.scoring.production_scores import ke_band_ratio
        d = mod.ke_data(inputs["read"], inputs["ked_ref"])
        ref = ke_band_ratio(inputs["read"], inputs["ked_ref"], n_lo=1, n_hi=int(d.n.max()))
        np.testing.assert_allclose(d.ratio[np.isin(d.n, ref.n)], ref.ratio)
        assert d.ratio_err.shape == d.ratio.shape

    def test_tail_mass_is_the_winners_table_column(self, mod, inputs):
        # mass_n15plus_solv = solvated share at n >= 15;
        # tail_n 3 so the two synthetic n = 3 ions land in it
        d = mod.size_data(inputs["read"], inputs["abundance"], tail_n=3)
        np.testing.assert_allclose(d.sim_tail_mass, d.frac_sim_solv[d.n_sim_solv >= 3].sum())
        assert d.sim_tail_mass > 0.0
        assert 0.0 < d.ref_tail_mass < 1.0

    def test_pv_rejects_unknown_representation(self, mod, inputs):
        with pytest.raises(ValueError, match="representation"):
            mod.pv_data(inputs["view"], IHE_KED_DIR, inputs["ked_ref"], 1, "1d")


class TestKedEnergyAxis:
    """``ked_traces``: P(E) = P(v) / (m v) of the committed P(v) recipe."""

    @pytest.mark.parametrize("n", [1, 2, 3, 4])
    def test_experiment_transform_is_the_committed_pe_column(self, mod, inputs, n):
        # the exporter's signal_3d_PE is the same Jacobian of signal_3d_Pv: the
        # transformed raw trace is proportional to it, on the CSV's E grid
        from i2_helium_md.postprocess import load_ihe_ked_curve
        d = mod.pv_data(inputs["view"], IHE_KED_DIR, inputs["ked_ref"], n, "3d")
        t = mod.ked_traces(d, "E", e_min_eV=0.0)
        curve = load_ihe_ked_curve(IHE_KED_DIR, n)
        # E grid: CSV mass convention = complex_mass_amu to ~1e-5 (export rounding)
        np.testing.assert_allclose(t.x_exp, curve.E_eV, rtol=1e-4, atol=1e-4)
        ok = np.isfinite(t.exp_raw) & np.isfinite(curve.signal_3d_PE) & (curve.signal_3d_PE > 0.05)
        ratio = t.exp_raw[ok] / curve.signal_3d_PE[ok]
        assert np.std(ratio) / np.mean(ratio) < 1e-3     # CSV is 5-significant-figure

    def test_traces_are_unit_peak_and_cut_below_e_min(self, mod, inputs):
        d = mod.pv_data(inputs["view"], IHE_KED_DIR, inputs["ked_ref"], 1, "3d")
        t = mod.ked_traces(d, "E", e_min_eV=0.05)
        assert np.nanmax(t.exp_smooth) == pytest.approx(1.0)
        assert np.nanmax(t.sim) == pytest.approx(1.0)
        assert np.all(np.isnan(t.sim[t.x_sim < 0.05]))
        assert np.all(np.isnan(t.exp_raw[t.x_exp < 0.05]))
        # sim grid is the Å/ps histogram grid mapped through E = m v^2 / 2
        from i2_helium_md.postprocess import energy_eV_of_speed_mps
        np.testing.assert_allclose(t.x_sim, energy_eV_of_speed_mps(100.0 * d.v_sim_Aps,
                                                                   d.mass_amu))
        # markers sit at E-bar itself, not at v(E-bar)
        assert (t.mark_exp, t.mark_sim) == (d.mean_E_exp_eV, d.mean_E_sim_eV)

    def test_speed_axis_is_the_unchanged_pv_data(self, mod, inputs):
        d = mod.pv_data(inputs["view"], IHE_KED_DIR, inputs["ked_ref"], 1, "3d")
        t = mod.ked_traces(d, "v", e_min_eV=0.01)
        assert t.x_exp is d.v_exp_Aps and t.sim is d.sim_trace
        assert t.mark_exp == d.v_mean_E_exp_Aps

    def test_energy_axis_refuses_the_2d_projection(self, mod, inputs):
        d = mod.pv_data(inputs["view"], IHE_KED_DIR, inputs["ked_ref"], 1, "2d")
        with pytest.raises(ValueError, match="3-D"):
            mod.ked_traces(d, "E", e_min_eV=0.01)

    def test_unknown_axis_raises(self, mod, inputs):
        d = mod.pv_data(inputs["view"], IHE_KED_DIR, inputs["ked_ref"], 1, "3d")
        with pytest.raises(ValueError, match="x_axis"):
            mod.ked_traces(d, "p", e_min_eV=0.01)


class TestAnchorValues:
    def test_anchor_values_cover_quoted_scalars(self, mod, inputs):
        v = mod.anchor_values(mod.size_data(inputs["read"], inputs["abundance"]),
                              mod.ke_data(inputs["read"], inputs["ked_ref"]))
        assert set(v) == {"num_scored", "supp", "nbar_det", "n1_solv", "w1_solv",
                          "mass_n15plus_solv", "midHot", "midHot_bins", "deepKE",
                          "deepKE_bins", "chi2_med", "ke_npts", "KE1_mean"}


class TestBuilders:
    @pytest.mark.parametrize("layout,n_axes", [("1x2", 2), ("2x1", 2), ("solvated_only", 1)])
    def test_lq_1_layouts(self, mod, inputs, layout, n_axes):
        fig = mod.build_lq_1(mod.size_data(inputs["read"], inputs["abundance"]),
                             {**mod.FIG_LQ_1, "layout": layout})
        try:
            assert len(fig.axes) == n_axes
        finally:
            plt.close(fig)

    def test_lq_1_bare_bin_is_a_plain_bar_with_bare_fraction(self, mod, inputs):
        # Decoupled release: n = 0 is bare I+ -- drawn like every other bar (no hatch, no
        # legend entry) and annotated as the n = 0 share of the scored ions
        d = mod.size_data(inputs["read"], inputs["abundance"])
        assert d.bare_frac == pytest.approx(d.frac_scored[d.n_scored == 0].sum())
        assert d.bare_frac > 0.0
        fig = mod.build_lq_1(d)
        try:
            ax = fig.axes[0]
            assert all(not p.get_hatch() for p in ax.patches)   # bars + landing band
            labels = ax.get_legend_handles_labels()[1]
            assert not any("Suppressed" in lab or "n = 0" in lab for lab in labels)
            texts = [t.get_text() for t in ax.texts]
            assert any(f"Bare fraction {100.0 * d.bare_frac:.1f} %" in t for t in texts)
            assert not any("Suppressed" in t for t in texts)
        finally:
            plt.close(fig)

    def test_lq_2_split_matches_section(self, mod, sections):
        assert mod.FIG_LQ_2["split_n"] == sections.IHE_KED_MEAN_ENERGY_SPLIT_N

    @pytest.mark.parametrize("thin", [False, True])
    @pytest.mark.parametrize("lower", ["ratio", "z"])
    def test_lq_2_split_three_panels_linear(self, mod, inputs, thin, lower):
        fig = mod.build_lq_2(mod.ke_data(inputs["read"], inputs["ked_ref"]),
                             {**mod.FIG_LQ_2, "layout": "split", "show_thin_bins": thin,
                              "lower_panel": lower})
        try:
            assert len(fig.axes) == 3
            assert all(ax.get_yscale() == "linear" for ax in fig.axes[:2])
        finally:
            plt.close(fig)

    @pytest.mark.parametrize("lower", ["ratio", "z"])
    def test_lq_2_default_is_stacked_log_with_shared_n(self, mod, inputs, lower):
        assert mod.FIG_LQ_2["layout"] == "stacked"
        fig = mod.build_lq_2(mod.ke_data(inputs["read"], inputs["ked_ref"]),
                             {**mod.FIG_LQ_2, "lower_panel": lower})
        try:
            top, bottom = fig.axes
            assert top.get_yscale() == "log" and bottom.get_yscale() == "linear"
            assert top.get_shared_x_axes().joined(top, bottom)
        finally:
            plt.close(fig)

    @pytest.mark.parametrize("key,value,match", [("lower_panel", "chi2", "lower_panel"),
                                                 ("layout", "grid", "layout")])
    def test_lq_2_rejects_unknown_options(self, mod, inputs, key, value, match):
        with pytest.raises(ValueError, match=match):
            mod.build_lq_2(mod.ke_data(inputs["read"], inputs["ked_ref"]),
                           {**mod.FIG_LQ_2, key: value})

    def test_figures_span_the_text_width(self, mod):
        for fig_style in (mod.FIG_LQ_1, mod.FIG_LQ_2, mod.FIG_LQ_3, mod.FIG_LQ_4):
            assert fig_style["figsize"][0] == pytest.approx(mod.TEXTWIDTH_CM / 2.54)

    def test_lq_2_split_variant_matches_stacked_footprint(self, mod, inputs):
        v = mod.FIG_LQ_2_SPLIT
        diff = {k for k in mod.FIG_LQ_2 if mod.FIG_LQ_2[k] != v[k]}
        # legend_loc_ratio: the shorter split (c) panel needs the legend below the 1.0 band
        assert diff == {"stem", "layout", "figsize_split", "height_ratios_split",
                        "legend_loc_ratio"}
        fig = mod.build_lq_2(mod.ke_data(inputs["read"], inputs["ked_ref"]), v)
        try:
            assert len(fig.axes) == 3
            assert tuple(fig.get_size_inches()) == pytest.approx(mod.FIG_LQ_2["figsize"])
        finally:
            plt.close(fig)

    def test_lq_3_default_is_n1_to_n6_with_figure_legend(self, mod, inputs):
        assert mod.FIG_LQ_3["n_values"] == tuple(range(1, 7))
        panels = [mod.pv_data(inputs["view"], IHE_KED_DIR, inputs["ked_ref"], n, "3d")
                  for n in mod.FIG_LQ_3["n_values"]]
        fig = mod.build_lq_3(panels)
        try:
            assert len(fig.axes) == 6
            assert len(fig.legends) == 1
            assert all(ax.get_legend() is None for ax in fig.axes)
            # per-n energy range; inner column / upper rows carry no axis labels
            assert mod.FIG_LQ_3["x_axis"] == "E"
            assert fig.axes[0].get_xlim() == mod.FIG_LQ_3["e_xlim_by_n"][1]
            assert fig.axes[1].get_ylabel() == "" and fig.axes[0].get_xlabel() == ""
            assert fig.axes[4].get_xlabel() == mod.FIG_LQ_3["xlabel_E"]
            assert fig.axes[4].get_ylabel()
        finally:
            plt.close(fig)

    def test_lq_4_is_lq_3_on_the_2d_projection_in_speed(self, mod):
        # the 2-D P(E) is centre-fill dominated at low E: LQ-4 keeps the speed axis
        diff = {k for k in mod.FIG_LQ_3 if mod.FIG_LQ_3[k] != mod.FIG_LQ_4[k]}
        assert diff == {"stem", "representation", "x_axis"}
        assert mod.FIG_LQ_4["representation"] == "2d" and mod.FIG_LQ_4["x_axis"] == "v"

    def test_lq_4_draws_on_the_speed_axis(self, mod, inputs):
        panels = [mod.pv_data(inputs["view"], IHE_KED_DIR, inputs["ked_ref"], n, "2d")
                  for n in (1, 2)]
        fig = mod.build_lq_3(panels, mod.FIG_LQ_4)
        try:
            assert fig.axes[0].get_xlim() == mod.FIG_LQ_4["v_xlim_by_n"][1]
            assert fig.axes[0].get_xlabel() == mod.FIG_LQ_4["xlabel_v"]
        finally:
            plt.close(fig)

    def test_lq_3_grid_hides_spare_axes_and_figure_legend(self, mod, inputs):
        panels = [mod.pv_data(inputs["view"], IHE_KED_DIR, inputs["ked_ref"], n, "3d")
                  for n in (1, 2, 3)]
        fig = mod.build_lq_3(panels, {**mod.FIG_LQ_3, "legend_panel": "figure"})
        try:
            assert len(fig.axes) == 4
            assert not fig.axes[3].axison
            assert len(fig.legends) == 1
        finally:
            plt.close(fig)
