"""Detection-stage section builders of ``common/summary_sections.py``.

``diagnostics/plot_detection_summary.py`` renders the **detected** read
(retained-excluded, solvated renormalized, n = 1 median anchor) through these
builders, with every physics convention imported from
``i2_helium_md.postprocess.scoring.tier2_confirmation`` (rule 1 — no
duplicated conventions):

* ``_section_detected_size_distribution`` — scored histogram (incl. the n = 0
  suppressed/bare bin) + solvated branch vs the abundance reference;
* ``_section_detected_ked_mean_energy`` — detected per-n mean KE vs the
  ihe_ked reference under the committed error model, χ²_med and the
  mean-legacy χ² annotated.

Both are drawn in the thesis style (experiment ``EXP_COLOR``, simulation
``SIM_COLOR``, thesis text width).

Synthetic inputs reuse the ``test_tier2_confirmation`` builders — tiny
in-memory ``DetectionResult`` / reference objects, no production
artifacts, no figures written (Agg backend, figures closed).
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402

from tests import test_tier2_confirmation as t2c  # noqa: E402  (builders)

from i2_helium_md.postprocess.scoring.tier2_confirmation import (  # noqa: E402
    read_confirmation_detection,
    score_ke_curve_vs_reference,
)
from scripts.post_processing.common import summary_sections as mod  # noqa: E402


def _synthetic_detection():
    """12 ions: 1 retained (excluded), 2 suppressed (bin 0), 9 solvated —
    n = 1..3 carry >= 2 ions each so the KE scorer (min_count = 2) keeps
    them; KE values are unit-scale eV."""
    return t2c.make_detection(
        n_detected=[21.0, 21.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0,
                    3.0, 9.0],
        state_reason=["suppressed", "suppressed"] + ["frozen"] * 9
        + ["droplet_retained"],
        ke_eV=[3.0, 3.1, 1.00, 1.05, 0.95, 1.10, 0.70, 0.72, 0.68, 0.50,
               0.52, 42.0],
    )


def _synthetic_read():
    return read_confirmation_detection(_synthetic_detection(), label="syn")


def _synthetic_refs():
    abundance = t2c.make_abundance_reference(
        n=[0, 1, 2, 3, 4],
        fraction=[0.30, 0.30, 0.20, 0.15, 0.05],
    )
    ked = t2c.make_ked_reference(
        n=[1, 2, 3],
        mean_KE_eV=[1.10, 0.70, 0.50],
        median_KE_eV=[0.98, 0.70, 0.50],
    )
    return abundance, ked


def _fig_text(fig):
    return " ".join(
        t.get_text() for ax in fig.axes for t in ax.texts
    ) + " " + " ".join(t.get_text() for t in fig.texts)


class TestDetectedSectionBuilders:
    def test_size_distribution_renders_with_reference(self):
        abundance, _ = _synthetic_refs()
        fig = mod._section_detected_size_distribution(_synthetic_read(), abundance)
        assert isinstance(fig, plt.Figure)
        plt.close(fig)

    def test_size_distribution_renders_without_reference(self):
        # mass-spectrum precedent: sim-only rendering, never a skip
        fig = mod._section_detected_size_distribution(_synthetic_read(), None)
        assert isinstance(fig, plt.Figure)
        plt.close(fig)

    def test_size_distribution_renders_when_reference_lacks_n2(self):
        # ratio-annotation guard (post-review hardening, 2026-07-22): a
        # reference with no n = 2 mass must render (ratio inf/nan), not
        # raise ZeroDivisionError; the committed reference cannot fire
        # this, so the guard is locked synthetically
        abundance = t2c.make_abundance_reference(
            n=[0, 1, 3], fraction=[0.4, 0.4, 0.2]
        )
        fig = mod._section_detected_size_distribution(_synthetic_read(), abundance)
        assert isinstance(fig, plt.Figure)
        plt.close(fig)

    def test_ked_mean_energy_renders_and_annotates_chi2(self):
        _, ked = _synthetic_refs()
        fig = mod._section_detected_ked_mean_energy(_synthetic_read(), ked)
        assert isinstance(fig, plt.Figure)
        assert "med" in _fig_text(fig)  # both chi^2 columns annotated
        plt.close(fig)

    def test_ked_mean_energy_skips_without_reference(self):
        with pytest.raises(mod._SectionSkipped):
            mod._section_detected_ked_mean_energy(_synthetic_read(), None)

    def test_thesis_style_colours_and_width(self):
        from scripts.post_processing.common.thesis_style import (
            EXP_COLOR, SIM_COLOR, TEXTWIDTH_IN,
        )
        from matplotlib.colors import to_hex
        abundance, ked = _synthetic_refs()
        for fig in (mod._section_detected_size_distribution(_synthetic_read(), abundance),
                    mod._section_detected_ked_mean_energy(_synthetic_read(), ked)):
            try:
                assert fig.get_size_inches()[0] == pytest.approx(TEXTWIDTH_IN)
                drawn = set()
                for ax in fig.axes:
                    drawn |= {to_hex(p.get_facecolor()) for p in ax.patches}
                    drawn |= {to_hex(ln.get_color()) for ln in ax.lines}
                assert EXP_COLOR in drawn and SIM_COLOR in drawn, drawn
            finally:
                plt.close(fig)


def test_stage_note_is_stamped_below_the_axes():
    """The summaries' stage notes: stamped as figure text, with a strip
    reserved under a constrained layout so it never covers axis labels."""
    fig, _ = plt.subplots(figsize=(4.0, 2.0), constrained_layout=True)
    try:
        mod._apply_stage_note(fig, "detected ensemble")
        assert "detected ensemble" in _fig_text(fig)
        rect = fig.get_layout_engine().get()["rect"]
        assert rect[1] == pytest.approx(0.2 / 2.0)      # 0.2 in of a 2 in figure
    finally:
        plt.close(fig)


class TestMedianAnchorConvention:
    def test_ked_section_uses_median_anchor_at_n1(self):
        """The annotated chi2_med must equal the committed scorer's
        median-anchor value (not the mean-legacy one) — the I77 operative
        convention, locked against the module the section imports from."""
        _, ked = _synthetic_refs()
        read = _synthetic_read()
        want_med = score_ke_curve_vs_reference(
            read, ked, n_min=1, min_count=2, include_sim_se=True,
            n1_anchor="median",
        ).chi2_profiled
        fig = mod._section_detected_ked_mean_energy(read, ked)
        assert f"{want_med:.1f}" in _fig_text(fig)
        plt.close(fig)
