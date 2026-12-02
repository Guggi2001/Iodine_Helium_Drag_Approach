"""``calibration_ridge_figure.py`` — the thesis-style calibration ridge figure (plot-only).

Runs no MD: it reads the committed ridge grid ``ridge_m21.csv``, the LQ bundle and
the smoothed 18 Å TDDFT trace. Locks the grid reader (rows, the 9 Å failures, the
LQ check row bit-exact) and that the builder draws every ridge point once per
panel. Agg backend, figures closed, nothing written to disk.
"""

from __future__ import annotations

from dataclasses import replace

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402

from scripts.post_processing.thesis import calibration_ridge_figure as mod  # noqa: E402


@pytest.fixture(scope="module")
def lq():
    return mod.law_coefficients()["LQ"]


@pytest.fixture(scope="module")
def ref18():
    return mod.references()[0]


def test_figure_spans_the_text_width():
    from scripts.post_processing.common.thesis_style import TEXTWIDTH_IN
    assert mod.FIG_RIDGE["figsize"][0] == pytest.approx(TEXTWIDTH_IN)


def test_grid_rows_and_lq_check(lq):
    ridge = mod.read_ridge(lq)
    cs = [c for c, _, _ in ridge]
    assert cs == sorted(cs) and 1.6 in cs
    # the 9 Å bound cuts the steepest point only (c 7.224, THESIS_DISCUSSION.md §0 (tag thesis-final))
    assert [c for c, _, ok in ridge if not ok] == [7.224]


def test_rejects_a_lq_that_is_not_the_ridge_lq(lq):
    off = replace(lq, coefficients={**lq.coefficients, "a": lq.coefficients["a"] + 1e-9})
    with pytest.raises(ValueError, match="LQ row"):
        mod.read_ridge(off)


def test_draws_every_ridge_point_once_per_panel(lq, ref18):
    ridge = mod.read_ridge(lq)
    fig = mod.build_ridge(ridge, lq, ref18)
    try:
        ax, axz, cbar = fig.axes
        for a in (ax, axz):
            assert len(a.lines) == len(ridge)        # c = 1.6 drawn as LQ, not twice
        labels = [t.get_text() for t in ax.get_legend().get_texts()]
        assert labels == ["18 Å trace speeds", "Fails 9 Å bound", "LQ ($c$ = 1.6)"]
    finally:
        plt.close(fig)
