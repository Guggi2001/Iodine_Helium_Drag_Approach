"""``scripts/post_processing/common/thesis_style``: the font falls back without a warning.

The thesis font Palatino Linotype is a Windows font. On a system without it,
``FIG_RC`` must name an installed Palatino clone or matplotlib's serif font, so
that rendering logs no ``findfont`` warning (a successor's cold-start report).
"""

from __future__ import annotations

import logging

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from scripts.post_processing.common import thesis_style as ts  # noqa: E402


def _render_logs_no_findfont_warning(rc: dict, caplog) -> None:
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="matplotlib.font_manager"):
        with plt.rc_context(rc):
            fig, ax = plt.subplots()
            ax.set_xlabel(r"Text and $\mathit{E}_\mathrm{kin}$ / eV")
            fig.canvas.draw()
            plt.close(fig)
    assert not [r for r in caplog.records if "findfont" in r.getMessage()]


def test_fig_rc_names_an_installed_font_or_serif():
    family = ts.FIG_RC["font.family"]
    assert family == "serif" or family in ts.PALATINO_FAMILIES
    assert family == (ts.installed_palatino() or "serif")


def test_fig_rc_renders_without_a_findfont_warning(caplog):
    _render_logs_no_findfont_warning(ts.FIG_RC, caplog)


def test_no_palatino_falls_back_to_serif_without_a_warning(caplog):
    rc = ts._font_rc(None)
    assert rc == {"font.family": "serif", "mathtext.fontset": "stix"}
    _render_logs_no_findfont_warning(rc, caplog)


def test_an_installed_palatino_sets_text_and_math():
    rc = ts._font_rc("Palatino Linotype")
    assert rc["font.family"] == rc["mathtext.rm"] == "Palatino Linotype"
    assert rc["mathtext.it"] == "Palatino Linotype:italic"
    assert rc["mathtext.fontset"] == "custom"
