"""The calibration ridge figure in the thesis style: every m = 21 ridge law in bulk He.

docs/calibration.md. The 18 Å trace fixes one number, so ``F = a v + c v^2`` along a
one-parameter ridge fits it (``scripts/common/method_b_ridge.py``). This plot-only
script reads the committed ridge grid ``calibration_ridge/ridge/ridge_m21.csv`` and
draws two panels at the thesis text width:

(a) the ungated bulk F(v) of every ridge point over 0..12 Å/ps,
(b) a zoom on the speeds the 18 Å trace probes (shaded in both).

Ridge points are coloured by c (colour bar), the ones that fail the 9 Å exit bound
dashed; the c = 1.6 point is drawn as LQ, on top in its thesis colour. Units: a
[amu/ps], c [amu/A], F [amu*A/ps^2].

Writes ``data/figures/thesis_microscopic_calibration/calibration_ridge_m21_laws.png``.

Usage::

    python scripts/post_processing/thesis/calibration_ridge_figure.py
"""

from __future__ import annotations

import csv
from dataclasses import replace
from pathlib import Path
import sys

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.post_processing.common.thesis_style import FIG_RC, TEXTWIDTH_IN  # noqa: E402

# =============================================================================
# USER SETTINGS
# =============================================================================
RIDGE_PNG: Path = (PROJECT_ROOT / "data" / "figures" / "thesis_microscopic_calibration"
                   / "calibration_ridge_m21_laws.png")
DPI: int = 200
SHOW_FIGURE: bool = False

FIG_RIDGE: dict = {
    "figsize": (TEXTWIDTH_IN, 2.9),
    "width_ratios": (1.0, 1.0),
    "v_xlim": (0.0, 12.0),
    "zoom_margin_Aps": 0.25,             # (b): the trace-speed band +- this
    "cmap_span": (0.0, 0.9),             # viridis(0 .. 0.9) over c = 0 .. c_max
    "ridge_line": dict(lw=1.0, alpha=0.55),
    "lq_line": dict(lw=2.0, zorder=5),
    "shade": "0.90",
    "titles": ("Ridge laws in bulk He", "Zoom: 18 Å trace speeds"),
    "legend_loc": "upper left",
    "cbar_label": r"Ridge $c$ / amu Å$^{-1}$",
    "xlabel": r"Speed $|v|$ / Å ps$^{-1}$",
    "ylabel": r"Drag force $F$ / amu Å ps$^{-2}$",
}

# =============================================================================
# Imports
# =============================================================================
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402
from matplotlib.colors import ListedColormap, Normalize  # noqa: E402

from i2_helium_md.physics.drag import drag_force  # noqa: E402
from scripts.common.method_b_ridge import RIDGE_DIR  # noqa: E402
from scripts.post_processing.thesis.calibration_law_comparison_figure import (  # noqa: E402
    BULK_DEPTH_A, law_coefficients, references,
)
from scripts.post_processing.thesis.calibration_scores import GATE_A  # noqa: E402
from scripts.post_processing.thesis.production_lq_thesis_figure import (  # noqa: E402
    _finish_axis, _panel_letters, merged_style,
)
from scripts.post_processing.thesis.production_law_comparison_figure import LAWS  # noqa: E402


# =============================================================================
# Data layer
# =============================================================================
def read_ridge(lq_coeffs, path: Path = RIDGE_DIR / "ridge_m21.csv"
               ) -> list[tuple[float, float, bool]]:
    """Ridge-grid rows ``(c [amu/A], a [amu/ps], passes 9 Å)`` of ``ridge_m21.csv``.

    Only the grid rows (labels ``c<x>p<yyy>``); the LQ / A5 check rows are
    skipped. Raises unless the grid has a c = 1.6 row (replaced by LQ in the
    figure) and the CSV's LQ check row carries ``lq_coeffs`` bit-exactly.
    """
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    ridge = [(float(r["c_amu_per_A"]), float(r["a_amu_per_ps"]), r["bound_pass"] == "True")
             for r in rows if r["label"].startswith("c")]
    c_lq, a_lq = lq_coeffs.coefficients["c"], lq_coeffs.coefficients["a"]
    if not any(c == c_lq for c, _, _ in ridge):
        raise ValueError(f"{path.name} has no c = {c_lq} row to replace by LQ")
    lq_rows = [r for r in rows if r["label"] == "LQ"]
    if len(lq_rows) != 1 or (float(lq_rows[0]["c_amu_per_A"]),
                             float(lq_rows[0]["a_amu_per_ps"])) != (c_lq, a_lq):
        raise ValueError(f"{path.name}: LQ row does not carry the LQ law (c {c_lq}, a {a_lq})")
    return ridge


# =============================================================================
# Figure builder
# =============================================================================
def build_ridge(ridge: list[tuple[float, float, bool]], lq_coeffs, ref18,
                style: dict | None = None) -> plt.Figure:
    """(a) bulk F(v) of every ridge point over 0..12 Å/ps, (b) zoom on the 18 Å
    trace speeds; ridge points coloured by c (colour bar), the 9 Å failures
    dashed, LQ on top in its thesis colour."""
    st = merged_style(FIG_RIDGE if style is None else style)
    fig, axes = plt.subplots(1, 2, figsize=st["figsize"], constrained_layout=True,
                             gridspec_kw={"width_ratios": st["width_ratios"]})
    c_max = max(c for c, _, _ in ridge)
    cmap = ListedColormap(plt.get_cmap("viridis")(np.linspace(*st["cmap_span"], 256)))
    norm = Normalize(0.0, c_max)
    v_lo, v_hi = float(np.min(ref18.speed_Aps)), float(np.max(ref18.speed_Aps))
    c_lq = lq_coeffs.coefficients["c"]
    pad = st["zoom_margin_Aps"]
    for ax, v in ((axes[0], np.linspace(*st["v_xlim"], 241)),
                  (axes[1], np.linspace(v_lo - pad, v_hi + pad, 201))):
        bulk = np.full_like(v, BULK_DEPTH_A)
        ax.axvspan(v_lo, v_hi, color=st["shade"], zorder=0, lw=0, label="18 Å trace speeds")
        failed = False
        for c, a, bound_pass in ridge:
            if c == c_lq:
                continue
            coeffs = replace(lq_coeffs, coefficients={"a": a, "c": c})
            ax.plot(v, drag_force(v, bulk, coeffs, GATE_A), **st["ridge_line"],
                    ls="-" if bound_pass else "--", color=cmap(norm(c)),
                    label=None if bound_pass or failed else "Fails 9 Å bound")
            failed = failed or not bound_pass
        ax.plot(v, drag_force(v, bulk, lq_coeffs, GATE_A), **st["lq_line"],
                color=LAWS["LQ"][2], label=rf"{LAWS['LQ'][1]} ($c$ = {c_lq:g})")
        ax.set(xlim=(v[0], v[-1]), xlabel=st["xlabel"], ylabel=st["ylabel"])
        _finish_axis(ax, st)
    axes[0].set_ylim(0.0, None)
    axes[1].set_ylabel("")
    for ax, title in zip(axes, st["titles"]):
        ax.set_title(title, fontsize=st["title_fontsize"])
    axes[0].legend(loc=st["legend_loc"], frameon=st["legend_frameon"],
                   fontsize=st["legend_fontsize"])
    cbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=list(axes), pad=0.02)
    cbar.set_label(st["cbar_label"], fontsize=st["label_fontsize"])
    cbar.ax.tick_params(labelsize=st["tick_fontsize"])
    _panel_letters(axes, st)
    return fig


# =============================================================================
# Main
# =============================================================================
def main() -> int:
    lq_coeffs = law_coefficients()["LQ"]
    ref18 = references()[0]
    RIDGE_PNG.parent.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(FIG_RC):                  # thesis_style font (Palatino)
        fig = build_ridge(read_ridge(lq_coeffs), lq_coeffs, ref18)
        fig.savefig(RIDGE_PNG, dpi=DPI)
        print(f"[calibration_ridge] wrote {RIDGE_PNG}")
    if SHOW_FIGURE:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
