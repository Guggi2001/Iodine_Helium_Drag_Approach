"""Shared style of the production thesis figures (``data/figures/thesis_results_discussion/``).

One palette, font and size for every thesis figure script
(``production_shed_timing``, ``production_chord_map``, ``production_lq_thesis_figure``):

* simulation colours are samples of matplotlib's ``viridis`` (hex =
  ``viridis(x)``, x in the key; LQ blue 0.30); the experiment is one warm
  accent outside viridis, so measurement and model never share a hue; time
  and literature reference marks are black / grey;
* text and math in Palatino (the thesis font) via ``FIG_RC``, applied with
  ``plt.rc_context(FIG_RC)`` around figure creation and saving only; on a
  system without Palatino Linotype, the first installed clone, else serif;
* figures are drawn at the thesis text width, so the font sizes below are
  the printed sizes;
* axis labels: capitalised quantity, ``quantity / unit``; symbols in math.
"""

from __future__ import annotations

from matplotlib import font_manager

TEXTWIDTH_CM: float = 16.6                # thesis \textwidth
TEXTWIDTH_IN: float = TEXTWIDTH_CM / 2.54

VIRIDIS: dict[float, str] = {             # viridis(x) as hex
    0.00: "#440154", 0.10: "#482475", 0.30: "#355f8d", 0.33: "#31678e",
    0.50: "#21918c", 0.60: "#22a884", 0.70: "#44bf70", 0.85: "#9bd93c",
    1.00: "#fde725",
}
SIM_COLOR: str = VIRIDIS[0.30]            # production law LQ (simulation)
CONTRAST_COLOR: str = VIRIDIS[0.70]       # contrast law CC / second simulation series
LQ_EFF_COLOR: str = VIRIDIS[0.50]             # effective high-tail variant LQ_eff (between LQ and CC)
LEGACY_COLOR: str = VIRIDIS[0.10]         # legacy hard-sphere model (thesis_legacy figures)
EXP_COLOR: str = "#b2182b"                # experiment: crimson, outside viridis

# Law names as printed in the thesis figures. Keys are the repo / file-name
# labels (LQ, LQ_eff, CC stay in code, run dirs and file stems; they are
# historical); values are what a reader sees.
THESIS_NAMES: dict[str, str] = {
    "LQ": "LQ",                           # production law: linear-quadratic ridge, c 1.6
    "LQ_eff": r"LQ$_\mathrm{eff}$",           # effective high-tail variant of LQ
    "CC": r"CC$_{5.4}$",                # re-landed contrast law: capped cubic, v_c 5.40 A/ps
}
LIT_COLOR: str = "0.55"                   # literature marks, shaded windows

# The TDDFT traces, drawn alike in every figure that shows them.
HEDFT_V1_LINE: dict = dict(color="black", ls="-", lw=1.0, alpha=0.8)
HEDFT_V2_LINE: dict = dict(color="dimgray", ls=":", lw=1.0, alpha=0.8)

FONT: dict[str, float] = {
    "label_fontsize": 10, "tick_fontsize": 9, "title_fontsize": 10,
    "legend_fontsize": 8.5, "annot_fontsize": 8.5,
}

#: The thesis font first, then Palatino clones of other systems.
PALATINO_FAMILIES: tuple[str, ...] = (
    "Palatino Linotype", "Palatino", "TeX Gyre Pagella", "URW Palladio L", "P052")


def installed_palatino() -> str | None:
    """The first of :data:`PALATINO_FAMILIES` matplotlib has, or ``None``."""
    names = {f.name for f in font_manager.fontManager.ttflist}
    return next((family for family in PALATINO_FAMILIES if family in names), None)


def _font_rc(family: str | None) -> dict:
    """Text and math in ``family``; matplotlib's serif and STIX math without one
    (no findfont warning for a missing font)."""
    if family is None:
        return {"font.family": "serif", "mathtext.fontset": "stix"}
    return {"font.family": family, "mathtext.fontset": "custom",
            "mathtext.rm": family, "mathtext.it": f"{family}:italic",
            "mathtext.bf": f"{family}:bold", "mathtext.fallback": "stix"}


FIG_RC: dict = {                          # Palatino text + math (thesis font)
    **_font_rc(installed_palatino()),
    "axes.linewidth": 0.8, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
}


def style_axis(ax) -> None:
    """Apply the shared tick and axis-label font sizes to ``ax``."""
    ax.tick_params(labelsize=FONT["tick_fontsize"])
    ax.xaxis.label.set_size(FONT["label_fontsize"])
    ax.yaxis.label.set_size(FONT["label_fontsize"])


def panel_letter(ax, s: str) -> None:
    """Bold ``(s)`` in the top-left corner inside ``ax``."""
    ax.text(0.01, 0.98, f"({s})", transform=ax.transAxes, va="top", ha="left",
            fontsize=FONT["label_fontsize"], fontweight="bold")
