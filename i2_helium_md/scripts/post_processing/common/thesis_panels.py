"""Summary pages drawn with the B2 thesis figures' own data and draw layer.

``diagnostics/plot_detection_summary`` and ``legacy_diagnostics/plot_run_summary``
show two panels of the B2 thesis figures (``thesis/tier2_b2_thesis_figure``)
as pages of their own; this module is the one implementation both import
(rule 1; nothing re-derived):

* ``section_ked_shapes`` -- the KED shapes of ``b2_3_ked_shapes``, here for
  n = 0-7: experiment raw + movmean vs simulation, 3-D P(E) (the committed
  P(v) recipe through the Jacobian P(E) = P(v) / (m v)), peak-normalized,
  <E> markers. Takes any object with the checkpoint gate surface, an
  ``IonCheckpoint`` or a ``DetectedEnsembleView``. Only the 3-D
  representation: the ion distributions are anisotropic, so the 2-D
  detector projections do not compare shapes.
* ``section_ke_ratio`` -- panel (b) of ``b2_2_mean_ke``: the per-bin ratio
  of simulated to experimental mean KE on the detected read, with the
  profiled chi^2 annotated.

It sits beside ``summary_sections`` and not in it: the thesis script imports
``summary_sections``, so importing the thesis script there would be circular.
"""

from __future__ import annotations

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import matplotlib.pyplot as plt  # noqa: E402

from scripts.post_processing.common.summary_sections import (  # noqa: E402
    _SectionSkipped,
    _apply_stage_note,
    _detected_ke_scores,
)
from scripts.post_processing.common.thesis_style import FONT, TEXTWIDTH_IN  # noqa: E402
from scripts.post_processing.thesis.tier2_b2_thesis_figure import (  # noqa: E402
    FIG_B2_2,
    FIG_B2_3,
    build_b2_3,
    draw_ke_ratio,
    ke_data,
    merged_style,
    pv_data,
)

# The KED-shape page: B2-3 (FIG_B2_3) with these keys overridden.
KED_SHAPES_STYLE: dict = {
    "n_values": (0, 1, 2, 3, 4, 5, 6, 7),
    "figsize": (TEXTWIDTH_IN, 9.0),
    # n = 0: the 3-D columns end at the 6.1 eV edge of the speed window
    # (legacy_ked_shapes_figure); n = 1-6 as B2-3; n = 7 as n = 6
    "e_xlim_by_n": {0: (0.0, 6.0), **FIG_B2_3["e_xlim_by_n"], 7: (0.0, 1.0)},
}
KED_SHAPES_NOTE: str = "n = 5-7 curve exports not verified"


def section_ked_shapes(ion, ked_dir, ked_ref, *, sim_label: str | None = None,
                       stage_note: str | None = None) -> plt.Figure:
    """KED shapes for n = 0-7 as one page (``KED_SHAPES_STYLE`` over ``FIG_B2_3``).

    Parameters
    ----------
    ion : IonCheckpoint or DetectedEnsembleView
        The ensemble; each panel takes the ions in the n gate
        (``pv_data``). A gate with no ions draws the experiment alone.
    ked_dir, ked_ref : the ihe_ked curve directory and the loaded reference
        table; either ``None`` skips the page (``_SectionSkipped``).
    sim_label : name in the simulation legend entry; ``None`` keeps the B2
        law name of the thesis figure.
    stage_note : caller's stage note; ``KED_SHAPES_NOTE`` is appended.

    Returns the figure (4 x 2 panels, figure legend on top).
    """
    if ked_dir is None or ked_ref is None:
        raise _SectionSkipped("IHE_KED_REFERENCE_DIR is None")
    override = {**FIG_B2_3, **KED_SHAPES_STYLE}
    if sim_label is not None:
        override["sim_label"] = sim_label
    st = merged_style(override)
    panels = [pv_data(ion, ked_dir, ked_ref, n, st["representation"])
              for n in st["n_values"]]
    fig = build_b2_3(panels, st)
    note = KED_SHAPES_NOTE if not stage_note else f"{stage_note}; {KED_SHAPES_NOTE}"
    return _apply_stage_note(fig, note)


def section_ke_ratio(read, ked_ref) -> plt.Figure:
    """Per-bin ratio of simulated to experimental mean KE: panel (b) of
    ``b2_2_mean_ke`` (``ke_data`` + ``draw_ke_ratio``, ``FIG_B2_2`` style).

    Correlated calibration / condition bands as 1 +- frac envelopes, the
    committed midHot (n 2-8, geometric) and deepKE (n 10-17, arithmetic)
    band means as segments; open markers are bins below the chi^2 min
    count. The profiled chi^2 (median and mean-legacy anchor) and its two
    nuisance amplitudes a_calib, b_cond are annotated.

    ``read`` is a ``read_confirmation_detection`` result (detected runs
    only); ``ked_ref`` ``None`` skips the page.
    """
    if ked_ref is None:
        raise _SectionSkipped("IHE_KED_REFERENCE_DIR is None")
    st = merged_style(FIG_B2_2)
    ke = ke_data(read, ked_ref)
    med, legacy = _detected_ke_scores(read, ked_ref)
    fig, ax = plt.subplots(figsize=(TEXTWIDTH_IN, 3.0), constrained_layout=True)
    draw_ke_ratio(ax, ke, st)
    ax.set_title("Per-bin mean-KE ratio, simulation / experiment (detected read)",
                 fontsize=FONT["title_fontsize"])
    ax.text(
        0.02, 0.04,
        rf"$\chi^2_\mathrm{{med}}$ = {med.chi2_profiled:.1f} (mean-legacy "
        rf"{legacy.chi2_profiled:.1f}), {med.n_points} bins; "
        rf"$a_\mathrm{{calib}}$ = {med.a_calib:.2f}, "
        rf"$b_\mathrm{{cond}}$ = {med.b_condition:.2f}",
        transform=ax.transAxes, ha="left", va="bottom",
        fontsize=FONT["annot_fontsize"],
        bbox=dict(boxstyle="square,pad=0.2", facecolor="white",
                  edgecolor="none", alpha=0.85),
    )
    return fig
