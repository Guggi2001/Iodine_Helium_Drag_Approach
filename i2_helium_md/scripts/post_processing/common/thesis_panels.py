"""Summary pages drawn with the LQ thesis figures' own data and draw layer.

``diagnostics/plot_detection_summary`` and ``legacy_diagnostics/plot_run_summary``
show two panels of the LQ thesis figures (``thesis/production_lq_thesis_figure``)
as pages of their own; this module is the one implementation both import
(rule 1; nothing re-derived):

* ``section_ked_shapes`` -- the KED shapes of ``lq_3_ked_shapes``, here for
  n = 0-7: experiment raw + movmean vs simulation, 3-D P(E) (the committed
  P(v) recipe through the Jacobian P(E) = P(v) / (m v)), peak-normalized,
  <E> markers. Takes any object with the checkpoint gate surface, an
  ``IonCheckpoint`` or a ``DetectedEnsembleView``. Only the 3-D
  representation: the ion distributions are anisotropic, so the 2-D
  detector projections do not compare shapes.
* ``section_ke_ratio`` -- panel (b) of ``lq_2_mean_ke``: the per-bin ratio
  of simulated to experimental mean KE on the detected read, with the
  profiled chi^2 annotated.

Five more pages are whole thesis figures, drawn for the summarised run
instead of the thesis law (no contrast-law overlay, no anchor checks
against the committed thesis tables; those belong to the thesis scripts):

* ``section_chord_map`` -- ``chord_map_lq_only``
  (``thesis/production_chord_map``): chord -> scored n, chord -> detected KE,
  chord distribution. Suppressed ions are scored at n = 0, as in the
  scorer.
* ``section_exit_vs_detection`` and ``section_shed_timing`` --
  ``exit_vs_detection`` and ``shed_timing``
  (``thesis/production_shed_timing``). Need ``co_moving`` sheds; the
  identity checks of ``read_run_arrays`` run on every run read, and a failed
  check skips both pages with its message.
* ``section_anisotropy`` -- ``lq_5_anisotropy``
  (``thesis/production_anisotropy_figure``): beta per fragment vs experiment.
* ``section_calibration_law`` -- ``calibration_LQ_CC`` with the run's own drag
  law alone (``thesis/calibration_law_comparison_figure``), calibrated on the spot from
  the run's ``cfg.json``, so it works for a custom law too.

The chord map and the shed pages need the MD artifacts (``neutral.npz``,
and for the shed pages ``ion.npz`` + ``stage1_events.npz``), which every member and
every merged pool holds (``simulation/pooling``); for the thesis pools these
pages are the thesis figures. A run without them (a detection-only pool)
skips the pages, naming the missing files.

It sits beside ``summary_sections`` and not in it: the thesis script imports
``summary_sections``, so importing the thesis script there would be circular.
"""

from __future__ import annotations

import sys
import warnings
from collections.abc import Callable
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from i2_helium_md.presets import pool_dir, thesis_law_of  # noqa: E402
from i2_helium_md.simulation.battery import POOL_MANIFEST  # noqa: E402
from i2_helium_md.simulation.run_directory import RunDirectory  # noqa: E402
from scripts.post_processing.common.summary_sections import (  # noqa: E402
    _SectionSkipped,
    _apply_stage_note,
    _detected_ke_scores,
)
from scripts.post_processing.common.thesis_style import (  # noqa: E402
    FONT,
    SIM_COLOR,
    TEXTWIDTH_IN,
    THESIS_NAMES,
)
from scripts.post_processing.thesis import production_anisotropy_figure as anisotropy  # noqa: E402
from scripts.post_processing.thesis import production_shed_timing as shed  # noqa: E402
from scripts.post_processing.thesis import production_chord_map as chord  # noqa: E402
from scripts.post_processing.thesis.production_lq_thesis_figure import (  # noqa: E402
    FIG_LQ_2,
    FIG_LQ_3,
    build_lq_3,
    draw_ke_ratio,
    ke_data,
    merged_style,
    pv_data,
)

# The KED-shape page: LQ-3 (FIG_LQ_3) with these keys overridden.
KED_SHAPES_STYLE: dict = {
    "n_values": (0, 1, 2, 3, 4, 5, 6, 7),
    "figsize": (TEXTWIDTH_IN, 9.0),
    # n = 0: the 3-D columns end at the 6.1 eV edge of the speed window
    # (legacy_ked_shapes_figure); n = 3 to 2.0 eV as there, so the legacy
    # tail (to ~1.8 eV) is not cut; n = 1, 2, 4-6 as LQ-3; n = 7 as n = 6
    "e_xlim_by_n": {**FIG_LQ_3["e_xlim_by_n"],
                    0: (0.0, 6.0), 3: (0.0, 2.0), 7: (0.0, 1.0)},
}
KED_SHAPES_NOTE: str = "n = 5-7 curve exports not verified"


def section_ked_shapes(ion, ked_dir, ked_ref, *, sim_label: str | None = None,
                       stage_note: str | None = None) -> plt.Figure:
    """KED shapes for n = 0-7 as one page (``KED_SHAPES_STYLE`` over ``FIG_LQ_3``).

    Parameters
    ----------
    ion : IonCheckpoint or DetectedEnsembleView
        The ensemble; each panel takes the ions in the n gate
        (``pv_data``). A gate with no ions draws the experiment alone.
    ked_dir, ked_ref : the ihe_ked curve directory and the loaded reference
        table; either ``None`` skips the page (``_SectionSkipped``).
    sim_label : name in the simulation legend entry; ``None`` keeps the LQ
        law name of the thesis figure.
    stage_note : caller's stage note; ``KED_SHAPES_NOTE`` is appended.

    Returns the figure (4 x 2 panels, figure legend on top).
    """
    if ked_dir is None or ked_ref is None:
        raise _SectionSkipped("IHE_KED_REFERENCE_DIR is None")
    override = {**FIG_LQ_3, **KED_SHAPES_STYLE}
    if sim_label is not None:
        override["sim_label"] = sim_label
    st = merged_style(override)
    panels = [pv_data(ion, ked_dir, ked_ref, n, st["representation"])
              for n in st["n_values"]]
    fig = build_lq_3(panels, st)
    note = KED_SHAPES_NOTE if not stage_note else f"{stage_note}; {KED_SHAPES_NOTE}"
    return _apply_stage_note(fig, note)


def section_ke_ratio(read, ked_ref) -> plt.Figure:
    """Per-bin ratio of simulated to experimental mean KE: panel (b) of
    ``lq_2_mean_ke`` (``ke_data`` + ``draw_ke_ratio``, ``FIG_LQ_2`` style).

    Correlated calibration / condition bands as 1 +- frac envelopes, the
    committed midHot (n 2-8, geometric) and deepKE (n 10-17, arithmetic)
    band means as segments; open markers are bins below the chi^2 min
    count. The profiled chi^2 (median and mean-legacy anchor) and its two
    nuisance amplitudes a_calib, b_cond are annotated.

    ``read`` is a ``read_production_detection`` result (detected runs
    only); ``ked_ref`` ``None`` skips the page.
    """
    if ked_ref is None:
        raise _SectionSkipped("IHE_KED_REFERENCE_DIR is None")
    st = merged_style(FIG_LQ_2)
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


# --- whole thesis figures for the summarised run -----------------------------

#: Artifacts the chord map reads per run (birth points: ``emission_chords``).
CHORD_ARTIFACTS: tuple[str, ...] = ("detection.npz", "neutral.npz")
#: Artifacts the shed read (``production_shed_timing.read_run_arrays``) needs per run.
SHED_ARTIFACTS: tuple[str, ...] = ("detection.npz", "neutral.npz", "ion.npz",
                                   "stage1_events.npz")


def run_name(run_dir: Path) -> str:
    """Printed name of a run: the thesis name of its law for a
    thesis member or pool, else the directory name."""
    law = thesis_law_of(Path(run_dir))
    return THESIS_NAMES[law] if law is not None else Path(run_dir).name


#: Banner of the calibration page; filled with the gate width.
CALIBRATION_NOTE: str = ("Calibration of this run's drag law, computed now: single ion vs "
                         "TDDFT, fixed m = I+ + 21 He, gate {gate:g} Å, N = 50 "
                         "(not data of this run)")


def section_calibration_law(run_dir: Path) -> plt.Figure:
    """``calibration_LQ_CC`` with this run's drag law alone, calibrated on the spot.

    The run's law (``cfg.json``: drag form, coefficients, binding, gate and its
    width) goes through the thesis calibration recipe
    (``scripts/common/calibration_runs.calibrate_drag_law``, about a second; the 9 A run
    lands in a temporary directory), so a custom law needs no calibration run.
    Drawn by ``calibration_law_comparison_figure.build_calibration``: (a) 18 Å trace vs TDDFT
    with its RMSE, (b) 9 Å trace with the exit bound and margin, (c) the bulk F(v).

    Raises ``_SectionSkipped`` for a run without ``cfg.json`` or without a drag
    law (hard-sphere legacy).
    """
    import tempfile

    from scripts.post_processing.thesis import calibration_law_comparison_figure as calib_fig
    from scripts.common.calibration_runs import calibrate_drag_law

    run = RunDirectory(run_dir)
    if not run.has_cfg():
        raise _SectionSkipped(f"{Path(run_dir).name} has no cfg.json")
    cfg = run.load_cfg()
    if cfg.drag_coefficients is None:
        raise _SectionSkipped(f"{Path(run_dir).name} has no drag law")
    key, name = "run", run_name(run_dir)
    with tempfile.TemporaryDirectory() as work:
        series, scores = calibrate_drag_law(
            cfg.drag_coefficients, cfg.binding_energy_I_ion_eV, drag_bundle=cfg.drag_bundle,
            drag_spatial_gate=cfg.drag_spatial_gate, gate_A=cfg.drag_gate_steepness,
            work_dir=Path(work), key=key)
    fig = calib_fig.build_calibration(
        (key,), series, {key: scores}, {key: cfg.drag_coefficients}, *calib_fig.references(),
        law_styles={key: (name, SIM_COLOR, "-")})
    return _apply_stage_note(fig, CALIBRATION_NOTE.format(gate=cfg.drag_gate_steepness))


def require_artifacts(run_dir: Path, artifacts: tuple[str, ...]) -> Path:
    """``run_dir``, or ``_SectionSkipped`` naming the ``artifacts`` it lacks.

    A thesis pool (``presets.pool_dir`` name) also needs ``pool.json``: it is
    written only after the merged files were verified against the members."""
    run_dir = Path(run_dir)
    law = thesis_law_of(run_dir)
    if law is not None and run_dir.name == pool_dir(law).name:
        artifacts = (*artifacts, POOL_MANIFEST)
    missing = [a for a in artifacts if not (run_dir / a).is_file()]
    if missing:
        raise _SectionSkipped(f"{run_dir.name} has no {', '.join(missing)}")
    return run_dir


def once(load: Callable[[], object]) -> Callable[[], object]:
    """``load`` called at most once: later calls return its result, or raise
    its ``_SectionSkipped`` again (the two shed pages share one read)."""
    box: list[tuple[object, _SectionSkipped | None]] = []

    def get():
        if not box:
            try:
                box.append((load(), None))
            except _SectionSkipped as skip:
                box.append((None, skip))
        result, skip = box[0]
        if skip is not None:
            raise skip
        return result

    return get


def section_chord_map(run_dir: Path, ked_ref, *, stage_note: str | None = None) -> plt.Figure:
    """``chord_map_lq_only`` for the run (``production_chord_map`` read and draw).

    Parameters
    ----------
    run_dir : a member run or a merged pool.
    ked_ref : loaded I+He KED reference (experimental KE1 lines); ``None``
        skips the page.
    stage_note : banner text.

    Raises ``_SectionSkipped`` without the artifacts (``CHORD_ARTIFACTS``) or
    with fewer than two scored n = 1 ions (no n = 1 chord window).
    """
    if ked_ref is None:
        raise _SectionSkipped("IHE_KED_REFERENCE_DIR is None")
    run_dir = require_artifacts(run_dir, CHORD_ARTIFACTS)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)   # as production_chord_map.main
        d = chord._per_ion([run_dir])
    n1 = d["scored"] & np.isfinite(d["ke"]) & (d["n"] == 1)
    if n1.sum() < 2:
        raise _SectionSkipped(f"{int(n1.sum())} scored n = 1 ions; the n = 1 window needs 2")
    stats = chord._ke_width_stats(d)
    fig = chord._draw(d, None, {"LQ": chord._binned_from_ions(d)},
                   (stats["n1_chord_q05_A"], stats["n1_chord_q95_A"]),
                   chord._exp_ke1(ked_ref)[:2], sim_name=run_name(run_dir))
    return _apply_stage_note(fig, stage_note)


def shed_read(run_dir: Path) -> tuple:
    """The shed read of the run: ``(LawRead, t_handover_ps, t_detect_ps)``.

    Raises ``_SectionSkipped`` without the artifacts, for a run whose sheds
    are not ``co_moving``, or when an identity check of ``read_run_arrays``
    fails (its message is kept).
    """
    run_dir = require_artifacts(run_dir, SHED_ARTIFACTS)
    cfg = RunDirectory(run_dir).load_cfg()
    if cfg.evaporation_shed_convention != shed.SHED_CONVENTION:
        raise _SectionSkipped(
            f"{run_dir.name}: shed convention {cfg.evaporation_shed_convention!r}; the shed "
            f"KE read needs {shed.SHED_CONVENTION!r}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)   # as production_shed_timing.main
        try:
            read = shed.read_run(run_dir)
        except RuntimeError as err:
            raise _SectionSkipped(f"shed identity check failed: {err}") from err
    return (read, float(cfg.ion_simulation_time), float(cfg.detection_time_ps))


def section_exit_vs_detection(run_dir: Path, read: Callable[[], tuple], *,
                              stage_note: str | None = None) -> plt.Figure:
    """``exit_vs_detection`` for the run; ``read`` returns ``shed_read(run_dir)``."""
    r, _, _ = read()
    law = thesis_law_of(Path(run_dir)) or Path(run_dir).name
    fig = shed.plot_exit(r, law, name=run_name(run_dir))
    return _apply_stage_note(fig, stage_note)


def section_shed_timing(run_dir: Path, read: Callable[[], tuple], *,
                        stage_note: str | None = None) -> plt.Figure:
    """``shed_timing`` for the run; ``read`` returns ``shed_read(run_dir)``."""
    r, t_h, t_det = read()
    fig = shed.plot_timing(r, t_h, t_det)
    return _apply_stage_note(fig, stage_note)


def section_anisotropy(run_dir: Path, beta_ref_path: Path | None, *,
                       stage_note: str | None = None) -> plt.Figure:
    """``lq_5_anisotropy`` for the run: beta = 5<P2(v_x/|v|)> per fragment of
    the detected ensemble (``production_anisotropy_figure``, its ``N_MAX_MODEL`` and
    ``MIN_COUNT``) against the experimental ``beta_mean``.

    Reads ``run_dir/detection.npz`` only, so pools and members alike. Raises
    ``_SectionSkipped`` when ``beta_ref_path`` is ``None`` or ``model_beta``
    refuses the run (no fragment reaches ``MIN_COUNT`` ions, a zero speed).
    """
    if beta_ref_path is None:
        raise _SectionSkipped("BETA_REF_PATH is None")
    try:
        model = anisotropy.model_beta(Path(run_dir), anisotropy.N_MAX_MODEL,
                                      anisotropy.MIN_COUNT)
    except ValueError as err:
        raise _SectionSkipped(str(err)) from err
    fig = anisotropy.build_figure(model, anisotropy.experiment_beta(Path(beta_ref_path)),
                                  sim_name=run_name(run_dir))
    return _apply_stage_note(fig, stage_note)
