"""Detection-stage summary for one finished Tier-2 confirmation run.

The detector-facing counterpart of ``plot_run_summary.py``
(TIER2_DETECTION_SUMMARY_SPEC.md (tag thesis-final), delivered 2026-07-22): every panel is
rendered from the **detection stage** (``detection.npz``, t_detect), the
asymptotic state of the Tier-2 physics — under the drag + biphasic mass
mechanism the ion keeps evolving long after the MD window (E2 relaxation
+ the µs RRK cascade), so end-of-window comparisons are handover
diagnostics, not detector observables.

Conventions (spec §3): the recipe sections run **verbatim** on a
checkpoint-shaped ``DetectedEnsembleView`` — retained ions match no gate
(excluded per-fragment), suppressed ions score in the bare n = 0 gate
with their stored detected velocities (the RQ3 bare-peak channel, newly
populated), and the cov panels pair the molecule's two **detected**
fragments (the E1 2N convention carried through the detection stage).
VMI/polar/cov panels carry the Tier-3 caveat: ensemble second moments
stay under-dispersed until the noise tier is built.

This document has **no legacy mode**: a run dir without ``detection.npz``
raises ``FileNotFoundError``.

Every page is drawn in the thesis style (``common/thesis_style``: Palatino
via ``FIG_RC``, the shared palette and font sizes, the thesis text width).
Two pages are the thesis B2 figures' own panels (``common/thesis_panels``,
the ``thesis/tier2_b2_thesis_figure`` data and draw layer; nothing re-derived):
the per-bin mean-KE ratio (panel (b) of ``b2_2_mean_ke``), right after the
split mean-KE page, and the KED shapes (``b2_3_ked_shapes``: 3-D P(E),
experiment raw + movmean vs simulation, peak-normalized) for n = 0-7. Only
the 3-D representation is shown: the ion distributions are anisotropic, so
the 2-D detector projections do not compare shapes. Four whole thesis
figures follow, drawn for this run (``common/thesis_panels``): the chord map
(``g6_chord_map_b2_only``), exit vs detection and shed timing
(``g13_exit_vs_detection``, ``g13_shed_timing``) and the anisotropy beta per
fragment (``b2_5_anisotropy``, last, leading into the angular pages). The
chord map and the g13 pages need the MD artifacts: a thesis pool reads its
members, any other run without them skips those pages; the g13 pages also
skip for sheds other than ``co_moving`` or a failed identity check, with
the reason printed. The VMI, polar and cov pages stay as diagnostics.

The one MD-window section is the ion energy budget: the 5-term ledger over
the MD window (member runs from their ``ion.npz``; a thesis pool as the
N-weighted mean of its members' traces, exact for this per-molecule sum)
and the same five terms at detection (every run), with the stage-boundary
and total residuals. The other
panels of the legacy run summary are left out on purpose: the temperature
diagnostic and the neutral balance are empty in drag runs (no collisions,
a 0.01 ps neutral stage), the radial heatmap and final pair distances
carry nothing the budget and the detected panels do not, the HeDFT
comparison has no matching single-trajectory reference for a sampled
ensemble (``plot_hedft_comparison`` scores the Tier-0 runs), and the
Boltzmann overlay assumes one droplet radius.

Edit the ``USER SETTINGS`` block below and run the script (e.g. from
PyCharm)::

    python scripts/post_processing/diagnostics/plot_detection_summary.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[3]

# =============================================================================
# IMPORT SETUP
# =============================================================================
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

from i2_helium_md.postprocess import (  # noqa: E402
    detected_energy_totals,
    detected_ensemble_view,
    ion_energy_totals,
    pool_energy_totals,
    load_he_abundance_reference,
    load_ihe_ked_reference,
)
from i2_helium_md.simulation.run_directory import RunDirectory  # noqa: E402
from i2_helium_md.postprocess.scoring.tier2_confirmation import (  # noqa: E402
    knob_columns_from_cfg,
    read_confirmation_detection,
)
from i2_helium_md.simulation.detection_stage import (  # noqa: E402
    STATE_REASONS,
    load_detection_result,
)
from i2_helium_md.presets import require_run  # noqa: E402

from scripts.post_processing.common.summary_sections import (  # noqa: E402
    LEDGER_COLORS,
    LEDGER_TERMS,
    PDF_RASTER_DPI,
    _SectionSkipped,
    _apply_stage_note,
    _section_detected_ked_mean_energy,
    _section_detected_size_distribution,
    _section_paper_cov_angular,
    _section_paper_cov_phi_distribution,
    _section_paper_cov_radial,
    _section_paper_cov_radial_distribution,
    _section_paper_cov_traces,
    _section_paper_v2_polar,
    _section_paper_v2_vmi,
    rasterize_meshes,
)
from scripts.post_processing.common.thesis_panels import (  # noqa: E402
    md_source_dirs,
    once,
    section_anisotropy,
    section_chord_map,
    section_exit_vs_detection,
    section_ke_ratio,
    section_ked_shapes,
    section_shed_timing,
    shed_read,
)
from scripts.post_processing.common.thesis_style import (  # noqa: E402
    FIG_RC,
    FONT,
    TEXTWIDTH_IN,
    style_axis,
)

# =============================================================================
# Stage banners (spec §3/§4)
# =============================================================================
_DETECTED_NOTE = (
    "detected ensemble at t_detect; n = 0 = suppressed/bare channel "
    "(RQ3); droplet-retained excluded"
)
_TIER3_NOTE = (
    "detected ensemble at t_detect; ensemble second moments "
    "under-dispersed — Tier-3 noise stubbed; droplet-retained excluded"
)

# =============================================================================
# USER SETTINGS -- edit these and run the script (e.g. from PyCharm)
# =============================================================================
# Run directory holding cfg.json + detection.npz (a member also has ion.npz).
RUN_DIR: Path = PROJECT_ROOT / "data" / "runs" / "B2_N6000_pooled"

# Reference paths (same meanings as in plot_run_summary.py). ``None``
# skips the matching comparison panels.
IHE_KED_REFERENCE_DIR: Path | None = (
    PROJECT_ROOT / "data" / "reference" / "ihe_ked"
)
ABUNDANCE_REF_PATH: Path | None = (
    PROJECT_ROOT / "data" / "reference" / "integrated_i_he_abundance.csv"
)
PAPER_V2_REFERENCE_DIR: Path | None = (
    PROJECT_ROOT / "data" / "reference" / "paper_v2"
)
PAPER_COV_REFERENCE_DIR: Path | None = (
    PROJECT_ROOT / "data" / "reference" / "paper_cov"
)
# Experimental anisotropy beta per fragment (the b2_5_anisotropy reference).
BETA_REF_PATH: Path | None = (
    PROJECT_ROOT / "data" / "reference" / "ihe_ked" / "IHe_KED_beta.csv"
)

# Experimental-panel noise clip fraction (see plot_run_summary.py).
EXPERIMENTAL_NOISE_FLOOR: float = 0.20

# Mass channel for the VMI / polar / cov panels: on the detected ensemble
# the m = 131 amu gate is exactly the detected n = 1 channel.
PAPER_V2_MASS_AMU: float = 131.0

# Output directory for the PDF and per-panel PNGs. ``None`` -> <RUN_DIR>/figures.
OUT_DIR: Path | None = None


# =============================================================================
# Cover / metadata section
# =============================================================================
def _section_detection_metadata(run_dir, cfg, det, read) -> plt.Figure:
    """Stage-identity cover page: times, per-reason census, scored
    totals, and the physics knobs from the authoritative cfg.json
    (the F3 convention — knobs are never parsed from the dir tag)."""
    # Fixed placement, no layout engine: the text block is the whole page.
    fig = plt.figure(figsize=(TEXTWIDTH_IN, 5.0))
    fig.text(0.5, 0.97, f"Detection summary — {Path(run_dir).name}",
             ha="center", va="top", fontsize=FONT["title_fontsize"])
    try:
        shown_dir = Path(run_dir).resolve().relative_to(PROJECT_ROOT).as_posix()
    except ValueError:                       # a run outside the repository
        shown_dir = str(run_dir)

    lines: list[str] = [
        f"run_dir = {shown_dir}",
        "stage: DETECTION (terminal detector ensemble)",
        f"  t_handover = {det.t_handover_ps:.1f} ps",
        f"  t_detect   = {det.detection_time_ps:.0f} ps "
        f"({det.detection_time_ps / 1e6:.2f} us)",
        f"ions: 2N = {2 * det.num_molecules}",
    ]
    reason = np.asarray(det.state_reason)
    for name in STATE_REASONS:
        count = int(np.count_nonzero(reason == name))
        lines.append(f"  {name}: {count} "
                     f"({100.0 * count / reason.size:.1f} %)")
    lines.append(
        f"scored (retained excluded): {read.num_scored}/{read.num_ions}"
    )
    lines.append(
        "  suppressed (bare) fraction: "
        f"{100.0 * read.suppressed_frac:.1f} %"
    )
    lines.append(f"  n_mean(det) = {read.n_mean:.3f}")

    if cfg is not None:
        lines.append("knobs (cfg.json):")
        for key, value in knob_columns_from_cfg(cfg).items():
            lines.append(f"  {key} = {value}")
    else:
        lines.append("no cfg.json found")

    fig.text(0.04, 0.90, "\n".join(lines), family="monospace",
             fontsize=FONT["annot_fontsize"], verticalalignment="top")
    return fig


# =============================================================================
# Ion energy budget
# =============================================================================
def _section_ion_energy_budget(det, totals, *, dt_ion_ps=None,
                               stage_note=None) -> plt.Figure:
    """The 5-term ledger (docs/physics.md §4), per molecule, in eV.

    Energies are summed over all 2N ions (droplet-retained included: the
    ledger is a conservation check, not the detected-observable selection)
    and divided by N, as in ``ion_energy_totals``.

    With MD-window traces ``totals`` (``EnergyTotals``: a member's
    ``ion_energy_totals``, or a pool's ``pool_energy_totals`` over its
    members): the five terms and E_system over the MD window, each stored
    sample marked, with a note on the storage interval (``dt_ion_ps``, the
    integrator step from cfg.json, is quoted when given); on the right the
    terms at t_detect as bars, with the MD-end values as hollow markers, and
    the stage-boundary and total residuals as text. With ``totals = None``
    (no ion.npz in the run or its pool members): the detected terms only,
    with a note that the MD-window ledger is not available. ``stage_note``
    is stamped at the bottom (``_apply_stage_note``).
    """
    detected = detected_energy_totals(det)
    names = [name for name, _ in LEDGER_TERMS]
    colors = LEDGER_COLORS
    det_values = [getattr(detected, f"{name}_eV") for name in names]
    title_size = FONT["title_fontsize"]

    if totals is None:
        fig, ax_end = plt.subplots(figsize=(TEXTWIDTH_IN, 3.6),
                                   constrained_layout=True)
    else:
        fig, (ax_md, ax_end) = plt.subplots(
            1, 2, figsize=(TEXTWIDTH_IN, 4.0), constrained_layout=True,
            gridspec_kw={"width_ratios": (3, 2)})

    x = np.arange(len(names))
    ax_end.bar(x, det_values, color=colors, alpha=0.75, label="Detected")
    ax_end.set_xticks(x, [label for _, label in LEDGER_TERMS], rotation=30)
    ax_end.set_ylabel("Energy / eV per molecule")
    ax_end.set_title(
        rf"Detected, $t_\mathrm{{detect}}$ = {detected.detection_time_ps / 1e6:.2f} µs",
        fontsize=title_size)
    lines = [rf"$\Sigma$ detected = {detected.E_system_eV:.4f} eV"]

    top = max(det_values)
    if totals is None:
        lines.append("MD-window ledger not available\n"
                     "(no ion.npz in the run or its pool members)")
        ax_end.set_title("Ion energy budget at detection "
                         "(all ions, per molecule)\n"
                         rf"$t_\mathrm{{detect}}$ = "
                         f"{detected.detection_time_ps / 1e6:.2f} µs",
                         fontsize=title_size)
    else:
        # Markers on every stored sample: the lines between them are not
        # resolved (ion.npz stores every k-th integrator step).
        for (name, label), color in zip(LEDGER_TERMS, colors):
            ax_md.plot(totals.time_ps, getattr(totals, f"{name}_eV"),
                       ".-", markersize=3, color=color, label=label)
        ax_md.plot(totals.time_ps, totals.E_system_eV, "k.-", markersize=3,
                   label=r"$E_{system}$")
        # The ledger moves within the first ~10 ps of a 500 ps window:
        # linear up to 1 ps, logarithmic beyond.
        ax_md.set_xscale("symlog", linthresh=1.0)
        ax_md.set_xlim(0.0, float(totals.time_ps[-1]))
        ax_md.set(xlabel=r"Time $t$ / ps", ylabel="Energy / eV per molecule")
        ax_md.set_title(f"MD window, 0–{totals.time_ps[-1]:.0f} ps "
                        "(linear to 1 ps, log beyond)\n"
                        f"{_sampling_note(totals.time_ps, dt_ion_ps)}",
                        fontsize=title_size)
        # below both panels: inside the MD panel the legend covers the curves
        fig.legend(*ax_md.get_legend_handles_labels(), loc="outside lower center",
                   ncols=6, frameon=False, fontsize=FONT["legend_fontsize"])
        style_axis(ax_md)

        md_end = [float(getattr(totals, f"{name}_eV")[-1]) for name in names]
        ax_end.plot(x, md_end, "o", markerfacecolor="none",
                    markeredgecolor="k", label="MD end")
        ax_end.legend(frameon=False, fontsize=FONT["legend_fontsize"],
                      loc="center right")
        top = max(top, max(md_end))
        boundary = detected.E_system_eV - float(totals.E_system_eV[-1])
        total = detected.E_system_eV - float(totals.E_system_eV[0])
        lines.append(rf"stage boundary ($\Sigma$ det $-$ $\Sigma$ MD end):"
                     f" {boundary:.1e} eV")
        lines.append(rf"total ($\Sigma$ det $-$ $E_{{system}}(0)$):"
                     f" {1e3 * total:.2f} meV")
        fig.suptitle("Ion energy budget (all ions, per molecule)",
                     fontsize=title_size)

    # Headroom above the tallest bar so the text block never covers a bar.
    ax_end.set_ylim(0.0, 1.45 * top if top > 0 else 1.0)
    ax_end.text(0.02, 0.98, "\n".join(lines), transform=ax_end.transAxes,
                fontsize=FONT["annot_fontsize"] - 1.0, va="top", ha="left")
    style_axis(ax_end)
    return _apply_stage_note(fig, stage_note)


def _sampling_note(time_ps, dt_ion_ps) -> str:
    """'stored every 0.16 ps (16 x dt_ion = 0.01 ps)', from the stored time axis.

    The interval is the median spacing of ``time_ps`` [ps]; the step count is
    quoted only when ``dt_ion_ps`` is given and divides it to within 1e-6.
    """
    interval = float(np.median(np.diff(time_ps)))
    note = f"stored every {interval:.3g} ps"
    if dt_ion_ps:
        steps = interval / float(dt_ion_ps)
        if abs(steps - round(steps)) < 1e-6:
            note += f" ({round(steps)} × dt_ion = {float(dt_ion_ps):.3g} ps)"
        else:
            note += f" (dt_ion = {float(dt_ion_ps):.3g} ps)"
    return note


# =============================================================================
# Wiring
# =============================================================================
def _load_inputs(run_dir: Path):
    """Load (det, read, view, cfg) from a confirmation run dir.

    Raises ``FileNotFoundError`` when ``detection.npz`` is absent — this
    document has no legacy mode (spec §2.2)."""
    run_dir = Path(run_dir)
    det_path = run_dir / "detection.npz"
    if not det_path.exists():
        raise FileNotFoundError(
            f"{det_path} not found — plot_detection_summary.py renders the "
            "detection-stage ensemble and has no legacy mode; for a run "
            "without a detection stage use plot_run_summary.py."
        )
    det = load_detection_result(det_path)
    read = read_confirmation_detection(det, label=run_dir.name)
    view = detected_ensemble_view(det)
    cfg_path = run_dir / "cfg.json"
    cfg = (
        json.loads(cfg_path.read_text(encoding="utf-8"))
        if cfg_path.exists() else None
    )
    return det, read, view, cfg


def _md_totals(run_dir: Path):
    """MD-window ledger traces of the run: ``(EnergyTotals | None, note | None)``.

    A member run: ``ion_energy_totals`` of its ``ion.npz``. A thesis pool
    (which keeps only ``detection.npz``): ``pool_energy_totals`` over its
    members (``md_source_dirs``), one ``ion.npz`` loaded at a time, and a
    note naming them. ``(None, None)`` when neither holds ``ion.npz`` or
    the members' time axes differ; the reason is printed.
    """
    try:
        dirs = md_source_dirs(run_dir, ("ion.npz",))
    except _SectionSkipped as why:
        print(f"[detection_summary] ion_energy_budget: detected terms only ({why})")
        return None, None
    totals, num_molecules = [], []
    for rd in dirs:
        ion = RunDirectory(rd).load_ion()
        totals.append(ion_energy_totals(ion))
        num_molecules.append(int(ion.num_molecules))
        del ion                                    # one checkpoint in memory at a time
    if len(totals) == 1:
        return totals[0], None
    try:
        pooled = pool_energy_totals(totals, num_molecules)
    except ValueError as err:
        print(f"[detection_summary] ion_energy_budget: detected terms only ({err})")
        return None, None
    return pooled, (f"MD window: N-weighted mean of the {len(dirs)} pool members' traces "
                    f"{dirs[0].name} … {dirs[-1].name}")


def _sections(*, run_dir, cfg, det, read, view, ked_dir, ked_ref,
              abundance, paper_v2_ref_dir, paper_cov_ref_dir,
              beta_ref_path=None):
    """The §4 roster, in order: (label, builder) pairs."""
    sheds = once(lambda: shed_read(run_dir))      # the two g13 pages share one read

    def budget():
        totals, note = _md_totals(run_dir)
        return _section_ion_energy_budget(
            det, totals, dt_ion_ps=(cfg or {}).get("dt_ion"), stage_note=note)

    return [
        ("detection_metadata",
         lambda: _section_detection_metadata(run_dir, cfg, det, read)),
        ("ion_energy_budget", budget),
        ("detected_size_distribution",
         lambda: _section_detected_size_distribution(read, abundance)),
        ("detected_ihe_ked_mean_energy",
         lambda: _section_detected_ked_mean_energy(read, ked_ref)),
        ("detected_ke_ratio",
         lambda: section_ke_ratio(read, ked_ref)),
        ("detected_ked_shapes_3d",
         lambda: section_ked_shapes(view, ked_dir, ked_ref,
                                    stage_note=_DETECTED_NOTE)),
        ("detected_chord_map",
         lambda: section_chord_map(run_dir, ked_ref)),
        ("exit_vs_detection",
         lambda: section_exit_vs_detection(run_dir, sheds)),
        ("shed_timing",
         lambda: section_shed_timing(run_dir, sheds)),
        ("detected_anisotropy",
         lambda: section_anisotropy(run_dir, beta_ref_path,
                                    stage_note=_DETECTED_NOTE)),
        ("detected_paper_v2_vmi",
         lambda: _section_paper_v2_vmi(
             view, paper_v2_ref_dir, EXPERIMENTAL_NOISE_FLOOR,
             mass_amu=PAPER_V2_MASS_AMU, stage_note=_TIER3_NOTE)),
        ("detected_paper_v2_polar",
         lambda: _section_paper_v2_polar(
             view, paper_v2_ref_dir, EXPERIMENTAL_NOISE_FLOOR,
             mass_amu=PAPER_V2_MASS_AMU, stage_note=_TIER3_NOTE)),
        ("detected_paper_cov_radial_distribution",
         lambda: _section_paper_cov_radial_distribution(
             view, paper_cov_ref_dir, paper_v2_ref_dir,
             mass_amu=PAPER_V2_MASS_AMU, stage_note=_TIER3_NOTE)),
        ("detected_paper_cov_phi_distribution",
         lambda: _section_paper_cov_phi_distribution(
             view, paper_cov_ref_dir, mass_amu=PAPER_V2_MASS_AMU,
             stage_note=_TIER3_NOTE)),
        ("detected_paper_cov_angular_pair_cov",
         lambda: _section_paper_cov_angular(
             view, paper_cov_ref_dir, mass_amu=PAPER_V2_MASS_AMU,
             stage_note=_TIER3_NOTE)),
        ("detected_paper_cov_radial_pair_cov",
         lambda: _section_paper_cov_radial(
             view, paper_cov_ref_dir, mass_amu=PAPER_V2_MASS_AMU,
             stage_note=_TIER3_NOTE)),
        ("detected_paper_cov_pair_cov_traces",
         lambda: _section_paper_cov_traces(
             view, paper_cov_ref_dir, mass_amu=PAPER_V2_MASS_AMU,
             stage_note=_TIER3_NOTE)),
    ]


def main(run_dir: Path | None = None) -> int:
    run_dir = require_run(Path(RUN_DIR if run_dir is None else run_dir), "gen_thesis_laws.py")
    det, read, view, cfg = _load_inputs(run_dir)

    ked_dir = Path(IHE_KED_REFERENCE_DIR) if IHE_KED_REFERENCE_DIR else None
    ked_ref = (
        load_ihe_ked_reference(ked_dir / "IHe_KED_reference.csv")
        if ked_dir else None
    )
    abundance = (
        load_he_abundance_reference(Path(ABUNDANCE_REF_PATH))
        if ABUNDANCE_REF_PATH else None
    )
    paper_v2_ref_dir = (
        Path(PAPER_V2_REFERENCE_DIR) if PAPER_V2_REFERENCE_DIR else None
    )
    paper_cov_ref_dir = (
        Path(PAPER_COV_REFERENCE_DIR) if PAPER_COV_REFERENCE_DIR else None
    )

    out_dir = Path(OUT_DIR) if OUT_DIR else (run_dir / "figures")
    out_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = out_dir / "detection_summary.pdf"

    print(f"[detection_summary] writing {pdf_path}")
    # thesis_style font (Palatino) around figure creation and saving only
    with plt.rc_context(FIG_RC), PdfPages(pdf_path) as pdf:
        for label, builder in _sections(
            run_dir=run_dir, cfg=cfg, det=det, read=read, view=view,
            ked_dir=ked_dir, ked_ref=ked_ref, abundance=abundance,
            paper_v2_ref_dir=paper_v2_ref_dir,
            paper_cov_ref_dir=paper_cov_ref_dir,
            beta_ref_path=Path(BETA_REF_PATH) if BETA_REF_PATH else None,
        ):
            try:
                fig = builder()
            except _SectionSkipped as skip:
                print(f"[detection_summary] skip {label}: {skip}")
                continue
            if fig is None:
                continue
            rasterize_meshes(fig)
            pdf.savefig(fig, dpi=PDF_RASTER_DPI)
            fig.savefig(out_dir / f"{label}.png", dpi=150)
            plt.close(fig)
            print(f"[detection_summary] wrote {label}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
