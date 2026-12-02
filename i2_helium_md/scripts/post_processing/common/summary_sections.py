"""Shared section builders for the run-summary family of scripts.

The detector-facing figure recipes consolidated out of
``plot_run_summary.py`` (2026-07-22, TIER2_DETECTION_SUMMARY_SPEC.md (tag thesis-final)
§2.1) so that ``legacy_diagnostics/plot_run_summary.py`` (MD-window
document, fixed-mass runs only) and ``diagnostics/plot_detection_summary.py``
(detection-stage document) render every panel through the **same**
implementation — rule 1, no duplicated recipes.

The mass-gated builders accept any object exposing the checkpoint gate
surface (``mass_final_kg``, ``velocities_final_{x,y,z}``,
``b_ion_outside``, ``num_molecules``) — an ``IonCheckpoint`` or a
``DetectedEnsembleView``.

Window-only sections (metadata, energy balances, temperature, radial
evolution, pair distance, Boltzmann, HeDFT comparisons) stay in
``plot_run_summary.py``: they are about the MD trajectory, not the
detector.
"""

from __future__ import annotations

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from i2_helium_md.postprocess import (  # noqa: E402
    fragment_gate_counts,
    fragment_mean_kinetic_energy,
    mass_spectrum,
    paper_v2_velocity_curve,
    paper_v2_velocity_map,
    paper_v4_angular_pair_covariance,
    radial_pair_speed_covariance,
)
from i2_helium_md.postprocess.legacy_diagnostics.paper_v2_plotting import (  # noqa: E402
    build_polar_image_figure,
    build_vmi_figure,
    load_optional_image,
    load_optional_polar_image,
    polar_histogram_matched_to_reference,
)
from i2_helium_md.postprocess.legacy_diagnostics.paper_cov_plotting import (  # noqa: E402
    build_angular_cov_figure as build_paper_cov_angular_cov_figure,
    build_pair_cov_traces_figure as build_paper_cov_pair_cov_traces_figure,
    build_phi_distribution_figure as build_paper_cov_phi_distribution_figure,
    build_radial_cov_figure as build_paper_cov_radial_cov_figure,
    build_radial_distribution_figure as build_paper_cov_radial_distribution_figure,
    load_optional_cov_reference,
    load_optional_high_snr_radial,
    load_optional_phi_reference as load_optional_paper_cov_phi_reference,
)
from i2_helium_md.postprocess.scoring.production_scores import (  # noqa: E402
    score_histogram_vs_reference,
    score_ke_curve_vs_reference,
    solvated_renormalized,
)
from matplotlib.collections import QuadMesh  # noqa: E402
from scripts.post_processing.common.thesis_style import (  # noqa: E402
    EXP_COLOR,
    FONT,
    LIT_COLOR,
    SIM_COLOR,
    TEXTWIDTH_IN,
    VIRIDIS,
    style_axis,
)


# =============================================================================
# Plot-tuning constants (kept aligned with the existing focused scripts)
# =============================================================================
MASS_I = 127.0
MASS_SPECTRUM_MAX_AMU = 127.0 + 5.0 * 4.0

HIST_BIN_WIDTH_APS = 0.04
HIST_SMOOTHING_WINDOW = 15

# ihe_ked overlay panels: cover the full detector range (crop edge
# 354 px = 3052 m/s at m = 127; reference README).
IHE_KED_HIST_V_MAX_APS = 31.0
IHE_KED_HIST_NUM_BINS = int(round(IHE_KED_HIST_V_MAX_APS / HIST_BIN_WIDTH_APS))

# Display smoothing for the experimental curve overlays: the exporter's own
# mask/normalization window ("movmean": 10, omitnan, in
# IHe_KED_reference.provenance.json). Using the same window means the
# smoothed envelope peaks at ~1 by construction of the reference
# normalization.
IHE_KED_EXP_SMOOTHING_WINDOW = 10

# Mean-energy figure: left panel covers the trusted-curve fragments
# (n < split), right panel the evaporative tail (n >= split), each on
# its own linear scale -- log-y compressed the low-n comparison where
# the reference is strongest.
IHE_KED_MEAN_ENERGY_SPLIT_N = 5
# The ion counts N per simulated point form one row at this height (axes
# fraction, text top); the data fill the lower MEAN_KE_DATA_TOP_FRACTION of
# the axes so the row never touches a point or band.
MEAN_KE_COUNT_ROW_Y = 0.97
MEAN_KE_DATA_TOP_FRACTION = 0.88

# Detection-stage sections (Production confirmation runs only; adjudication D4
# option (a), log entry "PRODUCTION POINT ADJUDICATED" 2026-07-21): scorer
# kwargs mirror i2_helium_md/postprocess/scoring/battery_score.py — the
# solvated branch n >= 1, thin bins need >= 2 ions, sim-side SE widens the
# per-point sigma, and the n = 1 anchor is the I77 operative "median"
# (the mean-legacy chi^2 is annotated alongside, never substituted).
DETECTED_KE_N_MIN = 1
DETECTED_KE_MIN_BIN_COUNT = 2
DETECTED_KE_INCLUDE_SIM_SE = True
DETECTED_KE_N1_ANCHOR = "median"


# The 5-term ion ledger (docs/physics.md §4), drawn alike in both summaries:
# one viridis sample per term (thesis_style); E_system is black.
LEDGER_TERMS: tuple[tuple[str, str], ...] = (
    ("E_kin", r"$E_{kin}$"),
    ("E_pot", r"$E_{pot}$"),
    ("E_dissip", r"$E_{dissip}$"),
    ("E_mass_transfer", r"$E_{mass\,transfer}$"),
    ("E_int", r"$E_{int}$"),
)
LEDGER_COLORS: tuple[str, ...] = tuple(VIRIDIS[x] for x in (0.00, 0.30, 0.50, 0.70, 0.85))

# Resolution of the colour maps (VMI, polar, cov, heatmaps) embedded in a PDF.
PDF_RASTER_DPI: int = 200


class _SectionSkipped(RuntimeError):
    pass


def rasterize_meshes(fig: plt.Figure) -> None:
    """Embed every ``pcolormesh`` of ``fig`` as an image in vector output.

    A vector mesh is one quad per bin; PDF viewers anti-alias the shared
    edges into hairline seams that read as grid lines over the VMI, polar
    and cov maps. Rasterized, the map is one image (at the ``dpi`` the
    figure is saved with, ``PDF_RASTER_DPI`` in the summaries); axes,
    ticks and text stay vector. Changes the rendering only, not the
    plotted values.
    """
    for ax in fig.axes:
        for artist in ax.collections:
            if isinstance(artist, QuadMesh):
                artist.set_rasterized(True)


def _apply_stage_note(fig: plt.Figure, stage_note: str | None) -> plt.Figure:
    """Stamp the stage-identity banner onto a figure (no-op on ``None``).

    The summaries stamp their stage and caveat notes with it. Under a constrained layout a 0.2 in strip is reserved at
    the bottom, so the note never runs into the axis labels."""
    if stage_note:
        engine = fig.get_layout_engine()
        if engine is not None and "rect" in engine.get():
            strip = 0.2 / fig.get_size_inches()[1]
            engine.set(rect=(0.0, strip, 1.0, 1.0 - strip))
        fig.text(0.005, 0.005, stage_note, fontsize=FONT["annot_fontsize"] - 1.5,
                 color="0.35", style="italic", ha="left", va="bottom")
    return fig


def _section_mass_spectrum(ion, abundance) -> plt.Figure:
    """Final ion mass spectrum; side-by-side with the experimental
    I+He_n abundance when the reference is configured.

    Sim fractions use the same mass gates as the velocity diagnostics
    (m(n) +/- 0.5 amu, outside ions only), so a detected-fraction bar is
    directly the mass-gated ensemble the other ihe_ked sections draw from.
    """
    if abundance is None:
        spec = mass_spectrum(ion, bin_width_amu=1.0)
        fig, ax = plt.subplots(figsize=(TEXTWIDTH_IN, 3.2), constrained_layout=True)
        ax.bar(spec.bin_centers_amu, spec.counts, width=0.9, color=SIM_COLOR,
               edgecolor="black", linewidth=0.5)
        ax.set(xlabel="Mass $m$ / u", ylabel="Count")
        _thesis_title(ax, "Final ion mass spectrum")
        ax.set_xlim(left=MASS_I - 1, right=MASS_SPECTRUM_MAX_AMU + 1)
        ax.set_xticks(np.arange(MASS_I, MASS_SPECTRUM_MAX_AMU + 1, 4))
        style_axis(ax)
        return fig

    counts = fragment_gate_counts(ion, abundance.n)
    total = counts.sum()
    if total == 0:
        raise _SectionSkipped("no outside ions in any I+He_n mass gate")
    sim_percent = 100.0 * counts / total
    exp_percent = 100.0 * abundance.ion_fraction

    fig, ax = plt.subplots(figsize=(TEXTWIDTH_IN, 3.4), constrained_layout=True)
    width = 0.4
    ax.bar(abundance.n - width / 2, exp_percent, width=width,
           color=EXP_COLOR, label="Experiment (ionPercent)")
    ax.bar(abundance.n + width / 2, sim_percent, width=width,
           color=SIM_COLOR, label=f"Simulation ($N$ = {int(total)} ions)")
    ax.set(xlabel=r"Shell size $n$", ylabel="Fraction / %")
    _thesis_title(ax, "Final I$^+$He$_n$ size distribution vs experimental abundance")
    ax.set_xticks(abundance.n)
    ax.legend(frameon=False, fontsize=FONT["legend_fontsize"])
    style_axis(ax)
    return fig


def _section_ihe_ked_mean_energy(ion, ked_ref) -> plt.Figure:
    """Mean kinetic energy per fragment: sim vs experiment, mean-to-mean.

    Error model per the reference README: per-point error is
    sqrt(stat^2 + sys^2); the calibration and condition bands are
    correlated (they shift the whole experimental curve coherently) and
    are drawn as shaded envelopes, never folded into point errors. Gold
    points are calib-limited: a disagreement there is real physics beyond
    the two bands.

    Rendered as two side-by-side linear-scale panels split at
    ``IHE_KED_MEAN_ENERGY_SPLIT_N``: a single log-y panel compresses the
    visual distance exactly where absolute sim-vs-exp discrepancies matter
    most (low n, the trusted-curve / gold-point regime) and flatters
    near-zero sim values at high n. The left panel covers the
    trusted-curve fragments (n < split); the right panel the evaporative
    tail (n >= split); each on its own linear scale.
    """
    if ked_ref is None:
        raise _SectionSkipped("IHE_KED_REFERENCE_DIR is None")

    sim_points = []
    for n in ked_ref.n:
        try:
            sim_points.append(fragment_mean_kinetic_energy(ion, int(n)))
        except ValueError:
            continue

    split = IHE_KED_MEAN_ENERGY_SPLIT_N
    mean = ked_ref.mean_KE_eV
    gold = ked_ref.gold_mask
    n_max = int(ked_ref.n.max())

    fig, axes = plt.subplots(1, 2, figsize=(TEXTWIDTH_IN, 3.8), constrained_layout=True)
    panel_specs = (
        (axes[0], ked_ref.n < split, lambda n: n < split,
         f"$n$ = 0–{split - 1} (trusted-curve fragments)"),
        (axes[1], ked_ref.n >= split, lambda n: n >= split,
         f"$n$ = {split}–{n_max}"),
    )

    for ax, subset, in_panel, panel_title in panel_specs:
        if not np.any(subset):
            ax.set_axis_off()
            continue

        for frac, label, alpha in (
            (ked_ref.calib_syst_frac,
             "Calibration band (correlated)", 0.20),
            (ked_ref.condition_syst_frac,
             "Condition band (correlated)", 0.12),
        ):
            ax.fill_between(
                ked_ref.n[subset],
                mean[subset] * (1.0 - frac[subset]),
                mean[subset] * (1.0 + frac[subset]),
                color=EXP_COLOR, alpha=alpha, linewidth=0, label=label,
            )
        ax.errorbar(
            ked_ref.n[subset], mean[subset],
            yerr=ked_ref.point_err_eV[subset], fmt="o",
            color=EXP_COLOR, markersize=4, capsize=2,
            label=r"Experiment $\bar{E}$ (stat $\oplus$ sys)")
        gold_subset = gold & subset
        ax.plot(ked_ref.n[gold_subset], mean[gold_subset], "o",
                markersize=9,
                markerfacecolor="none", markeredgecolor=LIT_COLOR,
                markeredgewidth=1.3, label="Gold points (calib-limited)")

        panel_sim = [p for p in sim_points if in_panel(p.n)]
        if panel_sim:
            ax.errorbar(
                [p.n for p in panel_sim],
                [p.mean_KE_eV for p in panel_sim],
                yerr=[p.stat_err_mean_KE_eV for p in panel_sim],
                fmt="s", linestyle="none", color=SIM_COLOR, markersize=4,
                capsize=2, label=r"Simulation $\bar{E}$ (top row: ions $N$)",
            )
            # one row of counts at the top, aligned with n, above the data
            # (per-point labels overlapped at n = 10-17 and hit n = 1's point)
            for p in panel_sim:
                ax.text(p.n, MEAN_KE_COUNT_ROW_Y, str(p.num_atoms_used),
                        transform=ax.get_xaxis_transform(),
                        fontsize=FONT["annot_fontsize"] - 1.5,
                        color=SIM_COLOR, ha="center", va="top")
            data_top = max(
                np.max(mean[subset] * (1.0 + np.maximum(
                    ked_ref.calib_syst_frac[subset],
                    ked_ref.condition_syst_frac[subset]))),
                np.max(mean[subset] + ked_ref.point_err_eV[subset]),
                max(p.mean_KE_eV + p.stat_err_mean_KE_eV for p in panel_sim),
            )
            ax.set_ylim(top=data_top / MEAN_KE_DATA_TOP_FRACTION)

        ax.set_ylim(bottom=0.0)
        ax.set(xlabel=r"Shell size $n$", ylabel="Mean kinetic energy / eV")
        _thesis_title(ax, panel_title)
        ax.set_xticks(ked_ref.n[subset])
        style_axis(ax)

    handles = {}
    for ax in axes:
        for handle, label in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(label, handle)
    fig.legend(handles.values(), handles.keys(), loc="outside upper center",
               ncols=3, frameon=False, fontsize=FONT["legend_fontsize"])
    return fig


def _nan_aware_moving_mean(values: np.ndarray, window: int) -> np.ndarray:
    """Centered moving mean with MATLAB ``movmean(..., 'omitnan')`` semantics
    that additionally preserves NaN positions.

    Each finite entry becomes the mean of the finite entries inside its
    window; entries that are NaN in the input stay NaN in the output, so the
    reference's deliberate NaN cuts (low-E Abel exclusions in the 3-D
    columns) render as gaps and smoothing never bleeds across them.

    Parameters
    ----------
    values : (N,) float array, may contain NaN
    window : positive int, boxcar length in samples

    Returns
    -------
    (N,) float array with NaN exactly where ``values`` has NaN.
    """
    if window < 1:
        raise ValueError(f"window must be >= 1, got {window}")
    v = np.asarray(values, dtype=float)
    finite = np.isfinite(v)
    kernel = np.ones(int(window))
    num = np.convolve(np.where(finite, v, 0.0), kernel, mode="same")
    den = np.convolve(finite.astype(float), kernel, mode="same")
    out = np.divide(num, den, out=np.full_like(v, np.nan), where=den > 0.0)
    out[~finite] = np.nan
    return out


def _section_paper_v2_vmi(
    ion, reference_dir, noise_floor, *, mass_amu, stage_note=None,
) -> plt.Figure:
    if reference_dir is None:
        raise _SectionSkipped("PAPER_V2_REFERENCE_DIR is None")
    image_ref = load_optional_image(reference_dir, log_prefix="[run_summary]")
    velocity_map = paper_v2_velocity_map(ion, mass_amu=mass_amu)
    return _apply_stage_note(build_vmi_figure(
        image_ref=image_ref,
        velocity_map=velocity_map,
        experimental_noise_floor=noise_floor,
    ), stage_note)


def _section_paper_cov_radial_distribution(
    ion, reference_dir, paper_v2_reference_dir, *, mass_amu, stage_note=None,
) -> plt.Figure:
    if reference_dir is None:
        raise _SectionSkipped("PAPER_COV_REFERENCE_DIR is None")
    high_snr_ref = None
    if paper_v2_reference_dir is not None:
        high_snr_ref = load_optional_high_snr_radial(
            paper_v2_reference_dir, log_prefix="[run_summary]",
        )
    cov_ref = load_optional_cov_reference(reference_dir, log_prefix="[run_summary]")
    try:
        sim_radial_curve = paper_v2_velocity_curve(
            ion, mass_amu=mass_amu,
        )
        sim_radial = radial_pair_speed_covariance(
            ion, mass_amu=mass_amu,
        )
    except ValueError as exc:
        raise _SectionSkipped(str(exc))
    return _apply_stage_note(build_paper_cov_radial_distribution_figure(
        high_snr_ref=high_snr_ref,
        sim_radial_curve=sim_radial_curve,
        sim_radial=sim_radial,
        cov_ref=cov_ref,
        title = 'run_summary'
    ), stage_note)


def _section_paper_cov_phi_distribution(
    ion, reference_dir, *, mass_amu, stage_note=None,
) -> plt.Figure:
    if reference_dir is None:
        raise _SectionSkipped("PAPER_COV_REFERENCE_DIR is None")
    phi_ref = load_optional_paper_cov_phi_reference(
        reference_dir, log_prefix="[run_summary]",
    )
    try:
        return _apply_stage_note(build_paper_cov_phi_distribution_figure(
            phi_ref=phi_ref,
            ion=ion,
            mass_amu=mass_amu,
        ), stage_note)
    except ValueError as exc:
        raise _SectionSkipped(str(exc))


def _section_paper_cov_angular(
    ion, reference_dir, *, mass_amu, stage_note=None,
) -> plt.Figure:
    cov_ref = _required_paper_cov_reference(reference_dir)
    try:
        sim_angular = paper_v4_angular_pair_covariance(
            ion, mass_amu=mass_amu,
        )
    except ValueError as exc:
        raise _SectionSkipped(str(exc))
    return _apply_stage_note(build_paper_cov_angular_cov_figure(
        cov_ref=cov_ref, sim_angular=sim_angular,
    ), stage_note)


def _section_paper_cov_radial(
    ion, reference_dir, *, mass_amu, stage_note=None,
) -> plt.Figure:
    cov_ref = _required_paper_cov_reference(reference_dir)
    try:
        sim_radial = radial_pair_speed_covariance(
            ion, mass_amu=mass_amu,
        )
    except ValueError as exc:
        raise _SectionSkipped(str(exc))
    return _apply_stage_note(build_paper_cov_radial_cov_figure(
        cov_ref=cov_ref, sim_radial=sim_radial,
    ), stage_note)


def _section_paper_cov_traces(
    ion, reference_dir, *, mass_amu, stage_note=None,
) -> plt.Figure:
    cov_ref = _required_paper_cov_reference(reference_dir)
    try:
        sim_angular = paper_v4_angular_pair_covariance(
            ion, mass_amu=mass_amu,
        )
        sim_radial = radial_pair_speed_covariance(
            ion, mass_amu=mass_amu,
        )
    except ValueError as exc:
        raise _SectionSkipped(str(exc))
    return _apply_stage_note(build_paper_cov_pair_cov_traces_figure(
        cov_ref=cov_ref,
        sim_angular=sim_angular,
        sim_radial=sim_radial,
    ), stage_note)


def _required_paper_cov_reference(reference_dir):
    if reference_dir is None:
        raise _SectionSkipped("PAPER_COV_REFERENCE_DIR is None")
    cov_ref = load_optional_cov_reference(reference_dir, log_prefix="[run_summary]")
    if cov_ref is None:
        raise _SectionSkipped("no paper-cov experimental covariance reference found")
    return cov_ref


def _section_paper_v2_polar(
    ion, reference_dir, noise_floor, *, mass_amu, stage_note=None,
) -> plt.Figure:
    if reference_dir is None:
        raise _SectionSkipped("PAPER_V2_REFERENCE_DIR is None")
    polar_ref = load_optional_polar_image(
        reference_dir, log_prefix="[run_summary]"
    )
    if polar_ref is None:
        raise _SectionSkipped("no polar VMI image reference found")
    polar_hist = polar_histogram_matched_to_reference(
        ion, polar_ref, mass_amu=mass_amu,
    )
    return _apply_stage_note(build_polar_image_figure(
        polar_ref, polar_hist,
        experimental_noise_floor=noise_floor,
    ), stage_note)


# =============================================================================
# Detection-stage sections (used by plot_detection_summary)
# =============================================================================
def _section_detected_size_distribution(read, abundance) -> plt.Figure:
    """Detected I$^+$He$_n$ size distribution at t_detect (the production
    scored surface: ``droplet_retained`` excluded, suppressed ions in the
    n = 0 bare bin). Left: the full scored histogram. Right: the solvated
    (n >= 1 renormalized, RQ8) branch vs the experimental abundance
    reference with the W1/n1/ratio scores annotated; sim-only single
    panel when no reference is configured (mass-spectrum precedent).
    Drawn in the thesis style (``thesis_style``) at the text width."""
    n_vals = read.n_values
    frac = read.fraction

    ncols = 2 if abundance is not None else 1
    fig, axes = plt.subplots(
        1, ncols, figsize=(TEXTWIDTH_IN, 3.4), constrained_layout=True,
        squeeze=False,
    )
    ax = axes[0][0]
    ax.bar(n_vals, 100.0 * frac, width=0.8, color=SIM_COLOR,
           edgecolor="black", linewidth=0.4)
    ax.set(xlabel=r"Shell size $n$ (suppressed at $n = 0$)",
           ylabel="Scored fraction / %")
    _thesis_title(ax, "Scored read")
    fig.suptitle(f"Detected I$^+$He$_n$ at $t_\\mathrm{{detect}}$ — {read.label}",
                 fontsize=FONT["title_fontsize"])
    _annot_box(
        ax,
        f"scored {read.num_scored}/{read.num_ions} ions\n"
        f"retained excluded: {read.num_ions - read.num_scored}\n"
        f"suppressed (bare): {100.0 * read.suppressed_frac:.1f} %\n"
        rf"$\bar{{n}}_\mathrm{{det}}$ = {read.n_mean:.3f}",
    )
    style_axis(ax)

    if abundance is None:
        return fig

    score = score_histogram_vs_reference(read, abundance)
    sim_n, sim_f = solvated_renormalized(n_vals, frac, n_min=score.n_min)
    ref_n, ref_f = solvated_renormalized(
        abundance.n, abundance.ion_fraction, n_min=score.n_min
    )
    ax = axes[0][1]
    width = 0.4
    ax.bar(ref_n - width / 2, 100.0 * ref_f, width=width, color=EXP_COLOR,
           label="Experiment")
    ax.bar(sim_n + width / 2, 100.0 * sim_f, width=width, color=SIM_COLOR,
           label="Simulation")
    ratio = score.ratio_n1_over_n2
    if score.ref_n2 > 0.0:
        ref_ratio = score.ref_n1 / score.ref_n2
    else:
        # scorer convention (score_histogram_vs_reference): inf when only
        # the numerator carries mass, nan when both are empty
        ref_ratio = float("inf") if score.ref_n1 > 0.0 else float("nan")
    _annot_box(
        ax,
        rf"$W_1$(solv) = {score.w1_solvated:.3f} bins" "\n"
        rf"$n_1$ = {score.sim_n1:.3f} (ref {score.ref_n1:.3f})" "\n"
        rf"$n_1/n_2$ = {ratio:.2f} (ref "
        rf"{ref_ratio:.2f})",
    )
    ax.set(xlabel=r"Shell size $n$", ylabel=r"Fraction ($n \geq 1$) / %")
    _thesis_title(ax, r"Solvated branch ($n \geq 1$ renormalized)")
    ax.legend(frameon=False, fontsize=FONT["legend_fontsize"], loc="center right")
    style_axis(ax)
    return fig


def _thesis_title(ax, title: str) -> None:
    """Panel title at the thesis title size."""
    ax.set_title(title, fontsize=FONT["title_fontsize"])


def _annot_box(ax, text: str, *, loc=(0.97, 0.95), ha="right", va="top") -> None:
    """Annotation block at the thesis annotation size, on a white box."""
    ax.text(*loc, text, transform=ax.transAxes, ha=ha, va=va,
            fontsize=FONT["annot_fontsize"],
            bbox=dict(boxstyle="square,pad=0.2", facecolor="white",
                      edgecolor="none", alpha=0.85))


def _detected_ke_scores(read, ked_ref):
    """The committed KE-curve score under the operative median anchor,
    plus the mean-legacy chi^2 (both always reported side by side)."""
    kwargs = dict(
        n_min=DETECTED_KE_N_MIN,
        min_count=DETECTED_KE_MIN_BIN_COUNT,
        include_sim_se=DETECTED_KE_INCLUDE_SIM_SE,
    )
    med = score_ke_curve_vs_reference(
        read, ked_ref, n1_anchor=DETECTED_KE_N1_ANCHOR, **kwargs
    )
    legacy = (
        med if DETECTED_KE_N1_ANCHOR == "mean"
        else score_ke_curve_vs_reference(
            read, ked_ref, n1_anchor="mean", **kwargs
        )
    )
    return med, legacy


def _section_detected_ked_mean_energy(read, ked_ref) -> plt.Figure:
    """Detected per-n mean KE vs the ihe_ked reference under the committed
    error model (per-point stat (+) sys; correlated bands as envelopes),
    with the n = 1 median anchor (I77) marked and both chi^2 columns
    annotated. Split-panel layout (n < ``IHE_KED_MEAN_ENERGY_SPLIT_N`` |
    n >= split, each on its own linear scale), one legend above both
    panels; thesis style at the text width."""
    if ked_ref is None:
        raise _SectionSkipped("IHE_KED_REFERENCE_DIR is None")

    med, legacy = _detected_ke_scores(read, ked_ref)
    ke = read.ke_by_n(min_count=DETECTED_KE_MIN_BIN_COUNT)

    split = IHE_KED_MEAN_ENERGY_SPLIT_N
    mean = ked_ref.mean_KE_eV
    n_max = int(ked_ref.n.max())

    fig, axes = plt.subplots(1, 2, figsize=(TEXTWIDTH_IN, 3.6),
                             constrained_layout=True)
    panel_specs = (
        (axes[0], ked_ref.n < split, f"$n$ = 1–{split - 1}"),
        (axes[1], ked_ref.n >= split, f"$n$ = {split}–{n_max}"),
    )
    for ax, subset, panel_title in panel_specs:
        subset = subset & (ked_ref.n >= DETECTED_KE_N_MIN)
        if not np.any(subset):
            ax.set_axis_off()
            continue
        for frac, label, alpha in (
            (ked_ref.calib_syst_frac, "Calibration band (correlated)", 0.20),
            (ked_ref.condition_syst_frac, "Condition band (correlated)", 0.12),
        ):
            ax.fill_between(
                ked_ref.n[subset],
                mean[subset] * (1.0 - frac[subset]),
                mean[subset] * (1.0 + frac[subset]),
                color=EXP_COLOR, alpha=alpha, linewidth=0, label=label,
            )
        ax.errorbar(
            ked_ref.n[subset], mean[subset],
            yerr=ked_ref.point_err_eV[subset], fmt="o",
            color=EXP_COLOR, markersize=4, capsize=2,
            label=r"Experiment $\bar{E}$ (stat $\oplus$ sys)")
        anchor_hit = subset & (ked_ref.n == 1)
        if np.any(anchor_hit):
            ax.plot(ked_ref.n[anchor_hit], ked_ref.median_KE_eV[anchor_hit],
                    "D", markersize=6, markerfacecolor="none",
                    markeredgecolor=EXP_COLOR, markeredgewidth=1.3,
                    label="Experiment median ($n = 1$, anchor)")
        in_panel = (ke.n < split) if ax is axes[0] else (ke.n >= split)
        in_panel = in_panel & (ke.n >= DETECTED_KE_N_MIN)  # unscored bare bin stays off
        if np.any(in_panel):
            ax.errorbar(
                ke.n[in_panel], ke.mean_eV[in_panel],
                yerr=ke.se_eV[in_panel], fmt="s", linestyle="none",
                color=SIM_COLOR, markersize=4, capsize=2,
                label=r"Simulation $\bar{E}$ (detected)",
            )
        ax.set(xlabel=r"Shell size $n$", ylabel="Mean kinetic energy / eV")
        _thesis_title(ax, panel_title)
        style_axis(ax)
    handles = {}
    for ax in axes:
        for handle, label in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(label, handle)
    fig.legend(handles.values(), handles.keys(), loc="outside upper center",
               ncols=3, frameon=False, fontsize=FONT["legend_fontsize"])
    _annot_box(
        axes[0],
        rf"$\chi^2_\mathrm{{med}}$ = {med.chi2_profiled:.1f}"
        rf" (mean-legacy {legacy.chi2_profiled:.1f})" "\n"
        f"{med.n_points} bins",
    )
    return fig
