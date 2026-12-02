"""Consolidated post-processing summary for one finished run directory.

Produces every numerical diagnostic the legacy MATLAB post-processing
scripts produced *that is in scope per CLAUDE.md*, in a single
multi-page PDF plus per-figure PNGs. Sections that need optional
reference data (HeDFT trajectory, experimental VMI) are gated on the
matching ``*_REF_PATH`` user setting so each run type stays separable
(per CLAUDE.md "Keep these workflows separate.").

The following legacy scripts are consolidated here:

* ``vmi_sim_3d_neutral_propa_HeDFT_mimic.m``    -> neutral energy balance
* ``vmi_sim_3d_ion_propa.m``                   -> ion energy balance + temperature
* ``simulation_image_only_trajectories.m``     -> HeDFT R(t), v(t)
* ``post_process_single_pulse_paper_v3.m``     -> 1D and 2D polar VMI panels
* ``post_process_single_pulse_paper_IplusHe_comparison_cov.m``
                                                 -> covariance-paper overlays
* ``post_process_single_pulse_paper.m``        -> bimodal Gaussian fit
* ``post_process_single_pulse.m``              -> 2D (vx, vy) histogram
* ``post_process_compare_radial_distributions.m`` -> time-resolved radial,
                                                     interatomic distance,
                                                     Boltzmann reference
* ``compare_neutral_dynamics_to_HeDFT.m``      -> neutral cumtrapz r(t)

The legacy ``simulation_image.m`` velocity overlay against the
``vmi_summary`` CSVs was retired 2026-07-14 in favor of the frozen
``data/reference/ihe_ked/`` per-fragment reference (mean-KE table +
per-fragment curves); see
``docs/superpowers/specs/2026-07-14-ihe-ked-run-summary-design.md`` (tag thesis-final).
The curves are drawn as the KED shapes of the LQ thesis figure for n = 0-7
(``common/thesis_panels``: 3-D P(E), peak-normalized). Only the 3-D
representation is shown: the ion distributions are anisotropic, so the 2-D
detector projections do not compare shapes.

Every page is drawn in the thesis style (``common/thesis_style``: Palatino
via ``FIG_RC``, the shared palette and font sizes, the thesis text width);
colour maps are embedded as images in the PDF (``rasterize_meshes``).

Out of scope (deferred per CLAUDE.md): Abel inversion, pump-probe,
effusive / gas-phase comparison, live-debug 3D animations.

Fixed-mass runs only (the legacy collision runs and the calibration drag runs):
every panel reads ``ion.npz``, the end of the MD window, which is the final
state only under ``mass_scenario="fixed"``. A biphasic run is refused
(``postprocess.legacy_diagnostics.scope.require_fixed_mass``); its detected
ensemble is drawn by ``diagnostics/plot_detection_summary.py``.

Edit the ``USER SETTINGS`` block below and run the script (e.g. from
PyCharm)::

    python scripts/post_processing/legacy_diagnostics/plot_run_summary.py
"""

from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
import sys
from types import SimpleNamespace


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
    boltzmann_population,
    compare_distance,
    compare_neutral_to_hedft,
    compare_velocity_magnitude,
    interparticle_distance_histogram,
    ion_energy_totals,
    load_he_abundance_reference,
    load_hedft_trajectory,
    load_ihe_ked_reference,
    neutral_energy_totals,
    radial_distribution_evolution,
)
from i2_helium_md.postprocess.legacy_diagnostics.scope import require_fixed_mass  # noqa: E402
from i2_helium_md.simulation.run_directory import RunDirectory  # noqa: E402
from i2_helium_md.presets import require_run  # noqa: E402

# Shared section builders (rule 1: one implementation per recipe, used by
# this script, plot_detection_summary.py and the thesis figures alike) live in
# scripts/post_processing/common/.

from scripts.post_processing.common.summary_sections import (  # noqa: E402, F401  -- _nan_aware_moving_mean
    # is re-exported through this module's namespace; the test_ihe_ked pin
    # tests read it here.
    LEDGER_COLORS,
    LEDGER_TERMS,
    PDF_RASTER_DPI,
    _SectionSkipped,
    _nan_aware_moving_mean,
    _section_ihe_ked_mean_energy,
    _section_mass_spectrum,
    _section_paper_cov_angular,
    _section_paper_cov_phi_distribution,
    _section_paper_cov_radial,
    _section_paper_cov_radial_distribution,
    _section_paper_cov_traces,
    _section_paper_v2_polar,
    _section_paper_v2_vmi,
    rasterize_meshes,
)
from scripts.post_processing.common.thesis_panels import section_ked_shapes  # noqa: E402
from scripts.post_processing.common.thesis_style import (  # noqa: E402
    CONTRAST_COLOR,
    FIG_RC,
    FONT,
    HEDFT_V1_LINE,
    HEDFT_V2_LINE,
    LIT_COLOR,
    SIM_COLOR,
    TEXTWIDTH_IN,
    style_axis,
)


# =============================================================================
# Plot-tuning constants for the window-only sections (the detector-facing
# recipe constants moved to summary_sections.py with their builders)
# =============================================================================
PAIR_DIST_NUM_BINS = 100
TIME_HEATMAP_N_SLICES = 60
TIME_HEATMAP_N_R_BINS = 100
# Initial radii spread [Å] at or below which the molecules count as starting
# at one radius (Boltzmann page): far below any sampled spread (Å scale),
# far above floating-point noise of a fixed start (~1e-15 Å).
INITIAL_RADIUS_SPREAD_TOL_A = 1e-9


# =============================================================================
# USER SETTINGS -- edit these and run the script (e.g. from PyCharm)
# =============================================================================
# Path to the run directory holding cfg.json + neutral.npz + ion.npz.
RUN_DIR: Path = PROJECT_ROOT / "data" / "runs" / "legacy_droplet_N20000"

# Optional reference CSVs. Set to ``None`` to skip the matching section.
# Typical experimental-droplet configuration:
HEDFT_REF_PATH: Path | None = None

# Directory holding the frozen I+He_n kinetic-energy reference
# (IHe_KED_reference.csv + IHe_KED_curves_n{0..4}.csv). ``None`` skips
# the ihe_ked mean-energy and curve-overlay sections.
IHE_KED_REFERENCE_DIR: Path | None = (
    PROJECT_ROOT / "data" / "reference" / "ihe_ked"
)

# Experimental I+He_n abundance CSV for the mass-spectrum side-by-side.
# ``None`` keeps the plain simulated mass spectrum.
ABUNDANCE_REF_PATH: Path | None = (
    PROJECT_ROOT / "data" / "reference" / "integrated_i_he_abundance.csv"
)

# Directory holding paper-v2 reference CSVs and images/. Set to ``None`` to
# skip the paper-v2 VMI and polar sections.
PAPER_V2_REFERENCE_DIR: Path | None = (
    PROJECT_ROOT / "data" / "reference" / "paper_v2"
)

# Directory holding paper-cov covariance references. Set to ``None`` to skip
# the covariance-paper radial, phi, and pair-covariance replacement sections.
PAPER_COV_REFERENCE_DIR: Path | None = (
    PROJECT_ROOT / "data" / "reference" / "paper_cov"
)

# Fraction of experimental panel max intensity below which pixels clip to
# background. Raise to suppress more low-level noise; 0 disables. Only
# experimental panels use this; simulated panels are unaffected.
EXPERIMENTAL_NOISE_FLOOR: float = 0.20

# Mass channel used for the paper-v2 simulated curves.
PAPER_V2_MASS_AMU: float = 131.0

# Typical 9 A HeDFT comparison configuration (uncomment and comment out the
# experimental block above to switch):
# RUN_DIR = PROJECT_ROOT / "data" / "runs" / "legacy_9A_N2000"
# HEDFT_REF_PATH = PROJECT_ROOT / "data" / "reference" / "TDDFT" / "9A" / "9A_All_Data.csv"
# IHE_KED_REFERENCE_DIR = None
# ABUNDANCE_REF_PATH = None

# Output directory for the PDF and per-panel PNGs. ``None`` -> <RUN_DIR>/figures.
OUT_DIR: Path | None = None

# Show figures interactively after writing them. False is the right setting
# for PyCharm / headless / smoke-test runs.
SHOW_FIGURES: bool = False


def main() -> int:
    run_dir = Path(RUN_DIR)
    require_run(run_dir / "ion.npz", "gen_legacy_runs.py")
    hedft_ref = Path(HEDFT_REF_PATH) if HEDFT_REF_PATH else None
    ihe_ked_dir = Path(IHE_KED_REFERENCE_DIR) if IHE_KED_REFERENCE_DIR else None
    abundance_ref_path = Path(ABUNDANCE_REF_PATH) if ABUNDANCE_REF_PATH else None
    paper_v2_ref_dir = (
        Path(PAPER_V2_REFERENCE_DIR) if PAPER_V2_REFERENCE_DIR else None
    )
    paper_cov_ref_dir = (
        Path(PAPER_COV_REFERENCE_DIR) if PAPER_COV_REFERENCE_DIR else None
    )
    args = SimpleNamespace(
        run_dir=run_dir,
        hedft_ref=hedft_ref,
        ihe_ked_dir=ihe_ked_dir,
        abundance_ref_path=abundance_ref_path,
        paper_v2_ref_dir=paper_v2_ref_dir,
        paper_cov_ref_dir=paper_cov_ref_dir,
    )

    run = RunDirectory(run_dir)
    ion = run.load_ion()
    require_fixed_mass(ion, script="plot_run_summary")

    out_dir = Path(OUT_DIR) if OUT_DIR else (run.root / "figures")
    out_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = out_dir / "run_summary.pdf"

    cfg = run.load_cfg() if run.has_cfg() else None
    neutral = run.load_neutral() if run.has_neutral() else None

    hedft = load_hedft_trajectory(hedft_ref) if hedft_ref else None
    ked_ref = (
        load_ihe_ked_reference(ihe_ked_dir / "IHe_KED_reference.csv")
        if ihe_ked_dir else None
    )
    abundance = (
        load_he_abundance_reference(abundance_ref_path)
        if abundance_ref_path else None
    )

    print(f"[run_summary] writing {pdf_path}")
    # thesis_style font (Palatino) around figure creation and saving only
    with plt.rc_context(FIG_RC), PdfPages(pdf_path) as pdf:
        for label, builder in _sections(
            args=args, cfg=cfg, ion=ion, neutral=neutral, hedft=hedft,
            ked_ref=ked_ref, abundance=abundance,
        ):
            try:
                fig = builder()
            except _SectionSkipped as skip:
                print(f"[run_summary] skip {label}: {skip}")
                continue
            if fig is None:
                continue
            rasterize_meshes(fig)
            pdf.savefig(fig, dpi=PDF_RASTER_DPI)
            fig.savefig(out_dir / f"{label}.png", dpi=150)
            plt.close(fig)
            print(f"[run_summary] wrote {label}")

    if SHOW_FIGURES:
        plt.show()
    return 0


def _sections(*, args, cfg, ion, neutral, hedft, ked_ref, abundance):
    """The document roster, in order: (label, builder) pairs. Sections whose
    input is missing (no neutral checkpoint, no HeDFT reference, no cfg.json)
    are left out; a builder whose reference is ``None`` raises
    ``_SectionSkipped``."""
    sections = [
        ("metadata", lambda: _section_metadata(cfg, ion, neutral, args)),
    ]
    if neutral is not None:
        sections += [
            ("neutral_energy_balance",
             lambda: _section_neutral_energy(neutral)),
        ]
    sections += [
        ("ion_energy_balance",
         lambda: _section_ion_energy(ion)),
        ("ion_temperature_diagnostic",
         lambda: _section_temperature(ion)),
        ("mass_spectrum",
         lambda: _section_mass_spectrum(ion, abundance)),
        ("ihe_ked_mean_energy",
         lambda: _section_ihe_ked_mean_energy(ion, ked_ref)),
        ("ked_shapes_3d",
         lambda: section_ked_shapes(ion, args.ihe_ked_dir, ked_ref,
                                    sim_label=args.run_dir.name)),
        ("paper_v2_vmi_comparison",
         lambda: _section_paper_v2_vmi(
             ion, args.paper_v2_ref_dir, EXPERIMENTAL_NOISE_FLOOR,
             mass_amu=PAPER_V2_MASS_AMU)),
        ("paper_cov_radial_distribution",
         lambda: _section_paper_cov_radial_distribution(
             ion, args.paper_cov_ref_dir, args.paper_v2_ref_dir,
             mass_amu=PAPER_V2_MASS_AMU)),
        ("paper_cov_phi_distribution",
         lambda: _section_paper_cov_phi_distribution(
             ion, args.paper_cov_ref_dir, mass_amu=PAPER_V2_MASS_AMU)),
        ("paper_v2_polar_image_comparison",
         lambda: _section_paper_v2_polar(
             ion, args.paper_v2_ref_dir, EXPERIMENTAL_NOISE_FLOOR,
             mass_amu=PAPER_V2_MASS_AMU)),
        ("radial_evolution_heatmap",
         lambda: _section_radial_evolution(ion)),
        ("interparticle_distance_histogram",
         lambda: _section_pair_distance(ion)),
        ("paper_cov_angular_pair_cov",
         lambda: _section_paper_cov_angular(
             ion, args.paper_cov_ref_dir, mass_amu=PAPER_V2_MASS_AMU)),
        ("paper_cov_radial_pair_cov",
         lambda: _section_paper_cov_radial(
             ion, args.paper_cov_ref_dir, mass_amu=PAPER_V2_MASS_AMU)),
        ("paper_cov_pair_cov_traces",
         lambda: _section_paper_cov_traces(
             ion, args.paper_cov_ref_dir, mass_amu=PAPER_V2_MASS_AMU)),
    ]
    if neutral is not None and hedft is not None:
        sections += [
            ("hedft_neutral_comparison",
             lambda: _section_hedft_neutral(neutral, hedft)),
        ]
    if hedft is not None:
        sections += [
            ("hedft_ion_comparison",
             lambda: _section_hedft_ion(ion, hedft)),
        ]
    if cfg is not None:
        sections += [
            ("boltzmann_overlay_initial",
             lambda: _section_boltzmann(cfg, ion)),
        ]
    return sections


# =============================================================================
# Section builders (window-only; detector-facing builders live in
# summary_sections.py). Thesis style (common/thesis_style) at the text width.
# =============================================================================
def _finish(ax, title: str | None = None, *, legend: bool | str = False) -> None:
    """Shared axis finish: thesis title / tick / label sizes, optional legend
    (``True`` = best location, or a matplotlib location string)."""
    if title:
        ax.set_title(title, fontsize=FONT["title_fontsize"])
    if legend:
        ax.legend(frameon=False, fontsize=FONT["legend_fontsize"],
                  loc="best" if legend is True else legend)
    style_axis(ax)


def _section_metadata(cfg, ion, neutral, args) -> plt.Figure:
    # Fixed placement, no layout engine: the text block is the whole page.
    fig = plt.figure(figsize=(TEXTWIDTH_IN, 5.0))
    fig.text(0.5, 0.97, f"Run summary — {args.run_dir.name}",
             ha="center", va="top", fontsize=FONT["title_fontsize"])

    lines: list[str] = [f"run_dir = {_shown_path(args.run_dir)}"]
    if cfg is not None:
        cfg_dict = asdict(cfg)
        for key in (
            "num_molecules", "T_particles_K", "T_source_K", "dt_ps",
            "potential_steepness", "potential_steepness_molecule",
            "binding_energy_I_atom_K", "binding_energy_molecule_K",
            "binding_energy_I_ion_eV",
        ):
            if key in cfg_dict:
                lines.append(f"  {key} = {cfg_dict[key]}")
    else:
        lines.append("  no cfg.json found")
    if neutral is not None:
        lines.append(
            f"neutral: N={neutral.num_molecules}, "
            f"t=[{neutral.time_ps[0]:.3f},{neutral.time_ps[-1]:.3f}] ps "
            f"({neutral.time_ps.size} steps)"
        )
    lines.append(
        f"ion:     N={ion.num_molecules}, "
        f"t=[{ion.time_ps[0]:.3f},{ion.time_ps[-1]:.3f}] ps "
        f"({ion.time_ps.size} steps)"
    )
    refs = []
    if args.hedft_ref:
        refs.append(f"HeDFT: {_shown_path(args.hedft_ref)}")
    if args.ihe_ked_dir:
        refs.append(f"IHe KED (mean-KE + curves): {_shown_path(args.ihe_ked_dir)}")
    if args.abundance_ref_path:
        refs.append(f"I+He_n abundance: {_shown_path(args.abundance_ref_path)}")
    if args.paper_v2_ref_dir:
        refs.append(f"paper-v2 ref dir: {_shown_path(args.paper_v2_ref_dir)}")
    if args.paper_cov_ref_dir:
        refs.append(f"paper-cov ref dir: {_shown_path(args.paper_cov_ref_dir)}")
    if refs:
        lines.append("references:")
        lines.extend(f"  {r}" for r in refs)

    fig.text(0.04, 0.90, "\n".join(lines), family="monospace",
             fontsize=FONT["annot_fontsize"] - 1.0, verticalalignment="top")
    return fig


def _shown_path(path) -> str:
    """``path`` relative to the repository when inside it (fits the page)."""
    try:
        return Path(path).resolve().relative_to(PROJECT_ROOT).as_posix()
    except ValueError:
        return str(path)


def _section_neutral_energy(neutral) -> plt.Figure:
    totals = neutral_energy_totals(neutral)
    fig, ax = plt.subplots(figsize=(TEXTWIDTH_IN, 3.4), constrained_layout=True)
    for (name, label), color in zip(LEDGER_TERMS[:3], LEDGER_COLORS):
        ax.plot(totals.time_ps, getattr(totals, f"{name}_eV"), color=color,
                label=label)
    ax.plot(totals.time_ps, totals.E_system_eV, "k", label=r"$E_{system}$")
    ax.set(xlabel=r"Time $t$ / ps", ylabel="Energy / eV")
    _finish(ax, "Neutral energy balance", legend=True)
    return fig


def _section_ion_energy(ion) -> plt.Figure:
    totals = ion_energy_totals(ion)
    fig, ax = plt.subplots(figsize=(TEXTWIDTH_IN, 3.4), constrained_layout=True)
    for (name, label), color in zip(LEDGER_TERMS, LEDGER_COLORS):
        values = getattr(totals, f"{name}_eV")
        if values is not None:              # E_mass_transfer / E_int may be absent
            ax.plot(totals.time_ps, values, color=color, label=label)
    ax.plot(totals.time_ps, totals.E_system_eV, "k", label=r"$E_{system}$")
    ax.set(xlabel=r"Time $t$ / ps", ylabel="Energy / eV per molecule")
    _finish(ax, "Ion energy balance (per molecule)", legend=True)
    return fig


def _section_temperature(ion) -> plt.Figure:
    td = ion.temperature_diagnostic
    valid = np.isfinite(td[:, 0])
    if valid.sum() == 0:
        raise _SectionSkipped("no collision rows in temperature_diagnostic")
    t = ion.time_ps[valid]
    td = td[valid]
    fig, ax_left = plt.subplots(figsize=(TEXTWIDTH_IN, 3.4), constrained_layout=True)
    ax_right = ax_left.twinx()
    ax_left.plot(t, td[:, 0], color=SIM_COLOR, label=r"Actual $\langle T'/T\rangle$")
    ax_left.plot(t, td[:, 1], "--", color=CONTRAST_COLOR,
                 label=r"$\langle T'/T\rangle$ from mass ratio")
    ax_right.plot(t, td[:, 2] * 180.0 / np.pi, color=LIT_COLOR,
                  label=r"$\langle\theta\rangle$")
    ax_left.set(xlabel=r"Time $t$ / ps", ylabel=r"$\langle T'/T\rangle$")
    ax_right.set_ylabel(r"$\theta_\mathrm{lab}$ / deg")
    h1, l1 = ax_left.get_legend_handles_labels()
    h2, l2 = ax_right.get_legend_handles_labels()
    ax_left.legend(h1 + h2, l1 + l2, loc="center left",
                   bbox_to_anchor=(0.0, 0.5), frameon=False,
                   fontsize=FONT["legend_fontsize"])
    _finish(ax_left, "Ion temperature diagnostic")
    style_axis(ax_right)
    return fig


def _section_radial_evolution(ion) -> plt.Figure:
    ev = radial_distribution_evolution(
        ion,
        n_time_slices=TIME_HEATMAP_N_SLICES,
        n_r_bins=TIME_HEATMAP_N_R_BINS,
    )
    t_c = ev.time_centers_ps
    if t_c.size >= 2:
        t_edges = np.concatenate((
            [t_c[0] - 0.5 * (t_c[1] - t_c[0])],
            0.5 * (t_c[:-1] + t_c[1:]),
            [t_c[-1] + 0.5 * (t_c[-1] - t_c[-2])],
        ))
    else:
        t_edges = np.array([t_c[0] - 0.5, t_c[0] + 0.5])
    fig, ax = plt.subplots(figsize=(TEXTWIDTH_IN, 3.8), constrained_layout=True)
    pcm = ax.pcolormesh(
        t_edges, ev.r_edges_A, ev.counts.T,
        shading="flat", cmap="viridis",
    )
    ax.set(xlabel=r"Time $t$ / ps", ylabel=r"Radius $|r|$ / Å")
    _finish(ax, r"Radial distribution evolution $|r|(t)$")
    cbar = fig.colorbar(pcm, ax=ax, label="Count")
    style_axis(cbar.ax)
    return fig


def _section_pair_distance(ion) -> plt.Figure:
    h = interparticle_distance_histogram(ion, num_bins=PAIR_DIST_NUM_BINS)
    fig, ax = plt.subplots(figsize=(TEXTWIDTH_IN, 3.2), constrained_layout=True)
    ax.plot(h.bin_centers_A, h.counts, color=SIM_COLOR)
    ax.set(xlabel=r"Separation $|r_a - r_b|$ / Å", ylabel="Count")
    _finish(ax, "Final per-molecule I–I separation")
    return fig


def _section_hedft_neutral(neutral, hedft) -> plt.Figure:
    cmp1 = compare_neutral_to_hedft(neutral, hedft, atom="I1")
    cmp2 = compare_neutral_to_hedft(neutral, hedft, atom="I2")
    fig, axes = plt.subplots(1, 2, figsize=(TEXTWIDTH_IN, 3.4),
                             constrained_layout=True)
    ax_v, ax_z = axes
    ax_v.plot(cmp1.t_overlap_ps, cmp1.v_md_z_Aps, color=SIM_COLOR, label="MD I1")
    ax_v.plot(cmp1.t_overlap_ps, cmp1.v_hedft_z_Aps, label="HeDFT I1", **HEDFT_V1_LINE)
    ax_v.plot(cmp2.t_overlap_ps, cmp2.v_md_z_Aps, color=CONTRAST_COLOR, label="MD I2")
    ax_v.plot(cmp2.t_overlap_ps, cmp2.v_hedft_z_Aps, label="HeDFT I2", **HEDFT_V2_LINE)
    ax_v.set(xlabel=r"Time $t$ / ps", ylabel=r"Velocity $v_z$ / Å ps$^{-1}$")
    _finish(ax_v, f"Neutral $v_z(t)$, RMSE(I1) = {cmp1.rmse_velocity_Aps:.3f} Å/ps",
            legend=True)

    ax_z.plot(cmp1.t_overlap_ps, cmp1.z_md_A, color=SIM_COLOR, label="MD I1")
    ax_z.plot(cmp1.t_overlap_ps, cmp1.z_hedft_A, label="HeDFT I1", **HEDFT_V1_LINE)
    ax_z.plot(cmp2.t_overlap_ps, cmp2.z_md_A, color=CONTRAST_COLOR, label="MD I2")
    ax_z.plot(cmp2.t_overlap_ps, cmp2.z_hedft_A, label="HeDFT I2", **HEDFT_V2_LINE)
    ax_z.set(xlabel=r"Time $t$ / ps", ylabel=r"Position $z$ / Å")
    _finish(ax_z, f"$z(t)$ from cumtrapz($v_z$), RMSE(I1) = {cmp1.rmse_position_A:.3f} Å",
            legend=True)
    return fig


def _section_hedft_ion(ion, hedft) -> plt.Figure:
    dist = compare_distance(ion, hedft)
    v1 = compare_velocity_magnitude(ion, hedft, atom="I1")
    v2 = compare_velocity_magnitude(ion, hedft, atom="I2")
    fig, axes = plt.subplots(1, 2, figsize=(TEXTWIDTH_IN, 3.4),
                             constrained_layout=True)
    ax_d, ax_v = axes
    ax_d.plot(dist.t_overlap_ps, dist.md_on_hedft_grid, color=SIM_COLOR, label="MD")
    ax_d.plot(dist.t_overlap_ps, dist.hedft_on_overlap, label="HeDFT", **HEDFT_V1_LINE)
    ax_d.set(xlabel=r"Time $t$ / ps", ylabel=r"Distance $R$ / Å")
    _finish(ax_d, f"I–I distance, RMSE = {dist.rmse:.3f} Å", legend=True)

    ax_v.plot(v1.t_overlap_ps, v1.md_on_hedft_grid, color=SIM_COLOR, label=r"MD $|v_{I1}|$")
    ax_v.plot(v1.t_overlap_ps, v1.hedft_on_overlap, label=r"HeDFT $|v_{I1}|$",
              **HEDFT_V1_LINE)
    ax_v.plot(v2.t_overlap_ps, v2.md_on_hedft_grid, color=CONTRAST_COLOR,
              label=r"MD $|v_{I2}|$")
    ax_v.plot(v2.t_overlap_ps, v2.hedft_on_overlap, label=r"HeDFT $|v_{I2}|$",
              **HEDFT_V2_LINE)
    ax_v.set(xlabel=r"Time $t$ / ps", ylabel=r"Speed $|v|$ / Å ps$^{-1}$")
    _finish(ax_v, f"$|v|(t)$, RMSE I1 = {v1.rmse:.3f}, I2 = {v2.rmse:.3f} Å/ps",
            legend=True)
    return fig


def _section_boltzmann(cfg, ion) -> plt.Figure:
    if not hasattr(ion, "droplet_radii_angstrom"):
        raise _SectionSkipped("ion checkpoint has no droplet_radii_angstrom")
    radii = np.asarray(ion.droplet_radii_angstrom)
    if radii.size == 0:
        raise _SectionSkipped("droplet_radii_angstrom is empty")
    droplet_radius = float(np.median(radii))

    from i2_helium_md.physics.constants import EV, K_B
    binding_energy_eV = cfg.binding_energy_molecule_K * K_B / EV
    curve = boltzmann_population(
        droplet_radius_A=droplet_radius,
        temperature_K=cfg.T_particles_K,
        steepness_A=cfg.potential_steepness_molecule,
        binding_energy_eV=binding_energy_eV,
    )

    n = ion.num_molecules
    r_init = np.sqrt(
        ion.positions_x[:n, 0] ** 2
        + ion.positions_y[:n, 0] ** 2
        + ion.positions_z[:n, 0] ** 2
    )
    fig, ax = plt.subplots(figsize=(TEXTWIDTH_IN, 3.4), constrained_layout=True)
    if r_init.size > 0 and np.ptp(r_init) <= INITIAL_RADIUS_SPREAD_TOL_A:
        # A fixed initial state (the HeDFT comparison runs): every molecule
        # starts at one radius, a range 40 histogram bins cannot split.
        ax.axvline(float(np.mean(r_init)), color=SIM_COLOR, linewidth=1.4,
                   label=rf"Initial $|r|$ = {np.mean(r_init):.2f} Å "
                         f"(all {r_init.size} molecules)")
    elif r_init.size > 0:
        ax.hist(r_init, bins=40, density=True, alpha=0.4, color=SIM_COLOR,
                label=r"Initial $|r|$ histogram")
    ax.plot(curve.r_grid_A, curve.density, color="black",
            label=f"Boltzmann $T$ = {cfg.T_particles_K:.2f} K, "
                  f"$R$ = {droplet_radius:.1f} Å")
    ax.set(xlabel=r"Radius $|r|$ / Å", ylabel=r"Density / Å$^{-1}$")
    _finish(ax, "Initial population vs Boltzmann reference", legend=True)
    return fig


if __name__ == "__main__":
    raise SystemExit(main())
