"""Tier-0 TDDFT drag comparison for one finished drag run.

Implements the §6.4 Tier-0 validation step specified in
``TIER0_COMPARISON_spec.md``: score a deterministic, fixed-``m_eff``,
``linear_cubic`` drag run against the TDDFT distance + velocity-magnitude
reference traces **inside the extraction window only**, and report the numbers
that set (or check) the Tier-0 acceptance thresholds.

What this script does
---------------------
1. Loads a finished drag run (``RunDirectory``) and the matching HeDFT
   reference CSV (``9A_All_Data.csv`` / ``18A_All_Data.csv``).
2. Takes the scored window ``[t_start, t_end]`` from
   ``scripts.tier0_common.TIER0_WINDOWS_PS`` (per droplet case) and ``m_eff``
   from the run's ``cfg.json``.
3. Asserts MD<->HeDFT time-origin alignment (spec §3.2) as a hard safeguard.
4. Scores, **in-window only** (spec §4):
     * distance RMSE (angstrom),
     * mean(I1, I2) velocity-magnitude RMSE (angstrom/ps).
   and reports, as diagnostics (not gates): ``mean_ratio`` and the I1-I2
   velocity split (symmetry sanity, spec §4).
5. Plots the **full** trajectory (plotted-but-not-scored, spec §3 D2) with the
   scored window shaded.
6. Optionally exports the ensemble-mean trajectories
   ``{time_ps, mean_distance_A, mean_speed_I1_Aps, mean_speed_I2_Aps}`` to a
   small CSV. These four series fully reproduce every scored + diagnostic
   number, since the comparisons reduce to means over molecules.

Interpretation guard (spec §2): a mid-window-good / ends-poorer residual is the
*expected signature of the constant-m_eff approximation*, NOT a ``linear_cubic``
failure. Do not promote ``linear_quadratic`` on end-of-window divergence alone;
a real form problem shows as mid-window shape mismatch.

How to use
----------
Edit USER SETTINGS, then::

    python scripts/post_processing/tier0_drag_comparison.py
"""

from __future__ import annotations

from pathlib import Path
import sys
import matplotlib.pyplot as plt
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]


# =============================================================================
# USER SETTINGS
# =============================================================================
CASE = "18A"      # droplet geometry: "9A" or "18A"

# Run to score: a thesis run of scripts/gen_tier0_runs.py (tier0_18A_B2_stuck,
# tier0_18A_B2, tier0_9A_B2, tier0_9A_B3, tier0_9A_h405; its case must be CASE),
# or None for a custom run, named by CASE / VARIANT / N / RUN_TAG below.
RUN_NAME: str | None = "tier0_18A_B2"

# Custom run only. Drag law: "LQ", "LQ_eff" or "CC"; must match the LAW (and
# CASE / N / RUN_TAG) the run was generated with by scripts/gen_tier0_runs.py.
VARIANT = "LQ"
N = 50
RUN_TAG = "B2m21"  # set to the same marker used in gen_tier0_runs.py for a tuned run

# Show the figure window. Off for headless / batch use.
SHOW_FIGURE = True
scale_figure = 0.75
# Maximum time to display on x-axis (ps). Set to None for auto-scaling.
T_MAX = 20  # e.g., set to 15 or 20 to zoom in
# Also build the per-atom kinetic-energy diagnostic figure (mean KE of I1, I2
# vs time, with the droplet binding-depth line). Same gating pattern as the
# positions figure; rendered by the shared plt.show() in the SHOW_FIGURE block.
ENERGY_FIGURE = False

FORCE_FIGURE = True

plasma_colors = plt.cm.get_cmap('plasma', 256)
colors = [plasma_colors(i) for i in np.linspace(0, 1,10)]

# =============================================================================
# IMPORT SETUP
# =============================================================================
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from i2_helium_md.presets import tddft_reference_path  # noqa: E402
from scripts.post_processing.thesis_style import (  # noqa: E402
    FONT,
    HEDFT_V1_LINE,
    HEDFT_V2_LINE,
    TEXTWIDTH_IN,
    panel_letter,
    style_axis,
)
from scripts.tier0_common import TIER0_WINDOWS_PS, run_dir_name  # noqa: E402


def run_dir(run_name: str | None, case: str, variant: str, n: int, run_tag: str) -> Path:
    """Directory of the run to score, under ``data/runs``.

    ``run_name`` names a thesis run of ``gen_tier0_runs.py``; ``None`` names the
    custom run of ``case`` / ``variant`` / ``n`` / ``run_tag``.

    Raises
    ------
    ValueError
        ``run_name`` is a run of another droplet case than ``case``.
    """
    if run_name is None:
        return PROJECT_ROOT / "data" / "runs" / run_dir_name(case, variant, n, run_tag)
    if f"_{case}_" not in f"{run_name}_":
        raise ValueError(f"{run_name} is not a {case} run; set CASE to its case")
    return PROJECT_ROOT / "data" / "runs" / run_name


# The finished drag run to score (produced by scripts/gen_tier0_runs.py).
RUN_DIR = run_dir(RUN_NAME, CASE, VARIANT, N, RUN_TAG)

# HeDFT reference trace for the same case.
HEDFT_PATH = tddft_reference_path(CASE)

# Optional: write the ensemble-mean series to this path (free-to-churn
# diagnostic). None skips the export.
EXPORT_MEAN_SERIES_PATH = None

def smoothed_reference_path(case: str) -> Path:
    """The CEEMDAN + SG smoothed speed trace of ``case`` (``cleaned_data_long.csv``)."""
    return tddft_reference_path(case, "cleaned_data_long.csv")


import numpy as np  # noqa: E402


from i2_helium_md.physics.drag import drag_force  # noqa: E402
from i2_helium_md.physics.interactions import partner_interaction_ion  # noqa: E402
from i2_helium_md.physics.leapfrog import _droplet_acceleration  # noqa: E402
from i2_helium_md.simulation.ion import  drag_gate_steepness  # noqa: E402
from i2_helium_md.physics.constants import U

from i2_helium_md.postprocess import (  # noqa: E402
    HedftTrajectory,
    SmoothedSpeedReference,
    load_hedft_trajectory,
    load_smoothed_speed_reference,
)
from i2_helium_md.postprocess.compare_trajectories import (  # noqa: E402
    compare_distance,
    compare_speed_to_reference,
    compare_velocity_magnitude,
)
from i2_helium_md.config import SimConfig  # noqa: E402
from i2_helium_md.simulation.checkpoint import IonCheckpoint  # noqa: E402
from i2_helium_md.simulation.ion_propagation_step import _E_kin_eV  # noqa: E402
from i2_helium_md.simulation.run_directory import RunDirectory  # noqa: E402
from i2_helium_md.simulation.thesis_runs import require_run  # noqa: E402
from scripts.tier0_runs import finished_tier0_run  # noqa: E402


# The calibration figures sit side by side in the thesis: half the text width,
# so the thesis_style font sizes are the printed sizes.
CAL_FIGSIZE_IN: tuple[float, float] = (TEXTWIDTH_IN / 2, 3.9)
CAL_ALONE_FIGSIZE_IN: tuple[float, float] = (TEXTWIDTH_IN, 3.2)  # a figure not in a pair
CAL_LW: float = 1.4
CAL_XLABEL: str = r"Time $t$ / ps"
CAL_Y_MARGINS: tuple[float, float] = (0.06, 0.22)  # of the y span; top: the panel letter
CAL_ZERO_PAD: float = 0.02  # below 0, of the axis top: a line touching 0 stays whole


def _finish_calibration_axis(ax, title: str, ylabel: str, letter: str, *,
                             from_zero: bool = False) -> None:
    """Title, label, thesis style, panel letter and y limits of one calibration panel.

    The y limits fit the lines inside the current x limits, so set those first.
    ``from_zero`` is for quantities that cannot be negative: the axis ends just
    below 0 (``CAL_ZERO_PAD``), so a line that touches 0 is not clipped.
    """
    ax.set_title(title, fontsize=FONT["title_fontsize"])
    ax.set_ylabel(ylabel)
    style_axis(ax)
    panel_letter(ax, letter)

    # Fit y to the lines inside the x limits, not to the whole run.
    x_min, x_max = ax.get_xlim()
    visible = [np.asarray(line.get_ydata(), dtype=float)[
                   (np.asarray(line.get_xdata(), dtype=float) >= x_min)
                   & (np.asarray(line.get_xdata(), dtype=float) <= x_max)]
               for line in ax.get_lines()]
    y_min = min(float(np.min(y)) for y in visible if y.size)
    y_max = max(float(np.max(y)) for y in visible if y.size)
    span = y_max - y_min
    top = y_max + CAL_Y_MARGINS[1] * span
    bottom = -CAL_ZERO_PAD * top if from_zero else y_min - CAL_Y_MARGINS[0] * span
    ax.set_ylim(bottom, top)


def _calibration_legend(fig, axes, *, right: bool = False) -> None:
    """One legend above the panels, or beside them with ``right``; each label once."""
    entries: dict[str, object] = {}
    for ax in axes:
        for handle, label in zip(*ax.get_legend_handles_labels()):
            entries.setdefault(label, handle)
    loc, ncols = ("outside center right", 1) if right else ("outside upper center", 2)
    fig.legend(entries.values(), entries.keys(), loc=loc, ncols=ncols,
               frameon=False, fontsize=FONT["legend_fontsize"])


# Tolerance for the MD<->HeDFT time-origin alignment safeguard (spec §3.2).
_ORIGIN_TOL_PS = 1e-6


def drag_bundle_label(cfg: SimConfig) -> str:
    """One-line description of the drag law a run was simulated with.

    Read from the run's own ``cfg.json`` (not the USER SETTINGS), e.g.
    ``"linear_cubic: a=0, b=2.229 | E_bind 0.1214 eV"`` -- the drag form, its
    coefficients and the binding energy, for figure titles (thesis format,
    2026-10: no bundle name, no gate).
    """
    coeffs = cfg.drag_coefficients
    terms = ", ".join(f"{k}={v:.4g}" for k, v in coeffs.coefficients.items())
    return f"{coeffs.form}: {terms} | E_bind {cfg.binding_energy_I_ion_eV:.4g} eV"


def assert_time_origin_aligned(
    ion: IonCheckpoint,
    hedft: HedftTrajectory,
    window: tuple[float, float],
    *,
    tol_ps: float = _ORIGIN_TOL_PS,
) -> None:
    """Hard precondition: MD ion-stage t=0 coincides with HeDFT t=0 (spec §3.2).

    A half-ps offset would silently score the wrong segment. The ion stage
    starts at charge-switch (t=0) and the HeDFT trace starts at ionization
    (t=0); both axes are in ps. Also checks the scored window lies inside both
    series so the windowed overlap is not silently clipped.
    """
    t0_md = float(ion.time_ps[0])
    t0_ref = float(hedft.time_ps[0])
    if abs(t0_md - t0_ref) > tol_ps:
        raise ValueError(
            "MD<->HeDFT time origins are not aligned: "
            f"ion.time_ps[0]={t0_md} ps, hedft.time_ps[0]={t0_ref} ps "
            f"(tol={tol_ps} ps). Resolve the offset before scoring (spec §3.2)."
        )

    t_start, t_end = window
    md_lo, md_hi = float(ion.time_ps[0]), float(ion.time_ps[-1])
    ref_lo, ref_hi = float(hedft.time_ps[0]), float(hedft.time_ps[-1])
    lo = max(md_lo, ref_lo)
    hi = min(md_hi, ref_hi)
    if t_start < lo - tol_ps or t_end > hi + tol_ps:
        raise ValueError(
            f"scored window [{t_start}, {t_end}] ps is not contained in the "
            f"MD<->HeDFT overlap [{lo}, {hi}] ps; the windowed RMSE would be "
            "silently clipped (spec §3.2)."
        )


def ensemble_mean_series(
    ion: IonCheckpoint,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(time_ps, mean_distance_A, mean_speed_I1, mean_speed_I2)``.

    These are exactly the molecule-means the comparisons reduce to, so they are
    a lossless reference for every Tier-0 scored + diagnostic quantity.
    """
    n = ion.num_molecules
    dx = ion.positions_x[:n] - ion.positions_x[n:]
    dy = ion.positions_y[:n] - ion.positions_y[n:]
    dz = ion.positions_z[:n] - ion.positions_z[n:]
    mean_distance = np.mean(np.sqrt(dx * dx + dy * dy + dz * dz), axis=0)

    speed = np.sqrt(
        ion.velocities_x**2 + ion.velocities_y**2 + ion.velocities_z**2
    )
    mean_speed_i1 = np.mean(speed[:n], axis=0)
    mean_speed_i2 = np.mean(speed[n:], axis=0)
    return (
        np.asarray(ion.time_ps, dtype=float),
        mean_distance,
        mean_speed_i1,
        mean_speed_i2,
    )


def export_mean_series(
    path: Path,
    ion: IonCheckpoint,
    *,
    provenance: str,
) -> None:
    """Write the four ensemble-mean series to a small, inspectable CSV."""
    t, dist, v1, v2 = ensemble_mean_series(ion)
    path.parent.mkdir(parents=True, exist_ok=True)
    header = (
        f"{provenance}\n"
        "time_ps,mean_distance_A,mean_speed_I1_Aps,mean_speed_I2_Aps"
    )
    np.savetxt(
        path,
        np.column_stack([t, dist, v1, v2]),
        delimiter=",",
        header=header,
        comments="# ",
    )
    print(f"Wrote mean-series reference ({t.size} rows) -> {path}")


def score(
    ion: IonCheckpoint,
    hedft: HedftTrajectory,
    window: tuple[float, float],
    smoothed: SmoothedSpeedReference,
) -> dict:
    """Compute the Tier-0 scored numbers + diagnostics for one run.

    The **GATE** is the in-window |v2| RMSE against the *same-smoothed* reference
    (``cleaned_data_long.csv``, column ``cleaned_SG``) -- the very quantity the
    Method-B trajectory-matching extraction minimised, so the comparison scores
    what the coefficients were fit to (METHOD_B_trajectory_matching_extraction.md
    §6). The raw-HeDFT distance + I1/I2 velocity-magnitude RMSEs are retained as
    reported-not-gated diagnostics (there is no smoothed distance or smoothed I1
    reference; the smoothed metric is intrinsically I2-velocity-only).
    """
    # GATE: same-smoothed |v2| RMSE (Method-B objective).
    v2_smoothed = compare_speed_to_reference(
        ion,
        atom="I2",
        t_ref_ps=smoothed.time_ps,
        ref_speed_Aps=smoothed.speed_Aps,
        window=window,
    )

    # Diagnostics: raw-HeDFT distance + per-atom velocity magnitude.
    dist = compare_distance(ion, hedft, window=window)
    v1 = compare_velocity_magnitude(ion, hedft, atom="I1", window=window)
    v2 = compare_velocity_magnitude(ion, hedft, atom="I2", window=window)

    mean_velocity_rmse = 0.5 * (v1.rmse + v2.rmse)
    velocity_split = abs(v1.rmse - v2.rmse)
    return {
        "window": window,
        "n_scored": dist.num_overlap_points,
        "v_I2_smoothed_rmse_Aps": v2_smoothed.rmse,
        "v_I2_smoothed_mean_ratio": v2_smoothed.mean_ratio,
        "n_scored_smoothed": v2_smoothed.num_overlap_points,
        "distance_rmse_A": dist.rmse,
        "distance_mean_ratio": dist.mean_ratio,
        "v_I1_rmse_Aps": v1.rmse,
        "v_I2_rmse_Aps": v2.rmse,
        "v_mean_rmse_Aps": mean_velocity_rmse,
        "v_split_Aps": velocity_split,
        "v_I1_mean_ratio": v1.mean_ratio,
        "v_I2_mean_ratio": v2.mean_ratio,
    }


def print_summary(metrics: dict, *, label: str) -> None:
    t_start, t_end = metrics["window"]
    print()
    print(f"===== Tier-0 comparison: {label} =====")
    print(f"  scored window      : [{t_start:.3f}, {t_end:.3f}] ps "
          f"({metrics['n_scored']} HeDFT samples)")
    print(f"  GATE |v2| RMSE     : {metrics['v_I2_smoothed_rmse_Aps']:.4f} A/ps "
          f"(same-smoothed cleaned_data_long.csv, Method-B objective; "
          f"{metrics['n_scored_smoothed']} samples)")
    print("  -- diagnostics (reported, not gated) --")
    print(f"  |v2| smoothed ratio: {metrics['v_I2_smoothed_mean_ratio']:.4f}")
    print(f"  raw distance RMSE  : {metrics['distance_rmse_A']:.4f} A")
    print(f"  raw mean |v| RMSE  : {metrics['v_mean_rmse_Aps']:.4f} A/ps "
          f"(= mean of I1={metrics['v_I1_rmse_Aps']:.4f}, "
          f"I2={metrics['v_I2_rmse_Aps']:.4f})")
    print(f"  distance mean_ratio: {metrics['distance_mean_ratio']:.4f}")
    print(f"  I1-I2 vel split    : {metrics['v_split_Aps']:.4f} A/ps")
    print(f"  vel mean_ratio I1/I2: {metrics['v_I1_mean_ratio']:.4f} / "
          f"{metrics['v_I2_mean_ratio']:.4f}")
    print("=" * (28 + len(label)))


def build_figure(
    ion: IonCheckpoint,
    hedft: HedftTrajectory,
    window: tuple[float, float],
    positions_figure: bool,
    droplet_radius = None,
    bundle_label: str | None = None,
    *,
    case: str = CASE,
    t_max: float | None = T_MAX,
    letters: tuple[str, str] = ("a", "b"),
):
    """Create two figures:

    - top figure: mean z positions (ax_t)
    - bottom figure: distance + velocity panels (ax_d, ax_v) with the
      scored window shaded.

    ``case`` is the droplet geometry ("9A" or "18A"), ``t_max`` the x-axis limit
    [ps] (None: auto), ``letters`` the panel letters of the bottom figure.
    Returns the bottom figure, or the tuple (fig_bottom, fig_top) with
    ``positions_figure``.
    """
    global fig_top
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    t_md, dist_md, v1_md, v2_md = ensemble_mean_series(ion)
    t_start, t_end = window

    n = ion.num_molecules
    x1 = ion.positions_x[:n]
    y1 = ion.positions_y[:n]
    z1 = ion.positions_z[:n]

    x2 = ion.positions_x[n:]
    y2 = ion.positions_y[n:]
    z2 = ion.positions_z[n:]
    r1_mean = np.mean(np.sqrt(x1*x1 + y1*y1 + z1*z1), axis=0)
    r2_mean = np.mean(np.sqrt(x2*x2 + y2*y2 + z2*z2), axis=0)

    # Smoothed reference trace of this case.
    structured_SG = np.genfromtxt(smoothed_reference_path(case), delimiter=",",
                                  names=True, dtype=float)
    time_SG = np.atleast_1d(np.asarray(structured_SG["time"], dtype=float))
    velocity_SG = np.atleast_1d(np.asarray(structured_SG["cleaned_SG"], dtype=float))

    if positions_figure:
        # Top figure: mean x, y, z positions for both atoms (3 stacked subplots)
        fig_top, axes_top = plt.subplots(
            3, 1, figsize=(8.0, 6.0), sharex=True, constrained_layout=True
        )
        ax_x, ax_y, ax_z = axes_top

        ax_x.plot(t_md, np.mean(x1, axis=0), color="tab:red", lw=1.5, label="$x_1$ mean")
        ax_x.plot(t_md, np.mean(x2, axis=0), color="tab:green", lw=1.5, label="$x_2$ mean")
        ax_x.set_ylabel(r"x / $\mathrm{\AA}$")
        ax_x.legend(frameon=False)

        ax_y.plot(t_md, np.mean(y1, axis=0), color="tab:red", lw=1.5, label="$y_1$ mean")
        ax_y.plot(t_md, np.mean(y2, axis=0), color="tab:green", lw=1.5, label="$y_2$ mean")
        ax_y.set_ylabel(r"y / $\mathrm{\AA}$")
        ax_y.legend(frameon=False)

        ax_z.plot(t_md, np.mean(z1, axis=0), color="tab:red", lw=1.5, label="$z_1$ mean")
        ax_z.plot(t_md, np.mean(z2, axis=0), color="tab:green", lw=1.5, label="$z_2$ mean")
        ax_z.set_ylabel(r"z / $\mathrm{\AA}$")
        ax_z.legend(frameon=False)

    # Bottom figure: distance and velocity panels (share x-axis)

    fig_bottom, (ax_d, ax_v) = plt.subplots(2, 1, figsize=CAL_FIGSIZE_IN, sharex=True, constrained_layout=True)

    hedft_label = r"HeDFT $R$, $|v_1|$"          # one line style in both panels
    ax_d.plot(t_md, dist_md, color=colors[1], lw=CAL_LW, label=r"MD mean $R$")
    ax_d.plot(hedft.time_ps, hedft.distance_A, **HEDFT_V1_LINE, label=hedft_label)

    if droplet_radius is not None:
        x_max = hedft.time_ps[-1] if t_max is None else t_max
        ax_d.hlines(2*droplet_radius, xmin=hedft.time_ps[0], xmax=x_max,
                    color="tab:gray", lw=1.0, ls="--",
                    label=f"Droplet diameter {2*droplet_radius:.0f} Å")

    ax_v.plot(t_md, v1_md, color=colors[7], lw=CAL_LW, label=r"MD mean $|v_1|$")
    ax_v.plot(t_md, v2_md, color=colors[6], ls="--", lw=CAL_LW, label=r"MD mean $|v_2|$")
    if case == "18A":
        ax_v.plot(time_SG, velocity_SG, color=colors[4], lw=1.2, label=r"Smoothed $|v_1|$")
        ax_d.axvspan(t_start, t_end, color="tab:green", alpha=0.12, zorder=0, lw=0,
                     label="Scored window")
        ax_v.axvspan(t_start, t_end, color="tab:green", alpha=0.12, zorder=0, lw=0)
    ax_v.plot(hedft.time_ps, hedft.v1_magnitude_Aps, **HEDFT_V1_LINE, label=hedft_label)
    ax_v.plot(hedft.time_ps, hedft.v2_magnitude_Aps, **HEDFT_V2_LINE, label=r"HeDFT $|v_2|$")

    if case == "9A":
        ax_v.axhline(y=4.236575, color="green", ls="--", label="Exit-speed bound")

    ax_v.set_xlabel(CAL_XLABEL)

    # Apply t_max to both bottom figure axes
    if t_max is not None:
        ax_d.set_xlim(0, t_max)
        ax_v.set_xlim(0, t_max)

    _finish_calibration_axis(
        ax_d, f"Internuclear separation, $R_0 = {hedft.droplet_radius_A:.0f}$ Å",
        r"Separation $R$ / Å", letters[0])
    _finish_calibration_axis(
        ax_v, "Fragment speed", r"Speed $|v|$ / Å ps$^{-1}$", letters[1], from_zero=True)
    ax_v.yaxis.set_major_locator(MultipleLocator(2.0))
    _calibration_legend(fig_bottom, (ax_d, ax_v))

    # title = f"$R_0 = {hedft.droplet_radius_A:.0f}$ Å"
    # # if bundle_label:
    # #     title += f"\n{bundle_label}"
    # fig_bottom.suptitle(title)
    # if positions_figure and bundle_label:
    #     fig_top.suptitle(bundle_label)
    # layout is handled by constrained_layout=True in the subplots calls;
    # calling tight_layout() after constrained_layout can trigger a Matplotlib
    # warning about switching layout engines, so avoid it.
    if positions_figure:
        y = fig_bottom, fig_top
    else:
        y = fig_bottom
    return y


def plot_energy_analysis(
    ion: IonCheckpoint,
    cfg: SimConfig,
    window: tuple[float, float],
    hedft: HedftTrajectory,
):
    """Per-atom mean kinetic energy of both iodine atoms vs time.

    Two ensemble-mean curves -- mean KE over the N atom-1's and over the N
    atom-2's -- with a horizontal line at the droplet binding depth
    (``cfg.binding_energy_I_ion_eV``) and the scored window shaded. KE is the
    translational ``0.5*m*v^2`` via the shared ``_E_kin_eV`` idiom (single
    source; v in A/ps, result in eV), evaluated with the per-atom, per-step
    ``mass_history_kg`` so it stays correct if the mass ever evolves (Tier 1);
    for Tier-0 the mass is the constant ``m_eff``.

    The binding-depth line is the depth of the droplet confining well, not a
    strict escape threshold (the well has finite range and there is also the
    Coulomb term) -- labelled accordingly.

    Returns the Matplotlib figure; the caller shows all open figures.
    """
    import matplotlib.pyplot as plt

    n = ion.num_molecules
    ke = _E_kin_eV(
        ion.mass_history_kg,
        ion.velocities_x,
        ion.velocities_y,
        ion.velocities_z,
    )
    ke_i1 = np.mean(ke[:n], axis=0)
    ke_i2 = np.mean(ke[n:], axis=0)
    t_md = np.asarray(ion.time_ps, dtype=float)
    t_start, t_end = window

    fig, ax = plt.subplots(figsize=(8.0*scale_figure, 4.5*scale_figure), constrained_layout=True)
    ax.plot(t_md, ke_i1, color="tab:blue", lw=1.4, label="MD mean KE $\mathrm{I}_1$")
    ax.plot(t_md, ke_i2, color="tab:cyan", lw=1.4, ls="--", label="MD mean KE $\mathrm{I}_2$")
    ax.axhline(
        cfg.binding_energy_I_ion_eV, color="tab:orange", lw=1.2, ls=":",
        label=f"Droplet binding depth = {cfg.binding_energy_I_ion_eV:.3g} eV",
    )
    ax.axvspan(t_start, t_end, color="tab:green", alpha=0.12,label="Scored window")
    if T_MAX is not None:
        ax.set_xlim(0, T_MAX)
    ax.set_xlabel("t / ps")
    ax.set_ylabel(r"$E_\mathrm{kin}$ / eV")
    ax.legend(frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.suptitle(f"{hedft.droplet_radius_A:.0f} Å: Per-atom kinetic energy") #\n{drag_bundle_label(cfg)}")
    return fig


def _reconstruct_radial_forces(ion, cfg, *, atom_index):
    """Reconstruct the three radial-projected forces for one atom over time.

    The ``IonCheckpoint`` stores no forces, but they are deterministic functions
    of the stored state + ``cfg``, so they are replayed here with the *same*
    physics functions the ion driver uses (CLAUDE.md rule 1 -- no duplicate
    physics). Each force is projected onto the radial unit vector ``r_hat``;
    sign convention: outward ``+``, inward ``-``.

    Returns ``(drag_radial, coulomb_radial, droplet_radial)`` arrays of shape
    ``(num_stored_steps,)`` in amu*A/ps^2, for the requested ``atom_index`` in
    the 2N layout.
    """
    px, py, pz = ion.positions_x, ion.positions_y, ion.positions_z
    vx, vy, vz = ion.velocities_x, ion.velocities_y, ion.velocities_z
    mass_kg = ion.mass_kg  # (2N,)
    mass_amu = mass_kg / U  # (2N,)
    droplet_radii = ion.droplet_radii_angstrom  # (2N,)
    two_N = px.shape[0]
    charge = np.ones(two_N, dtype=float)
    steepness = drag_gate_steepness(cfg)

    n_steps = px.shape[1]
    drag_r = np.empty(n_steps)
    coul_r = np.empty(n_steps)
    drop_r = np.empty(n_steps)

    for j in range(n_steps):
        x, y, z = px[:, j], py[:, j], pz[:, j]
        ux, uy, uz = vx[:, j], vy[:, j], vz[:, j]

        r = np.sqrt(x ** 2 + y ** 2 + z ** 2)
        r_safe = np.where(r > 0, r, 1.0)
        rhx, rhy, rhz = x / r_safe, y / r_safe, z / r_safe

        depth = r - droplet_radii
        speed = np.sqrt(ux ** 2 + uy ** 2 + uz ** 2)
        s_safe = np.where(speed > 0, speed, 1.0)
        vhx, vhy, vhz = ux / s_safe, uy / s_safe, uz / s_safe

        # Drag: native force [amu*A/ps^2], magnitude form, direction -v_hat.
        f_drag = drag_force(speed, depth, cfg.drag_coefficients, steepness)
        fdx, fdy, fdz = -f_drag * vhx, -f_drag * vhy, -f_drag * vhz
        drag_radial = fdx * rhx + fdy * rhy + fdz * rhz

        # Droplet confining: accel [A/ps^2] -> force via * mass_amu.
        adx, ady, adz = _droplet_acceleration(
            x, y, z, mass_kg, droplet_radii, cfg, use_ion_binding=True,
        )
        drop_radial = (adx * rhx + ady * rhy + adz * rhz) * mass_amu

        # Coulomb partner: accel [A/ps^2] -> force via * mass_amu.
        acx, acy, acz, _ = partner_interaction_ion(
            x, y, z, mass_kg, charge, cfg,
        )
        coul_radial = (acx * rhx + acy * rhy + acz * rhz) * mass_amu

        drag_r[j] = drag_radial[atom_index]
        coul_r[j] = coul_radial[atom_index]
        drop_r[j] = drop_radial[atom_index]

    return drag_r, coul_r, drop_r


def surface_crossing_time_ps(ion, *, atom_index: int) -> float | None:
    """Median time [ps] at which the fragment of ``atom_index`` reaches the droplet surface.

    The fragment is the atom block of ``atom_index`` in the 2N layout (first N
    atoms = fragment 1, last N = fragment 2). Each ion's crossing is the first
    stored step with depth ``r - R_drop >= 0`` [Å]; an ion that never crosses
    counts as +inf. Returns None if the median is +inf, i.e. at least half of
    the ions stay inside the droplet (the recaptured "stuck" runs).
    """
    n = int(ion.num_molecules)
    if not 0 <= atom_index < 2 * n:
        raise ValueError(f"atom_index must lie in [0, {2 * n}), got {atom_index}")
    block = slice(0, n) if atom_index < n else slice(n, 2 * n)
    r = np.sqrt(ion.positions_x[block] ** 2 + ion.positions_y[block] ** 2
                + ion.positions_z[block] ** 2)                     # (N, T) [Å]
    outside = r - np.asarray(ion.droplet_radii_angstrom)[block, None] >= 0.0
    time = np.asarray(ion.time_ps, dtype=float)
    t_first = np.where(outside.any(axis=1), time[np.argmax(outside, axis=1)], np.inf)
    t_median = float(np.median(t_first))
    return None if np.isinf(t_median) else t_median


def build_force_figure(ion, cfg, window, hedft, *, atom_index=1, t_max=T_MAX,
                       letters=("c", "d"), alone=False, mark_surface=False):
    """Plot the radial-projected force evolution for the clean atom (atom 2).

    Complements :func:`tier0_drag_comparison.build_figure`: it shows *how the
    forces balance along the radial axis* over time -- drag, Coulomb, and the
    droplet-confining force, each projected onto ``r_hat`` (outward ``+``). The
    drag trace under-resolves the true dissipation for the non-radial 9 A case,
    the visual counterpart of the model-dimensionality residual.

    ``atom_index`` defaults to 1 = atom 2 (single-molecule 2N layout), the clean
    extraction atom the drag law was fit to. ``t_max`` is the x-axis limit [ps]
    (None: auto), ``letters`` the panel letters. ``alone`` is for a figure not
    in a side-by-side pair: full text width, legend to the right of the panels.
    ``mark_surface`` draws the fragment's droplet surface crossing
    (:func:`surface_crossing_time_ps`) in both panels when it falls inside the
    plotted range.

    Returns a 2x1 subplot figure with individual forces on top and net force on
    the bottom.
    """
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    drag_r, coul_r, drop_r = _reconstruct_radial_forces(
        ion, cfg, atom_index=atom_index,
    )
    t = ion.time_ps
    t_start, t_end = window
    net_force = coul_r + drop_r + drag_r

    n = ion.num_molecules
    ke = _E_kin_eV(
        ion.mass_history_kg,
        ion.velocities_x,
        ion.velocities_y,
        ion.velocities_z,
    )
    ke_i1 = np.mean(ke[:n], axis=0)
    ke_i2 = np.mean(ke[n:], axis=0)
    t_md = np.asarray(ion.time_ps, dtype=float)



    figsize = CAL_ALONE_FIGSIZE_IN if alone else CAL_FIGSIZE_IN
    fig, (ax_top, ax_bottom) = plt.subplots(2, 1, figsize=figsize, sharex=True,
                                            constrained_layout=True)
    ax_top.axhline(0.0, color="0.6", lw=0.8)
    ax_top.plot(t, coul_r, color="tab:red", lw=CAL_LW, label="Coulomb")
    ax_top.plot(t, net_force, color="tab:purple", lw=1.8, label="Net force")
    ax_top.plot(t, drop_r, color="tab:blue", lw=CAL_LW, label="Droplet")
    ax_top.plot(t, drag_r, color="tab:green", lw=CAL_LW, label="Drag")
    ax_top.axvspan(t_start, t_end, color="tab:green", alpha=0.12, zorder=0, lw=0,
                   label="Scored window")

    ax_bottom.plot(t_md, ke_i1, color=colors[5], lw=CAL_LW, label=r"MD mean $\mathrm{I}_1$")
    ax_bottom.plot(t_md, ke_i2, color=colors[6], ls="--", lw=CAL_LW, label=r"MD mean $\mathrm{I}_2$")
    ax_bottom.axhline(
        cfg.binding_energy_I_ion_eV, color=colors[7], lw=1.2, ls=":",
        label=f"Binding depth {cfg.binding_energy_I_ion_eV:.3g} eV",
    )
    ax_bottom.axvspan(t_start, t_end, color="tab:green", alpha=0.12, zorder=0, lw=0)
    ax_bottom.set_xlabel(CAL_XLABEL)


    if t_max is not None:
        ax_top.set_xlim(0, t_max)
        ax_bottom.set_xlim(0, t_max)

    _finish_calibration_axis(
        ax_top, f"Radial forces, fragment {atom_index + 1}",
        r"Force $F \cdot \hat{r}$ / amu Å ps$^{-2}$", letters[0])
    _finish_calibration_axis(
        ax_bottom, "Fragment kinetic energy", r"Energy $E_\mathrm{kin}$ / eV", letters[1],
        from_zero=True)
    if alone:                                    # the wider axes tick too finely in t
        ax_top.xaxis.set_major_locator(MultipleLocator(5.0))
        ax_bottom.yaxis.set_major_locator(MultipleLocator(0.05))
    # Droplet surface crossing of the plotted fragment: E_b above is the asymptotic
    # well depth, and the droplet force peaks here (erf potential), not at E_kin = E_b.
    # Drawn after the axis limits, which would otherwise stretch to the line's 0..1 span.
    t_surface = surface_crossing_time_ps(ion, atom_index=atom_index) if mark_surface else None
    if t_surface is not None and (t_max is None or t_surface <= t_max):
        ax_top.axvline(t_surface, color="0.35", ls="--", lw=1.0)
        ax_bottom.axvline(t_surface, color="0.35", ls="--", lw=1.0,
                          label="Droplet surface crossing")   # bottom: last legend entry
    _calibration_legend(fig, (ax_top, ax_bottom), right=alone)


    # fig, (ax_top, ax_bottom) = plt.subplots(2, 1, figsize=(8 * scale_figure, 7 * scale_figure))
    # # Top subplot: individual forces
    # ax_top.axhline(0.0, color="0.6", lw=0.8)
    # ax_top.plot(t, coul_r, color="tab:red", label="Coulomb")
    # ax_top.plot(t, drop_r, color="tab:blue", label="Droplet (confining)")
    # ax_top.plot(t, drag_r, color="tab:green", label="Drag")
    # ax_top.axvspan(t_start, t_end, color="tab:green", alpha=0.12,
    #                label="Scored window")
    # ax_top.set_ylabel(r"$F \cdot \hat{r}$ / $\mathrm{amu}\,\mathrm{\AA}/\mathrm{ps}^2$")
    # ax_top.set_title(
    #     f"{hedft.droplet_radius_A:.0f} Å: Radial-projected forces, atom {atom_index + 1}"
    #     #f"\n{drag_bundle_label(cfg)}"
    # )
    # ax_top.legend(frameon=False, ncol=2)
    # ax_top.spines["top"].set_visible(False)
    # ax_top.spines["right"].set_visible(False)
    #
    # # Bottom subplot: net force
    # ax_bottom.axhline(0.0, color="0.6", lw=0.8)
    # ax_bottom.plot(t, net_force, color="tab:purple", label="Net force", lw=2)
    # ax_bottom.axvspan(t_start, t_end, color="tab:green", alpha=0.12,
    #                   label="Scored window")
    # ax_bottom.set_xlabel("t / ps")
    # ax_bottom.set_ylabel(r"$F_{\mathrm{net}} \cdot \hat{r}$ / $\mathrm{amu}\,\mathrm{\AA}/\mathrm{ps}^2$")
    # ax_bottom.set_title("Net force")
    # ax_bottom.legend(frameon=False, ncol=2)
    # ax_bottom.spines["top"].set_visible(False)
    # ax_bottom.spines["right"].set_visible(False)
    # # Apply T_MAX to both bottom figure axes
    # if T_MAX is not None:
    #     ax_top.set_xlim(0, T_MAX)
    #     ax_bottom.set_xlim(0, T_MAX)
    return fig


def load_run() -> RunDirectory:
    """The run to score: a thesis run through ``finished_tier0_run`` (missing, partial
    or another model is refused), else the custom ``RUN_DIR`` (missing is named)."""
    if RUN_NAME is not None:
        return finished_tier0_run(RUN_NAME, root=RUN_DIR.parent)
    require_run(RUN_DIR / "ion.npz", "gen_tier0_runs.py")
    return RunDirectory(RUN_DIR)


def main() -> int:
    run = load_run()
    ion = run.load_ion()
    cfg = run.load_cfg()
    hedft = load_hedft_trajectory(HEDFT_PATH)
    window = t_start, t_end = TIER0_WINDOWS_PS[CASE]
    droplet_radius = float(ion.droplet_radii_angstrom[0])

    print(
        f"Loaded drag ion checkpoint: N={ion.num_molecules}, "
        f"time=[{ion.time_ps[0]:.3f}, {ion.time_ps[-1]:.3f}] ps "
        f"({ion.time_ps.size} samples)"
    )
    print(
        f"Loaded HeDFT reference: r0={hedft.droplet_radius_A:.1f} A, "
        f"time=[{hedft.time_ps[0]:.3f}, {hedft.time_ps[-1]:.3f}] ps "
        f"({hedft.time_ps.size} samples)"
    )
    print(f"Scoring window: [{t_start:.3f}, {t_end:.3f}] ps, "
          f"m_eff={cfg.m_eff_amu:.6f} amu")

    assert_time_origin_aligned(ion, hedft, window)

    # Method-B gate reference: the same CEEMDAN+SG-smoothed |v2| trace the
    # trajectory-matching extraction minimised against (cleaned_data_long.csv,
    # column cleaned_SG). Loader accepts both the 2-col (18A) and 3-col (9A,
    # +IMF_cleaned) layouts.
    smoothed = load_smoothed_speed_reference(smoothed_reference_path(CASE))

    metrics = score(ion, hedft, window, smoothed)
    print_summary(metrics, label=f"r0={hedft.droplet_radius_A:.0f}A N={ion.num_molecules}")

    if EXPORT_MEAN_SERIES_PATH is not None:
        provenance = (
            f"Tier-0 MD ensemble-mean trajectory. run={RUN_DIR.name}, "
            f"N={ion.num_molecules}, ion_steps={ion.time_ps.size}, "
            f"window=[{t_start},{t_end}] ps, m_eff={cfg.m_eff_amu} amu."
        )
        export_mean_series(EXPORT_MEAN_SERIES_PATH, ion, provenance=provenance)

    if SHOW_FIGURE:
        import matplotlib.pyplot as plt
        build_figure(ion, hedft, window, False, droplet_radius,
                     bundle_label=drag_bundle_label(cfg))
        if ENERGY_FIGURE:
            plot_energy_analysis(ion, cfg, window, hedft)
        plt.show()
        if FORCE_FIGURE:
            build_force_figure(ion, cfg, window, hedft, atom_index=0)
            plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
