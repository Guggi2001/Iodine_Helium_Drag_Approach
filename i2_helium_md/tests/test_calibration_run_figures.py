"""The five calibration figures: run table (no propagation) and thesis layout."""

from __future__ import annotations

import struct
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402

from scripts.post_processing.common.thesis_style import TEXTWIDTH_IN  # noqa: E402
from scripts.post_processing.thesis.calibration_run_figures import (  # noqa: E402
    DPI,
    OUT_DIR,
    RUNS,
)
from scripts.post_processing.diagnostics.plot_hedft_comparison import (  # noqa: E402
    CAL_ALONE_FIGSIZE_IN,
    CAL_FIGSIZE_IN,
    CAL_Y_MARGINS,
    CAL_ZERO_PAD,
    _finish_calibration_axis,
    surface_crossing_time_ps,
)
import numpy as np  # noqa: E402


def _png_size(path):
    with open(path, "rb") as fh:
        return struct.unpack(">II", fh.read(24)[16:24])


def test_the_five_figures():
    names = {r.velocity_png for r in RUNS} | {r.force_png for r in RUNS if r.force_png}
    assert names == {"18A_Stuck_Velocity_R.png", "18A_Stuck_Force_Energy.png",
                     "18A_LQ.png", "18A_LQ_Force_Energy.png", "9A_LQ.png"}


def test_committed_pngs_keep_the_paired_size():
    """Pairs sit side by side in the thesis: half the text width, same size."""
    assert CAL_FIGSIZE_IN[0] == TEXTWIDTH_IN / 2
    paired = tuple(int(side * DPI) for side in CAL_FIGSIZE_IN)
    alone = tuple(int(side * DPI) for side in CAL_ALONE_FIGSIZE_IN)
    for run in RUNS:
        assert _png_size(OUT_DIR / run.velocity_png) == paired
        if run.force_png:
            assert _png_size(OUT_DIR / run.force_png) == (alone if run.force_alone else paired)


def test_only_the_18A_LQ_force_figure_stands_alone():
    assert [r.force_png for r in RUNS if r.force_alone] == ["18A_LQ_Force_Energy.png"]


def _panel_ylim(**kwargs):
    """y limits of a panel with a line reaching 100 only outside its x limits."""
    fig, ax = plt.subplots()
    ax.plot([0.0, 1.0, 2.0, 3.0], [1.0, 2.0, 3.0, 100.0])
    ax.set_xlim(0.0, 2.0)
    _finish_calibration_axis(ax, "title", "label", "a", **kwargs)
    ylim = ax.get_ylim()
    plt.close(fig)
    return ylim


def test_panel_y_limits_fit_only_the_visible_lines():
    low, high = CAL_Y_MARGINS
    assert _panel_ylim() == pytest.approx((1.0 - 2.0 * low, 3.0 + 2.0 * high))


def test_zero_based_panel_keeps_a_line_at_zero_whole():
    bottom, top = _panel_ylim(from_zero=True)
    assert bottom == pytest.approx(-CAL_ZERO_PAD * top)


def test_stuck_and_lq_runs_get_distinct_directories():
    names = [r.sim.name for r in RUNS]
    assert len(set(names)) == len(names)


def _radial_ion(r_frag1, r_frag2, radius=10.0):
    """Synthetic 2N checkpoint stand-in: atoms on the +x axis at radii r [Å], t = 0, 1, ... ps."""
    r = np.vstack([r_frag1, r_frag2]).astype(float)
    return SimpleNamespace(num_molecules=len(r_frag1), time_ps=np.arange(r.shape[1], dtype=float),
                           positions_x=r, positions_y=np.zeros_like(r),
                           positions_z=np.zeros_like(r),
                           droplet_radii_angstrom=np.full(r.shape[0], radius))


def test_surface_crossing_is_the_median_first_step_at_or_past_the_surface():
    # fragment 1 crosses R_drop = 10 at t = 1, 2, 3 ps -> median 2; fragment 2 at 3 ps
    frag1 = [[5, 10, 12, 13], [5, 8, 11, 13], [5, 6, 9, 10]]
    frag2 = [[5, 6, 7, 10]] * 3
    ion = _radial_ion(frag1, frag2)
    assert surface_crossing_time_ps(ion, atom_index=0) == 2.0
    assert surface_crossing_time_ps(ion, atom_index=4) == 3.0


def test_surface_crossing_is_none_when_most_ions_stay_inside():
    frag1 = [[5, 12, 13], [5, 6, 7], [5, 6, 7]]   # one of three escapes: median = inf
    assert surface_crossing_time_ps(_radial_ion(frag1, frag1), atom_index=0) is None
    with pytest.raises(ValueError):
        surface_crossing_time_ps(_radial_ion(frag1, frag1), atom_index=6)


def test_only_the_18A_LQ_force_figure_marks_the_surface_crossing():
    assert [r.force_png for r in RUNS if r.mark_surface] == ["18A_LQ_Force_Energy.png"]


# --- plot_hedft_comparison: which runs of a law folder it draws ----------------

def _fake_run(path, cfg):
    """A complete run directory of ``cfg`` with empty checkpoints."""
    from i2_helium_md.simulation.run_directory import RunDirectory

    path.mkdir(parents=True)
    RunDirectory(path).save_cfg(cfg)
    for name in ("neutral.npz", "ion.npz"):
        (path / name).write_bytes(b"PK\x05\x06" + bytes(18))


def test_drag_comparison_draws_the_lq_folder_by_default():
    from scripts.post_processing.diagnostics import plot_hedft_comparison as cmp
    from scripts.common.calibration_runs import CALIBRATION_ROOT

    assert cmp.LAW_DIR == CALIBRATION_ROOT / "LQ"


def test_drag_comparison_missing_runs_name_the_driver(tmp_path):
    """On a new PC the missing folder or run is named with its driver."""
    from scripts.post_processing.diagnostics import plot_hedft_comparison as cmp

    with pytest.raises(FileNotFoundError, match="gen_calibration_runs.py"):
        cmp.case_runs(tmp_path / "LQ")
    (tmp_path / "custom" / "mine" / "18A").mkdir(parents=True)
    with pytest.raises(FileNotFoundError, match="gen_calibration_runs.py"):
        cmp.case_runs(tmp_path / "custom" / "mine")


def test_drag_comparison_refuses_a_partial_thesis_run(tmp_path):
    """A thesis run is read through finished_calibration_run: partial or other model is refused."""
    from i2_helium_md.simulation.battery import RunDirectoryMismatch
    from i2_helium_md.simulation.run_directory import RunDirectory
    from scripts.post_processing.diagnostics import plot_hedft_comparison as cmp
    from scripts.common.calibration_runs import calibration_runs

    (tmp_path / "LQ" / "18A").mkdir(parents=True)
    RunDirectory(tmp_path / "LQ" / "18A").save_cfg(calibration_runs()["LQ/18A"])
    with pytest.raises(RunDirectoryMismatch):
        cmp.case_runs(tmp_path / "LQ")


def test_drag_comparison_reads_the_cases_present(tmp_path):
    """Each case folder present is read; a custom folder is not checked against the thesis."""
    import dataclasses

    from scripts.post_processing.diagnostics import plot_hedft_comparison as cmp
    from scripts.common.calibration_runs import calibration_runs

    thesis = calibration_runs()
    _fake_run(tmp_path / "LQ_eff" / "9A", thesis["LQ_eff/9A"])
    assert list(cmp.case_runs(tmp_path / "LQ_eff")) == ["9A"]
    other = dataclasses.replace(thesis["LQ/18A"], num_molecules=7)
    for case in ("18A", "9A"):
        _fake_run(tmp_path / "custom" / "LQ" / case, other)
    assert list(cmp.case_runs(tmp_path / "custom" / "LQ")) == ["18A", "9A"]
