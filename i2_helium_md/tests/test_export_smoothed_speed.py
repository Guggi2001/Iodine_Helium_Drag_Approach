"""``data/reference/scripts/export_smoothed_speed.py``: the recipes reproduce the
committed traces ``data/reference/TDDFT/<case>/<case>_smoothed_speed.csv``.

No CEEMDAN here (slow, and PyEMD is an optional dependency): the 9 A check
starts from the committed ``IMF_cleaned`` column and covers the deterministic
second half of its recipe; the IMF selection is checked on synthetic modes.
Nothing is written to disk.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from i2_helium_md import tddft_reference_path, tddft_smoothed_speed_path

SCRIPT = Path(__file__).resolve().parents[1] / "data" / "reference" / "scripts" / "export_smoothed_speed.py"

#: 18 A is a pure Savitzky-Golay filter of the committed raw export, so only the
#: CSV round trip of the floats separates it from the committed file [Å/ps].
TOL_18A_APS = 1e-12
#: The 9 A smoothing spline of SciPy 1.16 differs from the one that wrote the
#: committed file by at most 5.9e-7 Å/ps (at the window start; median 8e-8).
#: That is ~1e-7 relative and far below the calibration RMSEs (~1e-2 Å/ps).
TOL_9A_APS = 1e-6


@pytest.fixture(scope="module")
def exporter():
    spec = importlib.util.spec_from_file_location("export_smoothed_speed_under_test", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_18A_recipe_reproduces_the_committed_trace(exporter):
    new = exporter.trace_18A(pd.read_csv(tddft_reference_path("18A")))
    old = pd.read_csv(tddft_smoothed_speed_path("18A"))
    assert list(new.columns) == list(old.columns) == ["time", "cleaned_SG"]
    np.testing.assert_array_equal(new["time"].to_numpy(), old["time"].to_numpy())
    np.testing.assert_allclose(new["cleaned_SG"], old["cleaned_SG"], rtol=0, atol=TOL_18A_APS)


def test_9A_smoothing_reproduces_the_committed_trace(exporter):
    old = pd.read_csv(tddft_smoothed_speed_path("9A"))
    assert list(old.columns) == ["time", "cleaned_SG", "IMF_cleaned"]
    t = old["time"].to_numpy()
    assert t[0] == pytest.approx(exporter.T_START_9A_PS)
    new = exporter.smooth_9A(t, old["IMF_cleaned"].to_numpy())
    np.testing.assert_allclose(new, old["cleaned_SG"], rtol=0, atol=TOL_9A_APS)


def test_only_the_breathing_mode_is_dropped(exporter):
    t = np.arange(0.0, 14.0, 0.001)
    periods_ps = (0.3, 1.2, 4.0)
    imfs = np.array([np.sin(2 * np.pi * t / p + 0.1) for p in periods_ps])
    assert exporter.zero_crossing_period(t, imfs[1]) == pytest.approx(1.2, rel=1e-3)
    assert exporter.breathing_imfs(t, imfs) == [1]
    np.testing.assert_allclose(exporter.without_imfs(imfs, [1]), imfs[0] + imfs[2])


def test_period_needs_four_crossings_and_some_imf_must_stay(exporter):
    t = np.linspace(0.0, 1.0, 101)
    assert exporter.zero_crossing_period(t, np.sin(2 * np.pi * t)) is None
    with pytest.raises(ValueError, match="all IMFs"):
        exporter.without_imfs(np.ones((2, 3)), [0, 1])


def test_unknown_case_is_refused(exporter):
    with pytest.raises(ValueError, match="unknown case"):
        exporter.main(["12A"])
