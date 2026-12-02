"""Exporter of the smoothed TDDFT speed traces ``data/reference/TDDFT/<case>/<case>_smoothed_speed.csv``.

The calibration reference of every drag law. A literal port of the two recipes
of the former ``Drag_function`` project (9 A: ``smoothing_ceemdam.py``, 18 A:
``velocities_plot.py``), reading the committed raw export
``<case>_All_Data.csv``:

* **9A** -- speed of ion 2 (``V2_mag``) for t >= 2.67 ps. CEEMDAN (PyEMD, 80
  trials, noise width 0.2, seed 0) splits it into IMFs; every IMF whose
  zero-crossing period lies within 1.2 ps ± 20 % (the bubble breathing mode)
  is dropped, the rest summed (``IMF_cleaned``). Then Savitzky-Golay (window
  9401, order 2) and a smoothing spline (lam = 5) give ``cleaned_SG``.
* **18A** -- speed of ion 1 (``V1_mag``) for 4.54 <= t <= 14.768 ps,
  Savitzky-Golay (window 9401, order 1) gives ``cleaned_SG``.

The ion choice (2 for 9 A, 1 for 18 A) is historical; the stored calibrations
were made with exactly these traces. Units: ``time`` in ps, speeds in Å/ps.

The traces are written to ``data/reference_regenerated/TDDFT/<case>/`` (never
into ``data/reference/``) and compared with the committed file.

Usage:   python data/reference/scripts/export_smoothed_speed.py [9A] [18A]
Needs:   pip install -e .[reference]   (PyEMD, for 9A only)
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import make_smoothing_spline
from scipy.signal import savgol_filter

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from i2_helium_md.presets import (  # noqa: E402
    TDDFT_CASES,
    tddft_reference_path,
    tddft_smoothed_speed_path,
)

OUT_ROOT: Path = PROJECT_ROOT / "data" / "reference_regenerated" / "TDDFT"

# 9 A recipe
T_START_9A_PS: float = 2.67
CEEMDAN_TRIALS: int = 80
CEEMDAN_NOISE_WIDTH: float = 0.2
CEEMDAN_SEED: int = 0
BREATHING_PERIOD_PS: float = 1.2      # IMFs within ±BREATHING_REL_TOL are dropped
BREATHING_REL_TOL: float = 0.20
SG_WINDOW_9A: int = 9401
SG_ORDER_9A: int = 2
SPLINE_LAM_9A: float = 5.0

# 18 A recipe
WINDOW_18A_PS: tuple[float, float] = (4.54, 14.768)
SG_WINDOW_18A: int = 9401
SG_ORDER_18A: int = 1

#: Relative spacing tolerance of a uniform time axis (as in the original).
UNIFORM_DT_RTOL: float = 1e-3


def uniform_dt(t_ps: np.ndarray) -> float:
    """Mean step of ``t_ps`` [ps]; raises ValueError if the axis is not uniform."""
    steps = np.diff(t_ps)
    dt = float(np.mean(steps))
    if not np.allclose(steps, dt, rtol=UNIFORM_DT_RTOL, atol=1e-12):
        raise ValueError("time axis is not uniformly sampled")
    return dt


def zero_crossing_period(t_ps: np.ndarray, x: np.ndarray) -> float | None:
    """Period of an oscillatory signal [ps]: twice the median spacing of its
    linearly interpolated zero crossings; ``None`` below four crossings."""
    s = np.sign(x)
    s[s == 0] = 1                                   # exact zeros count as positive
    idx = np.where(np.diff(s) != 0)[0]
    if idx.size < 4:
        return None
    t_zc = []
    for i in idx:
        x0, x1 = x[i], x[i + 1]
        if (x1 - x0) == 0:
            continue
        t_zc.append(t_ps[i] - x0 / (x1 - x0) * (t_ps[i + 1] - t_ps[i]))
    t_zc = np.array(t_zc, float)
    if t_zc.size < 4:
        return None
    return 2.0 * float(np.median(np.diff(t_zc)))


def breathing_imfs(t_ps: np.ndarray, imfs: np.ndarray) -> list[int]:
    """Indices of the IMFs (rows of ``imfs``, shape (n_imf, n_t)) whose period
    lies within ``BREATHING_PERIOD_PS`` ± ``BREATHING_REL_TOL``."""
    lo = (1.0 - BREATHING_REL_TOL) * BREATHING_PERIOD_PS
    hi = (1.0 + BREATHING_REL_TOL) * BREATHING_PERIOD_PS
    out = []
    for k in range(imfs.shape[0]):
        period = zero_crossing_period(t_ps, imfs[k])
        if period is not None and lo <= period <= hi:
            out.append(k)
    return out


def without_imfs(imfs: np.ndarray, drop: list[int]) -> np.ndarray:
    """Sum of the IMFs not in ``drop``; raises ValueError if all are dropped."""
    keep = [k for k in range(imfs.shape[0]) if k not in set(drop)]
    if not keep:
        raise ValueError("all IMFs were dropped")
    return np.sum(imfs[keep, :], axis=0)


def smooth_9A(t_ps: np.ndarray, imf_cleaned: np.ndarray) -> np.ndarray:
    """The deterministic second half of the 9 A recipe: Savitzky-Golay, then
    the smoothing spline evaluated on ``t_ps``. Returns ``cleaned_SG`` [Å/ps]."""
    sg = savgol_filter(imf_cleaned, window_length=SG_WINDOW_9A, polyorder=SG_ORDER_9A,
                       deriv=0, delta=uniform_dt(t_ps), mode="interp")
    return make_smoothing_spline(t_ps, sg, lam=SPLINE_LAM_9A)(t_ps)


def trace_9A(raw: pd.DataFrame) -> pd.DataFrame:
    """The 9 A trace from its ``9A_All_Data.csv`` frame: ``time``, ``cleaned_SG``,
    ``IMF_cleaned``."""
    try:
        from PyEMD import CEEMDAN
    except ImportError as exc:
        raise ImportError("the 9A trace needs PyEMD: pip install -e .[reference]") from exc
    t = raw["Time_ps"].to_numpy(float)
    v = raw["V2_mag"].to_numpy(float)
    mask = t >= T_START_9A_PS
    t_ps, y = t[mask], v[mask]
    uniform_dt(t_ps)
    ceemdan = CEEMDAN(trials=CEEMDAN_TRIALS, noise_width=CEEMDAN_NOISE_WIDTH)
    ceemdan.random_seed = CEEMDAN_SEED
    imfs = ceemdan.ceemdan(y, t_ps)
    imf_cleaned = without_imfs(imfs, breathing_imfs(t_ps, imfs))
    return pd.DataFrame({"time": t_ps, "cleaned_SG": smooth_9A(t_ps, imf_cleaned),
                         "IMF_cleaned": imf_cleaned})


def trace_18A(raw: pd.DataFrame) -> pd.DataFrame:
    """The 18 A trace from its ``18A_All_Data.csv`` frame: ``time``, ``cleaned_SG``."""
    t = raw["Time_ps"].to_numpy(float)
    v = raw["V1_mag"].to_numpy(float)
    mask = (t >= WINDOW_18A_PS[0]) & (t <= WINDOW_18A_PS[1])
    t_ps = t[mask]
    sg = savgol_filter(v[mask], window_length=SG_WINDOW_18A, polyorder=SG_ORDER_18A,
                       deriv=0, mode="interp")
    return pd.DataFrame({"time": t_ps, "cleaned_SG": sg})


RECIPES = {"9A": trace_9A, "18A": trace_18A}


def compare(new_csv: Path, committed_csv: Path) -> str:
    """``"identical"`` if the files match byte for byte, else the largest
    absolute deviation per column."""
    if new_csv.read_bytes() == committed_csv.read_bytes():
        return "identical"
    new, old = pd.read_csv(new_csv), pd.read_csv(committed_csv)
    if list(new.columns) != list(old.columns) or len(new) != len(old):
        return f"differs in shape: {list(new.columns)} x {len(new)} vs {list(old.columns)} x {len(old)}"
    devs = ", ".join(f"{c} {np.max(np.abs(new[c] - old[c])):.3e}" for c in new.columns)
    return f"differs (max |dev|: {devs})"


def main(cases: list[str]) -> None:
    """Write the traces of ``cases`` under ``OUT_ROOT`` and compare each."""
    for case in cases:
        if case not in RECIPES:
            raise ValueError(f"unknown case {case!r}; expected one of {TDDFT_CASES}")
        frame = RECIPES[case](pd.read_csv(tddft_reference_path(case)))
        committed = tddft_smoothed_speed_path(case)
        out = OUT_ROOT / case / committed.name
        out.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(out, index=False)
        print(f"{case}: {out.relative_to(PROJECT_ROOT)}: {compare(out, committed)}")


if __name__ == "__main__":
    main(sys.argv[1:] or list(TDDFT_CASES))
