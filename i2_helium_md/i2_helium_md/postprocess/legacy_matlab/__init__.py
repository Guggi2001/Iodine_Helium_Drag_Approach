"""Literal ports of the legacy MATLAB paper-figure scripts (v2, v3, v4, cov).

They read ``ion.npz`` (the state at the end of the MD window), so they describe
fixed-mass runs. For biphasic runs the detected ensemble differs; use the
detection-stage recipes instead. ``scope.require_fixed_mass`` is the check the
paper scripts run. See ``postprocess/README.md``.
"""
