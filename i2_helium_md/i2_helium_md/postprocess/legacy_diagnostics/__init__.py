"""Recipes of the legacy diagnostics: literal ports of the MATLAB paper scripts.

``paper_v2``, ``paper_v3``, ``paper_v4`` and ``paper_cov`` port the legacy
paper-figure scripts. They read the final state of ``ion.npz`` (the end of the
MD window), so the scripts that use them describe fixed-mass runs only;
``scope.require_fixed_mass`` is the check those scripts run. For biphasic runs
the detected ensemble differs; use the detection-stage recipes instead. See
``docs/postprocess/README.md``.
"""
