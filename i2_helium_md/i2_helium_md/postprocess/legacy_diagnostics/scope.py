"""Which runs the legacy diagnostics describe.

The scripts in ``scripts/post_processing/legacy_diagnostics/`` (the MATLAB
paper ports, the run summary, the experimental VMI comparison and the legacy
HeDFT trajectory comparison) were written for fixed-mass runs. Most read the
final state of ``ion.npz``, the end of the MD window: under
``mass_scenario="fixed"`` that is the final state of the run, under
``"biphasic"`` the ions keep shedding helium in the detection stage, so a mass
gate on ``ion.npz`` picks a different population than the detector sees; the
detected ensemble is in ``detection.npz`` (``scoring.detected_view``).
"""

from __future__ import annotations

#: The only scenario whose ion.npz final state is the detected state.
FIXED_MASS_SCENARIO = "fixed"

#: Where a biphasic run is drawn instead, unless a caller names another script.
DETECTION_SUMMARY = (
    "scripts/post_processing/diagnostics/plot_detection_summary.py "
    "(draws the detected ensemble)"
)


def require_fixed_mass(ion, *, script: str, alternative: str = DETECTION_SUMMARY) -> None:
    """Refuse an ion checkpoint that is not from a fixed-mass run.

    Parameters
    ----------
    ion
        The loaded ion checkpoint (``IonCheckpoint``); only its scalar string
        ``mass_scenario`` is read.
    script
        Name of the calling script, quoted in the error.
    alternative
        The script to use instead, quoted in the error. Defaults to
        ``diagnostics/plot_detection_summary.py``.

    Raises
    ------
    ValueError
        If ``ion.mass_scenario`` is not ``"fixed"``.
    """
    scenario = str(ion.mass_scenario)
    if scenario != FIXED_MASS_SCENARIO:
        raise ValueError(
            f"{script} is a legacy diagnostic written for fixed-mass runs "
            f"(mass_scenario={FIXED_MASS_SCENARIO!r}); it reads ion.npz, the "
            f"state at the end of the MD window. This run has "
            f"mass_scenario={scenario!r}. Use {alternative} instead."
        )
