"""Which runs the legacy diagnostics describe.

The scripts in ``scripts/post_processing/legacy_diagnostics/`` (the MATLAB
paper ports, the run summary and the experimental VMI comparison) read the
final state of ``ion.npz``, the end of the MD window. Under
``mass_scenario="fixed"`` that is the final state of the run. Under
``"biphasic"`` the ions keep shedding helium in the detection stage, so a mass
gate on ``ion.npz`` picks a different population than the detector sees; the
detected ensemble is in ``detection.npz`` (``scoring.detected_view``).
"""

from __future__ import annotations

#: The only scenario whose ion.npz final state is the detected state.
FIXED_MASS_SCENARIO = "fixed"


def require_fixed_mass(ion, *, script: str) -> None:
    """Refuse an ion checkpoint that is not from a fixed-mass run.

    Parameters
    ----------
    ion
        The loaded ion checkpoint (``IonCheckpoint``); only its scalar string
        ``mass_scenario`` is read.
    script
        Name of the calling script, quoted in the error.

    Raises
    ------
    ValueError
        If ``ion.mass_scenario`` is not ``"fixed"``. The message names
        ``scripts/post_processing/diagnostics/plot_detection_summary.py``, which
        draws the detected ensemble.
    """
    scenario = str(ion.mass_scenario)
    if scenario != FIXED_MASS_SCENARIO:
        raise ValueError(
            f"{script} is a legacy diagnostic and reads ion.npz, the state at the "
            f"end of the MD window; that is the final state only for "
            f"mass_scenario={FIXED_MASS_SCENARIO!r}, but this run has "
            f"mass_scenario={scenario!r}. For a biphasic run use "
            "scripts/post_processing/diagnostics/plot_detection_summary.py, which "
            "draws the detected ensemble."
        )
