"""Recipe functions for the legacy MATLAB post-processing figures.

Reproduces the in-script "live debug" panels of
``vmi_sim_3d_neutral_propa_HeDFT_mimic.m`` (energy balance, line 965)
and ``vmi_sim_3d_ion_propa.m`` (energy balance, line 898; temperature
diagnostic, line 883 -- the third column there is the lab-frame
scattering angle, not the COM angle), plus the simulation-side panels
of ``post_process_single_pulse_paper_v3.m`` (azimuthal phi histogram,
line 314; final ion mass spectrum, line 397) that don't require
polar VMI image data.

``detected_energy_totals`` closes the same ledger at detection, from a
``DetectionResult``, for the ion energy budget of ``plot_detection_summary``.

All functions are pure: they take a ``NeutralCheckpoint``,
``IonCheckpoint`` or ``DetectionResult`` and return numpy arrays or floats.
No plotting, no I/O.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ...physics.constants import U
from ...simulation.checkpoint import IonCheckpoint, NeutralCheckpoint
from ...simulation.detection_stage import DetectionResult


# ===========================================================================
# Energy totals
# ===========================================================================
@dataclass
class EnergyTotals:
    """Summed-over-atoms energy traces for one stage of the simulation.

    All traces share the same ``time_ps`` axis. ``E_system`` is the
    sum of the other components (matches MATLAB ``E_system =
    E_kin + E_pot + E_dissip [+ E_mass_transfer + E_int]``); it should be
    ~flat over time within Verlet drift.
    """
    time_ps: np.ndarray
    E_kin_eV: np.ndarray
    E_pot_eV: np.ndarray
    E_dissip_eV: np.ndarray
    E_system_eV: np.ndarray
    # Only populated for the ion stage; ``None`` for neutral. Renamed from
    # ``E_mass_attach_defect_eV`` at checkpoint schema v6 (the channel now
    # also covers He shedding, not only attachment).
    E_mass_transfer_eV: np.ndarray | None = None
    # The Tier-2 internal-energy reservoir summed over atoms, added to
    # ``E_system`` at checkpoint schema v7 (the fifth invariant term). Only
    # populated for the ion stage; ``None`` for neutral. All-zero for
    # ``fixed`` and v6-origin runs, so the 5-term
    # closure reduces to the 4-term baseline for those.
    E_int_eV: np.ndarray | None = None


def neutral_energy_totals(ckpt: NeutralCheckpoint) -> EnergyTotals:
    """Sum-over-atoms energy traces for a neutral run.

    Mirrors ``vmi_sim_3d_neutral_propa_HeDFT_mimic.m`` line 965 where
    each component is plotted as ``sum(E_*, 1)``. ``E_system`` is
    ``E_kin + E_pot + E_dissip``.
    """
    e_kin = np.sum(ckpt.E_kin_eV, axis=0)
    e_pot = np.sum(ckpt.E_pot_eV, axis=0)
    e_dis = np.sum(ckpt.E_dissip_eV, axis=0)
    return EnergyTotals(
        time_ps=ckpt.time_ps,
        E_kin_eV=e_kin,
        E_pot_eV=e_pot,
        E_dissip_eV=e_dis,
        E_system_eV=e_kin + e_pot + e_dis,
        E_mass_transfer_eV=None,
        E_int_eV=None,
    )


def ion_energy_totals(ckpt: IonCheckpoint) -> EnergyTotals:
    """Per-molecule energy traces for an ion run.

    Mirrors ``vmi_sim_3d_ion_propa.m`` line 898 where each component
    is plotted as ``sum(E_*, 1) / num_molecules``. ``E_system``
    includes ``E_mass_transfer`` and the Tier-2 ``E_int`` reservoir so the
    five-term total is conserved up to Verlet drift (docs/physics.md §4).
    For ``fixed`` and v6-origin runs ``E_int`` is
    all-zero, so the sum reduces to the Tier-1a four-term total.
    """
    n = float(ckpt.num_molecules)
    e_kin = np.sum(ckpt.E_kin_eV, axis=0) / n
    e_pot = np.sum(ckpt.E_pot_eV, axis=0) / n
    e_dis = np.sum(ckpt.E_dissip_eV, axis=0) / n
    e_def = np.sum(ckpt.E_mass_transfer_eV, axis=0) / n
    e_int = np.sum(ckpt.E_int_eV, axis=0) / n
    return EnergyTotals(
        time_ps=ckpt.time_ps,
        E_kin_eV=e_kin,
        E_pot_eV=e_pot,
        E_dissip_eV=e_dis,
        E_system_eV=e_kin + e_pot + e_dis + e_def + e_int,
        E_mass_transfer_eV=e_def,
        E_int_eV=e_int,
    )


_ION_TOTAL_FIELDS = ("E_kin_eV", "E_pot_eV", "E_dissip_eV", "E_mass_transfer_eV",
                     "E_int_eV", "E_system_eV")


def pool_energy_totals(totals: list[EnergyTotals],
                       num_molecules: list[int]) -> EnergyTotals:
    """Per-molecule ion-stage traces of a pool, from its members' traces.

    Every trace of :func:`ion_energy_totals` is a sum over the member's 2N
    ions divided by N, and each molecule's energy sits on its own two ions,
    so the pool's trace is exact: Σ_k N_k·T_k(t) / Σ_k N_k (the plain mean
    for equal N).

    Parameters
    ----------
    totals : list[EnergyTotals]
        Ion-stage traces of the members (``ion_energy_totals``), each with
        ``E_mass_transfer_eV`` and ``E_int_eV`` set; all on the same
        ``time_ps`` axis [ps].
    num_molecules : list[int]
        N of each member, same order, each > 0.

    Returns
    -------
    EnergyTotals
        On the common ``time_ps`` axis, every term in eV per molecule.

    Raises
    ------
    ValueError
        No members, a length mismatch, an N <= 0, a neutral-stage trace, or
        time axes that are not identical (traces are not interpolated).
    """
    if not totals or len(totals) != len(num_molecules):
        raise ValueError(f"need one N per member, got {len(totals)} traces and "
                         f"{len(num_molecules)} N values")
    weights = np.asarray(num_molecules, dtype=float)
    if np.any(weights <= 0):
        raise ValueError(f"num_molecules must be > 0, got {list(num_molecules)}")
    time_ps = np.asarray(totals[0].time_ps)
    for i, t in enumerate(totals):
        if t.E_mass_transfer_eV is None or t.E_int_eV is None:
            raise ValueError(f"member {i}: not an ion-stage trace (E_mass_transfer/E_int unset)")
        if not np.array_equal(np.asarray(t.time_ps), time_ps):
            raise ValueError(f"member {i}: time axis differs from member 0; "
                             "traces are not interpolated")
    pooled = {f: np.tensordot(weights, np.stack([getattr(t, f) for t in totals]), axes=1)
              / weights.sum() for f in _ION_TOTAL_FIELDS}
    return EnergyTotals(time_ps=time_ps, **pooled)


# ===========================================================================
# Energy-ledger closure (Tier-1a Slice B four-term; Tier-2 Slice X five-term)
# ===========================================================================
@dataclass
class LedgerClosure:
    """Energy-ledger closure for an ion run.

    The invariant
    ``E_kin + E_pot + E_dissip + E_mass_transfer + E_int`` should hold
    constant over the run up to Verlet drift (docs/physics.md §4).
    ``residual_eV`` is the per-step deviation of that summed system energy
    from its t=0 value; ``max_abs_residual_eV`` is its peak. The fifth
    ``E_int`` term (checkpoint schema v7, Tier 2) is all-zero for ``fixed``
    and v6-origin runs, so the closure reduces to
    the Tier-1a four-term invariant for those.

    This is a **wiring-correctness gate, not a physics result**: closure
    is "by construction" once the mass-transfer term matches the selected
    shed primitive (continuous-velocity in production Tier 1a; cold-shed
    only as a diagnostic bound) and the ``E_int`` increments match the
    S1/S2/K1/K2 budget (Tier 2). Its job is to *catch a miswire* -- a
    mass/velocity change with no matching ``E_mass_transfer`` increment, or
    an ``E_int`` deposit/drain with no offsetting term, makes the residual
    diverge.
    """
    time_ps: np.ndarray
    E_system_eV: np.ndarray
    residual_eV: np.ndarray
    max_abs_residual_eV: float


def ion_ledger_closure(ckpt: IonCheckpoint) -> LedgerClosure:
    """Ledger closure trace for an ion run (Slice B / Slice X gate).

    Reuses :func:`ion_energy_totals` (so the summed components match the
    MATLAB energy-balance panel and include the Tier-2 ``E_int`` reservoir)
    and reports the running residual of the system energy against its
    initial value. The machinery is unchanged from the Tier-1a four-term
    gate -- ``ion_energy_totals`` folds ``E_int`` into ``E_system_eV`` --
    so this extends the invariant to five terms in place.

    Parameters
    ----------
    ckpt : IonCheckpoint

    Returns
    -------
    LedgerClosure
        ``residual_eV[t] = E_system_eV[t] - E_system_eV[0]`` and its peak
        absolute value. A correct run keeps this within Verlet drift; a
        relabel-instead-of-reset fault makes it diverge.
    """
    totals = ion_energy_totals(ckpt)
    e_sys = totals.E_system_eV
    residual = e_sys - e_sys[0]
    return LedgerClosure(
        time_ps=totals.time_ps,
        E_system_eV=e_sys,
        residual_eV=residual,
        max_abs_residual_eV=float(np.max(np.abs(residual))),
    )


# ===========================================================================
# The ledger at detection
# ===========================================================================
@dataclass
class DetectedEnergyTotals:
    """The five ledger terms at detection, per molecule [eV].

    ``E_system_eV`` is their sum. It should equal the ion-stage
    ``E_system_eV`` at the handover up to float round-off: the detection
    stage moves energy between the terms but adds none (docs/physics.md §4).
    """
    detection_time_ps: float
    E_kin_eV: float
    E_pot_eV: float
    E_dissip_eV: float
    E_mass_transfer_eV: float
    E_int_eV: float
    E_system_eV: float


def detected_energy_totals(det: DetectionResult) -> DetectedEnergyTotals:
    """Per-molecule ledger terms of a detection result.

    Parameters
    ----------
    det : DetectionResult
        Holds the per-ion terminal ledger arrays
        ``E_{kin,pot,dissip,mass_transfer,int}_detected_eV``, shape (2N,), eV.

    Returns
    -------
    DetectedEnergyTotals
        Each term summed over **all** 2N ions and divided by N, the
        convention of :func:`ion_energy_totals`. Droplet-retained ions are
        included: the ledger is a conservation check over every ion, not the
        detected-observable selection.
    """
    n = float(det.num_molecules)
    terms = {
        name: float(np.sum(getattr(det, f"{name}_detected_eV")) / n)
        for name in ("E_kin", "E_pot", "E_dissip", "E_mass_transfer", "E_int")
    }
    return DetectedEnergyTotals(
        detection_time_ps=float(np.max(det.detection_time_ps)),
        **{f"{k}_eV": v for k, v in terms.items()},
        E_system_eV=sum(terms.values()),
    )


# ===========================================================================
# Phi histogram for the paper figure
# ===========================================================================
@dataclass
class PhiHistogram:
    """Azimuthal final-velocity histogram for one mass selection.

    ``counts`` is the raw histogram; ``density`` is normalised to
    integrate to 1. Bin centers are the midpoints of ``bin_edges``.
    """
    bin_centers_rad: np.ndarray
    bin_edges_rad: np.ndarray
    counts: np.ndarray
    density: np.ndarray
    num_atoms_used: int


def phi_histogram(
    ckpt: IonCheckpoint,
    *,
    bin_width_rad: float = 0.05,
    mass_amu: float | None = None,
    mass_tolerance_amu: float = 0.5,
) -> PhiHistogram:
    """Histogram ``arctan2(vy_final, vx_final) + pi`` over [0, 2*pi).

    Mirrors ``post_process_single_pulse_paper_v3.m`` line 314 which
    plots ``phi_sim = atan2(vy_total, vx_total) + pi`` for
    mass-selected ions.

    Parameters
    ----------
    ckpt : IonCheckpoint
    bin_width_rad : float, optional
        Bin width in radians. Default 0.05 rad ~ 2.86 deg.
    mass_amu : float, optional
        If given, restrict to atoms whose ``mass_final_kg`` is within
        ``mass_tolerance_amu`` of this value. ``None`` uses all atoms.
    mass_tolerance_amu : float, optional
        Half-width of the mass selection window in amu.
    """
    mass_final_amu = ckpt.mass_final_kg / U
    if mass_amu is None:
        mask = np.ones(mass_final_amu.shape, dtype=bool)
    else:
        mask = np.abs(mass_final_amu - mass_amu) <= mass_tolerance_amu

    vx = ckpt.velocities_final_x[mask]
    vy = ckpt.velocities_final_y[mask]
    phi = np.mod(np.arctan2(vy, vx) + np.pi, 2.0 * np.pi)

    edges = np.arange(0.0, 2.0 * np.pi + bin_width_rad, bin_width_rad)
    counts, edges = np.histogram(phi, bins=edges)
    centers = 0.5 * (edges[:-1] + edges[1:])
    total = counts.sum()
    if total > 0:
        density = counts / (total * bin_width_rad)
    else:
        density = np.zeros_like(counts, dtype=float)

    return PhiHistogram(
        bin_centers_rad=centers,
        bin_edges_rad=edges,
        counts=counts,
        density=density,
        num_atoms_used=int(mask.sum()),
    )


# ===========================================================================
# Mass spectrum for the paper figure
# ===========================================================================
@dataclass
class MassSpectrum:
    """Final ion mass histogram in 1-amu bins."""
    bin_centers_amu: np.ndarray
    bin_edges_amu: np.ndarray
    counts: np.ndarray


def mass_spectrum(
    ckpt: IonCheckpoint,
    *,
    bin_width_amu: float = 1.0,
) -> MassSpectrum:
    """Histogram ``mass_final_kg / U`` with bins centred on integer amu.

    Mirrors ``post_process_single_pulse_paper_v3.m`` line 397 which
    calls ``histogram(data_ion.mass_i(:,end)/u)``. Bin edges are at
    half-integer amu so that 127.0 lands in the bin centred on 127
    rather than on a bin edge.
    """
    masses_amu = ckpt.mass_final_kg / U
    if masses_amu.size == 0:
        return MassSpectrum(
            bin_centers_amu=np.array([], dtype=float),
            bin_edges_amu=np.array([], dtype=float),
            counts=np.array([], dtype=int),
        )

    half = 0.5 * bin_width_amu
    center_lo = float(np.floor(masses_amu.min())) - bin_width_amu
    center_hi = float(np.ceil(masses_amu.max())) + bin_width_amu
    edges = np.arange(
        center_lo - half, center_hi + half + bin_width_amu, bin_width_amu,
    )
    counts, edges = np.histogram(masses_amu, bins=edges)
    centers = 0.5 * (edges[:-1] + edges[1:])
    return MassSpectrum(
        bin_centers_amu=centers,
        bin_edges_amu=edges,
        counts=counts,
    )
