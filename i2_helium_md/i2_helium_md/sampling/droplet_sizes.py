"""Sampling helium-droplet sizes from log-normal source distributions.

Ports two MATLAB functions:

* ``get_dropletsize.m``         -> :func:`mean_droplet_size`
* ``generate_droplet_sizes.m``  -> :func:`sample_droplet_sizes`

The sampler simulates I2 pickup + evaporation and returns the post-pickup
distribution (the full legacy `generate_droplet_sizes`). The raw ln-normal
mode, the droplet prior analytic priors and Treiber's analytical Poisson
convolution were removed in handover P5 (no run used them).

Physics references
------------------
* Lackner dissertation (TU Graz)            -- nozzle correlation, Kornilov delta
* Kornilov (Mol. Phys. 2009)                -- log-normal width parameter
* Yang et al., 10.1007/978-3-030-94896-2_1  -- He-droplet chemical potential

Default source parameters reproduce the legacy `generate_droplet_sizes_simpler`
(p=40 bar, T=23 K, d=5 um). For other operating conditions, override via
``cfg.p_source_mbar`` / ``cfg.T_source_K`` or pass values to the function.

Pressure unit: the source pressure is in **bar** despite the ``_mbar`` field
and argument names. Legacy MATLAB passes a unitless ``p_source = 40`` into
the correlation, which is calibrated for bar. The names are kept because
renaming the config field changes ``cfg.json``. (The pickup-cell gas
pressure ``_PICKUP_GAS_PRESSURE_MBAR`` really is in mbar.)
"""

from __future__ import annotations

import numpy as np

from ..config import SimConfig


# ---------------------------------------------------------------------------
# Empirical constants from get_dropletsize.m
# ---------------------------------------------------------------------------
# <N> = k1 * p^k2 * T^k3 * d^k4
_K1: float = 4e5         # prefactor
_K2: float = 0.97        # pressure exponent
_K3: float = -3.88       # temperature exponent
_K4: float = 2.0         # nozzle-diameter exponent

_DEFAULT_NOZZLE_DIAMETER_UM: float = 5.0    # micrometers
_LOGNORMAL_DELTA: float = 0.625             # Kornilov 2009; constant for log-normal width

# Density used to convert N <-> R
_RHO_BULK_HE: float = 0.0218                # atoms / Angstrom^3
_RHO_DROPLET: float = 0.8 * _RHO_BULK_HE


# ---------------------------------------------------------------------------
# Pickup-simulation constants (from generate_droplet_sizes.m)
# ---------------------------------------------------------------------------
_HE_DENSITY_PER_M3: float = 2.18e28              # n_he, particles / m^3
_DROPLET_DENSITY_PER_M3: float = 0.8 * _HE_DENSITY_PER_M3

_MEAN_FREE_PATH_M: float = 4e-10                 # l, meters
_REL_ENERGY_LOSS_PER_COLLISION: float = 0.04     # epsilon

# Dopant-specific solvation energy and initial kinetic energy.
# IMPORTANT: There is an inconsistency between the thesis text and figure:
# - Thesis text states E_solv = 30 meV for iodine.
# - Thesis figure 3.2 was clearly produced with E_solv = 14 meV (the
#   reduced-σ distributions shift right by several thousand atoms, which
#   only happens with the stronger correction E_solv=14 gives).
# - The legacy MATLAB code uses E_solv = 14 meV.
#
# We default to 14 because that matches both the figure and the legacy
# MATLAB code, which is the more useful regression target. Pass
# `E_solv_meV=30.0` explicitly if you want the thesis-text value.
_DEFAULT_E_SOLV_meV: float = 14.0       # matches MATLAB and thesis figure 3.2
_E_KIN_THERMAL_meV: float = 25.85       # 3/2 k_B * 300 K, dopant thermal kinetic energy

_PICKUP_REGION_LENGTH_M: float = 2e-2            # a, meters
_PICKUP_GAS_TEMP_K: float = 275.0
_PICKUP_GAS_PRESSURE_MBAR: float = 0.5e-5        # pickup-cell pressure
_K_B: float = 1.381e-23                          # J/K (legacy local copy; matches constants.K_B)


# ===========================================================================
# Public functions
# ===========================================================================
def mean_droplet_size(
    p_source_mbar: float,
    T_source_K: float,
    nozzle_diameter_um: float = _DEFAULT_NOZZLE_DIAMETER_UM,
) -> tuple[float, float]:
    """Mean droplet size and radius for a given He source.

    Direct port of ``get_dropletsize.m``. Empirical correlation:

    .. math::

        \\langle N \\rangle = k_1 \\cdot p^{k_2} \\cdot T^{k_3} \\cdot d^{k_4}

    with ``k1=4e5, k2=0.97, k3=-3.88, k4=2``. The radius assumes a spherical
    droplet at 0.8 of bulk He density.

    Parameters
    ----------
    p_source_mbar : float
        Source (nozzle stagnation) pressure in **bar**. The unit is bar
        despite the argument name; see the module docstring.
    T_source_K : float
        Source temperature in Kelvin.
    nozzle_diameter_um : float, optional
        Nozzle diameter in micrometers. Default 5 um.

    Returns
    -------
    N_mean : float
        Mean number of He atoms per droplet.
    R_mean : float
        Mean droplet radius in Angstrom.
    """
    N_mean = _K1 * (p_source_mbar ** _K2) * (T_source_K ** _K3) * (nozzle_diameter_um ** _K4)
    R_mean = (3.0 / (4.0 * np.pi * _RHO_DROPLET)) ** (1.0 / 3.0) * N_mean ** (1.0 / 3.0)
    return N_mean, R_mean


def droplet_radius_from_N(N: np.ndarray | float) -> np.ndarray | float:
    """Convert droplet size N to droplet radius in Angstrom.

    Uses the same density assumption as :func:`mean_droplet_size`
    (0.8 of bulk He density, ~0.0175 atoms/A^3).
    """
    return (3.0 / (4.0 * np.pi * _RHO_DROPLET)) ** (1.0 / 3.0) * np.asarray(N) ** (1.0 / 3.0)


def sample_droplet_sizes(
    cfg: SimConfig,
    *,
    reduced_crosssection: bool = False,
    nozzle_diameter_um: float = _DEFAULT_NOZZLE_DIAMETER_UM,
    E_solv_meV: float = _DEFAULT_E_SOLV_meV,
    rng: np.random.Generator | None = None,
    oversample_factor: int = 10,
    max_retries: int = 3,
) -> np.ndarray:
    """Sample helium-droplet sizes for ``cfg.num_molecules`` simulated molecules.

    Generates ``oversample_factor * num_molecules`` raw samples from a
    log-normal distribution (mean from :func:`mean_droplet_size`, width
    delta=0.625, Kornilov 2009), simulates I2 pickup with evaporation
    cooling, and returns only droplets that picked up exactly one I2
    molecule. This matches the legacy ``generate_droplet_sizes.m``
    behaviour and is what experiments actually observe.

    For cold sources (large droplets), most droplets pick up multiple
    molecules and the single-pickup yield is low. The function
    automatically retries with a larger oversample factor up to
    ``max_retries`` times before raising.

    Parameters
    ----------
    cfg : SimConfig
        Used for ``num_molecules``, ``p_source_mbar``, ``T_source_K``, and
        ``seed``.
    reduced_crosssection : bool, optional
        If True, use the
        kinetic-energy-dissipation-reduced pickup cross section instead of
        the geometric one. Default False, matching the legacy preset.
    nozzle_diameter_um : float, optional
        Override the default nozzle diameter (5 um).
    E_solv_meV : float, optional
        Dopant solvation energy in meV (used for the reduced cross
        section threshold). Default 14 meV (matches legacy MATLAB and
        thesis figure 3.2). The thesis *text* says 30 meV for iodine but
        that value does not reproduce the thesis *figure* -- the inconsistency
        is documented in docs/matlab_port/migration_log.md (tag thesis-final). Pass `E_solv_meV=30.0`
        explicitly if you want to follow the thesis text instead.
    rng : np.random.Generator, optional
        Provide a numpy RNG for reproducibility. If None, build one from
        ``cfg.seed``.
    oversample_factor : int, optional
        How many raw samples to generate per requested molecule before the
        pickup simulation prunes them. Default 10. For cold sources where
        multi-pickup dominates, the function will automatically grow this
        up to ``max_retries`` times.
    max_retries : int, optional
        Maximum number of times to grow oversample_factor (each by 4x)
        when single-pickup yield is too low. Default 3 (-> up to 640x).

    Returns
    -------
    N : np.ndarray, shape (num_molecules,)
        Sampled droplet sizes (numbers of He atoms).

    Raises
    ------
    ValueError
        If after `max_retries` we still can't produce enough single-pickup
        droplets.
    """
    if rng is None:
        rng = np.random.default_rng(cfg.seed)

    N_mean, _ = mean_droplet_size(
        cfg.p_source_mbar, cfg.T_source_K, nozzle_diameter_um,
    )

    # Log-normal parameter mu derived from N_mean and delta
    # (matches MATLAB: mu = log(N_mean) - delta^2/2)
    mu = np.log(N_mean) - _LOGNORMAL_DELTA ** 2 / 2.0
    delta = _LOGNORMAL_DELTA

    factor = oversample_factor
    for attempt in range(max_retries + 1):
        oversample = max(cfg.num_molecules * factor, 10_000)
        N_raw = rng.lognormal(mean=mu, sigma=delta, size=oversample)
        try:
            return _simulate_pickup(
                N_raw,
                num_target=cfg.num_molecules,
                reduced_crosssection=reduced_crosssection,
                E_solv_meV=E_solv_meV,
                rng=rng,
            )
        except ValueError:
            if attempt == max_retries:
                raise
            factor *= 4   # try harder on the next round


# ===========================================================================
# Pickup simulation
# ===========================================================================
def _droplet_radius_m(N: np.ndarray) -> np.ndarray:
    """Droplet radius in meters (used inside the pickup-cell simulation)."""
    return (3.0 * N / (4.0 * np.pi * _DROPLET_DENSITY_PER_M3)) ** (1.0 / 3.0)


def _impact_parameter_threshold_m(
    N: np.ndarray,
    E_solv_meV: float = _DEFAULT_E_SOLV_meV,
) -> np.ndarray:
    """Threshold impact parameter beyond which kinetic energy can't dissipate
    enough for the dopant to be retained.

    Port of MATLAB ``b_thresh``.  Uses ``np.maximum(..., 0)`` only at the
    end (after the sqrt argument); for arguments that go negative this
    returns 0 (small droplets cannot capture the dopant).

    Parameters
    ----------
    N : np.ndarray
        Droplet sizes.
    E_solv_meV : float, optional
        Dopant solvation energy in meV. Default 30 (thesis value for I2).
    """
    R = _droplet_radius_m(N)
    E_kin_0 = _E_KIN_THERMAL_meV + E_solv_meV
    inside = (
        R ** 2
        - _MEAN_FREE_PATH_M ** 2
        / (4.0 * _REL_ENERGY_LOSS_PER_COLLISION ** 2)
        * np.log(E_solv_meV / E_kin_0) ** 2
    )
    return np.sqrt(np.maximum(inside, 0.0))


def _pickup_cross_section_m2(
    N: np.ndarray,
    reduced: bool,
    E_solv_meV: float = _DEFAULT_E_SOLV_meV,
) -> np.ndarray:
    """Geometric or reduced pickup cross section, in m^2."""
    if reduced:
        return np.pi * _impact_parameter_threshold_m(N, E_solv_meV) ** 2
    return np.pi * _droplet_radius_m(N) ** 2


def _evaporation_per_pickup(k: np.ndarray, N: np.ndarray) -> np.ndarray:
    """Number of He atoms lost when a droplet picks up its k-th molecule.

    Port of MATLAB ``num_evap``. The k>1 branch adds extra evaporation
    from the kinetic energy of the second-and-later dopants.

    `num_evap` returns negative numbers because the chemical potential ``mu``
    is negative and the evaporation reduces N -- matches MATLAB.

    Parameters
    ----------
    k : array
        Pickup count for each droplet (1-based, integer).
    N : array
        Current droplet size for each droplet.

    Returns
    -------
    delta_N : array
        Change in N due to evaporation (negative values).
    """
    # chemical potential in Kelvin (Yang et al., 2022)
    mu = -7.21 + 17.71 * N ** (-1.0 / 3.0) - 5.95 * N ** (-2.0 / 3.0)
    T_K = _PICKUP_GAS_TEMP_K
    base = T_K / mu
    extra = (k > 1) * (T_K * 5.0 / 2.0) / mu
    return base + extra


def _simulate_pickup(
    N_raw: np.ndarray,
    *,
    num_target: int,
    reduced_crosssection: bool,
    rng: np.random.Generator,
    E_solv_meV: float = _DEFAULT_E_SOLV_meV,
) -> np.ndarray:
    """Run the pickup-cell simulation on raw log-normal samples.

    Each iteration represents one "round trip" through a portion of the
    pickup region. Droplets that have picked up exactly one molecule are
    moved to the "completed" list; droplets that get destroyed (N<=0
    after evaporation) are dropped; the rest continue to the next round.

    Parameters
    ----------
    N_raw : np.ndarray
        Raw log-normal samples to feed into the pickup-cell simulation.
    num_target : int
        Number of one-pickup droplets to return.
    reduced_crosssection : bool
        Use kinetic-energy-dissipation-reduced cross section.
    rng : np.random.Generator
        Reproducible RNG.
    E_solv_meV : float, optional
        Dopant solvation energy in meV. Default 14.

    Returns
    -------
    np.ndarray
        ``num_target`` one-pickup droplet sizes.

    Raises
    ------
    ValueError
        If fewer than ``num_target`` droplets picked up exactly one molecule.
    """
    n_gas = _PICKUP_GAS_PRESSURE_MBAR * 100.0 / (_PICKUP_GAS_TEMP_K * _K_B)
    a = _PICKUP_REGION_LENGTH_M

    # Working arrays (mutated each round)
    samples = np.asarray(N_raw, dtype=float).copy()
    total_pickup = np.zeros_like(samples)

    completed_samples: list[np.ndarray] = []
    completed_pickups: list[np.ndarray] = []

    iter_id = 1
    max_pickup = 1
    max_iters = 100   # safety guard

    while samples.size > 0 and total_pickup.max(initial=0) < max_pickup:
        if iter_id > max_iters:
            break

        # 1. Probability of pickup this round (matches MATLAB)
        sigma = _pickup_cross_section_m2(
            samples, reduced=reduced_crosssection, E_solv_meV=E_solv_meV,
        )
        p_pickup = a * n_gas * sigma

        pickup_event = rng.random(samples.shape) < p_pickup
        total_pickup = total_pickup + pickup_event

        # 2. Evaporate He atoms from droplets that just picked up
        delta_N = _evaporation_per_pickup(total_pickup, samples) * pickup_event
        new_samples = samples + delta_N

        # 3. Drop droplets that got destroyed (N <= 0)
        alive = new_samples > 0
        new_samples = new_samples[alive]
        total_pickup = total_pickup[alive]

        # 4. Move droplets that did *not* pick up this round to "completed"
        no_pickup_this_round = total_pickup == iter_id - 1
        completed_samples.append(new_samples[no_pickup_this_round])
        completed_pickups.append(total_pickup[no_pickup_this_round])

        # 5. Carry the rest forward
        new_samples = new_samples[~no_pickup_this_round]
        total_pickup = total_pickup[~no_pickup_this_round]

        samples = new_samples
        iter_id += 1

    # Catch any remaining samples that hit max_pickup during the last round.
    completed_samples.append(samples)
    completed_pickups.append(total_pickup)

    all_samples = np.concatenate(completed_samples)
    all_pickups = np.concatenate(completed_pickups)

    one_pickup = all_samples[all_pickups == 1]

    if one_pickup.size < num_target:
        # Refuse to silently truncate.
        raise ValueError(
            f"only {one_pickup.size} droplets picked up exactly one molecule "
            f"out of {N_raw.size} initial samples (target {num_target}); "
            "increase the oversampling factor."
        )
    return one_pickup[:num_target]
