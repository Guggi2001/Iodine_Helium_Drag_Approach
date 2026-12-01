"""cfg.json migration: fields and values of removed options (handover P5).

Applied by ``RunDirectory.load_cfg`` before a stored config is built. The whole
module goes once no stored run predates the removals (handover P5 Q1).
"""

from __future__ import annotations

from dataclasses import MISSING, dataclass
from typing import Optional

from .drag import DRAG_SURFACE_FIELDS, current_drag_bundle_id
from .sim_config import SimConfig


@dataclass(frozen=True)
class Retired:
    """A ``SimConfig`` field that was removed, as stored ``cfg.json`` files still hold it.

    Attributes
    ----------
    inert : object
        The value at which the option took no effect; a stored field holding it loads.
    ignored_when : (str, object) or None
        ``(switch, value)``: any stored value loads while the field ``switch`` holds
        ``value``, because the option was then never read. ``switch`` is a live
        ``SimConfig`` field or another retired one. None = only ``inert`` loads.
    """

    inert: object
    ignored_when: Optional[tuple[str, object]] = None


#: Removed field -> the values a stored cfg.json may hold for it. Each removal
#: adds its row in the commit that removes the field. The table goes once no
#: stored run predates the removals (handover P5 Q1).
RETIRED_FIELDS: dict[str, Retired] = {
    # Task 3a: the depth-graded exit strip (Production atlas (C) design, off in every thesis run).
    "exit_strip_mode": Retired("off"),
    "exit_strip_v_ref": Retired(9.9, ignored_when=("exit_strip_mode", "off")),
    "exit_strip_exponent": Retired(2.0, ignored_when=("exit_strip_mode", "off")),
    "exit_strip_protect_j0": Retired(1.75, ignored_when=("exit_strip_mode", "off")),
    "exit_strip_width_rungs": Retired(0.75, ignored_when=("exit_strip_mode", "off")),
    "exit_strip_carry_eV": Retired(0.025, ignored_when=("exit_strip_mode", "off")),
    # Task 3b: the CE channel mixture (Production atlas (C) design, off in every thesis run).
    # Tuples are stored as JSON arrays.
    "ce_channel_mode": Retired("off"),
    "ce_channel_weights": Retired([0.3, 0.5, 0.2], ignored_when=("ce_channel_mode", "off")),
    "ce_fraction_f": Retired(0.8, ignored_when=("ce_channel_mode", "off")),
    "ce_channel_sigma_eV": Retired([0.42, 0.31, 0.55], ignored_when=("ce_channel_mode", "off")),
    "ce_single_ker_eV": Retired(0.53, ignored_when=("ce_channel_mode", "off")),
    "ce_q3_partner_mask": Retired(True, ignored_when=("ce_channel_mode", "off")),
    "ce_internal_energy_partition_fractions": Retired(
        None, ignored_when=("ce_channel_mode", "off")),
    # Task 3c: the drag-shell state coupling s(n) (Production atlas §3.5i, off in every thesis run).
    "drag_state_coupling": Retired("off"),
    "state_coupling_R_core_angstrom": Retired(3.2, ignored_when=("drag_state_coupling", "off")),
    "state_coupling_rho_shell_per_A3": Retired(0.03, ignored_when=("drag_state_coupling", "off")),
    # Task 4: the E2 relaxation stage (C1). Production skips it since 2026-09-30; the
    # production thesis cfgs store relaxation_time_ps 8000 and landau_gated_drag with it off.
    "relaxation_stage_enabled": Retired(False),
    "relaxation_time_ps": Retired(None, ignored_when=("relaxation_stage_enabled", False)),
    "relaxation_dt_ps": Retired(None, ignored_when=("relaxation_stage_enabled", False)),
    "relaxation_forces": Retired("coulomb", ignored_when=("relaxation_stage_enabled", False)),
    "relaxation_dissipation": Retired("zero_gamma",
                                      ignored_when=("relaxation_stage_enabled", False)),
    # Task 5a: the ensemble-width noise stubs (never built) and the histogram-metric selector
    # (only "wasserstein" was ever implemented).
    "noise_form": Retired("none"),
    "noise_calibration": Retired("hard_sphere_variance", ignored_when=("noise_form", "none")),
    "noise_geometry": Retired("longitudinal", ignored_when=("noise_form", "none")),
    "noise_low_v_behavior": Retired("vanish", ignored_when=("noise_form", "none")),
    "validation_histogram_metric": Retired("wasserstein"),
    # Task 5b: the diagnostic self-bound gate-onset override (never set in a thesis run).
    "gate_onset_override_eV": Retired(None),
    "allow_gate_onset_override": Retired(False),
    # Task 5c: the anchored schedule (read only under mass_scenario
    # "anchored_discrete", a removed value; the thesis cfgs store the defaults).
    "t_star_ps": Retired(5.0),
    "anchor_mode": Retired("time"),
    "anchor_n_final": Retired(14),
    # Task 6b: the low-velocity floor existed for power_law n < 1 only; never read.
    "drag_low_v_floor": Retired(0.0),
    # Task 7a: MATLAB-port scope flags no thesis run sets (each was refused by the
    # drivers); collision modes 1 and 2 were never implemented.
    "effusive_dynamics": Retired(False),
    "single_charge_ionization_allowed": Retired(False),
    "additional_droplet_charges": Retired(0),
    "highly_charged_iodine": Retired(False),
    "custom_DFT_start": Retired(False),
    "hard_sphere_collision_mode": Retired(3),
    "scattering_probability": Retired(0.004, ignored_when=("hard_sphere_collision_mode", 3)),
    # Task 7b: sampler selectors with one stored value. The birth law is the
    # thermal (Boltzmann) sampler, droplet sizes the legacy post-pickup chain.
    "birth_position_law": Retired("boltzmann"),
    "initial_position_margin_angstrom": Retired(0.0),
    "droplet_size_prior": Retired("legacy"),
    "droplet_prior_mean_N": Retired(2000.0, ignored_when=("droplet_size_prior", "legacy")),
    "droplet_prior_delta": Retired(0.625, ignored_when=("droplet_size_prior", "legacy")),
    "droplet_size_sampler_mode": Retired("post_pickup"),
    # Task 7c: the ladder picture, density profile and pickup law with one stored
    # value (several of the other members were never built).
    "ladder_electronic_picture": Retired("statistical_mixture"),
    "helium_density_profile": Retired("erf_complement"),
    "pickup_rate_form": Retired("density_only"),
    "pickup_occupancy_cap": Retired("langmuir"),
    "he_capture_velocity": Retired("at_rest"),
}


#: Their defaults before the defaults became None (handover P5): every stored cfg.json without a drag
#: law holds exactly these, and a stored drag run without one of the keys ran with it.
LEGACY_DRAG_DEFAULTS: dict[str, object] = {
    "drag_form": "linear_cubic",
    "drag_bundle": "CC",
    "drag_spatial_gate": "density_proportional",
    "drag_gate_steepness": 14.2,
}


def migrate_drag_surface(payload: dict, source: object = "cfg.json") -> dict:
    """A stored ``payload`` with the drag surface read as the current defaults read it.

    Without coefficients, each of the four fields must hold its old default (or
    ``None``) and becomes ``None``. With coefficients, a missing key takes its
    old default -- a run without ``drag_bundle`` reads as ``CC``. The
    payload is not modified; the file is never rewritten.

    Raises
    ------
    ValueError
        A field holds another value although the run has no drag coefficients.
    """
    out = dict(payload)
    if out.get("drag_coefficients") is None:
        def is_old_default(name):
            value = out.get(name)
            if name == "drag_bundle":   # pre-rename runs store CC's historical id
                value = current_drag_bundle_id(value)
            return value in (None, LEGACY_DRAG_DEFAULTS[name])

        refused = [f"{name} = {out[name]!r}" for name in DRAG_SURFACE_FIELDS
                   if not is_old_default(name)]
        if refused:
            raise ValueError(f"{source} sets {', '.join(refused)} without drag "
                             "coefficients; the drag surface is all or nothing")
        for name in DRAG_SURFACE_FIELDS:
            out[name] = None
        return out
    for name in DRAG_SURFACE_FIELDS:
        out.setdefault(name, LEGACY_DRAG_DEFAULTS[name])
    return out


#: Live field -> values it can no longer take. A stored run that used one cannot
#: be rebuilt, so it does not load (handover P5).
RETIRED_VALUES: dict[str, tuple] = {
    "mass_scenario": ("anchored_discrete",),   # anchored-schedule, retired 2026-10-13
    # Task 6b: drag forms no thesis law uses (counterfactual instruments).
    "drag_form": ("power_law", "pure_linear", "capped_linear_quadratic", "threshold"),
}


def _stored_or_default(payload: dict, name: str) -> object:
    """``payload[name]``; if absent, the retired field's inert value or the live default."""
    if name in payload:
        return payload[name]
    if name in RETIRED_FIELDS:
        return RETIRED_FIELDS[name].inert
    spec = SimConfig.__dataclass_fields__[name]
    return spec.default if spec.default is not MISSING else spec.default_factory()


def drop_retired_fields(payload: dict, source: object = "cfg.json") -> dict:
    """The stored ``payload`` without its retired fields; refuse ones that took effect.

    Parameters
    ----------
    payload : dict
        A parsed ``cfg.json``. It is not modified.
    source : object
        Named in the error message (the file or run directory).

    Returns
    -------
    dict
        ``payload`` minus every key of :data:`RETIRED_FIELDS`.

    Raises
    ------
    ValueError
        A retired field holds a value other than its inert one while its
        ``ignored_when`` condition does not hold, or a field holds one of its
        :data:`RETIRED_VALUES`; the message names every such field with its
        value (the option is gone, so the run cannot be rebuilt).
    """
    refused = []
    for name, entry in RETIRED_FIELDS.items():
        if name not in payload or payload[name] == entry.inert:
            continue
        if entry.ignored_when is not None:
            switch, off = entry.ignored_when
            if _stored_or_default(payload, switch) == off:
                continue
            refused.append(f"{name} = {payload[name]!r} (loads only at {entry.inert!r} "
                           f"or with {switch} = {off!r})")
        else:
            refused.append(f"{name} = {payload[name]!r} (loads only at {entry.inert!r})")
    for name, values in RETIRED_VALUES.items():
        if name in payload and payload[name] in values:
            refused.append(f"{name} = {payload[name]!r} (a removed value)")
    if refused:
        raise ValueError(f"{source} uses removed options: " + "; ".join(refused))
    return {k: v for k, v in payload.items() if k not in RETIRED_FIELDS}
