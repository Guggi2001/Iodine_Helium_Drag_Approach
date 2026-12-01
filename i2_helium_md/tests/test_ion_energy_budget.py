"""The ion energy budget of ``plot_detection_summary``.

The 5-term ledger ``E_kin + E_pot + E_dissip + E_mass_transfer + E_int``
(docs/physics.md §4) over the MD window and the same five terms at
detection, with the stage-boundary and total residuals. Energies are per molecule: the sum over all 2N ions
(droplet-retained ones included, the ledger is a conservation check, not the
detected-observable selection) divided by N, the convention of
``ion_energy_totals``.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from tests import test_tier2_confirmation as t2c  # noqa: E402  (builders)

from i2_helium_md.postprocess.diagnostics.energy_balance import (  # noqa: E402
    detected_energy_totals,
    ion_energy_totals,
)
from scripts.post_processing.diagnostics import plot_detection_summary as pds  # noqa: E402

RUNS = Path(__file__).resolve().parents[1] / "data" / "runs"
TERMS = ("E_kin", "E_pot", "E_dissip", "E_mass_transfer", "E_int")


def _detection(values_per_term):
    """Synthetic DetectionResult for 2 molecules (4 ions) with given ledger arrays."""
    det = t2c.make_detection(
        n_detected=[1.0, 2.0, 3.0, 4.0],
        state_reason=["frozen", "frozen", "frozen", "droplet_retained"],
        ke_eV=values_per_term["E_kin"],
    )
    return dataclasses.replace(det, **{
        f"{k}_detected_eV": np.asarray(v, dtype=float)
        for k, v in values_per_term.items() if k != "E_kin"
    })


_VALUES = {
    "E_kin": [0.1, 0.2, 0.3, 0.4],
    "E_pot": [1.0, 0.0, 0.5, 0.5],
    "E_dissip": [2.0, 2.0, 1.0, 1.0],
    "E_mass_transfer": [0.01, 0.02, 0.03, 0.04],
    "E_int": [0.0, 0.1, 0.0, 0.1],
}


def _ion(n_mol=2, n_t=4):
    """Synthetic ion checkpoint whose ledger moves E_pot into E_dissip,
    stored every 0.16 ps."""
    m = 2 * n_mol
    frac = np.linspace(0.0, 1.0, n_t)
    e_pot = np.tile(1.0 - 0.9 * frac, (m, 1))
    e_dis = np.tile(0.8 * frac, (m, 1))
    e_kin = np.tile(0.1 * frac, (m, 1))
    zeros = np.zeros((m, n_t))
    return SimpleNamespace(
        num_molecules=n_mol, time_ps=0.16 * np.arange(n_t),
        E_kin_eV=e_kin, E_pot_eV=e_pot, E_dissip_eV=e_dis,
        E_mass_transfer_eV=zeros, E_int_eV=zeros.copy(),
    )


def _fig_text(fig):
    return " ".join(t.get_text() for ax in fig.axes for t in ax.texts) + " " + \
        " ".join(t.get_text() for t in fig.texts) + " " + \
        " ".join(ax.get_title() for ax in fig.axes)


# ---------------------------------------------------------------------------
# detected_energy_totals: analytic sums, so the tolerance is float round-off
# ---------------------------------------------------------------------------
def test_detected_totals_are_per_molecule_sums_over_all_ions():
    tot = detected_energy_totals(_detection(_VALUES))
    for k in TERMS:
        assert getattr(tot, f"{k}_eV") == pytest.approx(sum(_VALUES[k]) / 2, abs=1e-12)
    assert tot.E_system_eV == pytest.approx(
        sum(sum(v) for v in _VALUES.values()) / 2, abs=1e-12)
    assert tot.detection_time_ps == pytest.approx(8.53e6)


def test_detected_totals_include_retained_ions():
    """The last ion is droplet_retained; dropping it would change E_kin."""
    tot = detected_energy_totals(_detection(_VALUES))
    assert tot.E_kin_eV == pytest.approx((0.1 + 0.2 + 0.3 + 0.4) / 2, abs=1e-12)


# ---------------------------------------------------------------------------
# Real-data wiring check: the detection stage continues the MD ledger exactly
# ---------------------------------------------------------------------------
@pytest.mark.skipif(not (RUNS / "B2_N1000_s1" / "ion.npz").exists()
                    or not (RUNS / "B2_N1000_s1" / "detection.npz").exists(),
                    reason="thesis member run B2_N1000_s1 not present")
def test_stage_boundary_closes_on_a_thesis_member():
    """Observed |difference| is ~1e-14 eV. The 1e-9 eV bound leaves room for
    float summation over 2000 ions on another machine and is still six orders
    below a miswire, which shows up in meV."""
    from i2_helium_md.simulation.detection_stage import load_detection_result
    from i2_helium_md.simulation.run_directory import RunDirectory

    run = RUNS / "B2_N1000_s1"
    md_end = ion_energy_totals(RunDirectory(run).load_ion()).E_system_eV[-1]
    det = detected_energy_totals(load_detection_result(run / "detection.npz"))
    assert abs(det.E_system_eV - md_end) < 1e-9


@pytest.mark.skipif(not (RUNS / "B2_N6000_pooled" / "detection.npz").exists()
                    or not all((RUNS / f"B2_N1000_s{k}" / "ion.npz").exists()
                               for k in range(1, 7)),
                    reason="thesis pool B2_N6000_pooled or its members not present")
def test_stage_boundary_closes_on_the_thesis_pool():
    """The members' pooled MD end meets the pool's own detection.npz: the
    pooled traces and the pooled detection describe the same ions. Same
    1e-9 eV bound as the member check (summation over 12000 ions)."""
    from i2_helium_md.simulation.detection_stage import load_detection_result

    totals, note = pds._md_totals(RUNS / "B2_N6000_pooled")
    det = detected_energy_totals(load_detection_result(RUNS / "B2_N6000_pooled" / "detection.npz"))
    assert "B2_N1000_s1" in note and "B2_N1000_s6" in note
    assert abs(det.E_system_eV - totals.E_system_eV[-1]) < 1e-9


# ---------------------------------------------------------------------------
# The section
# ---------------------------------------------------------------------------
def test_member_section_shows_window_sampling_and_endpoint():
    fig = pds._section_ion_energy_budget(_detection(_VALUES), ion_energy_totals(_ion()),
                                         dt_ion_ps=0.01)
    text = _fig_text(fig)
    assert len(fig.axes) == 2                      # MD window + detected endpoint
    assert "stored every 0.16 ps (16 × dt_ion = 0.01 ps)" in text
    assert "stage boundary" in text and "total" in text
    plt.close(fig)


def test_sampling_note_without_dt_or_with_a_non_dividing_dt():
    t = 0.16 * np.arange(5)
    assert pds._sampling_note(t, None) == "stored every 0.16 ps"
    assert pds._sampling_note(t, 0.03) == "stored every 0.16 ps (dt_ion = 0.03 ps)"


def test_section_without_traces_shows_endpoint_and_says_the_window_is_missing():
    fig = pds._section_ion_energy_budget(_detection(_VALUES), None)
    text = _fig_text(fig)
    assert len(fig.axes) == 1
    assert "not available" in text
    plt.close(fig)


def test_section_stamps_the_member_note():
    fig = pds._section_ion_energy_budget(_detection(_VALUES), ion_energy_totals(_ion()),
                                         stage_note="read from the members")
    assert "read from the members" in _fig_text(fig)
    plt.close(fig)


def test_run_without_ion_npz_and_no_pool_gives_no_traces(tmp_path):
    assert pds._md_totals(tmp_path) == (None, None)


# ---------------------------------------------------------------------------
# pool_energy_totals: exact linear algebra, so the tolerance is float round-off
# ---------------------------------------------------------------------------
def _split(ion, rows):
    """The sub-checkpoint of the molecules in ``rows`` (both fragments each)."""
    n = ion.num_molecules
    idx = np.r_[rows, np.asarray(rows) + n]
    return SimpleNamespace(
        num_molecules=len(rows), time_ps=ion.time_ps,
        **{k: getattr(ion, k)[idx] for k in
           ("E_kin_eV", "E_pot_eV", "E_dissip_eV", "E_mass_transfer_eV", "E_int_eV")})


def _varied_ion(n_mol=5, n_t=6, seed=3):
    rng = np.random.default_rng(seed)
    shape = (2 * n_mol, n_t)
    return SimpleNamespace(
        num_molecules=n_mol, time_ps=0.16 * np.arange(n_t),
        **{k: rng.normal(size=shape) for k in
           ("E_kin_eV", "E_pot_eV", "E_dissip_eV", "E_mass_transfer_eV", "E_int_eV")})


def test_pooled_traces_equal_the_whole_ensemble():
    """Splitting 5 molecules into members of 2 and 3 and pooling them back
    gives the whole ensemble's traces (unequal N: the weights matter)."""
    from i2_helium_md.postprocess import pool_energy_totals
    whole = _varied_ion()
    parts = [_split(whole, [0, 1]), _split(whole, [2, 3, 4])]
    pooled = pool_energy_totals([ion_energy_totals(p) for p in parts],
                                [p.num_molecules for p in parts])
    ref = ion_energy_totals(whole)
    for k in ("E_kin_eV", "E_pot_eV", "E_dissip_eV", "E_mass_transfer_eV",
              "E_int_eV", "E_system_eV"):
        np.testing.assert_allclose(getattr(pooled, k), getattr(ref, k), rtol=0, atol=1e-12)
    np.testing.assert_array_equal(pooled.time_ps, ref.time_ps)


@pytest.mark.parametrize("change, match", [
    (lambda t: dataclasses.replace(t, time_ps=t.time_ps + 1e-9), "time axis"),
    (lambda t: dataclasses.replace(t, E_int_eV=None), "ion-stage"),
])
def test_pooling_refuses_mismatched_members(change, match):
    from i2_helium_md.postprocess import pool_energy_totals
    a = ion_energy_totals(_varied_ion(seed=1))
    b = change(ion_energy_totals(_varied_ion(seed=2)))
    with pytest.raises(ValueError, match=match):
        pool_energy_totals([a, b], [5, 5])


def test_pooling_refuses_bad_weights():
    from i2_helium_md.postprocess import pool_energy_totals
    a = ion_energy_totals(_varied_ion())
    with pytest.raises(ValueError, match="one N per member"):
        pool_energy_totals([a, a], [5])
    with pytest.raises(ValueError, match="> 0"):
        pool_energy_totals([a, a], [5, 0])
