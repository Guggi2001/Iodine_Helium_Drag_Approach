"""Merging member checkpoints into one pool (``simulation/pooling.py``).

Pooled ion order (spec 2026-12-01-merged-thesis-pools-design.md): member ``k``
of ``K``, member ion ``i`` of ``2N`` -> ``k*N + i`` for the first fragment
(``i < N``), ``K*N + k*N + (i - N)`` for the second; per-molecule arrays in
member order. The same order as ``battery.pool_members`` for detection, so
ion ``i`` is one ion in every pooled artifact and ``(i, i + K*N)`` a pair.
Two real smoke members (N = 4) are the fixtures; every comparison is exact.
"""

from __future__ import annotations

import dataclasses
import warnings

import numpy as np
import pytest

from i2_helium_md.simulation import pooling
from i2_helium_md.simulation.battery import pool_members, run_member
from i2_helium_md.simulation.detection_stage import (
    load_detection_result,
    save_detection_result,
)
from i2_helium_md.simulation.pooling import (
    PoolMergeError,
    merge_ion,
    merge_neutral,
    merge_stage1_events,
    pool_order,
    verify_pool,
)
from i2_helium_md.simulation.run_directory import RunDirectory
from i2_helium_md.simulation.stage1_events import (
    KIND_SHED,
    STAGE1_EVENTS_FILENAME,
    Stage1EventLog,
    load_stage1_events,
    save_stage1_events,
)
from tests.test_battery import smoke_cfg

N = 4


@pytest.fixture(scope="module")
def member_dirs(tmp_path_factory):
    root = tmp_path_factory.mktemp("members")
    dirs = [root / f"B2_N{N}_s1", root / f"B2_N{N}_s2"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for d, m in zip(dirs, ("s1", "s2")):
            run_member(smoke_cfg(m), d, smoke=True)
    return dirs


@pytest.fixture(scope="module")
def ions(member_dirs):
    return [RunDirectory(d).load_ion() for d in member_dirs]


@pytest.fixture(scope="module")
def neutrals(member_dirs):
    return [RunDirectory(d).load_neutral() for d in member_dirs]


@pytest.fixture(scope="module")
def logs(member_dirs):
    return [load_stage1_events(d / STAGE1_EVENTS_FILENAME) for d in member_dirs]


def _per_ion_fields(ckpt):
    two_n = 2 * int(ckpt.num_molecules)
    return [f.name for f in dataclasses.fields(ckpt)
            if np.ndim(getattr(ckpt, f.name)) >= 1
            and np.shape(getattr(ckpt, f.name))[0] == two_n]


def test_pool_order_matches_the_documented_map():
    member, ion = pool_order(3, 2)
    assert member.tolist() == [0, 0, 1, 1, 2, 2, 0, 0, 1, 1, 2, 2]
    assert ion.tolist() == [0, 1, 0, 1, 0, 1, 2, 3, 2, 3, 2, 3]


def test_merged_ion_reorders_every_per_ion_field(ions):
    merged = merge_ion(ions)
    assert merged.num_molecules == 2 * N
    np.testing.assert_array_equal(merged.time_ps, ions[0].time_ps)
    names = _per_ion_fields(ions[0])
    assert "n_shell" in names and "positions_x" in names
    for name in names:
        for k, member in enumerate(ions):
            for m in range(N):
                np.testing.assert_array_equal(getattr(merged, name)[k * N + m],
                                              getattr(member, name)[m], err_msg=name)
                np.testing.assert_array_equal(getattr(merged, name)[2 * N + k * N + m],
                                              getattr(member, name)[m + N], err_msg=name)


def test_merged_ion_concatenates_per_molecule_fields(ions):
    merged = merge_ion(ions)
    np.testing.assert_array_equal(
        merged.b_ion_outside, np.concatenate([i.b_ion_outside for i in ions]))
    assert merged.mass_scenario == ions[0].mass_scenario


def test_merged_neutral_reorders_like_ion(neutrals):
    merged = merge_neutral(neutrals)
    assert merged.num_molecules == 2 * N
    for name in ("r0", "E_initial_eV"):
        np.testing.assert_array_equal(getattr(merged, name),
                                      np.concatenate([getattr(n, name) for n in neutrals]))
    member, ion = pool_order(2, N)
    for name in ("positions_x", "droplet_radii", "L_droplet_eV_ps"):
        want = np.stack([getattr(neutrals[k], name)[i] for k, i in zip(member, ion)])
        np.testing.assert_array_equal(getattr(merged, name), want, err_msg=name)


def _log(event_ions, crossing_ions, n=N, dt=0.01):
    """Hand-built event log (sheds at steps 1, 2, ...; outward crossings):
    the 0.5 ps smoke members record none."""
    e, c = np.asarray(event_ions, np.int64), np.asarray(crossing_ions, np.int64)
    return Stage1EventLog(
        num_atoms=2 * n, dt_ps=dt, event_ion=e, event_step=np.arange(1, e.size + 1),
        event_time_ps=dt * np.arange(e.size, dtype=float), event_kind=np.full(e.size, KIND_SHED, np.int8),
        event_n_before=np.full(e.size, 5, np.int16), event_n_after=np.full(e.size, 4, np.int16),
        event_x_angstrom=np.arange(e.size, dtype=float), event_y_angstrom=np.zeros(e.size),
        event_z_angstrom=np.zeros(e.size), event_depth_angstrom=-np.ones(e.size),
        crossing_ion=c, crossing_step=np.arange(1, c.size + 1),
        crossing_time_ps=dt * np.arange(c.size, dtype=float), crossing_direction=np.ones(c.size, np.int8))


def test_merged_events_map_ions_and_keep_steps():
    logs = [_log([0, 5, 7], [3]), _log([1, 4], [0, 6])]
    merged = merge_stage1_events(logs, N)
    # member 1 ion 4 (second fragment of molecule 0) -> 2N + N + 0 = 12
    assert merged.event_ion.tolist() == [0, 9, 11, 5, 12]
    assert merged.crossing_ion.tolist() == [3, 4, 14]
    assert merged.num_atoms == 4 * N
    assert merged.dt_ps == logs[0].dt_ps
    member, ion = pool_order(2, N)
    to_pool = {(int(k), int(i)): p for p, (k, i) in enumerate(zip(member, ion))}
    rows = 0
    for k, log in enumerate(logs):
        for prefix in ("event_", "crossing_"):
            count = getattr(log, prefix + "ion").size
            start = sum(getattr(logs[j], prefix + "ion").size for j in range(k))
            sl = slice(start, start + count)
            for f in dataclasses.fields(log):
                if not f.name.startswith(prefix):
                    continue
                got = getattr(merged, f.name)[sl]
                want = getattr(log, f.name)
                if f.name == prefix + "ion":
                    want = np.array([to_pool[(k, int(i))] for i in want], dtype=got.dtype)
                np.testing.assert_array_equal(got, want, err_msg=f.name)
        rows += log.event_ion.size
    assert merged.event_ion.size == rows


def test_merge_matches_pool_members_order(member_dirs, ions):
    """A droplet-retained ion keeps its handover state at detection, so its
    final velocity in ion.npz equals vx_detected; with distinct values per
    ion this holds only when the merged ion.npz and the pooled detection.npz
    share one ion order. (The 0.5 ps smoke members retain every ion.)"""
    det = pool_members([load_detection_result(d / "detection.npz") for d in member_dirs])
    ion = merge_ion(ions)
    retained = np.char.startswith(np.asarray(det.state_reason).astype(str), "droplet_retained")
    vx = np.asarray(ion.velocities_final_x)
    assert retained.sum() >= 4 and np.unique(vx[retained]).size == retained.sum()
    np.testing.assert_array_equal(vx[retained], np.asarray(det.vx_detected)[retained])


def test_merge_refuses_differing_time_axes(ions):
    other = dataclasses.replace(ions[1], time_ps=ions[1].time_ps + 1e-9)
    with pytest.raises(PoolMergeError, match="time_ps"):
        merge_ion([ions[0], other])


def test_merge_refuses_differing_settings(ions, logs):
    other = dataclasses.replace(ions[1], mass_scenario="fixed")
    with pytest.raises(PoolMergeError, match="mass_scenario"):
        merge_ion([ions[0], other])
    with pytest.raises(PoolMergeError, match="dt_ps"):
        merge_stage1_events([logs[0], dataclasses.replace(logs[1], dt_ps=0.02)], N)


def test_merge_refuses_a_measured_temperature_diagnostic(ions):
    td = np.array(ions[1].temperature_diagnostic, copy=True)
    td[0, 0] = 1.0
    with pytest.raises(PoolMergeError, match="temperature_diagnostic"):
        merge_ion([ions[0], dataclasses.replace(ions[1], temperature_diagnostic=td)])


def test_merge_refuses_an_unknown_field(ions, monkeypatch):
    monkeypatch.setattr(pooling, "_ION_PER_ION",
                        tuple(f for f in pooling._ION_PER_ION if f != "n_shell"))
    with pytest.raises(PoolMergeError, match="no merge rule for n_shell"):
        merge_ion(ions)


def test_merge_refuses_unequal_n(ions):
    with pytest.raises(PoolMergeError, match="num_molecules"):
        merge_ion([ions[0], dataclasses.replace(ions[1], num_molecules=N - 1)])


# --- verify_pool: a written pool against its members --------------------------
def _write_pool(member_dirs, out, *, ion_change=None, log_change=None):
    """Merge the members into ``out`` as the battery will; the optional
    callbacks corrupt the merged ion checkpoint or event log first."""
    cfg = RunDirectory(member_dirs[0]).load_cfg()
    run = RunDirectory(out)
    run.save_cfg(dataclasses.replace(cfg, num_molecules=cfg.num_molecules * len(member_dirs)))
    run.save_neutral(merge_neutral([RunDirectory(d).load_neutral() for d in member_dirs]))
    ion = merge_ion([RunDirectory(d).load_ion() for d in member_dirs])
    run.save_ion(ion_change(ion) if ion_change else ion)
    log = merge_stage1_events([load_stage1_events(d / STAGE1_EVENTS_FILENAME)
                               for d in member_dirs], N)
    save_stage1_events(log_change(log) if log_change else log, out / STAGE1_EVENTS_FILENAME)
    save_detection_result(pool_members([load_detection_result(d / "detection.npz")
                                        for d in member_dirs]), out / "detection.npz")
    return out


def test_a_correct_pool_verifies(member_dirs, tmp_path):
    assert verify_pool(_write_pool(member_dirs, tmp_path / "pool"), member_dirs,
                       sample=2 * N) is None


def test_a_swapped_fragment_block_is_caught(member_dirs, tmp_path):
    def swap(ion):
        x = np.array(ion.positions_x, copy=True)
        x[:2 * N], x[2 * N:] = ion.positions_x[2 * N:], ion.positions_x[:2 * N]
        return dataclasses.replace(ion, positions_x=x)
    out = _write_pool(member_dirs, tmp_path / "pool", ion_change=swap)
    with pytest.raises(PoolMergeError, match="positions_x"):
        verify_pool(out, member_dirs, sample=2 * N)


def test_a_spurious_event_is_caught(member_dirs, tmp_path):
    """One shed on pooled ion 0 that no member recorded (the smoke members
    record none): the sampled rows or the n_shell replay must disagree."""
    def add(log):
        extra = _log([0], [], n=log.num_atoms // 2, dt=log.dt_ps)
        return dataclasses.replace(log, **{
            f.name: np.concatenate([getattr(log, f.name), getattr(extra, f.name)])
            for f in dataclasses.fields(log) if f.name.startswith("event_")})
    out = _write_pool(member_dirs, tmp_path / "pool", log_change=add)
    with pytest.raises(PoolMergeError, match="event|crossing|replay"):
        verify_pool(out, member_dirs, sample=2 * N)


def test_a_broken_stage_boundary_is_caught(member_dirs, tmp_path):
    """+1 meV on one ion's final E_kin: below every per-field check of the
    sample only if that ion is not sampled, so the sample is set to one
    molecule elsewhere; the ledger check must still see it."""
    def nudge(ion):
        e = np.array(ion.E_kin_eV, copy=True)
        e[N - 1, -1] += 1e-3
        return dataclasses.replace(ion, E_kin_eV=e)
    out = _write_pool(member_dirs, tmp_path / "pool", ion_change=nudge)
    with pytest.raises(PoolMergeError, match="stage boundary"):
        verify_pool(out, member_dirs, sample=0)
