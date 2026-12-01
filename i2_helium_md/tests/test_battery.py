"""Battery module: run directories are run, skipped or refused, never overwritten."""

from __future__ import annotations

import dataclasses
import json
import os
import shutil
import warnings
from pathlib import Path

import numpy as np
import pytest

from i2_helium_md.presets import (
    THESIS_PRESETS,
    drag_effective_B3,
    drag_production_B2,
    same_model,
)
from i2_helium_md.simulation import battery
from i2_helium_md.simulation.battery import (
    ARTIFACTS,
    DETECTION_ONLY_POOL_ARTIFACTS,
    LOCK_NAME,
    POOL_ARTIFACTS,
    POOL_MANIFEST,
    RunDirectoryMismatch,
    pool_battery,
    pool_members,
    run_battery,
    run_member,
    verify_handover_alignment,
)
from i2_helium_md.simulation.detection_stage import DetectionResult, load_detection_result
from i2_helium_md.simulation.pooling import PoolMergeError, verify_pool
from i2_helium_md.simulation.run_directory import RunDirectory

pytestmark = pytest.mark.filterwarnings("ignore::RuntimeWarning")

RUNS = Path(__file__).resolve().parents[1] / "data" / "runs"


def smoke_cfg(member="s1", build=drag_production_B2, **overrides):
    return build(member, num_molecules=4, ion_simulation_time=0.5, **overrides)


def contents(run_dir):
    return {p.name: p.read_bytes() for p in run_dir.iterdir() if p.is_file()}


def mtimes(run_dir):
    return {p.name: p.stat().st_mtime_ns for p in run_dir.iterdir()}


@pytest.fixture(scope="module")
def finished(tmp_path_factory):
    """One finished smoke member; tests that change it work on a copy."""
    run_dir = tmp_path_factory.mktemp("finished") / "B2_N4_s1"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        run_member(smoke_cfg(), run_dir, smoke=True)
    return run_dir


@pytest.fixture
def member_dir(finished, tmp_path):
    return Path(shutil.copytree(finished, tmp_path / "member"))


# --- run_member --------------------------------------------------------------

def test_smoke_member_writes_every_artifact(finished):
    assert ARTIFACTS == ("cfg.json", "neutral.npz", "ion.npz", "stage1_events.npz",
                         "detection.npz")
    assert {p.name for p in finished.iterdir()} == set(ARTIFACTS)
    assert load_detection_result(finished / "detection.npz").num_molecules == 4
    assert same_model(RunDirectory(finished).load_cfg(), smoke_cfg()) == []


def test_complete_member_is_skipped(member_dir):
    before = mtimes(member_dir)
    assert run_member(smoke_cfg(), member_dir, smoke=True) == member_dir
    assert mtimes(member_dir) == before


def test_extra_entries_are_ignored(member_dir):
    (member_dir / "figures").mkdir()
    run_member(smoke_cfg(), member_dir, smoke=True)


def test_different_model_is_refused_and_untouched(member_dir):
    before = contents(member_dir)
    with pytest.raises(RunDirectoryMismatch, match="evap_rrk_dof"):
        run_member(smoke_cfg(evap_rrk_dof=10.0), member_dir, smoke=True)
    assert contents(member_dir) == before


@pytest.mark.parametrize("missing", ARTIFACTS)
def test_partial_directory_is_refused(member_dir, missing):
    (member_dir / missing).unlink()
    before = contents(member_dir)
    with pytest.raises(RunDirectoryMismatch, match=missing):
        run_member(smoke_cfg(), member_dir, smoke=True)
    assert contents(member_dir) == before


@pytest.mark.parametrize("truncated", [a for a in ARTIFACTS if a.endswith(".npz")])
@pytest.mark.parametrize("keep", [0, 300])
def test_a_file_cut_off_by_a_crash_is_refused(member_dir, truncated, keep):
    path = member_dir / truncated
    path.write_bytes(path.read_bytes()[:keep])
    with pytest.raises(RunDirectoryMismatch, match=f"{member_dir.name}.*{truncated}"):
        run_member(smoke_cfg(), member_dir, smoke=True)


def test_a_corrupt_cfg_is_refused_with_its_path(member_dir):
    (member_dir / "cfg.json").write_text('{"num_mol', encoding="utf-8")
    with pytest.raises(RunDirectoryMismatch, match=f"{member_dir.name}.*cfg.json"):
        run_member(smoke_cfg(), member_dir, smoke=True)


@pytest.mark.parametrize("complete", [True, False])
def test_a_directory_claimed_by_another_process_is_refused(member_dir, tmp_path, complete):
    run_dir = member_dir if complete else tmp_path / "new"
    run_dir.mkdir(exist_ok=True)
    (run_dir / LOCK_NAME).touch()
    before = contents(run_dir)
    with pytest.raises(RunDirectoryMismatch, match=LOCK_NAME):
        run_member(smoke_cfg(), run_dir, smoke=True)
    assert contents(run_dir) == before


def test_a_run_finished_while_waiting_for_the_claim_is_not_overwritten(member_dir):
    """Another process finished it between the first check and the claim."""
    with battery.claimed(member_dir, smoke_cfg(), ARTIFACTS) as start:
        assert not start


def test_a_failed_run_releases_its_claim(tmp_path, monkeypatch):
    def fail(*args, **kwargs):
        raise OSError("disk full")

    monkeypatch.setattr(battery, "run_neutral_propagation", fail)
    with pytest.raises(OSError, match="disk full"):
        run_member(smoke_cfg(), tmp_path / "m", smoke=True)
    assert [p.name for p in (tmp_path / "m").iterdir()] == ["cfg.json"]


def test_a_list_override_is_the_same_model_on_the_second_call(tmp_path):
    cfg = smoke_cfg(tabulated_ladder_rungs_eV=list(
        drag_production_B2().tabulated_ladder_rungs_eV))
    run_member(cfg, tmp_path / "m", smoke=True)
    run_member(cfg, tmp_path / "m", smoke=True)


def test_historical_bundle_label_is_the_same_model(member_dir):
    b3 = smoke_cfg(build=drag_effective_B3)
    RunDirectory(member_dir).save_cfg(dataclasses.replace(
        b3, drag_bundle="LQ",
        drag_coefficients=dataclasses.replace(b3.drag_coefficients, bundle_id="LQ")))
    before = contents(member_dir)
    run_member(b3, member_dir, smoke=True)
    assert contents(member_dir) == before


def test_production_run_refuses_a_window_that_misses_the_handover(tmp_path):
    with pytest.raises(ValueError, match="500"):
        run_member(smoke_cfg(), tmp_path / "m")
    assert not (tmp_path / "m").exists()


def test_thesis_handover_alignment():
    assert verify_handover_alignment(drag_production_B2()) == (50001, 16)


def test_handover_alignment_refuses_another_stride():
    with pytest.raises(ValueError, match="stride"):
        verify_handover_alignment(drag_production_B2(num_molecules=500))


# --- run_battery -------------------------------------------------------------

def test_failure_stops_new_members_and_names_it(member_dir, tmp_path):
    first, third = tmp_path / "first", tmp_path / "third"
    cfgs = {first: smoke_cfg("s2"), member_dir: smoke_cfg(evap_rrk_dof=10.0),
            third: smoke_cfg("s3")}
    with pytest.raises(RuntimeError, match=rf"^failed: {member_dir.name}: ") as failure:
        run_battery(cfgs, concurrency=1, smoke=True)
    assert isinstance(failure.value.__cause__, RunDirectoryMismatch)
    assert all((first / name).is_file() for name in ARTIFACTS)
    assert not third.exists()


def test_parallel_battery_finishes_started_members_and_starts_no_more(member_dir, tmp_path):
    """One slot fails at once while the other still runs: queued members stay unstarted."""
    dirs = [tmp_path / f"m{k}" for k in range(3)]
    slow = drag_production_B2("s2", num_molecules=1000, ion_simulation_time=2.0)
    cfgs = {member_dir: smoke_cfg(evap_rrk_dof=10.0), dirs[0]: slow,
            dirs[1]: smoke_cfg("s3"), dirs[2]: smoke_cfg("s4")}
    with pytest.raises(RuntimeError, match=rf"^failed: {member_dir.name}: ") as failure:
        run_battery(cfgs, concurrency=2, smoke=True)
    assert isinstance(failure.value.__cause__, RunDirectoryMismatch)
    assert all((dirs[0] / name).is_file() for name in ARTIFACTS)
    assert not dirs[1].exists() and not dirs[2].exists()


def test_battery_returns_the_directories_in_order(member_dir, tmp_path):
    cfgs = {tmp_path / "new": smoke_cfg("s2"), member_dir: smoke_cfg()}
    assert run_battery(cfgs, concurrency=2, smoke=True) == list(cfgs)


class KillsItsWorker:
    """Stands in for a config; unpickling it ends the worker process."""

    def __reduce__(self):
        return os._exit, (1,)


def test_a_killed_worker_is_reported_as_such(tmp_path):
    cfgs = {tmp_path / "dead": KillsItsWorker(), tmp_path / "never": smoke_cfg()}
    with pytest.raises(RuntimeError, match="dead.*worker process died") as failure:
        run_battery(cfgs, concurrency=2, smoke=True)
    assert "move the incomplete directories away" in str(failure.value)


def test_battery_refuses_zero_workers(tmp_path):
    with pytest.raises(ValueError, match="concurrency"):
        run_battery({tmp_path / "a": smoke_cfg()}, concurrency=0, smoke=True)


# --- pooling -----------------------------------------------------------------

def differing_fields(a, b):
    return [f.name for f in dataclasses.fields(DetectionResult)
            if not np.array_equal(getattr(a, f.name), getattr(b, f.name))]


@pytest.fixture(scope="module")
def two_members(finished, tmp_path_factory):
    other = tmp_path_factory.mktemp("other") / "B2_N4_s2"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        run_member(smoke_cfg("s2"), other, smoke=True)
    return [finished, other]


@pytest.mark.parametrize("law", list(THESIS_PRESETS))
def test_thesis_pool_is_rebuilt_array_for_array(law, tmp_path):
    members = [RUNS / f"{law}_N1000_s{k}" for k in range(1, 7)]
    committed = RUNS / f"{law}_N6000_pooled"
    if not all((d / "detection.npz").is_file() for d in [*members, committed]):
        pytest.skip("thesis runs not on disk")
    # detection only: a full merge here would write ~2 GB per law in the suite
    pooled = pool_members([load_detection_result(d / "detection.npz") for d in members])
    assert differing_fields(pooled, load_detection_result(committed / "detection.npz")) == []
    cfg = RunDirectory(members[0]).load_cfg()
    assert same_model(dataclasses.replace(cfg, num_molecules=pooled.num_molecules),
                      RunDirectory(committed).load_cfg()) == []


def test_pool_keeps_fragment_pairs_together(two_members):
    members = [load_detection_result(d / "detection.npz") for d in two_members]
    pooled = pool_members(members)
    assert pooled.num_molecules == 8
    for molecule in range(8):
        member, j = members[molecule // 4], molecule % 4
        assert pooled.vx_detected[molecule] == member.vx_detected[j]
        assert pooled.vx_detected[molecule + 8] == member.vx_detected[j + 4]


def test_pool_manifest_names_members_seeds_and_order(two_members, tmp_path):
    out = pool_battery(two_members, tmp_path / "pool")
    manifest = json.loads((out / POOL_MANIFEST).read_text(encoding="utf-8"))
    assert manifest["format"] == 1 and "K*N" in manifest["ion_order"]
    assert manifest["members"] == [
        {"name": d.name, "seed": RunDirectory(d).load_cfg().seed, "num_molecules": 4}
        for d in two_members]


def test_new_pool_holds_every_artifact_and_verifies(two_members, tmp_path):
    out = pool_battery(two_members, tmp_path / "pool")
    assert sorted(p.name for p in out.iterdir()) == sorted(POOL_ARTIFACTS)
    verify_pool(out, two_members, sample=8)


def test_members_are_kept_by_default(two_members, tmp_path):
    pool_battery(two_members, tmp_path / "pool")
    assert all(d.is_dir() for d in two_members)


def _copies(two_members, tmp_path):
    return [Path(shutil.copytree(d, tmp_path / "m" / d.name)) for d in two_members]


def test_members_are_removed_only_after_a_verified_pool(two_members, tmp_path, monkeypatch):
    members = _copies(two_members, tmp_path)
    pool_battery(members, tmp_path / "pool", keep_members=False)
    assert not any(d.exists() for d in members)

    members = _copies(two_members, tmp_path)
    def broken(*args, **kwargs):
        raise PoolMergeError("injected")
    monkeypatch.setattr(battery, "verify_pool", broken)
    with pytest.raises(PoolMergeError, match="injected"):
        pool_battery(members, tmp_path / "pool2", keep_members=False)
    assert all(d.is_dir() for d in members)
    assert not (tmp_path / "pool2" / POOL_MANIFEST).exists()   # unverified pool stays incomplete


def test_members_beside_a_complete_pool_are_left_alone(two_members, tmp_path):
    """Spec: a pool complete before this call is skipped and its members are
    not removed (they were not verified against it in this call)."""
    out = pool_battery(two_members, tmp_path / "pool")
    members = _copies(two_members, tmp_path)
    pool_battery(members, out, keep_members=False)
    assert all(d.is_dir() for d in members)


def _detection_only_pool(two_members, out):
    """The stored layout before merged pools: cfg.json, detection.npz, README."""
    full = pool_battery(two_members, out.parent / "full")
    out.mkdir()
    for name in DETECTION_ONLY_POOL_ARTIFACTS[:2]:
        shutil.copyfile(full / name, out / name)
    (out / "README_POOLED.txt").write_text("Pooled detection results.\n", encoding="utf-8")
    return out


def test_a_detection_only_pool_is_upgraded(two_members, tmp_path):
    out = _detection_only_pool(two_members, tmp_path / "pool")
    before = contents(out)
    pool_battery(two_members, out)
    after = contents(out)
    assert {k: after[k] for k in before} == before                # old files untouched
    assert sorted(after) == sorted({*POOL_ARTIFACTS, "README_POOLED.txt"})


def test_a_failed_upgrade_leaves_the_detection_only_pool(two_members, tmp_path, monkeypatch):
    """Review finding 1: a failed verification must not wedge a stored pool;
    it stays a valid detection-only pool and the next call upgrades it."""
    out = _detection_only_pool(two_members, tmp_path / "pool")
    before = contents(out)
    real = battery.verify_pool
    def broken(*args, **kwargs):
        raise PoolMergeError("injected")
    monkeypatch.setattr(battery, "verify_pool", broken)
    with pytest.raises(PoolMergeError, match="injected"):
        pool_battery(two_members, out)
    assert contents(out) == before
    monkeypatch.setattr(battery, "verify_pool", real)
    pool_battery(two_members, out)
    assert (out / POOL_MANIFEST).is_file()


def test_a_refused_merge_leaves_no_new_pool(two_members, tmp_path, monkeypatch):
    """Review finding 2: a merge refusal after cfg.json / detection.npz were
    written leaves an empty pool directory, so the next call starts fresh."""
    def refuse(members):
        raise PoolMergeError("injected refusal")
    monkeypatch.setattr(battery, "merge_ion", refuse)
    out = tmp_path / "pool"
    with pytest.raises(PoolMergeError, match="injected"):
        pool_battery(two_members, out)
    assert [p.name for p in out.iterdir()] == []


def test_an_upgrade_never_removes_members(two_members, tmp_path):
    """Regraded review finding 4: an upgrade reads stored members, which the
    spec leaves untouched, so keep_members=False does not apply to it."""
    members = _copies(two_members, tmp_path)
    out = _detection_only_pool(members, tmp_path / "pool")
    pool_battery(members, out, keep_members=False)
    assert all(d.is_dir() for d in members)


def test_a_detection_only_pool_with_other_arrays_is_refused_and_untouched(two_members, tmp_path):
    out = _detection_only_pool(two_members, tmp_path / "pool")
    before = contents(out)
    with pytest.raises(RunDirectoryMismatch, match="pool"):
        pool_battery(two_members[::-1], out)
    assert contents(out) == before


def test_a_crashed_pool_write_is_refused_and_members_kept(two_members, tmp_path):
    out = pool_battery(two_members, tmp_path / "pool")
    (out / LOCK_NAME).touch()
    with pytest.raises(RunDirectoryMismatch, match=LOCK_NAME):
        pool_battery(two_members, out, keep_members=False)
    (out / LOCK_NAME).unlink()
    (out / "ion.npz").write_bytes(b"PK")
    with pytest.raises(RunDirectoryMismatch, match="ion.npz"):
        pool_battery(two_members, out, keep_members=False)
    assert all(d.is_dir() for d in two_members)


def test_member_order_is_recorded(two_members, tmp_path):
    out = pool_battery(two_members[::-1], tmp_path / "pool")
    names = [m["name"] for m in json.loads((out / POOL_MANIFEST).read_text())["members"]]
    assert names == [d.name for d in two_members[::-1]]
    verify_pool(out, two_members[::-1], sample=8)


def test_pool_refuses_a_duplicate_seed(finished, tmp_path):
    with pytest.raises(ValueError, match="20260730"):
        pool_battery([finished, finished], tmp_path / "pool")
    assert not (tmp_path / "pool").exists()


def test_pool_refuses_an_unseeded_member(two_members, member_dir, tmp_path):
    run = RunDirectory(member_dir)
    run.save_cfg(dataclasses.replace(run.load_cfg(), seed=None))
    with pytest.raises(ValueError, match="None"):
        pool_battery([member_dir, two_members[1]], tmp_path / "pool")


def test_pool_names_the_member_without_detection(two_members, member_dir, tmp_path):
    (member_dir / "detection.npz").unlink()
    with pytest.raises(FileNotFoundError, match=member_dir.name):
        pool_battery([member_dir, two_members[1]], tmp_path / "pool")


def test_pool_refuses_members_of_different_models(two_members, member_dir, tmp_path):
    run = RunDirectory(member_dir)
    run.save_cfg(dataclasses.replace(run.load_cfg(), evap_rrk_dof=10.0))
    with pytest.raises(RunDirectoryMismatch, match="evap_rrk_dof"):
        pool_battery([member_dir, two_members[1]], tmp_path / "pool")


def test_pool_names_a_corrupt_cfg(two_members, member_dir, tmp_path):
    (member_dir / "cfg.json").write_text("{", encoding="utf-8")
    with pytest.raises(RunDirectoryMismatch, match=f"{member_dir.name}.*cfg.json"):
        pool_battery([member_dir, two_members[1]], tmp_path / "pool")


def test_pool_names_a_truncated_detection(two_members, member_dir, tmp_path):
    (member_dir / "detection.npz").write_bytes(b"PK")
    with pytest.raises(RunDirectoryMismatch, match=member_dir.name):
        pool_battery([member_dir, two_members[1]], tmp_path / "pool")


def test_pool_refuses_the_same_ions_under_two_seeds(two_members, member_dir, tmp_path):
    shutil.copyfile(two_members[1] / "detection.npz", member_dir / "detection.npz")
    with pytest.raises(RunDirectoryMismatch, match=f"{member_dir.name}.*{two_members[1].name}"):
        pool_battery([member_dir, two_members[1]], tmp_path / "pool")


def test_pool_refuses_a_detection_of_another_size(two_members, member_dir, tmp_path):
    for d, n in ((member_dir, 7), (other := Path(shutil.copytree(two_members[1], tmp_path / "o")), 7)):
        run = RunDirectory(d)
        run.save_cfg(dataclasses.replace(run.load_cfg(), num_molecules=n))
    with pytest.raises(RunDirectoryMismatch, match="num_molecules"):
        pool_battery([member_dir, other], tmp_path / "pool")


def test_pool_refuses_no_members(tmp_path):
    with pytest.raises(ValueError, match="no members"):
        pool_battery([], tmp_path / "pool")


def test_equal_pool_is_left_as_is(two_members, tmp_path):
    out = pool_battery(two_members, tmp_path / "pool")
    before = mtimes(out)
    assert pool_battery(two_members, out) == out
    assert mtimes(out) == before


def test_different_pool_is_refused(two_members, tmp_path):
    """Same members in another order: same model fields, other arrays."""
    out = pool_battery(two_members, tmp_path / "pool")
    before = contents(out)
    with pytest.raises(RunDirectoryMismatch, match="pool"):
        pool_battery(two_members[::-1], out)
    assert contents(out) == before


def test_pool_with_other_arrays_is_refused(two_members, tmp_path):
    out = pool_battery(two_members, tmp_path / "pool")
    shutil.copyfile(two_members[0] / "detection.npz", out / "detection.npz")
    with pytest.raises(RunDirectoryMismatch, match="num_molecules"):
        pool_battery(two_members, out)


def test_partial_pool_is_refused(two_members, tmp_path):
    out = pool_battery(two_members, tmp_path / "pool")
    (out / "detection.npz").unlink()
    with pytest.raises(RunDirectoryMismatch, match="detection.npz"):
        pool_battery(two_members, out)


# --- neutral + ion runs (legacy and Tier-0) ------------------------------------

def _two_stage_cfg(seed):
    from i2_helium_md.presets import single_pulse_N2000

    return single_pulse_N2000(num_molecules=4, seed=seed, ion_simulation_time=0.5)


def test_two_stage_seed_repeats_and_another_does_not(tmp_path):
    for name, seed in (("a", 1), ("b", 1), ("c", 2)):
        battery.run_neutral_and_ion(_two_stage_cfg(seed), tmp_path / name)
    with np.load(tmp_path / "a/ion.npz") as a, np.load(tmp_path / "b/ion.npz") as b, \
            np.load(tmp_path / "c/ion.npz") as c:
        assert all(np.array_equal(a[k], b[k], equal_nan=a[k].dtype.kind == "f")
                   for k in a.files)
        assert not np.array_equal(a["velocities_x"], c["velocities_x"])


def test_two_stage_run_holds_three_files_and_is_skipped(tmp_path):
    cfg, run_dir = _two_stage_cfg(1), tmp_path / "a"
    battery.run_neutral_and_ion(cfg, run_dir)
    before = {p: p.stat().st_mtime_ns for p in run_dir.iterdir()}
    assert {p.name for p in before} == set(battery.TWO_STAGE_ARTIFACTS)
    battery.run_neutral_and_ion(cfg, run_dir)
    assert {p: p.stat().st_mtime_ns for p in run_dir.iterdir()} == before


@pytest.mark.parametrize("spoil, match", [
    ("other", "seed"), ("partial", "ion.npz"), ("claimed", battery.LOCK_NAME)])
def test_two_stage_directory_is_refused(tmp_path, spoil, match):
    run_dir = tmp_path / "a"
    battery.run_neutral_and_ion(_two_stage_cfg(2 if spoil == "other" else 1), run_dir)
    if spoil == "partial":
        (run_dir / "ion.npz").unlink()
    if spoil == "claimed":
        (run_dir / battery.LOCK_NAME).touch()
    with pytest.raises(battery.RunDirectoryMismatch, match=match):
        battery.run_neutral_and_ion(_two_stage_cfg(1), run_dir)
