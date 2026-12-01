"""Merge member runs of one battery into one pooled run.

A thesis law runs as K members of N molecules each (parallel, resumable);
the stored result is one pool. Every pooled artifact uses one ion order,
the order ``battery.pool_members`` gives ``detection.npz``:

* member ``k``, member ion ``i < N`` (first fragment) -> ``k*N + i``;
* member ion ``i >= N`` (second fragment) -> ``K*N + k*N + (i - N)``;
* per-molecule arrays (length N): member molecule ``j`` -> ``k*N + j``.

So ion ``i`` is the same ion in ``neutral.npz``, ``ion.npz``,
``stage1_events.npz`` and ``detection.npz``, and ``(i, i + K*N)`` stays a
fragment pair. A merged checkpoint is a valid checkpoint of a run with
``K*N`` molecules; no schema changes.

Every dataclass field has an explicit rule below. A field without one
(a future schema field) refuses the merge instead of getting a default.
The ``merge_*`` functions are pure; :func:`verify_pool` reads a written pool
and its members and checks one against the other before any member may be
removed.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Sequence

import numpy as np

from .checkpoint import IonCheckpoint, NeutralCheckpoint
from .detection_stage import DetectionResult, load_detection_result
from .run_directory import RunDirectory
from .stage1_events import (
    STAGE1_EVENTS_FILENAME,
    Stage1EventLog,
    load_stage1_events,
    replay_n_shell,
)

#: Stage-boundary bound [eV] of the 5-term ledger between the pooled ion.npz
#: end and detection.npz: the member test's bound (float summation over 2N
#: ions); a merge error shows up in meV.
STAGE_BOUNDARY_TOL_EV: float = 1e-9


class PoolMergeError(ValueError):
    """Members that cannot be merged; the message names the field and member."""


# --- merge rules per dataclass ----------------------------------------------
_ION_PER_ION: tuple[str, ...] = (
    "positions_x", "positions_y", "positions_z",
    "velocities_x", "velocities_y", "velocities_z",
    "positions_final_x", "positions_final_y", "positions_final_z",
    "velocities_final_x", "velocities_final_y", "velocities_final_z",
    "mass_kg", "mass_final_kg", "mass_history_kg", "droplet_radii_angstrom",
    "E_kin_eV", "E_pot_eV", "E_dissip_eV", "E_mass_transfer_eV", "E_int_eV",
    "n_shell", "relative_loss_per_ps", "number_of_collisions",
    "ce_channel", "ce_E_m_eV", "ce_strip_count",
)
_ION_PER_MOLECULE: tuple[str, ...] = ("b_ion_outside",)
_ION_EQUAL: tuple[str, ...] = ("mass_scenario", "schema_version")
_ION_ALL_NAN: tuple[str, ...] = ("temperature_diagnostic",)

_NEUTRAL_PER_ION: tuple[str, ...] = (
    "positions_x", "positions_y", "positions_z",
    "velocities_x", "velocities_y", "velocities_z",
    "mass_kg", "droplet_radii", "E_kin_eV", "E_pot_eV", "E_dissip_eV", "L_droplet_eV_ps",
)
_NEUTRAL_PER_MOLECULE: tuple[str, ...] = ("r0", "E_initial_eV")
_NEUTRAL_EQUAL: tuple[str, ...] = ("schema_version",)

#: Count and time-axis fields of both checkpoints.
_SUMMED: tuple[str, ...] = ("num_molecules",)
_TIME_AXIS: tuple[str, ...] = ("time_ps",)

_EVENT_EQUAL: tuple[str, ...] = ("dt_ps",)
_EVENT_SUMMED: tuple[str, ...] = ("num_atoms",)
_EVENT_ION_FIELDS: tuple[str, ...] = ("event_ion", "crossing_ion")


def pool_order(num_members: int, num_molecules: int) -> tuple[np.ndarray, np.ndarray]:
    """Source of every pooled ion: ``(member index, member ion index)``.

    Parameters
    ----------
    num_members : int
        K, at least 1.
    num_molecules : int
        N per member, at least 1.

    Returns
    -------
    tuple of np.ndarray of int64, each of shape (2*K*N,)
        Pooled ion ``p`` is ion ``ion[p]`` of member ``member[p]``.
    """
    if num_members < 1 or num_molecules < 1:
        raise ValueError(f"need K >= 1 and N >= 1, got K={num_members}, N={num_molecules}")
    k = np.repeat(np.arange(num_members, dtype=np.int64), num_molecules)
    j = np.tile(np.arange(num_molecules, dtype=np.int64), num_members)
    return np.concatenate([k, k]), np.concatenate([j, j + num_molecules])


def _member_to_pooled(k: int, ion: np.ndarray, num_members: int, n: int) -> np.ndarray:
    """Pooled index of member ``k``'s ions ``ion`` (inverse of :func:`pool_order`)."""
    ion = np.asarray(ion, dtype=np.int64)
    return np.where(ion < n, k * n + ion, num_members * n + k * n + (ion - n))


def _check_rules(cls, groups: Sequence[tuple[str, ...]]) -> None:
    covered = {name for group in groups for name in group}
    for f in dataclasses.fields(cls):
        if f.name not in covered:
            raise PoolMergeError(f"no merge rule for {f.name} ({cls.__name__})")


def _equal(members: list, name: str) -> object:
    first = getattr(members[0], name)
    for k, m in enumerate(members[1:], 1):
        if not np.array_equal(np.asarray(getattr(m, name)), np.asarray(first)):
            raise PoolMergeError(f"{name}: member {k} differs from member 0")
    return first


def _equal_n(members: list) -> int:
    n = int(members[0].num_molecules)
    for k, m in enumerate(members[1:], 1):
        if int(m.num_molecules) != n:
            raise PoolMergeError(f"num_molecules: member {k} has {int(m.num_molecules)}, "
                                 f"member 0 has {n}")
    return n


def pool_per_ion(members: list, name: str, n: int) -> np.ndarray:
    """Per-ion field ``name`` (leading length 2N) of every member in the pooled
    ion order: all first fragments, then all second fragments."""
    arrays = [np.asarray(getattr(m, name)) for m in members]
    for k, a in enumerate(arrays):
        if a.ndim < 1 or a.shape[0] != 2 * n:
            raise PoolMergeError(f"{name}: member {k} has shape {a.shape}, expected (2N, ...)")
    return np.concatenate([a[:n] for a in arrays] + [a[n:] for a in arrays])


def _per_molecule(members: list, name: str, n: int) -> np.ndarray:
    arrays = [np.asarray(getattr(m, name)) for m in members]
    for k, a in enumerate(arrays):
        if a.shape[:1] != (n,):
            raise PoolMergeError(f"{name}: member {k} has shape {a.shape}, expected (N,)")
    return np.concatenate(arrays)


def _merge_checkpoint(members: list, cls, per_ion, per_molecule, equal, all_nan=()):
    if not members:
        raise PoolMergeError("no members to merge")
    _check_rules(cls, (per_ion, per_molecule, equal, all_nan, _SUMMED, _TIME_AXIS))
    n = _equal_n(members)
    out: dict[str, object] = {"num_molecules": n * len(members)}
    for name in _TIME_AXIS + equal:
        out[name] = _equal(members, name)
    for name in all_nan:
        for k, m in enumerate(members):
            if not np.all(np.isnan(np.asarray(getattr(m, name), dtype=float))):
                raise PoolMergeError(f"{name}: member {k} holds measured values; only an "
                                     "all-NaN diagnostic (no collisions) can be pooled")
        out[name] = np.asarray(getattr(members[0], name))
    for name in per_ion:
        out[name] = pool_per_ion(members, name, n)
    for name in per_molecule:
        out[name] = _per_molecule(members, name, n)
    return cls(**out)


def merge_ion(members: list[IonCheckpoint]) -> IonCheckpoint:
    """Pool the ion checkpoints of K members (same N, time axis and settings).

    Raises
    ------
    PoolMergeError
        No members, a field without a merge rule, unequal N, differing
        ``time_ps`` / ``mass_scenario`` / ``schema_version``, a member whose
        ``temperature_diagnostic`` is not all-NaN, or a wrongly shaped array.
    """
    return _merge_checkpoint(members, IonCheckpoint, _ION_PER_ION, _ION_PER_MOLECULE,
                             _ION_EQUAL, _ION_ALL_NAN)


def merge_neutral(members: list[NeutralCheckpoint]) -> NeutralCheckpoint:
    """Pool the neutral checkpoints of K members; refusals as :func:`merge_ion`."""
    return _merge_checkpoint(members, NeutralCheckpoint, _NEUTRAL_PER_ION,
                             _NEUTRAL_PER_MOLECULE, _NEUTRAL_EQUAL)


def merge_stage1_events(members: list[Stage1EventLog], num_molecules: int) -> Stage1EventLog:
    """Pool the stage-1 event logs of K members of ``num_molecules`` molecules.

    Event and crossing rows are concatenated in member order (all of member
    0, then member 1, ...), so the pooled rows are not in step order; each
    member's rows keep their own order, and one ion's rows all come from
    its member (``replay_n_shell`` and the g13 exit read work per ion and
    need no global order). ``event_ion`` and ``crossing_ion``
    are mapped to pooled ions. Steps and times are kept (one ``dt_ps``).

    Raises
    ------
    PoolMergeError
        No members, a field without a merge rule, differing ``dt_ps``, or a
        member whose ``num_atoms`` is not ``2 * num_molecules``.
    """
    if not members:
        raise PoolMergeError("no members to merge")
    rows = tuple(f.name for f in dataclasses.fields(Stage1EventLog)
                 if f.name.startswith(("event_", "crossing_")))
    _check_rules(Stage1EventLog, (_EVENT_EQUAL, _EVENT_SUMMED, rows))
    n, kk = int(num_molecules), len(members)
    for k, m in enumerate(members):
        if int(m.num_atoms) != 2 * n:
            raise PoolMergeError(f"num_atoms: member {k} has {m.num_atoms}, expected {2 * n}")
    out: dict[str, object] = {"num_atoms": 2 * n * kk}
    for name in _EVENT_EQUAL:
        out[name] = _equal(members, name)
    for name in rows:
        parts = [np.asarray(getattr(m, name)) for m in members]
        if name in _EVENT_ION_FIELDS:
            parts = [_member_to_pooled(k, p, kk, n).astype(p.dtype) for k, p in enumerate(parts)]
        out[name] = np.concatenate(parts)
    return Stage1EventLog(**out)


# --- verification of a written pool ------------------------------------------
_LEDGER_TERMS: tuple[str, ...] = ("E_kin", "E_pot", "E_dissip", "E_mass_transfer", "E_int")


def _same(a, b) -> bool:
    a, b = np.asarray(a), np.asarray(b)
    if a.dtype.kind in "fc" and b.dtype.kind in "fc":
        return a.shape == b.shape and bool(np.array_equal(a, b, equal_nan=True))
    return bool(np.array_equal(a, b))


def _detection_per_ion(det: DetectionResult) -> list[str]:
    two_n = 2 * int(det.num_molecules)
    return [f.name for f in dataclasses.fields(det)
            if f.name != "event_offsets" and not f.name.startswith("event_")
            and np.ndim(getattr(det, f.name)) == 1
            and np.shape(getattr(det, f.name))[0] == two_n]


def _check_sample(pool: dict, member: dict, pairs: list[tuple[int, int]], mols: list[tuple[int, int]],
                  name_k: str) -> None:
    """Compare the sampled ions ``pairs`` (pooled, member) and molecules
    ``mols`` of one member across all four artifacts."""
    for art, per_ion, per_mol in (("neutral.npz", _NEUTRAL_PER_ION, _NEUTRAL_PER_MOLECULE),
                                  ("ion.npz", _ION_PER_ION, _ION_PER_MOLECULE),
                                  ("detection.npz", _detection_per_ion(member["det"]), ())):
        key = {"neutral.npz": "neutral", "ion.npz": "ion", "detection.npz": "det"}[art]
        for name in per_ion:
            for p, i in pairs:
                if not _same(getattr(pool[key], name)[p], getattr(member[key], name)[i]):
                    raise PoolMergeError(f"{art} {name}: pooled ion {p} != {name_k} ion {i}")
        for name in per_mol:
            for p, j in mols:
                if not _same(getattr(pool[key], name)[p], getattr(member[key], name)[j]):
                    raise PoolMergeError(f"{art} {name}: pooled molecule {p} != {name_k} "
                                         f"molecule {j}")
    pd, md = pool["det"], member["det"]
    for p, i in pairs:
        ps, pe = int(pd.event_offsets[p]), int(pd.event_offsets[p + 1])
        ms, me = int(md.event_offsets[i]), int(md.event_offsets[i + 1])
        for f in dataclasses.fields(pd):
            if f.name.startswith("event_") and f.name != "event_offsets":
                if not _same(getattr(pd, f.name)[ps:pe], getattr(md, f.name)[ms:me]):
                    raise PoolMergeError(f"detection.npz {f.name}: pooled ion {p} != "
                                         f"{name_k} ion {i}")
    pl, ml = pool["log"], member["log"]
    for prefix in ("event_", "crossing_"):
        ion_name = prefix + "ion"
        for p, i in pairs:
            prow = np.flatnonzero(getattr(pl, ion_name) == p)
            mrow = np.flatnonzero(getattr(ml, ion_name) == i)
            for f in dataclasses.fields(pl):
                if f.name.startswith(prefix) and f.name != ion_name:
                    if not _same(getattr(pl, f.name)[prow], getattr(ml, f.name)[mrow]):
                        raise PoolMergeError(f"{STAGE1_EVENTS_FILENAME} {f.name}: pooled ion "
                                             f"{p} != {name_k} ion {i}")


def _load_run(run_dir: Path) -> dict:
    run = RunDirectory(run_dir)
    return {"neutral": run.load_neutral(), "ion": run.load_ion(),
            "log": load_stage1_events(run_dir / STAGE1_EVENTS_FILENAME),
            "det": load_detection_result(run_dir / "detection.npz")}


def verify_pool(pool_dir: Path, member_dirs: list[Path], *, sample: int = 60,
                seed: int = 20260730) -> None:
    """Check a written pool against the members it was merged from.

    Parameters
    ----------
    pool_dir : Path
        Holds ``cfg.json``, ``neutral.npz``, ``ion.npz``,
        ``stage1_events.npz`` and ``detection.npz`` of the pool.
    member_dirs : list of Path
        The members, in pool order.
    sample : int
        Molecules compared field by field (both fragments, all four
        artifacts, their event rows); clipped to the pool size.
    seed : int
        Seed of the sample.

    Checks, in order: every artifact loads (checkpoints validated against
    the pool ``cfg.json``); the sampled molecules equal their source; the
    pooled event log replays the pooled ``n_shell`` at every stored column;
    the 5-term ledger at the ion.npz end equals the detected one within
    ``STAGE_BOUNDARY_TOL_EV`` per molecule.

    Raises
    ------
    PoolMergeError
        At the first mismatch, naming the artifact, field and ion.
    """
    pool_dir = Path(pool_dir)
    pool = _load_run(pool_dir)
    kk = len(member_dirs)
    n = int(pool["ion"].num_molecules) // kk
    if n * kk != int(pool["ion"].num_molecules) or int(pool["det"].num_molecules) != n * kk:
        raise PoolMergeError(f"{pool_dir.name}: {int(pool['ion'].num_molecules)} molecules "
                             f"do not split into {kk} members")

    rng = np.random.default_rng(seed)
    total = n * kk
    picked = rng.choice(total, size=min(sample, total), replace=False) if sample > 0 else []
    for k, member_dir in enumerate(member_dirs):
        js = sorted(int(m) - k * n for m in picked if k * n <= int(m) < (k + 1) * n)
        if not js:
            continue
        pairs = [(k * n + j, j) for j in js] + [(kk * n + k * n + j, j + n) for j in js]
        _check_sample(pool, _load_run(Path(member_dir)), pairs, [(k * n + j, j) for j in js],
                      Path(member_dir).name)

    ion, log = pool["ion"], pool["log"]
    n_shell = np.asarray(ion.n_shell)
    steps = np.rint(np.asarray(ion.time_ps) / log.dt_ps).astype(np.int64)
    if not np.array_equal(replay_n_shell(log, n_shell[:, 0], steps), n_shell.astype(np.int64)):
        raise PoolMergeError(f"{pool_dir.name}: the event log does not replay n_shell")

    det = pool["det"]
    md_end = sum(float(np.sum(np.asarray(getattr(ion, f"{t}_eV"))[:, -1])) for t in _LEDGER_TERMS)
    detected = sum(float(np.sum(getattr(det, f"{t}_detected_eV"))) for t in _LEDGER_TERMS)
    gap = (detected - md_end) / total
    if not abs(gap) < STAGE_BOUNDARY_TOL_EV:
        raise PoolMergeError(f"{pool_dir.name}: stage boundary off by {gap:.3e} eV per "
                             f"molecule (bound {STAGE_BOUNDARY_TOL_EV:g})")
