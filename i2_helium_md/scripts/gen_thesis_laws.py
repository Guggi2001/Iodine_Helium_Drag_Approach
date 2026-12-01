"""Run the thesis laws B2 ("LQ" in the thesis), B3 and h405: members, pool, score.

Set the options below, then: ``python scripts/gen_thesis_laws.py``.

The six members of a law run in parallel in a work directory
(``MEMBERS_ROOT``); the pool ``<law>_N6000_pooled`` then holds every artifact
(``battery.POOL_ARTIFACTS``), checked against the members, and the members
are removed unless ``KEEP_MEMBERS``. A law whose pool is complete is skipped
without running a member. A finished run or pool with the same model is
skipped; a partial one or one with another model is refused. To vary a
parameter, set ``OVERRIDES`` and a ``TAG``; the tag keeps the variant's
directories apart from the thesis runs.

A detection-only pool of the earlier layout is upgraded in place when its
members are found: set ``MEMBERS_ROOT = RUNS_ROOT`` (where the stored members
are) and ``KEEP_MEMBERS = True``.
"""

from __future__ import annotations

import os
import sys
from dataclasses import replace
from pathlib import Path

for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_var, "1")     # one thread per member process

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from i2_helium_md.config import SimConfig  # noqa: E402
from i2_helium_md.postprocess.scoring.battery_score import (  # noqa: E402
    format_table,
    score_pool,
    write_rows_csv,
)
from i2_helium_md.presets import THESIS_MEMBER_SEEDS, THESIS_PRESETS, RUNS_ROOT  # noqa: E402
from i2_helium_md.simulation.battery import (  # noqa: E402
    DETECTION_ONLY_POOL_ARTIFACTS,
    POOL_ARTIFACTS,
    is_detection_only_pool,
    is_finished,
    pool_battery,
    run_battery,
)
from i2_helium_md import presets  # noqa: E402

# =============================================================================
# USER SETTINGS
# =============================================================================
LAWS = ("B2", "B3", "h405")
MEMBERS = "all"                              # or a list such as ["s1"]; a subset is not pooled
RUN_SIZE = "production"                      # "smoke": N = 20, 1 ps, pooled under smoke/, no score
CONCURRENCY = 2                              # members at a time
OUTPUT_ROOT = RUNS_ROOT
MEMBERS_ROOT: Path | None = None             # None: OUTPUT_ROOT/.members (smoke: OUTPUT_ROOT/smoke/.members)
KEEP_MEMBERS = False                         # True keeps the members after a verified pool
TAG = ""                                     # e.g. "_rrk10"; required with OVERRIDES
OVERRIDES: dict[str, object] = {}            # e.g. {"evap_rrk_dof": 10.0}
SCORES_CSV: Path | None = None               # None: OUTPUT_ROOT/thesis_scores{TAG}.csv
# =============================================================================

SMOKE = {"num_molecules": 20, "ion_simulation_time": 1.0}    # ion time in ps
SUMMARY_COLUMNS = ("label", "num_scored", "nbar_det", "n1_solv", "w1_solv", "midHot",
                   "deepKE", "KE1_mean", "KE2_mean", "chi2_med", "S", "trap")


def _root() -> Path:
    """Parent of the pools: ``OUTPUT_ROOT``, or its ``smoke`` folder."""
    return OUTPUT_ROOT / "smoke" if RUN_SIZE == "smoke" else OUTPUT_ROOT


def member_dir(law: str, member: str) -> Path:
    """Work directory of one member."""
    root = MEMBERS_ROOT if MEMBERS_ROOT is not None else _root() / ".members"
    if RUN_SIZE == "smoke":
        return root / f"{law}{TAG}_N{SMOKE['num_molecules']}_{member}"
    return presets.member_dir(law, member, root=root, tag=TAG)


def pool_dir(law: str) -> Path:
    """Directory of the six-member pool."""
    if RUN_SIZE == "smoke":
        n = SMOKE["num_molecules"] * len(THESIS_MEMBER_SEEDS)
        return _root() / f"{law}{TAG}_N{n}_pooled"
    return presets.pool_dir(law, root=OUTPUT_ROOT, tag=TAG)


def scores_csv() -> Path:
    """Path of the score table."""
    return SCORES_CSV or OUTPUT_ROOT / f"thesis_scores{TAG}.csv"


def _build(law: str, member: str) -> SimConfig:
    extra = {**OVERRIDES, **SMOKE} if RUN_SIZE == "smoke" else OVERRIDES
    return THESIS_PRESETS[law](member, **extra)


def _pool_cfg(law: str) -> SimConfig:
    cfg = _build(law, next(iter(THESIS_MEMBER_SEEDS)))
    return replace(cfg, num_molecules=cfg.num_molecules * len(THESIS_MEMBER_SEEDS))


def _check_settings() -> list[str]:
    """Refuse impossible settings; return the selected members."""
    if RUN_SIZE not in ("production", "smoke"):
        raise SystemExit(f"RUN_SIZE must be 'production' or 'smoke', got {RUN_SIZE!r}")
    if OVERRIDES and not TAG:
        raise SystemExit("OVERRIDES needs a TAG, so the variant gets its own directories")
    fixed = sorted({"seed", "num_molecules"} & set(OVERRIDES))
    if fixed:
        raise SystemExit(f"OVERRIDES cannot set {fixed}: the directory name states them")
    for law in LAWS:
        if law not in THESIS_PRESETS:
            raise KeyError(f"unknown law {law!r}; expected one of {list(THESIS_PRESETS)}")
    members = list(THESIS_MEMBER_SEEDS) if MEMBERS == "all" else list(MEMBERS)
    for member in members:
        if member not in THESIS_MEMBER_SEEDS:
            raise KeyError(
                f"unknown member {member!r}; expected one of {list(THESIS_MEMBER_SEEDS)}")
    return members


def _pool_state(law: str) -> str | None:
    """``"complete"``, ``"detection_only"`` (the earlier layout) or ``None``.

    Raises ``RunDirectoryMismatch`` for a partial or claimed pool, or one of
    another model."""
    pool, cfg = pool_dir(law), _pool_cfg(law)
    if all((pool / name).is_file() for name in DETECTION_ONLY_POOL_ARTIFACTS) \
            and is_detection_only_pool(pool, cfg):
        return "detection_only"
    # True when every file is there and the model matches; False when none is
    # there; raises for a partial or claimed pool or another model
    return "complete" if is_finished(pool, cfg, POOL_ARTIFACTS) else None


def main() -> int:
    """Run, pool and score the selected laws."""
    members = _check_settings()
    smoke = RUN_SIZE == "smoke"
    laws = []
    for law in LAWS:
        if _pool_state(law) == "complete":
            print(f"[{pool_dir(law).name}] skip (pool complete): no member is run", flush=True)
        else:
            laws.append(law)
    run_battery({member_dir(law, m): _build(law, m) for law in laws for m in members},
                concurrency=CONCURRENCY, smoke=smoke)
    if set(members) != set(THESIS_MEMBER_SEEDS):
        print("not pooled: a pool needs all members", flush=True)
        return 0
    for law in laws:
        pool_battery([member_dir(law, m) for m in THESIS_MEMBER_SEEDS], pool_dir(law),
                     keep_members=KEEP_MEMBERS)
    if smoke:
        return 0
    # Every law pooled so far, so that a call for one law keeps the others' rows.
    rows = [score_pool(pool_dir(law), law + TAG) for law in THESIS_PRESETS
            if _pool_state(law) is not None]
    print(format_table([{c: row[c] for c in SUMMARY_COLUMNS} for row in rows]))
    print(f"scores -> {write_rows_csv(scores_csv(), rows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
