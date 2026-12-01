# Restore or replace the committed figures and tables (P6 Task 12)

Status: implemented (uncommitted).

## Problem

`scripts/make_thesis_figures.py` writes only copies to
`data/figures_regenerated/` and puts every tracked file back. When a tracked
file under `data/` differs from git, `assert_clean` refuses with
"tracked files under data/ are modified; commit them or put them back first"
and a raw `git status --porcelain` dump. Neither the message nor any doc says
how to put them back, or how to deliberately replace a submitted figure.

## Change

### a) `assert_clean` error message (`scripts/make_thesis_figures.py`)

Same condition as today (porcelain of `data/`, `*.md` excluded, staged
deletions `D  ` ignored). Only the message changes. It lists the paths in two
groups and names both ways out:

```
tracked files under data/ differ from git:
  modified:
    data/figures/thesis_x/a.png
  deleted:
    data/tables/b.csv
To put the committed files back:  git restore --source=HEAD --staged --worktree data/figures data/tables
To keep new versions: commit them first (docs/reproduce.md, "Restore or replace
the committed figures").
```

- "deleted" = worktree deletion (` D`); every other status code is "modified".
- The `git restore` line names `data/figures data/tables` when every listed
  path lies under them, else the listed top-level `data/<dir>` folders.
- No behavior change: still `RuntimeError`, still before any script runs.

### b) `docs/reproduce.md`, under `make_thesis_figures.py`

New short subsection "Restore or replace the committed figures":

1. Changed or corrupted by accident: `git restore --source=HEAD --staged --worktree data/figures data/tables`
   brings back the exact submitted files, including the unseeded
   `thesis_legacy` ones that no rerun reproduces.
2. Deliberate new versions: run the single figure script directly (it writes
   in place), or copy the file from `data/figures_regenerated/`; check
   `git diff --stat data/`; commit.

No "write in place" switch in the driver: replacing a submitted figure stays a
deliberate step, and the legacy files would always differ.

## Tests

`tests/test_make_thesis_figures.py`, on the existing temporary-repo fixture:

- a modified and a deleted tracked file: `RuntimeError` whose message lists
  each path under its group and contains `git restore --source=HEAD --staged --worktree data/figures data/tables`, and running the printed command also undoes a staged change (review fix);
- a staged deletion only: no error (today's behavior, now pinned);
- a modified `*.md`: no error (pinned).

Then `tests/test_docs.py` (doc change) and the full suite.

## Out of scope

Any change to what the driver writes, restores or compares.
