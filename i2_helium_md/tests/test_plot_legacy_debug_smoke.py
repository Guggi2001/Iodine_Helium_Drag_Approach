"""Smoke tests for the legacy paper-figure plot scripts (``plot_paper_v2/v3/v4``).

Each test imports the script as a module, monkeypatches plt.show and
plt.savefig (so figures are not written during test runs), invokes
``main()``, and asserts the expected figure count.

Gated on the seeded experimental-condition run ``legacy_droplet_N20000``
(made by ``scripts/gen_legacy_runs.py``) being present, so a checkout
without it skips cleanly. The scripts create ``<run>/figures``, so they run on
a temporary directory whose run files are hard links to the stored ones: the
stored run directory is only read.
"""

from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import pytest  # noqa: E402

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SCRIPT_DIR = PROJECT_ROOT / "scripts" / "post_processing" / "legacy_diagnostics"

PAPER_SCRIPT = SCRIPT_DIR / "plot_paper_v3.py"
PAPER_V2_SCRIPT = SCRIPT_DIR / "plot_paper_v2.py"
PAPER_V4_SCRIPT = SCRIPT_DIR / "plot_paper_v4.py"

EXPERIMENTAL_RUN = (
    PROJECT_ROOT / "data" / "runs" / "legacy_droplet_N20000"
)
EXPERIMENTAL_NEUTRAL = EXPERIMENTAL_RUN / "neutral.npz"
EXPERIMENTAL_ION = EXPERIMENTAL_RUN / "ion.npz"
VMI_HE = PROJECT_ROOT / "data" / "reference" /  "vmi_summary" / "vmi_iplus_he.csv"
VMI_GAS = PROJECT_ROOT / "data" / "reference" / "vmi_summary" / "vmi_iplus_gas.csv"


pytestmark = pytest.mark.skipif(
    not (
        EXPERIMENTAL_NEUTRAL.exists()
        and EXPERIMENTAL_ION.exists()
        and VMI_HE.exists()
        and VMI_GAS.exists()
    ),
    reason="experimental-condition run or VMI references not present",
)


def _import_script(path: Path, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def linked_run(tmp_path_factory) -> Path:
    """A temporary run directory holding hard links to the stored run files."""
    run = tmp_path_factory.mktemp("legacy_run") / EXPERIMENTAL_RUN.name
    run.mkdir()
    for name in ("cfg.json", "neutral.npz", "ion.npz"):
        try:
            os.link(EXPERIMENTAL_RUN / name, run / name)
        except OSError as exc:   # another volume: a copy of ion.npz is too large
            pytest.skip(f"cannot hard-link {name} into the temporary directory: {exc}")
    return run


@pytest.fixture
def run_dir(linked_run, monkeypatch):
    """Point a script's RUN_DIR at the linked run; plt.show / savefig do nothing."""
    monkeypatch.setattr(plt, "show", lambda *a, **k: None)
    monkeypatch.setattr(plt.Figure, "savefig", lambda *a, **k: None)
    return linked_run


def test_paper_figure_smoke(run_dir):
    plt.close("all")
    module = _import_script(PAPER_SCRIPT, "plot_paper_v3_under_test")
    module.RUN_DIR = run_dir

    rc = module.main(["--no-show"])
    assert rc == 0
    assert len(plt.get_fignums()) == 2
    legend_labels = [
        text.get_text()
        for fig_num in plt.get_fignums()
        for ax in plt.figure(fig_num).axes
        if ax.get_legend() is not None
        for text in ax.get_legend().get_texts()
    ]
    assert any("(296:297)" in label for label in legend_labels)
    plt.close("all")


def test_paper_v2_figure_smoke(run_dir, tmp_path):
    plt.close("all")
    module = _import_script(PAPER_V2_SCRIPT, "plot_paper_v2_under_test")
    module.RUN_DIR = run_dir

    rc = module.main(["--no-show", "--reference-dir", str(tmp_path)])
    assert rc == 0
    assert len(plt.get_fignums()) == 5
    plt.close("all")


def test_paper_v4_figure_smoke(run_dir, tmp_path):
    plt.close("all")
    module = _import_script(PAPER_V4_SCRIPT, "plot_paper_v4_under_test")
    module.RUN_DIR = run_dir

    rc = module.main(["--no-show", "--reference-dir", str(tmp_path)])
    assert rc == 0
    assert len(plt.get_fignums()) == 3
    plt.close("all")
