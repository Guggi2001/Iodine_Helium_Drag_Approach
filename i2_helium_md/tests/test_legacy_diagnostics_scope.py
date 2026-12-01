"""The legacy diagnostics refuse a biphasic run.

The MATLAB paper ports, the run summary and the experimental VMI comparison
read ``ion.npz``, the state at the end of the MD window. In a biphasic run
about a third of the ions still change mass before detection (LQ_N1000_s1:
68 % keep their mass between t = 500 ps and detection), so their mass gates
would select a different population than the detector sees. The detected
ensemble is drawn by ``diagnostics/plot_detection_summary``.
"""

from __future__ import annotations

from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")

import pytest  # noqa: E402

from i2_helium_md.postprocess.legacy_diagnostics.scope import require_fixed_mass  # noqa: E402
from scripts.post_processing.legacy_diagnostics import (  # noqa: E402
    plot_experimental_comparison,
    plot_legacy_hedft_comparison,
    plot_paper_cov,
    plot_paper_v2,
    plot_paper_v3,
    plot_paper_v4,
    plot_run_summary,
)


def test_fixed_mass_checkpoint_passes():
    require_fixed_mass(SimpleNamespace(mass_scenario="fixed"), script="plot_paper_v2")


def test_biphasic_checkpoint_is_refused_with_the_alternative_named():
    with pytest.raises(ValueError, match="plot_detection_summary") as err:
        require_fixed_mass(SimpleNamespace(mass_scenario="biphasic"), script="plot_paper_v2")
    assert "plot_paper_v2" in str(err.value)
    assert "'biphasic'" in str(err.value)


def test_a_named_alternative_replaces_the_detection_summary():
    with pytest.raises(ValueError, match="other_script.py") as err:
        require_fixed_mass(SimpleNamespace(mass_scenario="biphasic"), script="s",
                           alternative="other_script.py")
    assert "plot_detection_summary" not in str(err.value)


def test_unknown_scenario_is_refused():
    """Only ``fixed`` is known to make ion.npz the final state."""
    with pytest.raises(ValueError, match="'other'"):
        require_fixed_mass(SimpleNamespace(mass_scenario="other"), script="plot_paper_v3")


class _BiphasicRun:
    """Stand-in for RunDirectory whose ion checkpoint is biphasic."""

    def __init__(self, root):
        self.root = root

    def load_ion(self):
        return SimpleNamespace(mass_scenario="biphasic")

    def load_cfg(self):  # pragma: no cover - the guard fires first
        raise AssertionError("the script must refuse before reading cfg")


@pytest.mark.parametrize("module", [plot_paper_v2, plot_paper_v3, plot_paper_v4, plot_paper_cov],
                         ids=lambda m: m.__name__.rsplit(".", 1)[-1])
def test_paper_script_refuses_a_biphasic_run(module, tmp_path, monkeypatch):
    (tmp_path / "ion.npz").write_bytes(b"")          # passes require_run
    monkeypatch.setattr(module, "RunDirectory", _BiphasicRun)
    with pytest.raises(ValueError, match="plot_detection_summary"):
        module.main(["--run-dir", str(tmp_path), "--no-show"])


@pytest.mark.parametrize("module", [plot_run_summary, plot_experimental_comparison],
                         ids=lambda m: m.__name__.rsplit(".", 1)[-1])
def test_settings_script_refuses_a_biphasic_run(module, tmp_path, monkeypatch):
    """These two take their run from the RUN_DIR setting, not from argv."""
    (tmp_path / "ion.npz").write_bytes(b"")          # passes require_run
    monkeypatch.setattr(module, "RUN_DIR", tmp_path)
    monkeypatch.setattr(module, "RunDirectory", _BiphasicRun)
    with pytest.raises(ValueError, match="plot_detection_summary"):
        module.main()
    assert not (tmp_path / "figures").exists()       # refused before writing


def test_legacy_hedft_comparison_points_to_the_drag_score(tmp_path, monkeypatch):
    """A drag run is compared with TDDFT by diagnostics/plot_hedft_comparison."""
    (tmp_path / "ion.npz").write_bytes(b"")          # passes require_run
    monkeypatch.setattr(plot_legacy_hedft_comparison, "RUN_DIR", tmp_path)
    monkeypatch.setattr(plot_legacy_hedft_comparison, "RunDirectory", _BiphasicRun)
    with pytest.raises(ValueError, match="diagnostics/plot_hedft_comparison.py"):
        plot_legacy_hedft_comparison.main()
