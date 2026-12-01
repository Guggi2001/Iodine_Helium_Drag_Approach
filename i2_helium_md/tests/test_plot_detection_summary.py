"""``plot_detection_summary.py`` — the detection-stage figure set
(TIER2_DETECTION_SUMMARY_SPEC.md §2.2 / §4 (tag thesis-final), delivered 2026-07-22).

Locks: the fail-loud no-legacy-mode contract, the §4 roster order, the
metadata cover, the thesis B2 panels (per-bin mean-KE ratio, KED shapes for
n = 0-7 with the newly-populated n = 0 suppressed/bare channel, RQ3)
rendered from the ``DetectedEnsembleView``, and the thesis style. Synthetic
detections only; the committed ihe_ked reference directory is used for
the curve files (same idiom as ``test_ihe_ked``); Agg backend, figures
closed, nothing written to disk by the section builders.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402
from scipy.io import savemat  # noqa: E402

from tests.test_detected_view import make_rich_detection  # noqa: E402
from scripts.post_processing.common import thesis_panels  # noqa: E402

from i2_helium_md.postprocess import (  # noqa: E402
    detected_ensemble_view,
    load_ihe_ked_reference,
)
from i2_helium_md.postprocess.scoring.tier2_confirmation import (  # noqa: E402
    read_confirmation_detection,
)
from i2_helium_md.simulation.detection_stage import (  # noqa: E402
    save_detection_result,
)

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = (
    PROJECT_ROOT / "scripts" / "post_processing" / "diagnostics" / "plot_detection_summary.py"
)
IHE_KED_DIR = PROJECT_ROOT / "data" / "reference" / "ihe_ked"


@pytest.fixture(scope="module")
def mod():
    spec = importlib.util.spec_from_file_location(
        "plot_detection_summary_under_test", SCRIPT
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _detection():
    # 4 molecules / 8 ions: solvated n=1/2 (frozen), one suppressed pair
    # member (rides at handover n=6 on disk, scores bare), one retained,
    # one time_exhausted at n=1; speeds unit-scale A/ps.
    return make_rich_detection(
        [1.0, 2.0, 1.0, 2.0, 6.0, 9.0, 1.0, 1.0],
        ["frozen", "frozen", "frozen", "frozen",
         "suppressed", "droplet_retained", "time_exhausted", "frozen"],
        vx=[3.0, 2.0, 3.5, 2.1, 8.0, 99.0, 4.0, 3.2],
        vy=[4.0, 1.0, 3.0, 1.5, 6.0, 99.0, 0.0, 3.8],
        vz=[0.0, 0.5, 0.2, 0.3, 0.0, 99.0, 1.0, 0.1],
    )


ROSTER = (
    "detection_metadata",
    "ion_energy_budget",
    "detected_size_distribution",
    "detected_ihe_ked_mean_energy",
    "detected_ke_ratio",
    "detected_ked_shapes_3d",
    "detected_chord_map",
    "exit_vs_detection",
    "shed_timing",
    "detected_anisotropy",
    "detected_paper_v2_vmi",
    "detected_paper_v2_polar",
    "detected_paper_cov_radial_distribution",
    "detected_paper_cov_phi_distribution",
    "detected_paper_cov_angular_pair_cov",
    "detected_paper_cov_radial_pair_cov",
    "detected_paper_cov_pair_cov_traces",
)


class TestFailLoud:
    def test_fails_loudly_without_detection_npz(self, mod, tmp_path):
        with pytest.raises(FileNotFoundError, match="detection.npz"):
            mod.main(tmp_path)


class TestRoster:
    def test_section_order_matches_spec(self, mod, tmp_path):
        det = _detection()
        read = read_confirmation_detection(det, label="syn")
        view = detected_ensemble_view(det)
        sections = mod._sections(
            run_dir=tmp_path, cfg=None, det=det, read=read, view=view,
            ked_dir=None, ked_ref=None, abundance=None,
            paper_v2_ref_dir=None, paper_cov_ref_dir=None,
        )
        assert tuple(label for label, _ in sections) == ROSTER

    def test_reference_less_sections_skip(self, mod, tmp_path):
        det = _detection()
        read = read_confirmation_detection(det, label="syn")
        view = detected_ensemble_view(det)
        sections = dict(mod._sections(
            run_dir=tmp_path, cfg=None, det=det, read=read, view=view,
            ked_dir=None, ked_ref=None, abundance=None,
            paper_v2_ref_dir=None, paper_cov_ref_dir=None,
        ))
        for label in ("detected_paper_v2_vmi",
                      "detected_paper_cov_angular_pair_cov",
                      "detected_ke_ratio",
                      "detected_ked_shapes_3d",
                      "detected_chord_map",
                      "detected_anisotropy"):
            with pytest.raises(mod._SectionSkipped):
                sections[label]()

    def test_g13_pages_skip_a_run_without_md_artifacts(self, mod, tmp_path):
        # tmp_path holds no ion.npz and is no thesis pool
        det = _detection()
        sections = dict(mod._sections(
            run_dir=tmp_path, cfg=None, det=det,
            read=read_confirmation_detection(det, label="syn"),
            view=detected_ensemble_view(det), ked_dir=None, ked_ref=None,
            abundance=None, paper_v2_ref_dir=None, paper_cov_ref_dir=None,
        ))
        for label in ("exit_vs_detection", "shed_timing"):
            with pytest.raises(mod._SectionSkipped, match="no thesis pool"):
                sections[label]()


def _touch_artifacts(run_dir: Path, artifacts) -> None:
    run_dir.mkdir(parents=True, exist_ok=True)
    for a in artifacts:
        (run_dir / a).write_bytes(b"")


class TestMdSources:
    """Which directories the chord-map and g13 pages read (presence only)."""

    ARTS = thesis_panels.SHED_ARTIFACTS

    def test_a_run_with_the_artifacts_reads_itself(self, tmp_path):
        run = tmp_path / "any_run"
        _touch_artifacts(run, self.ARTS)
        assert thesis_panels.md_source_dirs(run, self.ARTS) == [run]

    def test_a_thesis_pool_reads_its_members(self, tmp_path):
        from i2_helium_md.presets import thesis_pool_members
        pool = tmp_path / "B2_N6000_pooled"
        _touch_artifacts(pool, ("detection.npz",))
        members = thesis_pool_members(pool)
        for m in members:
            _touch_artifacts(m, self.ARTS)
        assert thesis_panels.md_source_dirs(pool, self.ARTS) == members

    def test_an_incomplete_pool_skips_and_names_the_gap(self, tmp_path):
        from i2_helium_md.presets import thesis_pool_members
        pool = tmp_path / "B2_N6000_pooled"
        _touch_artifacts(pool, ("detection.npz",))
        members = thesis_pool_members(pool)
        for m in members:
            _touch_artifacts(m, self.ARTS)
        (members[2] / "stage1_events.npz").unlink()
        with pytest.raises(thesis_panels._SectionSkipped,
                           match=f"{members[2].name}/stage1_events.npz"):
            thesis_panels.md_source_dirs(pool, self.ARTS)

    def test_g13_read_skips_sheds_that_are_not_co_moving(self, tmp_path):
        from i2_helium_md.config import SimConfig
        from i2_helium_md.simulation.run_directory import RunDirectory
        run = tmp_path / "cold_run"
        _touch_artifacts(run, self.ARTS)
        RunDirectory(run).save_cfg(SimConfig())        # default convention: cold
        with pytest.raises(thesis_panels._SectionSkipped, match="co_moving"):
            thesis_panels.shed_read(run)

    def test_once_reads_once_and_repeats_a_skip(self):
        calls = []

        def load():
            calls.append(1)
            raise thesis_panels._SectionSkipped("nothing to read")

        get = thesis_panels.once(load)
        for _ in range(2):
            with pytest.raises(thesis_panels._SectionSkipped, match="nothing"):
                get()
        assert len(calls) == 1
        ok = thesis_panels.once(lambda: calls.append(2) or "read")
        assert ok() == ok() == "read" and calls.count(2) == 1

    def test_run_name_is_the_printed_law_name_or_the_directory(self, tmp_path):
        assert thesis_panels.run_name(tmp_path / "B2_N6000_pooled") == "LQ"
        assert thesis_panels.run_name(tmp_path / "my_run") == "my_run"


class TestThesisFigurePages:
    def test_anisotropy_skips_when_no_fragment_has_enough_ions(self, tmp_path):
        # 8 synthetic ions: every fragment is below MIN_COUNT = 20
        save_detection_result(_detection(), tmp_path / "detection.npz")
        beta_ref = PROJECT_ROOT / "data" / "reference" / "ihe_ked" / "IHe_KED_beta.csv"
        with pytest.raises(thesis_panels._SectionSkipped, match="gated ions"):
            thesis_panels.section_anisotropy(tmp_path, beta_ref)

    def test_anisotropy_legend_carries_the_run_name(self):
        from scripts.post_processing.thesis.tier2_anisotropy_figure import (
            BetaSeries, build_figure)
        model = BetaSeries(n=np.array([0, 1]), beta=np.array([1.9, 2.0]),
                           beta_se=np.array([0.05, 0.05]), count=np.array([30, 40]))
        exp = BetaSeries(n=np.array([0, 1]), beta=np.array([1.5, 1.6]))
        fig = build_figure(model, exp, sim_name="my_run")
        try:
            assert [t.get_text() for t in fig.axes[0].get_legend().get_texts()] == [
                "my_run", "Experiment"]
        finally:
            plt.close(fig)

    def test_chord_map_labels_carry_the_run_name(self):
        from scripts.post_processing.thesis import tier2_g6_chord_map as g6
        rng = np.random.default_rng(1)
        k = 200
        d = {"chord": rng.uniform(25, 85, k), "n": rng.integers(0, 4, k).astype(float),
             "scored": np.ones(k, bool), "ke": rng.uniform(0.2, 1.2, k),
             "supp": np.zeros(k, bool)}
        d["n_scorer"] = d["n"]
        fig = g6._draw(d, None, {"B2": g6._binned_from_ions(d)}, (40.0, 60.0),
                       (0.9, 0.85), sim_name="my_run")
        try:
            labels = [t.get_text() for t in fig.axes[-1].get_legend().get_texts()]
            assert any(lab.startswith("my_run") for lab in labels)
            assert not any(lab.startswith("LQ") for lab in labels)
        finally:
            plt.close(fig)


class TestMetadataCover:
    def test_metadata_section_renders_stage_identity(self, mod, tmp_path):
        det = _detection()
        read = read_confirmation_detection(det, label="syn")
        cfg = {"drag_form": "capped_cubic",
               "internal_energy_cooling_tau_ps": 3.2,
               "dissociation_ladder": "rq4graded",
               "drag_coefficients": {"coefficients": {"v_c": 7.25,
                                                      "p_tail": -1.0}}}
        fig = mod._section_detection_metadata(
            tmp_path, cfg, det, read
        )
        assert isinstance(fig, plt.Figure)
        text = " ".join(t.get_text() for t in fig.texts)
        assert "t_detect" in text
        assert "suppressed" in text
        assert "droplet_retained" in text
        assert "capped_cubic" in text
        plt.close(fig)


def _ked_ref():
    if not IHE_KED_DIR.exists():
        pytest.skip("committed ihe_ked reference not present")
    return load_ihe_ked_reference(IHE_KED_DIR / "IHe_KED_reference.csv")


class TestKedShapes:
    def test_eight_panels_n0_to_n7_on_the_energy_axis(self, mod):
        view = detected_ensemble_view(_detection())
        fig = mod.section_ked_shapes(view, IHE_KED_DIR, _ked_ref(),
                                     stage_note=mod._DETECTED_NOTE)
        try:
            axes = [ax for ax in fig.axes if ax.axison]
            assert [ax.get_title() for ax in axes] == [f"$n = {n}$" for n in range(8)]
            want = thesis_panels.KED_SHAPES_STYLE["e_xlim_by_n"]
            assert [ax.get_xlim() for ax in axes] == [want[n] for n in range(8)]
            assert all("eV" in ax.get_xlabel() for ax in axes[-2:])
        finally:
            plt.close(fig)

    def test_n0_panel_carries_the_suppressed_channel(self, mod):
        # the RQ3 gain: the n = 0 panel is populated by the suppressed/bare
        # channel (one suppressed ion in the synthetic detection)
        view = detected_ensemble_view(_detection())
        fig = mod.section_ked_shapes(view, IHE_KED_DIR, _ked_ref(),
                                     stage_note=mod._DETECTED_NOTE)
        try:
            n0_texts = [t.get_text() for t in fig.axes[0].texts]
            assert "$N = 1$" in n0_texts, n0_texts
            note = " ".join(t.get_text() for t in fig.texts)
            assert "suppressed" in note and "not verified" in note
        finally:
            plt.close(fig)

    def test_simulation_drawn_in_the_thesis_colour(self, mod):
        from scripts.post_processing.common.thesis_style import EXP_COLOR, SIM_COLOR
        view = detected_ensemble_view(_detection())
        fig = mod.section_ked_shapes(view, IHE_KED_DIR, _ked_ref(),
                                     stage_note=mod._DETECTED_NOTE)
        try:
            colors = {ln.get_label(): ln.get_color() for ln in fig.axes[1].lines}
            assert colors["Experiment (smoothed)"] == EXP_COLOR
            assert any(lab.startswith("Simulation (") and col == SIM_COLOR
                       for lab, col in colors.items())
        finally:
            plt.close(fig)


class TestKeRatio:
    def test_ratio_page_annotates_the_profiled_chi2(self, mod):
        det = _detection()
        read = read_confirmation_detection(det, label="syn")
        ked_ref = _ked_ref()
        med, _ = thesis_panels._detected_ke_scores(read, ked_ref)
        fig = mod.section_ke_ratio(read, ked_ref)
        try:
            text = " ".join(t.get_text() for t in fig.axes[0].texts)
            assert f"{med.chi2_profiled:.1f}" in text
            assert r"a_\mathrm{calib}" in text and r"b_\mathrm{cond}" in text
            assert fig.axes[0].get_ylabel() == thesis_panels.FIG_B2_2["ylabel_ratio"]
        finally:
            plt.close(fig)


def _write_synthetic_cov_reference(reference_dir: Path) -> None:
    """Tiny covariance reference satisfying the loader contract
    (the ``test_plot_paper_cov_smoke`` fixture recipe)."""
    reference_dir.mkdir(parents=True, exist_ok=True)
    n_theta, n_v = 16, 20
    cov_angular = np.zeros((n_theta, n_theta), dtype=float)
    cov_radial = np.zeros((n_v, n_v), dtype=float)
    cov_angular[3, 11] = cov_angular[11, 3] = 1.0
    cov_radial[5, 7] = cov_radial[7, 5] = 1.0
    savemat(
        reference_dir / "iplus_he_covariance.mat",
        {
            "cov_angular": cov_angular,
            "cov_radial": cov_radial,
            "theta_centers_rad": np.linspace(
                -np.pi, np.pi, n_theta, endpoint=False
            ),
            "velocity_centers_mps": np.linspace(0.0, 2500.0, n_v),
        },
    )


def _write_synthetic_polar_reference(reference_dir: Path) -> None:
    """Tiny polar VMI image reference (the ``test_paper_v2`` npz +
    json-sidecar recipe, under the ``images/`` subdirectory the
    optional-image loader searches)."""
    image_dir = reference_dir / "images"
    image_dir.mkdir(parents=True, exist_ok=True)
    phi = np.linspace(0.0, 2.0 * np.pi, 12, endpoint=False)
    v_radius_mps = np.linspace(0.0, 800.0, 9)
    intensity = np.outer(np.cos(phi) ** 2 + 1.0, v_radius_mps + 1.0)
    np.savez(
        image_dir / "iplus_he_high_snr_vmi_polar_image.npz",
        phi_rad=phi,
        v_radius_mps=v_radius_mps,
        intensity_polar=intensity,
    )
    (image_dir / "iplus_he_high_snr_vmi_polar_image.json").write_text(
        json.dumps({"channel": "synthetic polar test fixture"}),
        encoding="ascii",
    )


class TestReferenceBackedSmoke:
    """Spec §5 'smoke render of every roster section on synthetic
    fixtures' — the reference-backed sections rendered from a
    ``DetectedEnsembleView``, locking the view's five-attribute surface
    against the frozen VMI/polar/cov helpers (a sixth checkpoint
    attribute read anywhere in that stack fails here, not at the next
    production render)."""

    MASS_AMU = 131.0  # detected n = 1 channel

    def test_vmi_renders_from_view_without_image_export(self, mod, tmp_path):
        # empty reference dir: the experimental panel renders its
        # "not exported" placeholder; the simulated map is built from
        # the view (the attribute-surface lock this test is for)
        view = detected_ensemble_view(_detection())
        ref_dir = tmp_path / "paper_v2_empty"
        ref_dir.mkdir()
        fig = mod._section_paper_v2_vmi(
            view, ref_dir, 0.2, mass_amu=self.MASS_AMU,
            stage_note=mod._TIER3_NOTE,
        )
        assert isinstance(fig, plt.Figure)
        note = " ".join(t.get_text() for t in fig.texts)
        assert "Tier-3" in note
        plt.close(fig)

    def test_vmi_maps_are_rasterized_for_the_pdf(self, mod, tmp_path):
        # vector meshes show hairline seams (grid lines) in PDF viewers
        from matplotlib.collections import QuadMesh
        view = detected_ensemble_view(_detection())
        ref_dir = tmp_path / "paper_v2_empty"
        ref_dir.mkdir()
        fig = mod._section_paper_v2_vmi(
            view, ref_dir, 0.2, mass_amu=self.MASS_AMU,
            stage_note=mod._TIER3_NOTE,
        )
        try:
            mod.rasterize_meshes(fig)
            meshes = [c for ax in fig.axes for c in ax.collections
                      if isinstance(c, QuadMesh)]
            assert meshes and all(m.get_rasterized() for m in meshes)
        finally:
            plt.close(fig)

    def test_polar_renders_from_view(self, mod, tmp_path):
        view = detected_ensemble_view(_detection())
        ref_dir = tmp_path / "paper_v2"
        _write_synthetic_polar_reference(ref_dir)
        fig = mod._section_paper_v2_polar(
            view, ref_dir, 0.2, mass_amu=self.MASS_AMU,
            stage_note=mod._TIER3_NOTE,
        )
        assert isinstance(fig, plt.Figure)
        plt.close(fig)

    def test_all_five_cov_sections_render_from_view(self, mod, tmp_path):
        # the two-detected-fragments pairing: molecule 2's fragments
        # (rows 2 and 6) are both detected at n = 1, so exactly one
        # pair survives the pair-AND in the 131 amu gate
        view = detected_ensemble_view(_detection())
        cov_dir = tmp_path / "paper_cov"
        _write_synthetic_cov_reference(cov_dir)
        builders = (
            lambda: mod._section_paper_cov_radial_distribution(
                view, cov_dir, None, mass_amu=self.MASS_AMU,
                stage_note=mod._TIER3_NOTE),
            lambda: mod._section_paper_cov_phi_distribution(
                view, cov_dir, mass_amu=self.MASS_AMU,
                stage_note=mod._TIER3_NOTE),
            lambda: mod._section_paper_cov_angular(
                view, cov_dir, mass_amu=self.MASS_AMU,
                stage_note=mod._TIER3_NOTE),
            lambda: mod._section_paper_cov_radial(
                view, cov_dir, mass_amu=self.MASS_AMU,
                stage_note=mod._TIER3_NOTE),
            lambda: mod._section_paper_cov_traces(
                view, cov_dir, mass_amu=self.MASS_AMU,
                stage_note=mod._TIER3_NOTE),
        )
        for builder in builders:
            fig = builder()
            assert isinstance(fig, plt.Figure)
            plt.close(fig)


class TestArtifactRoundTrip:
    def test_load_path_via_saved_detection(self, mod, tmp_path):
        save_detection_result(_detection(), tmp_path / "detection.npz")
        (tmp_path / "cfg.json").write_text("{}", encoding="utf-8")
        det, read, view, cfg = mod._load_inputs(tmp_path)
        assert view.num_molecules == 4
        assert read.num_ions == 8
        assert np.isnan(view.mass_final_kg[5])  # retained forced out
        assert cfg == {}
