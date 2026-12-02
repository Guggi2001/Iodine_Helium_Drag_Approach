"""scripts/common/calibration_runs.py: the calibration builders, the thesis runs, and that readers run nothing.

The builder tests read only the committed fit_parameters.json bundles and run no
propagation: each builds a ``SimConfig`` and inspects it.
"""

from __future__ import annotations

import ast
import dataclasses
import itertools
import json
import re
from pathlib import Path

import pytest

from i2_helium_md import DRAG_BUNDLE_CATALOG, load_capped_cc, resolve_drag_bundle_dir
from i2_helium_md.presets import same_model
from i2_helium_md.simulation import battery
from i2_helium_md.simulation.battery import LOCK_NAME, RunDirectoryMismatch
from i2_helium_md.simulation.run_directory import RunDirectory
from scripts import gen_calibration_runs
from scripts.common import calibration_runs
from scripts.common import method_b_ridge as ridge
from scripts.common.calibration_runs import (
    BUNDLE_M_EFF_AMU,
    CALIBRATION_M_EFF_AMU,
    CALIBRATION_WINDOWS_PS,
    build_drag_cfg,
    build_calibration_cfg,
    run_dir_name,
)

ROOT = Path(__file__).resolve().parents[1]
CALIBRATION_ROOT = calibration_runs.CALIBRATION_ROOT
LQ_9A = "LQ/9A"
#: Every law with both cases, and the 18 A stuck demonstration.
NAMES = {"LQ/18A", "LQ/9A", "LQ_eff/18A", "LQ_eff/9A", "CC/18A", "CC/9A", "LQ_stuck/18A"}
_LQ_COEFFS = {"a": 18.007189923460135, "c": 1.6}
#: Directory of the ridge script's LQ exit-bound run.
RIDGE_LQ = "9A_drag_srho3p5A18A_linear_quadratic_N50_g11m21B2"


def fake_run(path, cfg):
    """A complete run directory of ``cfg`` with empty checkpoints."""
    path.mkdir(parents=True, exist_ok=True)
    run = RunDirectory(path)
    run.save_cfg(cfg)
    empty_zip = b"PK\x05\x06" + bytes(18)
    for name in ("neutral.npz", "ion.npz"):
        (path / name).write_bytes(empty_zip)


def contents(path):
    return {p.name: p.read_bytes() for p in path.iterdir()}


def test_names():
    assert set(calibration_runs.calibration_runs()) == NAMES


@pytest.mark.parametrize("run", calibration_runs.CALIBRATION_RUNS, ids=lambda r: r.name)
def test_calibration_configs(run):
    cfg = run.cfg()
    if run.law == "CC":
        assert cfg.drag_coefficients.coefficients["v_c"] == 5.4
    else:
        assert cfg.drag_coefficients.coefficients == {
            "LQ": _LQ_COEFFS, "LQ_eff": {"a": 19.8, "c": 1.6}}[run.law]
    assert cfg.m_eff_amu == 126.90 + 21 * 4.0026
    assert (cfg.num_molecules, cfg.seed) == (50, 20260604)
    assert cfg.ion_simulation_time == run.ion_time_ps
    if run.e_bind_eV is not None or run.law == "LQ":
        assert cfg.binding_energy_I_ion_eV == (run.e_bind_eV or 0.11727328616561973)


def test_the_seven_runs_are_seven_models():
    cfgs = list(calibration_runs.calibration_runs().values())
    assert len(cfgs) == 7
    assert all(same_model(a, b) for i, a in enumerate(cfgs) for b in cfgs[:i])


def test_names_state_law_folder_and_geometry():
    for name, cfg in calibration_runs.calibration_runs().items():
        folder, case = re.fullmatch(r"(LQ_eff|LQ_stuck|LQ|CC)/(\d+A)", name).groups()
        assert cfg.R0_GS_angstrom == float(case[:-1])
        law = "LQ" if folder == "LQ_stuck" else folder
        assert cfg.drag_bundle == law, name
        if law == "CC":
            assert cfg.drag_coefficients.coefficients["v_c"] == 5.4
        else:
            assert cfg.drag_coefficients.coefficients == {
                "LQ": _LQ_COEFFS, "LQ_eff": {"a": 19.8, "c": 1.6}}[law]


def test_every_law_has_both_cases_and_stuck_has_18a():
    names = set(calibration_runs.calibration_runs())
    for law in ("LQ", "LQ_eff", "CC"):
        assert {f"{law}/{case}" for case in calibration_runs.CASES} <= names
    assert {n for n in names if n.startswith("LQ_stuck/")} == {"LQ_stuck/18A"}
    assert set(calibration_runs.LAW_FOLDERS) == {n.split("/")[0] for n in names}


def test_every_run_is_a_calibration_run():
    assert {run.name for run in calibration_runs.CALIBRATION_RUNS} == NAMES


def test_lq_eff_9a_is_the_ridge_points_exit_bound_model():
    """Built from the LQ_eff law, it is the model of the ridge's exit-bound check
    of LQ_eff (``method_b_ridge.point_cfg``); only the bundle labels differ."""
    from scripts.common.method_b_ridge import point_cfg

    a, c, e_bind = calibration_runs.LINEAR_QUADRATIC_LAWS["LQ_eff"]
    ridge = point_cfg(c, a, e_bind, mass_amu=calibration_runs.CALIBRATION_M_EFF_AMU)
    assert same_model(calibration_runs.calibration_runs()["LQ_eff/9A"], ridge) == []


@pytest.mark.parametrize("law", ["LQ", "LQ_eff", "CC"])
def test_exit_bound_run_of_each_law(law):
    assert calibration_runs.bound_run_name(law) == f"{law}/9A"


def test_missing_run_names_the_driver(tmp_path):
    with pytest.raises(FileNotFoundError, match="gen_calibration_runs.py"):
        calibration_runs.finished_calibration_run(LQ_9A, root=tmp_path)


def test_empty_directory_names_the_driver(tmp_path):
    (tmp_path / LQ_9A).mkdir(parents=True)
    with pytest.raises(FileNotFoundError, match="gen_calibration_runs.py"):
        calibration_runs.finished_calibration_run(LQ_9A, root=tmp_path)


def test_unknown_name_lists_the_choices(tmp_path):
    with pytest.raises(KeyError, match="LQ_stuck/18A"):
        calibration_runs.finished_calibration_run("nope", root=tmp_path)
    with pytest.raises(KeyError, match="CC"):
        calibration_runs.bound_run_name("B9")


def test_another_model_is_refused_and_untouched(tmp_path):
    cfg = dataclasses.replace(calibration_runs.calibration_runs()[LQ_9A], num_molecules=7)
    fake_run(tmp_path / LQ_9A, cfg)
    before = contents(tmp_path / LQ_9A)
    with pytest.raises(RunDirectoryMismatch, match="num_molecules"):
        calibration_runs.finished_calibration_run(LQ_9A, root=tmp_path)
    assert contents(tmp_path / LQ_9A) == before


@pytest.mark.parametrize("spoil", ["partial", "claimed"])
def test_partial_or_claimed_run_is_refused(tmp_path, spoil):
    path = tmp_path / LQ_9A
    fake_run(path, calibration_runs.calibration_runs()[LQ_9A])
    if spoil == "partial":
        (path / "ion.npz").unlink()
    else:
        (path / LOCK_NAME).touch()
    with pytest.raises(RunDirectoryMismatch):
        calibration_runs.finished_calibration_run(LQ_9A, root=tmp_path)


def test_matching_run_is_returned(tmp_path):
    fake_run(tmp_path / LQ_9A, calibration_runs.calibration_runs()[LQ_9A])
    assert calibration_runs.finished_calibration_run(LQ_9A, root=tmp_path).load_cfg().num_molecules == 50


def test_stored_runs_are_the_ones_the_figures_expect():
    if not all((CALIBRATION_ROOT / name / "ion.npz").is_file() for name in NAMES):
        pytest.skip("calibration runs not on disk")
    for name in NAMES:
        calibration_runs.finished_calibration_run(name)


@pytest.mark.parametrize("script", ["calibration_run_figures", "calibration_scores"])
def test_figure_scripts_import_no_run_writer(script):
    path = ROOT / "scripts" / "post_processing" / "thesis" / f"{script}.py"
    names = {a.name for node in ast.walk(ast.parse(path.read_text(encoding="utf-8")))
             if isinstance(node, (ast.Import, ast.ImportFrom)) for a in node.names}
    assert not names & {"run_neutral_propagation", "run_neutral_and_ion"}


def test_calibration_generator_refuses_another_model(tmp_path, monkeypatch):
    """A custom law folder holding another model is never replaced in place."""
    path = tmp_path / "custom" / gen_calibration_runs.RUN_NAME / "18A"
    fake_run(path, dataclasses.replace(calibration_runs.calibration_runs()["LQ/18A"],
                                       num_molecules=7))
    before = contents(path)
    monkeypatch.setattr(gen_calibration_runs, "OUTPUT_ROOT", tmp_path)
    monkeypatch.setattr(gen_calibration_runs, "RUN_SET", "custom")
    monkeypatch.setattr(gen_calibration_runs, "write_figures",
                        lambda law_dir: pytest.fail("drew figures"))
    with pytest.raises(SystemExit, match="num_molecules.*\n.*RUN_NAME"):
        gen_calibration_runs.main()
    assert contents(path) == before


def test_exit_bound_mode_refuses_another_model(tmp_path, monkeypatch):
    name = RIDGE_LQ
    fake_run(tmp_path / name, dataclasses.replace(calibration_runs.calibration_runs()[LQ_9A], num_molecules=7))
    before = contents(tmp_path / name)
    monkeypatch.setattr(ridge, "RUNS_ROOT", tmp_path)
    monkeypatch.setattr(ridge, "dump_json", lambda row, path: pytest.fail(f"wrote {path}"))
    with pytest.raises(RunDirectoryMismatch):
        ridge.run_bound_m21(["LQ"])
    assert contents(tmp_path / name) == before
    assert json.loads(before["cfg.json"])["num_molecules"] == 7


def _record(monkeypatch, tmp_path, **settings):
    """Run the generator into ``tmp_path`` with MD and figures recorded, not done."""
    runs, figures = {}, []
    for name, value in dict(OUTPUT_ROOT=tmp_path, **settings).items():
        monkeypatch.setattr(gen_calibration_runs, name, value)
    monkeypatch.setattr(gen_calibration_runs, "run_neutral_and_ion",
                        lambda cfg, run_dir: runs.__setitem__(
                            run_dir.relative_to(tmp_path).as_posix(), cfg))
    monkeypatch.setattr(gen_calibration_runs, "write_figures",
                        lambda law_dir: figures.append(law_dir.relative_to(tmp_path).as_posix()))
    assert gen_calibration_runs.main() == 0
    return runs, figures


def test_thesis_set_makes_the_seven_runs_and_the_figures_of_each_law(tmp_path, monkeypatch):
    assert gen_calibration_runs.RUN_SET == "thesis"
    runs, figures = _record(monkeypatch, tmp_path)
    assert set(runs) == NAMES
    for name, cfg in calibration_runs.calibration_runs().items():
        assert same_model(runs[name], cfg) == []
    assert figures == list(calibration_runs.LAW_FOLDERS)


def test_custom_pair_at_the_defaults_is_the_lq_pair(tmp_path, monkeypatch):
    runs, figures = _record(monkeypatch, tmp_path, RUN_SET="custom", RUN_NAME="mine")
    thesis = calibration_runs.calibration_runs()
    assert set(runs) == {"custom/mine/18A", "custom/mine/9A"}
    for case in calibration_runs.CASES:
        assert runs[f"custom/mine/{case}"] == thesis[f"LQ/{case}"]
    assert figures == ["custom/mine"]


def test_custom_pair_with_a_coefficient_override_is_a_custom_law(tmp_path, monkeypatch):
    runs, _ = _record(monkeypatch, tmp_path, RUN_SET="custom", RUN_NAME="c2",
                      COEFF_OVERRIDES={"c": 2.0})
    for cfg in runs.values():
        assert cfg.drag_bundle == "custom"
        assert dict(cfg.drag_coefficients.coefficients) == {"a": _LQ_COEFFS["a"], "c": 2.0}
        assert cfg.drag_coefficients.extraction_mass_amu == cfg.m_eff_amu == _M21_AMU
        assert cfg.mass_scenario == "fixed"


def test_custom_pair_with_an_own_form_is_a_custom_law(tmp_path, monkeypatch):
    runs, _ = _record(monkeypatch, tmp_path, RUN_SET="custom", RUN_NAME="cubic",
                      DRAG_FORM="linear_cubic", DRAG_COEFFS={"a": 15.0, "b": 0.5})
    for cfg in runs.values():
        assert (cfg.drag_form, cfg.drag_bundle) == ("linear_cubic", "custom")
        assert dict(cfg.drag_coefficients.coefficients) == {"a": 15.0, "b": 0.5}


def test_generator_defaults_are_the_base_law():
    assert gen_calibration_runs.DRAG_FORM is None
    assert gen_calibration_runs.DRAG_COEFFS is None
    assert not hasattr(gen_calibration_runs, "LAW_SOURCE")


def test_custom_pair_of_one_case(tmp_path, monkeypatch):
    runs, figures = _record(monkeypatch, tmp_path, RUN_SET="custom", RUN_NAME="one",
                            CASES_TO_RUN=("9A",))
    assert set(runs) == {"custom/one/9A"}
    assert figures == ["custom/one"]


@pytest.mark.parametrize("settings, match", [
    (dict(RUN_NAME="a/b"), "RUN_NAME"),
    (dict(COEFF_OVERRIDES={"b": 1.0}), "COEFF_OVERRIDES"),
    (dict(DRAG_FORM="quartic", DRAG_COEFFS={"a": 1.0}), "DRAG_FORM"),
    (dict(DRAG_FORM="linear_cubic", DRAG_COEFFS={"a": 5.0, "b": 1.0},
          COEFF_OVERRIDES={"c": 2.0}), "not both"),
    (dict(DRAG_COEFFS={"a": 5.0, "b": 1.0}), "DRAG_FORM"),
    (dict(CASES_TO_RUN=("12A",)), "CASES_TO_RUN"),
    (dict(RIDGE_C=9.99), "c9p990"),
])
def test_custom_settings_errors_are_one_line_and_run_nothing(tmp_path, monkeypatch,
                                                             settings, match):
    for name, value in dict(OUTPUT_ROOT=tmp_path, RUN_SET="custom", **settings).items():
        monkeypatch.setattr(gen_calibration_runs, name, value)
    monkeypatch.setattr(gen_calibration_runs, "run_neutral_and_ion",
                        lambda *a: pytest.fail("ran MD"))
    with pytest.raises(SystemExit, match=f"settings not accepted: .*{match}"):
        gen_calibration_runs.main()
    assert not any(tmp_path.iterdir())


def test_custom_gate_width_is_set_and_accepted():
    cfg = calibration_runs.build_custom_calibration_cfg("18A", gate_A=5.0)
    assert (cfg.drag_spatial_gate, cfg.drag_gate_steepness) == ("erf_independent", 5.0)
    assert cfg.allow_inconsistent_gate_pairing
    assert cfg.drag_bundle == "LQ"


def test_custom_mass_is_the_fixed_run_mass():
    cfg = calibration_runs.build_custom_calibration_cfg("9A", mass_amu=250.0)
    assert cfg.m_eff_amu == cfg.mass_initial_amu == 250.0


def test_one_21_he_mass_for_the_thesis_runs_and_the_generator():
    """The thesis runs, the generator's default and the ridge use one mass, I+ + 21 He."""
    assert CALIBRATION_M_EFF_AMU == ridge.RIDGE_M_EFF_AMU == _M21_AMU
    assert gen_calibration_runs.MASS_AMU is None
    assert BUNDLE_M_EFF_AMU == 202.953908


def test_unknown_set_is_refused(monkeypatch):
    monkeypatch.setattr(gen_calibration_runs, "RUN_SET", "tiny")
    with pytest.raises(SystemExit, match="thesis"):
        gen_calibration_runs.main()


def test_stored_thesis_set_is_recognised_and_nothing_is_run(monkeypatch):
    if not all((CALIBRATION_ROOT / name / "ion.npz").is_file() for name in NAMES):
        pytest.skip("calibration runs not on disk")
    monkeypatch.setattr(battery, "run_neutral_propagation",
                        lambda *a, **k: pytest.fail("would run MD"))
    monkeypatch.setattr(gen_calibration_runs, "write_figures", lambda law_dir: None)
    assert gen_calibration_runs.OUTPUT_ROOT == CALIBRATION_ROOT
    assert gen_calibration_runs.main() == 0


def test_every_thesis_config_runs(tmp_path):
    for name, cfg in calibration_runs.calibration_runs().items():
        battery.run_neutral_and_ion(
            dataclasses.replace(cfg, num_molecules=2, ion_simulation_time=0.05), tmp_path / name)
        assert (tmp_path / name / "ion.npz").is_file()


# --- builders --------------------------------------------------------------

_CASES = ("9A", "18A")
_BUILD_KW = dict(num_molecules=2, ion_time_ps=0.02, dt_ion_ps=0.01, seed=123)


@pytest.mark.parametrize(
    "case,variant", list(itertools.product(_CASES, sorted(DRAG_BUNDLE_CATALOG)))
)
def test_every_catalog_variant_builds_and_validates(case, variant):
    """Each catalog bundle wires onto either geometry and validates.

    Pins the section-6.5.1 pairing identity: the cfg's binding equals the
    bundle's stamped effective binding, so ``validate()`` passes with no escape
    hatch, and the cfg form matches the bundle's stamped form.
    """
    cfg = build_drag_cfg(case, variant, **_BUILD_KW)
    cfg.validate()  # raises on any guard failure

    assert cfg.drag_coefficients is not None
    assert cfg.drag_form == cfg.drag_coefficients.form
    assert cfg.mass_scenario == "fixed"
    assert cfg.m_eff_amu == BUNDLE_M_EFF_AMU
    assert cfg.drag_coefficients.extraction_mass_amu == BUNDLE_M_EFF_AMU
    # The coupled-pair identity (binding wired straight from the bundle).
    assert (
        cfg.binding_energy_I_ion_eV
        == cfg.drag_coefficients.effective_binding_energy_I_ion_eV
    )


def test_default_build_matches_committed_bundle_coefficients():
    """With no overrides the cfg carries the committed coefficients verbatim."""
    from i2_helium_md import load_drag_coefficients

    coeffs = load_drag_coefficients(
        resolve_drag_bundle_dir("CC"),
        expected_m_eff_amu=BUNDLE_M_EFF_AMU,
    )
    cfg = build_drag_cfg("18A", "CC", **_BUILD_KW)
    assert cfg.drag_coefficients.coefficients == coeffs.coefficients
    assert (
        cfg.drag_coefficients.effective_binding_energy_I_ion_eV
        == coeffs.effective_binding_energy_I_ion_eV
    )


def test_coeff_override_lands_in_cfg():
    """A coefficient override replaces just that key; the rest stay committed."""
    cfg = build_drag_cfg(
        "18A", "CC", coeff_overrides={"b": 9.99}, **_BUILD_KW
    )
    assert cfg.drag_form == "linear_cubic"
    assert cfg.drag_coefficients.coefficients["b"] == 9.99
    # a is untouched (still the committed a = 0 of CC).
    assert cfg.drag_coefficients.coefficients["a"] == 0.0
    cfg.validate()


def test_e_bind_override_ties_both_fields_and_validates():
    """An E_bind override is wired into both the cfg and the bundle identity."""
    cfg = build_drag_cfg(
        "9A", "CC", e_bind_override=0.222, **_BUILD_KW
    )
    assert cfg.binding_energy_I_ion_eV == 0.222
    assert cfg.drag_coefficients.effective_binding_energy_I_ion_eV == 0.222
    cfg.validate()  # identity holds, no escape hatch needed


_LQ = "LQ"
_M21_AMU = 126.90 + 21 * 4.0026   # I+ + 21 He, constants.py m(n) convention


def test_m_eff_override_sets_mass_and_stamp_and_validates():
    """Extraction mass: a full lq override at m = 21 sets cfg mass and the bundle stamp."""
    cfg = build_drag_cfg("9A", _LQ, coeff_overrides={"a": 18.0, "c": 1.6},
                         e_bind_override=0.117, m_eff_amu=_M21_AMU, **_BUILD_KW)
    assert cfg.m_eff_amu == cfg.mass_initial_amu == _M21_AMU
    assert cfg.drag_coefficients.extraction_mass_amu == _M21_AMU
    cfg.validate()   # the §6.5 mass guard accepts the restamped pair


def test_m_eff_override_at_reference_mass_is_identity():
    """The mass parameter at BUNDLE_M_EFF_AMU builds the same cfg as no parameter."""
    kw = dict(coeff_overrides={"a": 18.0, "c": 1.6}, e_bind_override=0.117, **_BUILD_KW)
    assert (build_drag_cfg("9A", _LQ, m_eff_amu=BUNDLE_M_EFF_AMU, **kw)
            == build_drag_cfg("9A", _LQ, **kw))


def test_m_eff_override_without_coeff_overrides_runs_committed_law():
    """The committed bundle law at m = 21: coefficients verbatim, run cfg restamped."""
    plain = build_drag_cfg("18A", _LQ, **_BUILD_KW)
    heavy = build_drag_cfg("18A", _LQ, m_eff_amu=_M21_AMU, **_BUILD_KW)
    assert heavy.drag_coefficients.coefficients == plain.drag_coefficients.coefficients
    assert heavy.binding_energy_I_ion_eV == plain.binding_energy_I_ion_eV
    assert heavy.m_eff_amu == heavy.drag_coefficients.extraction_mass_amu == _M21_AMU
    heavy.validate()


def test_m_eff_override_must_be_positive():
    with pytest.raises(ValueError, match="must be positive"):
        build_drag_cfg("9A", _LQ, m_eff_amu=0.0, **_BUILD_KW)


def test_unknown_override_key_for_form_raises():
    """An override key that is not a coefficient of the form is refused."""
    with pytest.raises(ValueError, match="not coefficients of form"):
        # 'c' is a linear_quadratic key, not valid for linear_cubic.
        build_drag_cfg(
            "18A", "CC", coeff_overrides={"c": 1.0}, **_BUILD_KW
        )


def test_unknown_case_and_variant_raise():
    with pytest.raises(ValueError, match="CASE must be one of"):
        build_drag_cfg("12A", "CC", **_BUILD_KW)
    with pytest.raises(ValueError, match="variant must be one of"):
        build_drag_cfg("9A", "nope", **_BUILD_KW)


def test_calibration_lq_laws_are_the_bundles():
    for law in ("LQ", "LQ_eff"):
        assert build_calibration_cfg("18A", law, **_BUILD_KW) == build_drag_cfg("18A", law, **_BUILD_KW)


def test_calibration_cc_runs_capped_at_the_3p5_gate():
    cfg = build_calibration_cfg("9A", "CC", m_eff_amu=_M21_AMU, **_BUILD_KW)
    assert cfg.drag_form == "capped_cubic"
    assert cfg.drag_coefficients.coefficients == load_capped_cc().coefficients
    assert cfg.drag_coefficients.extraction_mass_amu == _M21_AMU
    assert (cfg.drag_spatial_gate, cfg.drag_gate_steepness) == ("erf_independent", 3.5)
    assert cfg.allow_inconsistent_gate_pairing


def test_calibration_ridge_point_is_the_committed_m21_fit():
    cfg = build_calibration_cfg("18A", "LQ", ridge_c=1.6, m_eff_amu=_M21_AMU, **_BUILD_KW)
    assert cfg.drag_coefficients.coefficients == {"a": 17.75706787001758, "c": 1.6}
    assert cfg.binding_energy_I_ion_eV == 0.11766211392031967
    override = build_calibration_cfg("18A", "LQ", ridge_c=1.6, e_bind_override=0.3,
                               m_eff_amu=_M21_AMU, **_BUILD_KW)
    assert override.binding_energy_I_ion_eV == 0.3


def test_calibration_ridge_needs_lq_and_an_existing_point():
    with pytest.raises(ValueError, match="ridge_c needs"):
        build_calibration_cfg("18A", "CC", ridge_c=1.6, **_BUILD_KW)
    with pytest.raises(FileNotFoundError):
        build_calibration_cfg("18A", "LQ", ridge_c=1.8, **_BUILD_KW)


def test_run_dir_name_keeps_the_stored_id_of_renamed_bundles():
    """Run names keep the id on disk, so generators still find finished runs."""
    assert (
        run_dir_name("9A", "CC", 50, run_tag="tuned")
        == "9A_drag_shared_pure_cubic_N50_tuned"
    )
    assert (run_dir_name("18A", "LQ", 50, run_tag="B2m21")
            == "18A_drag_srho3p5A18A_linear_quadratic_N50_B2m21")
    assert run_dir_name("18A", "LQ_eff", 50) == "18A_drag_LQ_eff_N50"


def test_calibration_windows_are_the_extraction_windows():
    """The values the per-case fit_parameters.json files stamped (spec section 3.1)."""
    assert CALIBRATION_WINDOWS_PS == {"9A": (2.67, 14.081), "18A": (4.54, 14.768)}
